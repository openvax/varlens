# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Multi-locus pileup container for grouping and summarizing read support."""

from __future__ import annotations

from collections import namedtuple, defaultdict
from collections.abc import Iterable
import logging
import itertools
import os
import re
from typing import Any

import pandas
from pysam import Samfile

from ..locus import Locus, normalize_contig, chromosome_name_map
from . import Pileup, PileupElement, alignment_key, read_key

logger = logging.getLogger(__name__)

MatchingEvidence = namedtuple("MatchingEvidence", "ref alt other")


def _iter_single_base_loci(loci, normalized_contig_names):
    """Yield single-base loci in sorted genomic order for localized BAM access."""
    return itertools.chain.from_iterable(
        (Locus.from_interbase_coordinates(locus_interval.contig, pos)
         if normalized_contig_names else
         Locus(locus_interval.contig, pos, pos + 1)
         for pos in locus_interval.pileup_positions)
        for locus_interval in sorted(loci))


def _populate_locus_pileup(pysam_samfile, chromosome, locus, result):
    """Fetch pysam pileup reads for one single-base ``locus`` into ``result``."""
    # Keep quality and mate filtering in PileupCollection.filter;
    # current pysam otherwise drops low-quality/overlapping bases.
    columns = pysam_samfile.pileup(
        chromosome,
        locus.position,
        locus.position + 1,  # exclusive, 0-indexed
        truncate=True,
        stepper="nofilter",
        min_base_quality=0,
        ignore_overlaps=False,
        ignore_orphans=False,
        max_depth=2**31 - 1)
    try:
        column = next(columns)
    except StopIteration:
        # No reads align to this locus.
        return

    # Storing column.pileups before exhausting columns is required because
    # advancing the iterator invalidates the previous column.
    pileups = column.pileups
    if list(columns):
        raise RuntimeError(
            "Expected at most one truncated pileup column at %s" % locus
        )
    for pileup_read in pileups:
        if not pileup_read.is_refskip:
            element = PileupElement.from_pysam_alignment(locus, pileup_read)
            result.pileups[locus].append(element)


class PileupCollection:
    '''
    A collection of Pileup instances for some loci.

    Attributes
    ----------
    pileups : dict of Locus to Pileup, optional
        A map from 1-base Locus instances to the Pileup at that locus.

    parent : PileupCollection, optional
        For PileupCollection instances that are derived (e.g. by filtering)
        from another instance, this attribute tracks the parent instance.

    normalized_contig_names : bool, optional
        Allow normalized aliases when looking up loci. Derived collections
        inherit this setting from their parent.
    '''

    def __init__(self, pileups=None, parent=None, normalized_contig_names=True):
        '''Construct a new PileupCollection.'''
        if pileups is None:
            pileups = {}
        self.pileups = pileups
        self.parent = parent
        self.normalized_contig_names = (
            parent.normalized_contig_names if parent is not None
            else normalized_contig_names)

    def pileup(self, locus):
        '''
        Given a 1-base locus, return the Pileup at that locus.

        Raises a KeyError if this PileupCollection does not have a Pileup at
        the specified locus.
        '''
        locus = to_locus(locus)
        if len(locus.positions) != 1:
            raise ValueError("Not a single-base locus: %s" % locus)
        return self.pileups[self._single_base_locus(locus, locus.start)]

    def _single_base_locus(self, locus, position):
        # Prefer an exact stored contig so raw names such as 'chr1' and '1'
        # remain distinct. Retain alias lookup for normalized collections.
        base_locus = Locus(locus.contig, position, position + 1)
        if self.normalized_contig_names and base_locus not in self.pileups:
            base_locus = base_locus._replace(
                contig=normalize_contig(base_locus.contig))
        return base_locus

    def at(self, *loci):
        '''
        Return a new PileupCollection instance including only pileups for
        the specified loci.
        '''
        loci = [to_locus(obj) for obj in loci]
        single_position_loci = []
        for locus in loci:
            for position in locus.pileup_positions:
                single_position_loci.append(
                    self._single_base_locus(locus, position))
        pileups = {
            locus: self.pileups[locus] for locus in single_position_loci
        }
        return PileupCollection(pileups, self)

    def loci(self):
        '''Return the loci included in this instance.'''
        return list(self.pileups)

    def reads(self):
        '''
        The reads in this PileupCollection. All reads will have an alignment
        that overlaps at least one of the included loci.

        Since SAM (and pysam) have no real notion of a "read", the returned
        instances are actually pysam.AlignedSegment instances, (i.e.
        alignments). However, only one alignment will be returned by this
        method per read.

        Returns
        -------
        list of pysam.AlignedSegment
            If a particular read has more than one alignment in this
            PileupCollection (e.g. one primary and one secondary), then the
            alignment returned is the one with the highest mapping quality.
        '''
        def alignment_precedence(pysam_alignment_record):
            return pysam_alignment_record.mapping_quality

        result = {}
        for pileup in self.pileups.values():
            for e in pileup.elements:
                key = read_key(e.alignment)
                if key not in result or (
                        alignment_precedence(e.alignment) >
                        alignment_precedence(result[key])):
                    result[key] = e.alignment
        return list(result.values())

    def num_reads(self):
        '''Return the number of reads in this PileupCollection.'''
        return len(self.reads())

    def read_attribute(self, attribute):
        '''
        Query a read attribute across all reads in this PileupCollection.

        Parameters
        ----------
        attribute : str
            Attribute to query. See ``PileupCollection.read_attributes`` for
            possible attributes.

        Returns
        -------
        pandas.Series
            Values for the attribute in each read. The order of reads is fixed,
            so multiple calls to this function return corresponding values.
        '''
        return self.read_attributes([attribute])[attribute]

    @staticmethod
    def _collect_tag_columns(reads, include):
        """Extract sorted ``TAG_<key>`` columns across ``reads``."""
        if not reads:
            return [], {}
        tag_dicts = [dict(x.get_tags()) for x in reads]
        tag_keys = set.union(*(set(item.keys()) for item in tag_dicts))
        possible_names = []
        columns = {}
        for tag_key in sorted(tag_keys):
            column_name = "TAG_%s" % tag_key
            possible_names.append(column_name)
            if include(column_name):
                columns[column_name] = [d.get(tag_key) for d in tag_dicts]
        return possible_names, columns

    def read_attributes(self, attributes=None):
        '''
        Collect read attributes across reads in this PileupCollection into a
        pandas.DataFrame.

        Valid attributes are the following properties of a pysam.AlignedSegment
        instance. See the `pysam API documentation
        <https://pysam.readthedocs.io/en/latest/api.html#pysam.AlignedSegment>`_
        for their meanings.

             * cigarstring
             * flag
             * inferred_length
             * is_duplicate
             * is_paired
             * is_proper_pair
             * is_qcfail
             * is_read1
             * is_read2
             * is_reverse
             * is_secondary
             * is_unmapped
             * mapping_quality
             * mate_is_reverse
             * mate_is_unmapped
             * next_reference_id
             * next_reference_start
             * query_alignment_end
             * query_alignment_length
             * query_alignment_qualities
             * query_alignment_sequence
             * query_alignment_start
             * query_length
             * query_name
             * reference_end
             * reference_id
             * reference_length
             * reference_start
             * template_length

        (Note: the above list is parsed into the _READ_ATTRIBUTE_NAMES class
        variable, so be careful when modifying it.)

        Additionally, for alignment "tags" (arbitrary key values associated
        with an alignment), a column of the form "TAG_{tag name}" is
        included.

        Finally, the column "pysam_alignment_record" gives the underlying
        ``pysam.AlignedSegment`` instances.

        Parameters
        ----------
        attributes : list of str, optional
            List of columns to include. If unspecified, all columns are
            included in the result.

        Returns
        -------
        pandas.DataFrame
            Read attributes table.
        '''
        def include(attribute):
            return attributes is None or attribute in attributes

        reads = self.reads()
        possible_column_names = list(PileupCollection._READ_ATTRIBUTE_NAMES)
        result = {
            name: [getattr(read, name) for read in reads]
            for name in PileupCollection._READ_ATTRIBUTE_NAMES
            if include(name)
        }

        tag_names, tag_columns = self._collect_tag_columns(reads, include)
        possible_column_names.extend(tag_names)
        result.update(tag_columns)

        possible_column_names.append("pysam_alignment_record")
        if include("pysam_alignment_record"):
            result["pysam_alignment_record"] = reads

        if attributes is not None:
            for attribute in attributes:
                if attribute not in result:
                    raise ValueError(
                        "No such attribute: %s. Valid attributes are: %s"
                        % (attribute, " ".join(possible_column_names)))

        return pandas.DataFrame(result)

    # Parse the bulleted list of attributes in the previous method's docstring.
    _READ_ATTRIBUTE_NAMES = []
    for line in (read_attributes.__doc__ or "").split("\n"):
        match = re.match(r"\s+\*\s*(\w+)\s*", line)
        if match:
            _READ_ATTRIBUTE_NAMES.append(match.groups()[0])

    def _map_reads_to_alleles_nonempty(self, locus):
        """Build ``(loci, alignment_key -> phased allele)`` for a >=1-base locus."""
        read_to_allele = None
        loci = []
        for position in locus.positions:
            base_position = self._single_base_locus(locus, position)
            loci.append(base_position)
            new_read_to_allele = {}
            for element in self.pileups[base_position]:
                allele_prefix = ""
                key = alignment_key(element.alignment)
                if read_to_allele is not None:
                    try:
                        allele_prefix = read_to_allele[key]
                    except KeyError:
                        continue
                new_read_to_allele[key] = allele_prefix + element.bases
            read_to_allele = new_read_to_allele
        return loci, read_to_allele

    def _map_reads_to_alleles_insertion(self, locus):
        """Build ``(loci, alignment_key -> inserted bases)`` for a 0-base locus."""
        position_before = self._single_base_locus(locus, locus.pileup_positions.start)
        read_to_allele = {}
        for element in self.pileups[position_before]:
            if not element.bases:
                continue
            allele = element.bases[1:]
            # Reference support requires an observed right flank.
            if not allele and not any(
                    start <= locus.start < end
                    for start, end in element.alignment.get_blocks()):
                continue
            read_to_allele[alignment_key(element.alignment)] = allele
        return [position_before], read_to_allele

    def group_by_allele(self, locus):
        '''
        Split the PileupCollection by the alleles suggested by the reads at the
        specified locus.

        If a read has an insertion immediately following the locus, then the
        insertion is included in the allele. For example, if locus is the
        1-base range [5,6), one allele might be "AGA", indicating that at
        locus 5 some read has an "A" followed by a 2-base insertion ("GA"). If
        a read has a deletion at the specified locus, the allele is the empty
        string.

        The given locus may include any number of bases. If the locus includes
        multiple bases, then the alleles consist of all bases aligning to that
        range in any read. Note that only sequences actually sequenced in a
        particular read are included. For example, if one read has "ATT" at a
        locus and another read has "GCC", then the alleles are "ATT" and
        "GCC", but not "GTT". That is, the bases in each allele are phased. For
        this reason, only reads that overlap the entire locus are included.

        If the locus is an empty interval (e.g. [5,5)), then the alleles
        consist only of inserted bases. In this example, only bases inserted
        between reference positions 4 and 5 (zero-based) would be included.
        An insertion after position 5 uses [6,6). In the previous example, the allele
        would be "GA", indicating a 2-base insertion. Reads that have no
        insertion at that position (matches or deletions) would have the empty
        string as their allele.

        Parameters
        ----------
        locus : Locus
            The reference locus, encompassing 0 or more bases.

        Returns
        -------
        dict of str to PileupCollection
            Keys are nucleotide strings giving the bases sequenced at the
            locus, sorted by supporting read count descending (ties broken
            lexicographically).
        '''
        locus = to_locus(locus)
        if locus.positions:
            loci, read_to_allele = self._map_reads_to_alleles_nonempty(locus)
        else:
            loci, read_to_allele = self._map_reads_to_alleles_insertion(locus)

        split = defaultdict(lambda: PileupCollection(pileups={}, parent=self))
        for base_locus in loci:
            pileup = self.pileups[base_locus]
            for e in pileup.elements:
                allele = read_to_allele.get(alignment_key(e.alignment))
                if allele is not None:
                    if base_locus in split[allele].pileups:
                        split[allele].pileups[base_locus].append(e)
                    else:
                        split[allele].pileups[base_locus] = Pileup(base_locus, [e])

        # Sort by number of reads (descending), breaking ties lexicographically.
        def sorter(pair):
            (allele, pileup_collection) = pair
            return (-1 * pileup_collection.num_reads(), allele)

        return dict(sorted(split.items(), key=sorter))

    def allele_summary(self, locus, score=lambda x: x.num_reads()):
        '''
        Convenience method to summarize the evidence for each of the alleles
        present at a locus. Applies a score function to the PileupCollection
        associated with each allele.

        See also ``PileupCollection.group_by_allele``.

        Parameters
        ----------
        locus : Locus
            The reference locus, encompassing 0 or more bases.

        score : callable, optional
            Function applied to each allele's :class:`PileupCollection`.
            Defaults to counting the number of supporting reads.

        Returns
        -------
        list of tuple
            List of ``(allele, score)`` pairs.
        '''
        locus = to_locus(locus)
        return [
            (allele, score(x))
            for (allele, x) in self.group_by_allele(locus).items()
        ]

    def group_by_match(self, variant):
        '''
        Given a variant, split the PileupCollection based on whether the
        data supports the reference allele, the alternate allele, or neither.

        Parameters
        ----------
        variant : varcode.Variant
            The variant. Must have fields ``ref`` and ``alt``.

        Returns
        -------
        MatchingEvidence
            Named tuple with fields ``(ref, alt, other)``, each a ``dict``
            mapping allele strings to the :class:`PileupCollection` supporting
            them.
        '''
        locus = to_locus(variant)
        if len(variant.ref) != len(locus.positions):
            logger.warning(
                "Ref is length %d but locus has %d bases in variant: %s",
                len(variant.ref),
                len(locus.positions),
                variant,
            )

        alleles_dict = self.group_by_allele(locus)
        single_base_loci = [
            self._single_base_locus(locus, position)
            for position in locus.positions
        ]
        empty_pileups = {
            base_locus: Pileup(locus=base_locus, elements=[])
            for base_locus in single_base_loci
        }
        empty_collection = PileupCollection(pileups=empty_pileups, parent=self)

        ref = {variant.ref: alleles_dict.pop(variant.ref, empty_collection)}
        alt = {variant.alt: alleles_dict.pop(variant.alt, empty_collection)}
        other = alleles_dict

        # TODO: consider end of read issues for insertions
        return MatchingEvidence(ref, alt, other)

    def match_summary(self, variant, score=lambda x: x.num_reads()):
        '''
        Convenience method to summarize the evidence for and against a variant
        using a user-specified score function.

        See also ``PileupCollection.group_by_match``.

        Parameters
        ----------
        variant : varcode.Variant
            The variant. Must have fields ``ref`` and ``alt``.

        score : callable, optional
            Function applied to each :class:`PileupCollection`. Defaults to
            counting the number of supporting reads.

        Returns
        -------
        list of tuple
            List of ``(allele, score)`` pairs with reference first, alternate
            second, and any other alleles following.
        '''
        split = self.group_by_match(variant)

        def name(allele_to_pileup_collection):
            return ",".join(allele_to_pileup_collection)

        def aggregate_and_score(pileup_collections):
            merged = PileupCollection.merge(*pileup_collections)
            return score(merged)

        result = [
            (name(split.ref), aggregate_and_score(split.ref.values())),
            (name(split.alt), aggregate_and_score(split.alt.values())),
        ]
        result.extend(
            (allele, score(collection))
            for (allele, collection) in split.other.items())
        return result

    def filter(self,
            drop_duplicates=False,
            drop_improper_mate_pairs=False,
            min_mapping_quality=None,
            min_base_quality=None,
            filters=None):
        '''
        Return a new PileupCollection that includes only pileup elements
        satisfying the specified criteria.

        Parameters
        ----------
        drop_duplicates : bool, default False
            Remove alignments with the ``is_duplicate`` flag.

        drop_improper_mate_pairs : bool, default False
            Retain only alignments that have ``is_proper_pair`` set.

        min_mapping_quality : int, optional
            If specified, retain only alignments with mapping quality >= the
            specified threshold.

        min_base_quality : int, optional
            If specified, retain only pileup elements where the base quality
            for the bases aligning to the pileup's locus are >= the specified
            threshold.

        filters : list of callable, optional
            User-specified predicates called on each :class:`PileupElement`.

        Returns
        -------
        PileupCollection
            New collection containing only elements matching all filters.
        '''
        filters = list(filters or [])
        if drop_duplicates:
            filters.append(lambda e: not e.alignment.is_duplicate)
        if drop_improper_mate_pairs:
            filters.append(lambda e: e.alignment.is_proper_pair)
        if min_mapping_quality is not None:
            filters.append(
                lambda e: e.alignment.mapping_quality >= min_mapping_quality)
        if min_base_quality is not None:
            filters.append(
                lambda e: e.min_base_quality >= min_base_quality)
        pileups = {
            locus: pileup.filter(filters)
            for (locus, pileup) in self.pileups.items()
        }
        return PileupCollection(pileups=pileups, parent=self)

    def merge(self, *others):
        '''
        Return a new PileupCollection that is the union of self and the other
        specified collections.
        '''
        new_pileups = {}
        for collection in (self,) + others:
            for (locus, pileup) in collection.pileups.items():
                if locus in new_pileups:
                    new_pileups[locus].update(pileup)
                else:
                    new_pileups[locus] = Pileup(locus, pileup.elements)
        return PileupCollection(new_pileups, parent=self)

    @staticmethod
    def from_bam(
        pysam_samfile: Samfile | str | os.PathLike[str],
        loci: Iterable[Any],
        normalized_contig_names: bool = True,
    ) -> PileupCollection:
        '''
        Create a PileupCollection for a set of loci from a BAM file.

        Parameters
        ----------
        pysam_samfile : pysam.Samfile or str or os.PathLike
            Open BAM handle or path to an indexed BAM file.

        loci : iterable of Locus
            Loci to collect pileups for.

        normalized_contig_names : bool, default True
            If true, normalize contig names and map aliases to BAM references.
            If false, preserve the supplied Locus contig names exactly.

        Returns
        -------
        PileupCollection
            Pileups for the specified loci including all alignments (duplicates,
            secondary alignments, etc.). Use :meth:`PileupCollection.filter` to
            filter alignments.
        '''
        loci = [to_locus(obj) for obj in loci]

        close_on_completion = False
        if isinstance(pysam_samfile, (str, os.PathLike)):
            pysam_samfile = Samfile(os.fspath(pysam_samfile))
            close_on_completion = True

        try:
            name_map = (
                chromosome_name_map(pysam_samfile.references)
                if normalized_contig_names else None
            )
            result = PileupCollection(
                {}, normalized_contig_names=normalized_contig_names)

            for locus in _iter_single_base_loci(loci, normalized_contig_names):
                result.pileups[locus] = Pileup(locus, [])
                if name_map is not None:
                    try:
                        chromosome = name_map[locus.contig]
                    except KeyError:
                        logger.warning("No such contig in bam: %s", locus.contig)
                        continue
                else:
                    chromosome = locus.contig
                _populate_locus_pileup(pysam_samfile, chromosome, locus, result)
            return result
        finally:
            if close_on_completion:
                pysam_samfile.close()


def to_locus(variant_or_locus):
    """Return the half-open reference interval for a Variant or Locus.

    Varcode substitutions and deletions use inclusive one-based coordinates.
    Its insertions have an empty reference allele and are anchored at the
    preceding one-based base; their interbase interval is [start, start).
    """
    if getattr(variant_or_locus, "is_structural", False):
        from ..errors import InputError
        raise InputError("A structural variant cannot be represented as one "
                         "pileup locus. Specify explicit loci for raw reads; "
                         "interval allele counts are not junction support.")
    if isinstance(variant_or_locus, Locus):
        return variant_or_locus
    try:
        return variant_or_locus.locus
    except AttributeError:
        if variant_or_locus.ref == "":
            # Varcode anchors insertions at the preceding one-based base.
            return Locus.from_interbase_coordinates(
                variant_or_locus.contig,
                variant_or_locus.start,
                variant_or_locus.start)
        # IMPORTANT: if varcode someday changes from inclusive to interbase
        # coordinates, this will need to be updated.
        return Locus.from_inclusive_coordinates(
            variant_or_locus.contig,
            variant_or_locus.start,
            variant_or_locus.end)
