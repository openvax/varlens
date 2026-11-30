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

"""BAM/SAM read source wrapper with indexing, filtering, and pileup extraction."""

import logging

import intervaltree
import pysam

from . import read_evidence
from .locus import chromosome_name_map
# alignment_key and read_key are defined in read_evidence.util; importing them
# here keeps varlens.read_source.alignment_key/read_key working.
from .read_evidence import alignment_key, read_key  # noqa: F401

logger = logging.getLogger(__name__)


class ReadSource:
    """Wrapper around a SAM/BAM file providing filtered reads and pileups.

    Parameters
    ----------
    name : str
        Human-readable label identifying this read source in output tables.
    filename : str
        Path to a SAM or BAM file.
    read_filters : iterable of callable, optional
        Predicates taking a ``pysam.AlignedSegment`` and returning True if
        the read should be retained.
    """

    def __init__(self, name, filename, read_filters=None):
        self.name = name
        self.filename = filename
        self.handle = pysam.Samfile(filename)
        self.read_filters = list(read_filters) if read_filters is not None else []

        self.chromosome_name_map = chromosome_name_map(self.handle.references)

    def index_if_needed(self):
        """Create a BAM index on disk and reopen the handle if missing."""
        if self.filename.endswith(".bam") and not self.handle.has_index():
            # pysam requires an index even to iterate through a bam by locus.
            logger.info("Attempting to create BAM index for file: %s", self.filename)
            samtools_output = pysam.index(self.filename)
            if samtools_output:
                logger.info("Done indexing: %s", samtools_output)
            else:
                logger.info("Done indexing")

            # Reopen
            self.handle.close()
            self.handle = pysam.Samfile(self.filename)

    def reads(self, loci=None):
        """Yield alignments passing ``self.read_filters``, optionally restricted to ``loci``.

        Parameters
        ----------
        loci : iterable of Locus, optional
            Genomic intervals to restrict reads to. If ``None``, all alignments
            in the file are yielded.

        Returns
        -------
        generator of pysam.AlignedSegment
            Filtered alignments deduplicated by alignment key when fetching
            across multiple loci.
        """
        if loci is None:
            def reads_iterator():
                return self.handle.fetch(until_eof=True)
        elif self.filename.endswith(".sam"):
            # Inefficient linear scan for unindexed SAM inputs.
            chromosome_intervals = {}
            for locus in loci:
                try:
                    chromosome = self.chromosome_name_map[locus.contig]
                except KeyError:
                    logger.warning("No such contig in bam: %s", locus.contig)
                    continue
                positions = locus.pileup_positions
                chromosome_intervals.setdefault(
                    chromosome, intervaltree.IntervalTree()
                ).addi(positions.start, positions.stop)

            def reads_iterator():
                seen = set()
                for read in self.handle.fetch(until_eof=True):
                    intervals = chromosome_intervals.get(read.reference_name)
                    if not intervals or not intervals.overlaps_range(
                            read.reference_start,
                            read.reference_end):
                        continue
                    key = alignment_key(read)
                    if key not in seen:
                        yield read
                        seen.add(key)
        else:
            self.index_if_needed()

            def reads_iterator():
                seen = set()
                for locus in loci:
                    try:
                        chromosome = self.chromosome_name_map[locus.contig]
                    except KeyError:
                        logger.warning("No such contig in bam: %s", locus.contig)
                        continue
                    for read in self.handle.fetch(
                            chromosome,
                            locus.pileup_positions.start,
                            locus.pileup_positions.stop):
                        key = alignment_key(read)
                        if key not in seen:
                            yield read
                            seen.add(key)

        return (
            read for read in reads_iterator()
            if self.read_passes_filters(read))

    def read_passes_filters(self, read):
        """Return True if ``read`` satisfies every predicate in ``self.read_filters``."""
        return all(read_filter(read) for read_filter in self.read_filters)

    def pileups(self, loci):
        """Build a filtered :class:`~varlens.read_evidence.PileupCollection` for ``loci``.

        Parameters
        ----------
        loci : iterable of Locus
            Genomic intervals to extract pileups for.

        Returns
        -------
        varlens.read_evidence.PileupCollection
            Pileups at the requested loci with ``self.read_filters`` applied.
        """
        self.index_if_needed()
        collection = read_evidence.PileupCollection.from_bam(self.handle, loci)
        if self.read_filters:
            for (locus, pileup) in collection.pileups.items():
                collection.pileups[locus] = pileup.filter(
                    [lambda element:
                        self.read_passes_filters(element.alignment)])
        return collection
