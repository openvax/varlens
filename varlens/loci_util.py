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

"""Collections of genomic intervals supporting overlap queries and unions."""

import collections
import intervaltree

from .commands.arguments import add_loci_args
from .locus import Locus


def add_args(parser):
    """Add ``--locus`` command-line options to ``parser``."""
    # TODO:
    # - Load intervals_list files
    add_loci_args(parser)


def load_from_args(args):
    """
    Return a Loci object giving the loci specified on the command line.

    If no loci-related arguments are specified, return None. This makes it
    possible to distinguish an empty set of loci, for example due to filters
    removing all loci, from the case where the user didn't specify any
    arguments.
    """
    if not args.locus:
        return None

    return Loci(Locus.parse(locus) for locus in args.locus)


class Loci:
    """Indexed collection of 0-based half-open genomic intervals and insertions.

    Non-empty intervals are stored per contig in `intervaltree.IntervalTree`
    instances, while zero-length insertion points (``start == end``) are stored
    in ``insertions``.

    Parameters
    ----------
    locus_iterator : iterable of Locus, optional
        Initial loci to add to the collection.
    contig_map : dict of str to intervaltree.IntervalTree, optional
        Pre-built per-contig interval trees to shallowly copy into
        `self.contigs` (the `IntervalTree` instances are shared).
    insertions : iterable of Locus, optional
        Pre-built zero-length insertion loci to store in ``self.insertions``.
    """

    def __init__(self, locus_iterator=(), contig_map=None, insertions=()):
        self.contigs = collections.defaultdict(intervaltree.IntervalTree)
        self.insertions = set(insertions)
        if contig_map:
            self.contigs.update(contig_map)
        for locus in locus_iterator:
            if locus.start == locus.end:
                self.insertions.add(locus)
            else:
                self.contigs[locus.contig].addi(locus.start, locus.end)

    def __iter__(self):
        for contig in sorted(self.contigs):
            for interval in sorted(self.contigs[contig]):
                yield Locus(contig, interval.begin, interval.end)
        yield from sorted(self.insertions)

    def __len__(self):
        return sum(len(tree) for tree in self.contigs.values()) + len(self.insertions)

    def intersects(self, locus):
        """Return True if ``locus`` overlaps any interval or insertion in this collection.

        Parameters
        ----------
        locus : Locus
            Query genomic interval or zero-length insertion locus.

        Returns
        -------
        bool
            True if any stored locus intersects ``locus``.
        """
        if locus in self.insertions:
            return True
        positions = locus.pileup_positions
        return (self.contigs[locus.contig].overlaps(positions.start, positions.stop)
                or any(p.contig == locus.contig and locus.start < p.start <= locus.end
                       for p in self.insertions))

    def union(self, other):
        """Return a new `Loci` containing all intervals from ``self`` and ``other``.

        Parameters
        ----------
        other : Loci
            Another collection of loci to combine with ``self``.

        Returns
        -------
        Loci
            Combined collection of intervals and insertion points.
        """
        contig_map = {}
        for contig in set(self.contigs).union(other.contigs):
            contig_map[contig] = self.contigs[contig].union(
                other.contigs[contig])
        return Loci(contig_map=contig_map, insertions=self.insertions | other.insertions)
