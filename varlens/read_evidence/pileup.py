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

"""Ordered collection of :class:`PileupElement` records at a single genomic base."""


class Pileup:
    '''
    A Pileup is a collection of PileupElement instances at a particular locus.

    Attributes
    ----------
    locus : varlens.locus.Locus
        The reference locus. Must be length 1, i.e. a single base.

    elements : dict of PileupElement to None
        Logically an ordered set implemented as an insertion-ordered ``dict``
        with all values mapping to ``None``.
    '''

    def __init__(self, locus, elements):
        '''
        Construct a new Pileup.

        Parameters
        ----------
        locus : varlens.locus.Locus
            The reference locus. Must be length 1, i.e. a single base.

        elements : iterable of PileupElement
            The pileup elements. The locus field of these instances must
            match the locus parameter.
        '''
        self.locus = locus
        self.elements = {e: None for e in elements}
        for e in self.elements:
            if e.locus != self.locus:
                raise ValueError(
                    "Element locus (%s) != Pileup locus (%s)"
                    % (e.locus, self.locus)
                )

    def __iter__(self):
        return iter(self.elements)

    def __len__(self):
        return len(self.elements)

    def append(self, element):
        '''
        Append a PileupElement to this Pileup. If an identical PileupElement is
        already part of this Pileup, do nothing.
        '''
        if element.locus != self.locus:
            raise ValueError(
                "Element locus (%s) != Pileup locus (%s)"
                % (element.locus, self.locus)
            )
        self.elements[element] = None

    def update(self, other):
        '''Add all pileup elements from ``other`` into ``self``.'''
        if self.locus != other.locus:
            raise ValueError(
                "Other Pileup locus (%s) != Pileup locus (%s)"
                % (other.locus, self.locus)
            )
        self.elements.update(other.elements)

    def filter(self, filters):
        '''
        Apply filters to the pileup elements, and return a new Pileup with the
        filtered elements removed.

        Parameters
        ----------
        filters : list of callable
            Predicates taking a :class:`PileupElement` and returning bool.
            A PileupElement is retained if all filters return True.
        '''
        new_elements = [
            e for e in self.elements
            if all(function(e) for function in filters)]
        return Pileup(self.locus, new_elements)
