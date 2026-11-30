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

"""Count allele-level and variant-level read support across BAM/SAM sources."""

import collections
import logging

import pandas

from .locus import normalize_contig
from .read_evidence.pileup_collection import to_locus

logger = logging.getLogger(__name__)

EXPECTED_COLUMNS = [
    "source",
    "contig",
    "interbase_start",
    "interbase_end",
    "allele",
    "count",
]

SUPPORT_METRICS = (
    "num_alt",
    "num_ref",
    "num_other",
    "total_depth",
    "alt_fraction",
    "any_alt_fraction",
)


def allele_support_df(loci, sources):
    """Return a DataFrame of allele counts for all given loci in the read sources.

    Parameters
    ----------
    loci : iterable of Locus
        Genomic intervals to query across ``sources``.
    sources : iterable of ReadSource
        Read sources from which to count supporting reads.

    Returns
    -------
    pandas.DataFrame
        Table with columns ``source``, ``contig``, ``interbase_start``,
        ``interbase_end``, ``allele``, and ``count``.
    """
    return pandas.DataFrame(
        allele_support_rows(loci, sources),
        columns=EXPECTED_COLUMNS)


def allele_support_rows(loci, sources):
    """Yield per-allele count rows as ``pandas.Series`` across ``sources`` and ``loci``.

    Parameters
    ----------
    loci : iterable of Locus
        Genomic intervals to inspect.
    sources : iterable of ReadSource
        Read sources to query in order.

    Yields
    ------
    pandas.Series
        One row per ``(source, locus, allele)`` tuple with keys matching
        :data:`EXPECTED_COLUMNS`.
    """
    for source in sources:
        logger.info("Reading from: %s (%s)", source.name, source.filename)
        for locus in loci:
            grouped = dict(source.pileups([locus]).group_by_allele(locus))
            if grouped:
                items = grouped.items()
            else:
                items = [("N" * (locus.end - locus.start), None)]
            for (allele, group) in items:
                d = {
                    "source": source.name,
                    "contig": locus.contig,
                    "interbase_start": str(locus.start),
                    "interbase_end": str(locus.end),
                    "allele": allele,
                    "count": group.num_reads() if group is not None else 0,
                }
                yield pandas.Series(d)


def _index_allele_support(allele_support_df):
    """Index an allele support DataFrame by ``(source, contig, start, end)``."""
    df = allele_support_df.copy()
    df[["interbase_start", "interbase_end"]] = (
        df[["interbase_start", "interbase_end"]].astype(int))
    sources = sorted(df["source"].unique())

    allele_support_dict = collections.defaultdict(dict)
    for (_i, row) in df.iterrows():
        key = (
            row["source"],
            normalize_contig(row.contig),
            row.interbase_start,
            row.interbase_end,
        )
        allele_support_dict[key][row.allele] = (
            allele_support_dict[key].get(row.allele, 0) + row["count"]
        )
    # Convert to a regular dict so missing lookups raise KeyError.
    return sources, dict(allele_support_dict)


def _lookup_variant_alleles(variant, source, allele_support_dict, ignore_missing):
    """Fetch ``{allele: count}`` for one ``(variant, source)`` pair."""
    locus = to_locus(variant)
    key = (source, locus.contig, locus.start, locus.end)
    try:
        return allele_support_dict[key]
    except KeyError:
        if ignore_missing:
            logger.warning(
                "No allele counts in source %s for variant %s", source, variant
            )
            return {}
        raise ValueError(
            "No allele counts in source %s for variant %s" % (source, str(variant))
        )


def variant_support(variants, allele_support_df, ignore_missing=False):
    '''
    Collect the read evidence support for the given variants.

    Parameters
    ----------

    variants : iterable of varcode.Variant

    allele_support_df : dataframe
        Allele support dataframe, as output by the varlens allele-support tool.
        It should have columns: source, contig, interbase_start, interbase_end,
        allele, and count (the number of supporting reads).

    ignore_missing : boolean
        If True, variants with no allele counts have zero depth. Otherwise
        missing counts raise ValueError.

    Returns
    -------
    pandas.DataFrame
        Rows are variants; columns have two named levels, ``measurement`` and
        ``source``. Metrics are num_alt, num_ref, num_other, total_depth,
        alt_fraction, and any_alt_fraction. For example, ``frame["num_alt"]``
        selects all sources' alternate-read counts.
    '''
    missing = [
        c for c in EXPECTED_COLUMNS if c not in allele_support_df.columns
    ]
    if missing:
        raise ValueError("Missing columns: %s" % " ".join(missing))

    variants = list(variants)
    sources, allele_support_dict = _index_allele_support(allele_support_df)

    dataframe_dicts = collections.defaultdict(
        lambda: collections.defaultdict(list))

    for variant in variants:
        for source in sources:
            alleles = _lookup_variant_alleles(
                variant, source, allele_support_dict, ignore_missing
            )
            alt = alleles.get(variant.alt, 0)
            ref = alleles.get(variant.ref, 0)
            total = sum(alleles.values())
            other = total - alt - ref

            dataframe_dicts["num_alt"][source].append(alt)
            dataframe_dicts["num_ref"][source].append(ref)
            dataframe_dicts["num_other"][source].append(other)
            dataframe_dicts["total_depth"][source].append(total)
            dataframe_dicts["alt_fraction"][source].append(
                float(alt) / max(1, total))
            dataframe_dicts["any_alt_fraction"][source].append(
                float(alt + other) / max(1, total))

    dataframes = {
        metric: pandas.DataFrame(
            dataframe_dicts[metric], index=variants, columns=sources)
        for metric in SUPPORT_METRICS
    }
    result = pandas.concat(dataframes, axis=1, names=["measurement", "source"])
    result.index.name = "variant"
    return result
