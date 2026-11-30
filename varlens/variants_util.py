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

"""Load, merge, filter, and convert genomic variants between VCF, CSV, and DataFrames."""

import collections
import gzip
import io
import json
import logging
import warnings
from urllib.parse import urlparse, unquote
from urllib.request import urlopen

import pandas
import varcode

from . import util, loci_util
from .locus import Locus
from .errors import InputError
from .read_evidence import pileup_collection

logger = logging.getLogger(__name__)

STANDARD_DATAFRAME_COLUMNS = [
    "genome",
    "contig",
    "interbase_start",
    "interbase_end",
    "ref",
    "alt",
]

STRUCTURAL_COLUMN = "structural_variant"
STRUCTURAL_SCHEMA = "varlens.structural_variant.v1"


def _confidence_info_for_alt(info, alt_index, num_alts):
    """Slice multi-ALT CIPOS/CIEND pairs to the selected ALT, matching varcode.vcf."""
    if num_alts <= 1 or not info:
        return info
    sliced = dict(info)
    for key in ("CIPOS", "CIEND"):
        values = sliced.get(key)
        if isinstance(values, (list, tuple)) and len(values) == 2 * num_alts:
            sliced[key] = values[2 * alt_index:2 * (alt_index + 1)]
    return sliced


def _structural_vcf_records(filename, variants, only_passing, max_variants):
    """Retain each source record before Varcode's per-event metadata deduplicates.

    Use Varcode's header/allele parsers so confidence intervals and alternate
    assemblies distinguish events even at an identical VCF locus/ALT.
    """
    from varcode.vcf_parsing import VCFHeader
    from varcode.sv_allele_parser import parse_symbolic_alt

    structural = {v for v in variants if isinstance(v, varcode.StructuralVariant)}
    if not structural:
        return {}
    keys = {(v.original_contig, v.original_start, v.original_ref, v.original_alt): v
            for v in structural}
    records = collections.defaultdict(list)
    parsed_url = urlparse(filename)
    raw = (urlopen(filename) if parsed_url.scheme in ("http", "https") else
           open(unquote(parsed_url.path) if parsed_url.scheme == "file" else filename, "rb"))
    with raw:
        content = gzip.GzipFile(fileobj=raw) if filename.endswith(".gz") else raw
        with io.TextIOWrapper(content) as stream:
            header_lines = []
            for line in stream:
                header_lines.append(line)
                if line.startswith("#CHROM"):
                    break
            header = VCFHeader.from_lines(header_lines)
            loaded = 0
            limit_reached = max_variants == 0
            for line in stream:
                if limit_reached:
                    break
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                chrom, pos, record_id, ref, alts, qual, filters = fields[:7]
                if only_passing and filters not in ("PASS", "."):
                    continue
                alt_list = alts.split(",")
                for index, alt in enumerate(alt_list):
                    if alt in (".", "*") or alt.upper() == ref.upper():
                        continue
                    if max_variants is not None and loaded >= max_variants:
                        limit_reached = True
                        break
                    loaded += 1
                    example = keys.get((chrom, int(pos), ref, alt))
                    if example is None:
                        continue
                    info = header.parse_info(fields[7])
                    alt_info = _confidence_info_for_alt(info, index, len(alt_list))
                    variant = parse_symbolic_alt(
                        chrom, int(pos), ref, alt, info=alt_info,
                        genome=example.original_genome,
                        normalize_contig_names=example.normalize_contig_names,
                        convert_ucsc_contig_names=example.convert_ucsc_contig_names)
                    if variant in structural:
                        records[variant].append({
                            "source": filename,
                            "vcf_line": line.rstrip("\r\n"),
                            "metadata": {
                                "id": None if record_id == "." else record_id,
                                "qual": None if qual == "." else float(qual),
                                "filter": (None if filters == "." else
                                           [] if filters == "PASS" else filters.split(";")),
                                "info": info,
                                "sample_info": header.parse_samples(fields[9:], fields[8])
                                if header.samples else None,
                                "alt_allele_index": index,
                                "vcf_alt_alleles": alt_list,
                            },
                        })
    if set(records) != structural:
        raise InputError("Could not retain all structural VCF source records")
    return records


def require_small_variants(variants, operation):
    """Raise :class:`~varlens.errors.InputError` if any variant is a ``StructuralVariant``."""
    for variant in variants:
        if isinstance(variant, varcode.StructuralVariant):
            raise InputError(
                "%s does not support structural variants (%s). Export/filter "
                "the calls with varlens variants, or use varlens fusions for "
                "supplied fusion RNA; interval allele counts are not junction "
                "support." % (operation, variant.short_description))


def variant_loci(variant):
    """Small-variant interval, or each known SV breakpoint as a single base."""
    if isinstance(variant, varcode.StructuralVariant):
        return [Locus.from_inclusive_coordinates(contig, position, position)
                for contig, position in variant.breakpoints]
    return [pileup_collection.to_locus(variant)]


def union_with_variant_loci(loci, variants, operation):
    """Return ``loci`` plus the pileup locus of each small variant.

    ``varlens reads`` and ``varlens allele-support`` use this to combine
    ``--locus`` with the loci of ``--variants``/``--single-variant``.

    Parameters
    ----------
    loci : loci_util.Loci or None
        Loci given explicitly, or None if none were given.
    variants : iterable of varcode.Variant
        Variants whose loci to add (see ``pileup_collection.to_locus``).
    operation : str
        What the loci are for, e.g. ``"allele support"``. Used in the error
        message for structural variants.

    Returns
    -------
    loci_util.Loci
        A new collection. The loci in ``loci`` are unchanged, although
        ``Loci.union`` may add empty per-contig entries to ``loci.contigs``.

    Raises
    ------
    InputError
        If any variant is a structural variant, which has no single locus.
    """
    variants = list(variants)
    require_small_variants(variants, operation)
    loci_of_variants = loci_util.Loci(
        pileup_collection.to_locus(variant) for variant in variants)
    return loci_of_variants if loci is None else loci.union(loci_of_variants)


def add_args(parser, positional=False):
    """Add variant input and filtering options to ``parser``."""
    from .commands.arguments import add_variant_args

    add_variant_args(parser, positional=positional)


def _load_variant_source_frames(args, variant_to_sources):
    """Load each file in ``args.variants`` and track source names per variant."""
    variant_source_names = util.name_sources(
        args.variants, args.variant_source_name,
        'variant_source_name', 'variant source')

    dfs = []
    for path, name in zip(args.variants, variant_source_names):
        prefix = (
            'metadata:' if len(args.variants) == 1 else "metadata:%s:" % name)
        df = load_as_dataframe(
            path,
            name=name,
            genome=args.genome,
            max_variants=args.max_variants_per_source,
            only_passing=not args.include_failing_variants,
            metadata_column_prefix=prefix)

        if df.shape[0] == 0:
            logger.warning("No variants loaded from: %s", path)
        else:
            for variant in df.variant:
                variant_to_sources[variant].append(name)
            dfs.append(df)
    return dfs


def _load_single_variants(args, variant_to_sources):
    """Build a DataFrame from ``--single-variant`` CLI arguments."""
    variants = []
    extra_args = {'genome': args.genome} if args.genome else {}
    for (locus_str, ref, alt) in args.single_variant:
        locus = Locus.parse(locus_str)
        variant = varcode.Variant(
            locus.contig,
            locus.inclusive_start,
            ref,
            alt,
            **extra_args)
        variants.append(variant)
        variant_to_sources[variant].append("commandline")
    return variants_to_dataframe(variants)


def _extract_structural_and_record_columns(dfs):
    """Strip and aggregate ``structural_variant`` and ``vcf_records`` across frames."""
    structural = {}
    records = collections.defaultdict(list)
    cleaned_dfs = []
    for frame in dfs:
        drop_cols = []
        if STRUCTURAL_COLUMN in frame:
            for variant, value in zip(frame.variant, frame[STRUCTURAL_COLUMN]):
                if pandas.notna(value):
                    structural.setdefault(variant, value)
            drop_cols.append(STRUCTURAL_COLUMN)
        if "vcf_records" in frame:
            for variant, value in zip(frame.variant, frame.vcf_records):
                if pandas.notna(value):
                    records[variant].extend(json.loads(value))
            drop_cols.append("vcf_records")
        cleaned_dfs.append(frame.drop(columns=drop_cols) if drop_cols else frame)
    return cleaned_dfs, structural, records


def _merge_variant_frames(dfs):
    """Outer-merge per-source variant DataFrames on variant and standard columns."""
    df = dfs[0]
    merge_keys = ["variant"] + STANDARD_DATAFRAME_COLUMNS
    for other_df in dfs[1:]:
        df = pandas.merge(df, other_df, how='outer', on=merge_keys)
    return df


def _filter_variants_dataframe(df, args):
    """Apply ``--ref``, ``--alt``, and ``--variant-locus`` filters to ``df``."""
    if args.ref:
        df = df.loc[df.ref.isin(args.ref)]
    if args.alt:
        df = df.loc[df.alt.isin(args.alt)]
    loci = loci_util.load_from_args(
        util.remove_prefix_from_parsed_args(args, "variant"))
    if loci is not None:
        df = df.loc[[
            any(loci.intersects(locus) for locus in variant_loci(v))
            for v in df.variant
        ]]
    return df


def load_from_args_as_dataframe(args):
    """
    Given parsed variant-loading arguments, return a merged and filtered DataFrame.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments produced by :func:`add_args`.

    Returns
    -------
    pandas.DataFrame or None
        Merged variant table with a ``sources`` column, or ``None`` if neither
        ``args.variants`` nor ``args.single_variant`` was specified.
    """
    if not args.variants and not args.single_variant:
        return None

    variant_to_sources = collections.defaultdict(list)
    dfs = _load_variant_source_frames(args, variant_to_sources)
    if args.single_variant:
        dfs.append(_load_single_variants(args, variant_to_sources))
    if not dfs:
        dfs.append(variants_to_dataframe([]))

    # These columns describe the typed object and its source records, not a
    # source-specific annotation. Preserve one object and all source records
    # when the same event occurs in several files.
    dfs, structural, records = _extract_structural_and_record_columns(dfs)
    df = _merge_variant_frames(dfs)

    if structural:
        df[STRUCTURAL_COLUMN] = [structural.get(v) for v in df.variant]
    if records:
        df["vcf_records"] = [json.dumps(records[v], sort_keys=True)
                             if v in records else None for v in df.variant]

    genomes = df["genome"].unique()
    if len(genomes) > 1:
        raise InputError(
            "Mixing references is not supported. "
            "Reference genomes: %s" % (", ".join(genomes)))

    df["sources"] = [" ".join(variant_to_sources[v]) for v in df.variant]
    return _filter_variants_dataframe(df, args)


def _load_vcf_dataframe(
        filename, genome, max_variants, only_passing, metadata_column_prefix):
    """Load a VCF/VCF.gz file via Varcode into a Varlens DataFrame."""
    # A successful export must not omit unsupported structural alleles.
    # Filtering PASS records and VCF placeholders remains Varcode's normal,
    # documented loading behavior.
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "error", message=r"(Could not parse|Skipped).*symbolic/breakend")
        try:
            collection = varcode.load_vcf(
                filename, genome=genome, max_variants=max_variants,
                only_passing=only_passing,
                allow_extended_nucleotides=True,
                parse_structural_variants=True)
        except UserWarning as error:
            raise InputError(
                "%s No partial output was written." % error) from error
    return variants_to_dataframe(
        collection,
        collection.metadata,
        metadata_column_prefix=metadata_column_prefix,
        source=filename,
        structural_records=_structural_vcf_records(
            filename, collection, only_passing, max_variants))


def _load_csv_dataframe(filename, genome, max_variants):
    """Load a Varlens CSV/CSV.gz file and validate required columns and records."""
    df = pandas.read_csv(
        filename, nrows=max_variants,
        dtype={"contig": str, "ref": str, "alt": str})
    if "genome" not in df and genome is not None:
        df["genome"] = genome
    for column in STANDARD_DATAFRAME_COLUMNS:
        if column not in df:
            raise InputError("Missing CSV column: %s" % column)
    for column in ['ref', 'alt']:
        df[column] = df[column].fillna('')
    # CSV cannot contain live Variant objects, even when a caller saved a
    # Python dataframe including its internal column.
    df = df.drop(columns="variant", errors="ignore")
    if "vcf_records" in df:
        for value in df.vcf_records.dropna():
            records = json.loads(value)
            if not isinstance(records, list) or not all(
                    isinstance(record, dict) for record in records):
                raise InputError("vcf_records must contain a JSON list of records")
    return df


def load_as_dataframe(
        filename,
        loader=None,
        name=None,
        genome=None,
        max_variants=None,
        only_passing=True,
        metadata_column_prefix=''):
    """Load variants from a VCF or Varlens CSV file into a pandas DataFrame.

    Parameters
    ----------
    filename : str or path-like
        Path (or URL) to a ``.vcf``, ``.vcf.gz``, ``.csv``, or ``.csv.gz`` file.
    loader : callable, optional
        Custom loader receiving ``filename`` and returning a DataFrame.
    name : str, optional
        Optional source name (defaults to ``filename``).
    genome : str or pyensembl.Genome, optional
        Reference genome name or object used when the file lacks one.
    max_variants : int, optional
        Maximum number of variants to read (must be nonnegative).
    only_passing : bool, default True
        When reading VCFs, ignore records failing VCF ``FILTER``.
    metadata_column_prefix : str, default ''
        Prefix prepended to VCF metadata columns.

    Returns
    -------
    pandas.DataFrame
        Variant DataFrame containing standard columns and live ``variant`` objects.
    """
    if name is None:
        name = filename
    filename = str(filename)
    if max_variants is not None and max_variants < 0:
        raise InputError("max_variants must be nonnegative")

    if loader is None:
        if filename.endswith((".vcf", ".vcf.gz")):
            def loader(path):
                return _load_vcf_dataframe(
                    path, genome, max_variants, only_passing, metadata_column_prefix)
        elif filename.endswith((".csv", ".csv.gz")):
            def loader(path):
                return _load_csv_dataframe(path, genome, max_variants)
        else:
            raise InputError(
                "Unsupported variant input: %s. Use VCF or Varlens CSV; "
                "for supplied fusion RNA JSON use varlens fusions." % filename)

    try:
        df = loader(filename)

        if 'genome' not in df:
            df["genome"] = genome

        if "variant" not in df:
            df["variant"] = [
                dataframe_row_to_variant(row) for (i, row) in df.iterrows()
            ]
    except (ValueError, OSError) as error:
        raise InputError("%s: %s" % (filename, error)) from error
    return df


def variants_to_dataframe(
        variants, metadata=None, metadata_column_prefix="", source=None,
        structural_records=None):
    """Convert an iterable of Varcode variants into a standard Varlens DataFrame."""
    def record(variant):
        locus = (Locus(variant.contig, variant.start - 1, variant.end)
                 if isinstance(variant, varcode.StructuralVariant) else
                 pileup_collection.to_locus(variant))
        d = {
            'variant': variant,
            'genome': str(variant.reference_name),
            'contig': variant.contig,
            'interbase_start': locus.start,
            'interbase_end': locus.end,
            'ref': variant.ref,
            'alt': variant.alt,
        }
        if isinstance(variant, varcode.StructuralVariant):
            values = variant.to_dict()
            # Genome instances are not JSON values; the canonical reference
            # name recreates the same assembly without serializing its cache.
            values["genome"] = variant.reference_name
            d[STRUCTURAL_COLUMN] = json.dumps(
                {"schema": STRUCTURAL_SCHEMA, "variant": values}, sort_keys=True)
            if source is not None:
                records = (structural_records[variant] if structural_records is not None else [{
                    "source": str(source),
                    "metadata": metadata.get(variant, {}) if metadata else {},
                }])
                d["vcf_records"] = json.dumps(records, sort_keys=True)
        if metadata:
            for (name, value) in metadata.get(variant, {}).items():
                if name == 'info':
                    for (info_col, value) in (value or {}).items():
                        column = '%sinfo:%s' % (
                            metadata_column_prefix, info_col)
                        d[column] = value
                else:
                    d["%s%s" % (metadata_column_prefix, name.lower())] = value
        return d

    rows = [record(v) for v in variants]
    df = (pandas.DataFrame.from_records(rows) if rows else
          pandas.DataFrame(columns=STANDARD_DATAFRAME_COLUMNS + ["variant"]))
    column_indices = {
        column: i for (i, column) in enumerate(STANDARD_DATAFRAME_COLUMNS)
    }
    columns = sorted(df.columns, key=lambda col: column_indices.get(col, 100))
    return df[columns]


def dataframe_row_to_variant(row):
    """Reconstruct a ``varcode.Variant`` or ``varcode.StructuralVariant`` from a DataFrame row."""
    serialized = row.get(STRUCTURAL_COLUMN)
    if serialized is not None and pandas.notna(serialized):
        payload = json.loads(serialized)
        if not isinstance(payload, dict) or payload.get("schema") != STRUCTURAL_SCHEMA:
            raise InputError("Unsupported structural_variant schema")
        try:
            variant = varcode.StructuralVariant(**payload["variant"])
        except (KeyError, TypeError, ValueError) as error:
            raise InputError("Invalid structural_variant payload: %s" % error) from error
        expected = (variant.reference_name, variant.contig, variant.start - 1,
                    variant.end, variant.ref, variant.alt)
        observed = (row.genome, str(row.contig), row.interbase_start,
                    row.interbase_end, row.ref, row.alt)
        if expected != observed:
            raise InputError("CSV columns disagree with structural_variant payload")
        return variant
    if any(character in row.alt for character in "<>[]."):
        raise InputError("Structural CSV alleles require the structural_variant "
                         "column; load the original VCF to preserve event fields")
    return varcode.Variant(
        genome=row.genome,
        contig=row.contig,
        start=(row.interbase_start if row.ref == '' and
               row.interbase_start == row.interbase_end else row.interbase_start + 1),
        ref=row.ref,
        alt=row.alt,
        allow_extended_nucleotides=True)


def dataframe_to_variants(df):
    """Convert a Varlens variant DataFrame into a ``varcode.VariantCollection``."""
    for column in STANDARD_DATAFRAME_COLUMNS:
        if column not in df:
            raise ValueError("Missing column: %s" % column)

    extra_columns = [
        c for c in df.columns if c not in STANDARD_DATAFRAME_COLUMNS + ["variant"]
    ]
    metadata = {}
    for (_i, row) in df.iterrows():
        variant = dataframe_row_to_variant(row)
        metadata[variant] = {c: row[c] for c in extra_columns}

    return varcode.VariantCollection(
        metadata.keys(), source_to_metadata_dict={"dataframe": metadata})


def load_csv(filename, genome=None):
    """Load a Varlens CSV file directly as a ``varcode.VariantCollection``."""
    df = load_as_dataframe(str(filename), genome=genome)
    return dataframe_to_variants(df)
