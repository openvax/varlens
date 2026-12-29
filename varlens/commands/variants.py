# PYTHON_ARGCOMPLETE_OK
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

'''
Given variants from one or more VCF or CSV files, apply filters, add additional
columns, and output to CSV.

Currently we can only output to CSV, not VCF.

A number of useful annotations can be added for each variant by specifying
options of the form '--include-XXX', e.g. '--include-gene'. See detailed help
below.

Examples:

Print basic info for the variants found in two VCF files. Note that variants
found in both files are listed in one row, and the 'sources' column lists
the files each variant was found in:

    %(prog)s tests/data/CELSR1/vcfs/vcf_1.vcf tests/data/CELSR1/vcfs/vcf_2.vcf

Same as the above but include additional columns giving varcode variant effect
annotations and the genes the variants overlap, and write to a file:

    %(prog)s tests/data/CELSR1/vcfs/vcf_1.vcf tests/data/CELSR1/vcfs/vcf_2.vcf \\
        --include-effect \\
        --include-gene \\
        --out /tmp/result.csv

Print counts for number of reads supporting reference/variant/other alleles
from the specified BAMs, counting only reads with mapping quality >= 10:

    %(prog)s tests/data/CELSR1/vcfs/vcf_1.vcf \\
        --include-read-evidence \\
        --reads tests/data/CELSR1/bams/*.bam \\
        --min-mapping-quality 10

'''

import logging
import sys

from . import configure_logging
from .arguments import (
    add_variant_args,
    add_variant_include_args,
    add_verbose_arg,
    add_version_arg,
)
from .help import HelpArgumentParser, enable_argcomplete
from ..errors import input_errors

logger = logging.getLogger(__name__)


def configure_parser(parser):
    """Add ``variants`` arguments to ``parser``."""
    parser.usage = "%(prog)s [VCF_OR_CSV ...] [--out FILE] [options]"
    parser.description = "Combine variants and write CSV. Use --include-* options to add annotations."
    parser.epilog = __doc__[__doc__.index("Example"):]
    add_version_arg(parser)
    add_variant_args(parser, positional=True)

    group = parser.add_argument_group("variant output")

    group.add_argument(
        "--no-standard-columns",
        action="store_true",
        default=False,
        help="Don't write standard columns (genome, contig, start, end, ref, alt)",
    )

    group.add_argument(
        "--chunk-rows",
        metavar="N",
        type=int,
        help="Write out current results after processing N rows.",
    )

    group.add_argument(
        "--limit",
        metavar="N",
        type=int,
        help="Process only the first N variants (useful for testing)",
    )

    group.add_argument(
        "--columns",
        help="Column separated list of columns to output",
    )

    group.add_argument(
        "--rename-column",
        nargs=2,
        action="append",
        default=[],
        metavar="COL",
        help="Rename output column first argument to second. Can be specified "
        "multiple times by repeating the --rename-column option.",
    )

    group.add_argument(
        "--out",
        help="Output file. If not specified the CSV is written to stdout.",
    )

    group.add_argument(
        "--include-metadata",
        action="store_true",
        default=False,
        help="Output variant metadata when loading from VCF (info column, etc).",
    )

    add_variant_include_args(parser)

    add_verbose_arg(group)
    return parser


def make_parser(prog=None):
    """Build the command-line argument parser for ``varlens variants``."""
    parser = HelpArgumentParser(prog=prog, usage=__doc__.lstrip())
    return configure_parser(parser)


parser = make_parser()


def run_parsed(args, active_parser=parser):
    """Execute ``variants`` using pre-parsed arguments."""
    configure_logging(args)
    if args.chunk_rows is not None and args.chunk_rows <= 0:
        active_parser.error("--chunk-rows must be positive")

    from .. import variant_includes, variants_util

    df = variants_util.load_from_args_as_dataframe(args)
    if df is None:
        active_parser.error("No variants specified.")
    if args.limit is not None:
        if args.limit < 0:
            active_parser.error("--limit must not be negative")
        df = df.iloc[:args.limit].copy()

    logger.info("Loaded %d variants.", df.shape[0])
    for includeable in variant_includes.INCLUDEABLES:
        if includeable.requested(args):
            variants_util.require_small_variants(df.variant, includeable.name)

    # We run the inverse of the column renames on the input df.
    column_renames = {}
    if args.rename_column:
        column_renames = dict(args.rename_column)
        column_renames_inverse = dict((v, k) for (k, v) in args.rename_column)
        if len(column_renames) != len(column_renames_inverse):
            raise ValueError("Column renames are not 1:1")

        df.columns = [
            column_renames_inverse.get(col, col) for col in df.columns
        ]

    def save(df):
        if column_renames:
            df = df.copy()
            df.columns = [column_renames.get(col, col) for col in df.columns]

        if args.columns:
            columns = [x.strip() for x in args.columns.split(",")]
        else:
            columns = [x for x in df.columns if x != "variant"]
            if not args.include_metadata:
                columns = [
                    x for x in columns
                    if not x.startswith("metadata")
                ]
            if args.no_standard_columns:
                columns = [
                    x for x in columns
                    if x not in variants_util.STANDARD_DATAFRAME_COLUMNS
                ]

        df_save = df[columns].copy()
        for column in ("interbase_start", "interbase_end"):
            column = column_renames.get(column, column)
            if column in df_save:
                df_save[column] = df_save[column].astype("Int64")

        if args.out is None:
            # Write to stdout.
            df_save.to_csv(sys.stdout, index=False)
        elif args.out.endswith(".csv"):
            df_save.to_csv(args.out, index=False)
            print("Wrote: %s" % args.out)
        else:
            active_parser.error("Unsupported output file extension: %s" % args.out)

    saved = False
    for includeable in variant_includes.INCLUDEABLES:
        if includeable.requested(args):
            logger.info("Running includeable: %s", includeable.name)
            instance = includeable.from_args(args)
            for num_rows in instance.compute(df, chunk_rows=args.chunk_rows):
                if args.chunk_rows is not None:
                    save(df)
                    saved = True

    if args.chunk_rows is None or not saved:
        save(df)


@input_errors(parser)
def run(raw_args=None):
    enable_argcomplete(parser)
    args = parser.parse_args(raw_args)
    run_parsed(args, parser)
 
