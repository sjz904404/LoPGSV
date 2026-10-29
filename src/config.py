#!/usr/bin/env python3
#
# LoPanSV
# Low-depth Pangenome-based Structural Variant caller
#
# This module was independently re-implemented for LoPanSV. The upstream
# Sniffles2 lineage is acknowledged in the LICENSE file shipped alongside
# this distribution.
#
# Modified distribution: LoPanSV project (low-depth pangenome SV calling)
#

"""The configuration of a LoPanSV run.

The command line of this distribution is deliberately narrow: only the
parameters that are meant to be varied between runs are exposed, while
everything else is fixed in :func:`build_config` below.  This keeps the
behaviour of the tool reproducible and prevents accidental changes to
settings that were tuned for the low-depth use case.
"""

import argparse
import datetime
import os
import sys

import util


VERSION = "LoPanSV"
BUILD = "2.2"

# The version of the intermediate file format.  It is a format marker,
# not a product name, and must not be changed without invalidating every
# previously written file.
SNF_FORMAT_VERSION = "S2_rc4"


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter,
                      argparse.RawDescriptionHelpFormatter):
    """Shows the default value of every option in the help text."""


def _parse_bool(text):
    """Accept the usual spellings of a boolean value."""
    if text is True or text is False:
        return text
    lowered = str(text).strip().lower()
    if lowered in ("true", "1"):
        return True
    if lowered in ("false", "0"):
        return False
    raise argparse.ArgumentTypeError("Boolean value (True | False) required for argument")


def _describe_options():
    """The text shown at the bottom of the help screen."""
    return """ Usage:
    lopg --input sample.bam --vcf output.vcf --threads 32 --seq-platform hifi

    The support threshold is derived from the sequencing platform unless it
    is given explicitly:
      hifi: one supporting read is enough
      ont : one supporting read below a coverage of ten, two above

    Every other parameter is fixed in this distribution; see config.py."""


def build_config(argv=None):
    """Build the configuration of a run.

    The command line is parsed and the fixed parameters are filled in.
    """
    banner = (f"LoPanSV: A fast structural variant (SV) caller for long-read "
              f"sequencing data\n Version {BUILD}\n Contact: moritz.g.smolka@gmail.com")
    usage = ("lopg --input SORTED_INPUT.bam --vcf OUTPUT.vcf [--threads 4] "
             "[--minsvlen N] [--minsupport N] [--seq-platform {hifi,ont}]\n\n")

    parser = argparse.ArgumentParser(
        description="",
        epilog=_describe_options(),
        formatter_class=lambda prog: _HelpFormatter(
            prog, max_help_position=100, width=150
        ),
        usage=usage + banner + "\n\n" + _describe_options()
        + "\n\n Use --help for full parameter/usage information\n \n",
    )
    parser.add_argument("--version", action="version", version=f"LoPanSV, Version {BUILD}")

    common = parser.add_argument_group("Common parameters")
    common.add_argument(
        "-i", "--input", metavar="IN", type=str, required=True, nargs="+",
        help="A coordinate-sorted and indexed .bam/.cram (BAM/CRAM format) file "
             "containing aligned reads.",
    )
    common.add_argument(
        "-v", "--vcf", metavar="OUT.vcf", type=str, required=False,
        help="VCF output filename to write the called and refined SVs to. If the "
             "given filename ends with .gz, the VCF file will be automatically "
             "bgzipped and a .tbi index built for it.",
    )
    common.add_argument(
        "-t", "--threads", metavar="N", type=int, default=4,
        help="Number of parallel threads to use (speed-up for multi-core CPUs)",
    )

    filtering = parser.add_argument_group("SV Filtering parameters")
    filtering.add_argument(
        "--minsupport", metavar="auto", type=str, default="auto",
        help="Minimum number of supporting reads for a SV to be reported "
             "(default: automatically choose based on the sequencing platform)",
    )
    filtering.add_argument(
        "--seq-platform", dest="seq_platform", metavar="{hifi,ont}", type=str,
        choices=["hifi", "ont"], default="hifi",
        help="Sequencing platform of the input data. hifi: minsupport fixed at 1. "
             "ont: minsupport 1 if average coverage < 10, else 2. Only takes effect "
             "when --minsupport is not explicitly set. (default: hifi)",
    )
    filtering.add_argument(
        "--minsvlen", metavar="N", type=int, default=45,
        help="Minimum SV length (in bp) (LoPanSV default: 45)",
    )

    developer = parser.add_argument_group("Developer parameters")
    developer.add_argument("--dev-cache", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-cache-dir", metavar="PATH", type=str, default=None, help=argparse.SUPPRESS)
    developer.add_argument("--dev-debug-svtyping", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-keep-lowqual-splits", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-call-region", metavar="REGION", type=str, default=None, help=argparse.SUPPRESS)
    developer.add_argument("--dev-dump-clusters", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-merge-inline", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-seq-cache-maxlen", metavar="N", type=int, default=50000, help=argparse.SUPPRESS)
    developer.add_argument("--consensus-max-reads", metavar="N", type=int, default=20, help=argparse.SUPPRESS)
    developer.add_argument("--consensus-max-reads-bin", metavar="N", type=int, default=10, help=argparse.SUPPRESS)
    developer.add_argument("--combine-consensus", help="Output the consensus genotype of all samples", default=False, action="store_true")
    developer.add_argument("--dev-dump-coverage", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-no-resplit", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-no-resplit-repeat", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--dev-skip-snf-validation", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--low-memory", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--repeat", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--qc-nm", default=False, action="store_true", help=argparse.SUPPRESS)
    developer.add_argument("--qc-nm-mult", metavar="F", type=float, default=1.66, help=argparse.SUPPRESS)
    developer.add_argument("--qc-coverage-max-change-frac", help="Maximum relative coverage change across SV breakpoints", metavar="F", type=float, default=-1)
    developer.add_argument("--coverage-updown-bins", metavar="N", type=int, default=5, help=argparse.SUPPRESS)
    developer.add_argument("--coverage-shift-bins", metavar="N", type=int, default=3, help=argparse.SUPPRESS)
    developer.add_argument("--coverage-shift-bins-min-aln-length", metavar="N", type=int, default=1000, help=argparse.SUPPRESS)
    developer.add_argument("--cluster-binsize-combine-mult", metavar="N", type=int, default=5, help=argparse.SUPPRESS)
    developer.add_argument("--cluster-resplit-binsize", metavar="N", type=int, default=20, help=argparse.SUPPRESS)
    developer.add_argument("--dev-trace-read", default=False, metavar="read_id", type=str, help=argparse.SUPPRESS)
    developer.add_argument("--dev-split-max-query-distance-mult", metavar="N", type=int, default=5, help=argparse.SUPPRESS)

    parsed = parser.parse_args(argv)

    config = _fill_fixed_parameters(parsed)
    return config


def _fill_fixed_parameters(parsed):
    """Fill in every parameter that is not exposed on the command line.

    The comments state where each value comes from: ``user`` marks the
    values of the production command line, ``default`` the upstream
    defaults that were kept.
    """
    config = parsed

    # --- defaults ---
    config.snf = None
    config.reference = None
    config.tandem_repeats = None
    config.phase = False
    config.minsupport_auto_mult = None
    config.minsvlen_screen_ratio = 0.9
    config.no_qc = False
    config.qc_stdev = True
    config.qc_stdev_abs_max = 500
    config.qc_strand = False
    config.qc_coverage = 1
    config.long_ins_length = 2500
    config.long_del_length = 50000
    config.long_del_coverage = 0.66
    config.long_dup_length = 50000
    config.long_dup_coverage = 1.33
    config.qc_bnd_filter_strand = True
    config.phase_conflict_threshold = 0.1
    config.cluster_r = 2.5
    config.cluster_repeat_h = 1.5
    config.cluster_repeat_h_max = 1000
    config.cluster_merge_pos = 150
    config.cluster_merge_len = 0.33
    config.genotype_ploidy = 2
    config.genotype_error = 0.05
    config.sample_id = None
    config.genotype_vcf = None
    config.combine_high_confidence = 0.0
    config.combine_low_confidence = 0.2
    config.combine_low_confidence_abs = 2
    config.combine_null_min_coverage = 5
    config.combine_match = 250
    config.combine_match_max = 1000
    config.combine_separate_intra = False
    config.combine_output_filtered = False
    config.combine_pair_relabel = False
    config.combine_pair_relabel_threshold = 20
    config.combine_close_handles = False
    config.no_consensus = False
    config.no_sort = False
    config.no_progress = False
    config.quiet = False
    config.max_del_seq_len = 50000
    config.symbolic = False
    config.mosaic = False
    config.mosaic_af_max = 0.3
    config.mosaic_af_min = 0.05
    config.mosaic_qc_invdup_min_length = 500
    config.mosaic_qc_nm = True
    config.mosaic_qc_nm_mult = 1.66
    config.mosaic_qc_coverage_max_change_frac = 0.1
    config.mosaic_qc_strand = True
    config.mosaic_include_germline = False

    # --- production values ---
    config.mapq = 0
    config.bnd_min_split_length = 20
    config.max_splits_kb = 200
    config.max_splits_base = 2000
    config.min_alignment_length = 1
    config.detect_large_ins = True
    config.cluster_binsize = 10
    config.cluster_merge_bnd = 2000
    config.output_rnames = True
    config.allow_overwrite = True

    if config.quiet:
        sys.stdout = open(os.devnull, "w")

    config.start_date = datetime.datetime.now().strftime("%Y/%m/%d %H:%M:%S")
    config.sort = not config.no_sort
    config.task_count_multiplier = 0

    config.version = VERSION
    config.build = BUILD
    config.snf_format_version = SNF_FORMAT_VERSION
    config.command = " ".join(sys.argv)

    if config.dev_call_region is not None:
        contig, span = config.dev_call_region.replace(",", "").split(":")
        start, end = span.split("-")
        config.dev_call_region = {
            "contig": contig,
            "start": int(start),
            "end": int(end),
        }

    # The screening threshold is slightly below the reporting threshold,
    # to account for the imprecision of the alignment.
    config.minsvlen_screen = int(config.minsvlen_screen_ratio * config.minsvlen)

    if config.minsupport != "auto":
        config.minsupport = int(config.minsupport)

    # --- coverage driven support threshold ---
    config.minsupport_auto_base = 1.5
    config.minsupport_auto_regional_coverage_weight = 0.75
    if config.minsupport_auto_mult is None:
        config.minsupport_auto_mult = 0.1

    # --- platform driven support threshold ---
    config.seq_platform_minsupport_hifi = 1
    config.seq_platform_minsupport_ont_low = 1      # coverage <  10
    config.seq_platform_minsupport_ont_high = 2     # coverage >= 10
    config.seq_platform_coverage_threshold = 10

    config.coverage_binsize = config.cluster_binsize
    config.coverage_binsize_combine = config.cluster_binsize * config.cluster_binsize_combine_mult

    # --- consensus of insertion sequences ---
    config.consensus_min_reads = 4
    config.consensus_kmer_len = 6
    config.consensus_kmer_skip_base = 3
    config.consensus_kmer_skip_seqlen_mult = 1.0 / 500.0
    config.consensus_low_threshold = 0.0

    # --- weighting of the support of long insertions ---
    config.long_ins_rescale_base = 1.66
    config.long_ins_rescale_mult = 0.33

    # --- breakends ---
    config.bnd_cluster_length = 1000

    # --- genotyping ---
    config.genotype_format = "GT:GQ:DR:DV"
    config.genotype_none = (".", ".", 0, 0, 0, None)
    config.genotype_null = (0, 0, 0, 0, 0, None)
    config.genotype_min_z_score = 5
    if config.genotype_ploidy != 2:
        util.fatal_error("Currently only --genotype-ploidy 2 is supported")

    # --- intermediate file format ---
    config.snf_block_size = 10 ** 5

    # --- combining of several samples ---
    config.combine_exhaustive = False
    config.combine_relabel_rare = False
    config.combine_overlap_abs = 2500
    config.combine_min_size = 100

    # --- miscellaneous ---
    config.precise = 25
    config.tandem_repeat_region_pad = 500
    config.id_prefix = "LoPG."
    config.phase_identifiers = ["1", "2"]

    config.dev_profile = False
    config.workdir = os.getcwd()

    if config.mosaic_include_germline:
        config.mosaic = True

    config.qc_nm_measure = config.qc_nm
    if config.mosaic:
        config.qc_nm_measure = config.qc_nm_measure or config.mosaic_qc_nm

    return config


# Kept for compatibility with the entry point of the original tool.
def from_cmdline():
    """Build the configuration from the command line."""
    return build_config()
