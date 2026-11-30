"""Signature read extraction.

Writes the reads that support a candidate variant to a FASTA file, one
sequence per read, for alignment against the pangenome graph.

The read sequences are not kept in memory: they are written to a plain
temporary file while the BAM is scanned, and read back one at a time when
the FASTA is produced.
"""

import argparse
import logging
import os
import tempfile
import time
from collections import defaultdict

import pysam
from cyvcf2 import VCF

import platform_profile

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# The support values whose reads are extracted, per profile.
# This set must stay aligned with the max_support default of
# sv_pangenome_filter.py, otherwise the variants of a support value are
# either kept without being judged or judged without read evidence.
SUPPORT_ALLOWED = {
    platform_profile.PROFILE_HIFI: frozenset({1, 2}),
    platform_profile.PROFILE_ONT:  frozenset({1, 2, 3}),
}

MAX_READS_PER_VARIANT = 2

VARIANT_SEP = '|'


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-vcf", "-i", required=True)
    parser.add_argument("--bam", "-b", required=True)
    parser.add_argument("--reference", "-r", default=None,
                        help="Reference genome (kept for compatibility, unused)")
    parser.add_argument("--output", "-o", required=True)
    parser.add_argument("--threads", "-t", type=int, default=4)
    parser.add_argument(
        "--seq-platform", choices=list(platform_profile.PLATFORMS),
        default='hifi',
        help=("Sequencing platform, selects the support values that are "
              "extracted: 'hifi' extracts support in {1, 2}; "
              "'ont' and 'cyclone' extract support in {1, 2, 3}."),
    )
    return parser.parse_args()


def parse_rnames(rnames_str):
    if not rnames_str:
        return []
    if rnames_str.startswith('['):
        return [r.strip() for r in rnames_str.strip('[]').split(',')]
    else:
        return [r.strip() for r in rnames_str.split(',')]


def main():
    args = parse_args()

    profile = platform_profile.profile_of(args.seq_platform)
    allowed_support = SUPPORT_ALLOWED[profile]
    logger.debug("Sequencing platform = %s, support values extracted = %s",
                 args.seq_platform, sorted(allowed_support))
    logger.debug("At most %d reads are selected per variant",
                 MAX_READS_PER_VARIANT)

    logger.info("=" * 60)
    logger.info("Signature Reads FASTA generator (memory balanced)")
    logger.info("=" * 60)

    logger.info("Step 1: collect variant and read information from the VCF")

    vcf_reader = VCF(args.input_vcf)

    variants = []
    needed_reads = set()
    filtered_out = 0
    support_dist = defaultdict(int)

    for i, variant in enumerate(vcf_reader):
        chrom = variant.CHROM
        start = variant.POS - 1
        svlen = abs(variant.INFO.get('SVLEN', 0))
        svtype = variant.INFO.get('SVTYPE', '').upper()
        var_id = variant.ID or f"var{i+1}"
        support = int(variant.INFO.get('SUPPORT', 0) or 0)

        if support not in allowed_support:
            filtered_out += 1
            continue

        if svtype == 'INS' and svlen > 0:
            end = start + svlen
        else:
            end = variant.INFO.get('END', start + svlen)

        rnames_str = variant.INFO.get('RNAMES', '')
        rnames_list = parse_rnames(rnames_str)

        variants.append({
            'chrom': chrom,
            'start': start,
            'end': end,
            'svlen': svlen,
            'svtype': svtype,
            'var_id': var_id,
            'support': support,
            'rnames': rnames_list,
        })

        needed_reads.update(rnames_list)
        support_dist[support] += 1

        if (i + 1) % 50000 == 0:
            logger.info(f"  Scanned {i+1} variants, "
                        f"collected {len(needed_reads)} unique reads")

    total_scanned = filtered_out + len(variants)
    logger.info(f"VCF scan complete: {total_scanned} variants in total, "
                f"{filtered_out} filtered out "
                f"(support not in {sorted(allowed_support)}), "
                f"{len(variants)} kept, "
                f"{len(needed_reads)} unique reads")
    if variants:
        logger.debug("  Support distribution of the kept variants:")
        for s in sorted(support_dist.keys()):
            logger.debug(f"    support={s}: {support_dist[s]} variants")

    read_to_variants = defaultdict(list)
    for var_info in variants:
        raw_id = var_info['var_id']
        var_id_short = raw_id.split('.', 1)[1] if '.' in raw_id else raw_id
        pos_ref = f"{var_info['chrom']}:{var_info['start']}:{var_info['end']}"
        for rn in var_info['rnames']:
            read_to_variants[rn].append({
                'svtype': var_info['svtype'],
                'pos_ref': pos_ref,
                'var_id_short': var_id_short,
            })
    logger.info(f"Reverse index built: {len(read_to_variants)} unique reads "
                f"cover {len(variants)} variants")

    logger.info("Step 2: collect read information from the BAM "
                "(sequential scan, sequences written to disk)")
    logger.info("  Note: the BAM is scanned end to end in one pass, which "
                "takes a while on large files. This is expected.")

    read_info = {}

    bam = pysam.AlignmentFile(args.bam, threads=args.threads)

    seq_tmp = tempfile.NamedTemporaryFile(
        prefix="svsig_seqs_", suffix=".tmp", delete=False
    )
    seq_tmp_path = seq_tmp.name
    seq_offsets = {}

    reads_found = 0
    records_scanned = 0
    for read in bam.fetch(until_eof=True):
        records_scanned += 1

        if records_scanned % 100000 == 0:
            logger.info(f"  Scanned {records_scanned} alignments, "
                        f"matched {reads_found}/{len(needed_reads)} reads")

        if read.query_name not in needed_reads:
            continue

        if read.is_secondary:
            continue

        if read.query_name in read_info:
            if read_info[read.query_name]['mapq'] >= read.mapping_quality:
                continue


        seq = read.query_sequence
        if seq:
            seq_offsets[read.query_name] = seq_tmp.tell()
            seq_tmp.write(seq.encode('ascii', errors='ignore'))
            seq_tmp.write(b"\n")

        read_info[read.query_name] = {
            'mapq': read.mapping_quality,
            'is_primary': not read.is_supplementary,
        }
        reads_found += 1

    bam.close()
    seq_tmp.flush()
    seq_tmp.close()

    logger.info(f"BAM scan complete: {records_scanned} alignments scanned, "
                f"{len(read_info)}/{len(needed_reads)} reads found")
    logger.debug(f"Sequence scratch file: {seq_tmp_path} "
                 f"({os.path.getsize(seq_tmp_path) / 1e6:.1f} MB)")

    logger.info("Step 3: select the best reads for every variant")

    skipped_no_reads = 0
    total_selected = 0

    for var_info in variants:
        rnames = var_info['rnames']
        if not rnames:
            var_info['selected_reads'] = []
            skipped_no_reads += 1
            continue

        candidates = []
        for read_name in rnames:
            if read_name in read_info:
                info = read_info[read_name]
                candidates.append((read_name, info['mapq'], info['is_primary']))

        candidates.sort(key=lambda x: (not x[2], -x[1]))

        selected = [c[0] for c in candidates[:MAX_READS_PER_VARIANT]]
        var_info['selected_reads'] = selected
        total_selected += len(selected)

        if not selected:
            skipped_no_reads += 1

    selected_dist = defaultdict(int)
    for var_info in variants:
        n = len(var_info.get('selected_reads', []))
        selected_dist[n] += 1

    logger.info(f"  Reads selected in total: {total_selected}")
    logger.info(f"  Variants skipped for lack of usable reads: "
                f"{skipped_no_reads}")
    logger.debug("  Distribution of the read count per variant:")
    for n in sorted(selected_dist.keys()):
        logger.debug(f"    {n} reads: {selected_dist[n]} variants")

    logger.info("Step 4: write the FASTA (read from the sequence scratch file)")

    output_count = 0
    no_seq_count = 0

    with open(args.output, 'w') as fasta_file:
        variant_per_read_dist = defaultdict(int)

        with open(seq_tmp_path, 'rb') as seq_file:
            for read_name, var_list in read_to_variants.items():
                info = read_info.get(read_name)
                if not info:
                    no_seq_count += 1
                    continue

                pos = seq_offsets.get(read_name)
                if pos is None:
                    no_seq_count += 1
                    continue

                seq_file.seek(pos)
                raw = seq_file.readline()
                full_seq = raw.decode('ascii', errors='ignore').rstrip('\n')

                if not full_seq:
                    no_seq_count += 1
                    continue

                seq_len = len(full_seq)
                if seq_len < 50:
                    continue

                variant_parts = [
                    f"{v['svtype']}@{v['pos_ref']}@{v['var_id_short']}"
                    for v in var_list
                ]
                header = f"{read_name}@{VARIANT_SEP.join(variant_parts)}"

                fasta_file.write(f'>{header}\n{full_seq}\n')
                output_count += 1
                variant_per_read_dist[len(var_list)] += 1

            full_seq = None

            if output_count % 10000 == 0:
                logger.info(f"  {output_count} records written")

    try:
        os.remove(seq_tmp_path)
    except OSError as exc:
        logger.warning(f"Failed to remove the sequence scratch file "
                       f"({seq_tmp_path}): {exc}")

    unique_reads = len(read_to_variants)
    total_variant_slots = sum(len(v) for v in read_to_variants.values())
    dup_saved = total_variant_slots - unique_reads
    avg_vars = total_variant_slots / unique_reads if unique_reads else 0

    logger.info(f"  Deduplication by read:")
    logger.debug(f"    unique reads: {unique_reads}")
    logger.debug(f"    total variant slots (before dedup): {total_variant_slots}")
    if total_variant_slots:
        logger.debug(f"    duplicate extractions avoided: {dup_saved} "
                     f"({dup_saved/total_variant_slots*100:.1f}%)")
    logger.debug(f"    variants supported per read (average): {avg_vars:.2f}")
    logger.debug(f"  Distribution of the variant count per read:")
    for n in sorted(variant_per_read_dist.keys()):
        logger.debug(f"    {n} variants: {variant_per_read_dist[n]} reads")

    logger.info(f"Done! {output_count} FASTA records written")
    logger.info(f"Output: {args.output}")
    logger.info("=" * 60)


if __name__ == "__main__":
    main()
