#!/usr/bin/env python3
"""
从 LoPanSV VCF 直接生成 signature reads FASTA (内存平衡版)
"""

import argparse
import logging
import os
import time
from collections import defaultdict

import pysam
from cyvcf2 import VCF

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# 仅提取低支持度变异的 signature reads, 用于后端泛基因组一致性验证.
# 背景: LoPG minsupport=1 引入大量 FP (HG002 5× 下 FP 16,226),
# 其中绝大多数来自低支持度 call. 后端过滤优先判这一段低支持度候选.
#
# 提取范围按测序平台差异化 (离散支持度集合, 不是连续区间):
#   - HiFi: {1, 2}    (HiFi 错误率 <1%, 1-read 信号可信度高, 覆盖最边缘候选)
#   - ONT:  {1, 2, 3} (2026-XX-XX 变更: 把 support=1 也纳入. 此前 {2,3}
#                     是有意跳过 support=1 的设计 (注释 1), 但实测/用户决定
#                     改回 {1,2,3}, 让 ONT 边缘候选也走一遍判据.
#                     注: 后端 sv_pangenome_filter 的 --max-support 默认仍是 2,
#                     想让 ONT support=1 信号进入下游需另调 --max-support >= 3)
#
# 注释 1 (历史决策, 保留可追溯):
#   此前 ont={2,3}: "ONT 错误率高, support=1 噪声大, 跳过; 从 support=2 起步,
#   且额外把 support=3 也纳入, 让中低支持度候选都过一遍判据"
SUPPORT_ALLOWED = {
    'hifi': frozenset({1, 2}),
    'ont':  frozenset({1, 2, 3}),
}

# 每个 variant 选 reads 数量上限 (Step 3 排序选最优 reads 时用).
MAX_READS_PER_VARIANT = 2

# 多 variant 分隔符 (同一 read 支持多 SV 时, header 内部分隔).
VARIANT_SEP = '|'


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-vcf", "-i", required=True)
    parser.add_argument("--bam", "-b", required=True)
    parser.add_argument("--reference", "-r", required=True)
    parser.add_argument("--output", "-o", required=True)
    parser.add_argument("--threads", "-t", type=int, default=4)
    parser.add_argument(
        "--seq-platform", choices=['hifi', 'ont'], default='hifi',
        help=("测序平台, 决定要提取的支持度集合: "
              "'hifi' 提取 support ∈ {1, 2}; "
              "'ont' 提取 support ∈ {1, 2, 3} "
              "(2026-XX 变更: 此前跳过 support=1, 现已纳入)."),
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

    allowed_support = SUPPORT_ALLOWED[args.seq_platform]
    logger.info(f"测序平台 = {args.seq_platform}, 提取支持度集合 = {sorted(allowed_support)}")
    logger.info(f"每 variant 最多选 {MAX_READS_PER_VARIANT} 条 reads")
    if args.seq_platform == 'ont':
        logger.info("注意: ONT 支持度集合 = {1, 2, 3}, 含 support=1.")
        logger.info("      sv_pangenome_filter 的 --max-support 默认 2, "
                    "若需让 ONT support=1 进入下游请显式传 --max-support >= 3.")

    logger.info("=" * 60)
    logger.info("Signature Reads FASTA 生成器 (内存平衡版)")
    logger.info("=" * 60)
    
    # ==========================================================================
    # 步骤1: 扫描VCF，收集所有需要的read names
    # ==========================================================================
    logger.info("步骤1: 从 VCF 收集 variant 和 read 信息")
    
    vcf_reader = VCF(args.input_vcf)

    variants = []
    needed_reads = set()  # 所有需要的read names
    filtered_out = 0       # support 不在 allowed_support 被过滤的 variant 数
    support_dist = defaultdict(int)  # 保留 variant 的 support 分布

    for i, variant in enumerate(vcf_reader):
        chrom = variant.CHROM
        start = variant.POS - 1
        svlen = abs(variant.INFO.get('SVLEN', 0))
        svtype = variant.INFO.get('SVTYPE', '').upper()
        var_id = variant.ID or f"var{i+1}"
        # 以 VCF INFO['SUPPORT'] 为准 (= LoPanSV 内部 set(read_qname) 去重数)
        support = int(variant.INFO.get('SUPPORT', 0) or 0)

        # 过滤: 仅保留该平台指定的支持度集合内的变异
        #   hifi → {1, 2}; ont → {2, 3}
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
            logger.info(f"  已扫描 {i+1} variants, 收集 {len(needed_reads)} 个唯一reads")

    total_scanned = filtered_out + len(variants)
    logger.info(f"VCF 扫描完成: 共 {total_scanned} variants, 过滤 {filtered_out} "
                f"(support 不在 {sorted(allowed_support)}), 保留 {len(variants)}, "
                f"{len(needed_reads)} 个唯一reads")
    if variants:
        logger.info("  保留 variants 的 support 分布:")
        for s in sorted(support_dist.keys()):
            logger.info(f"    support={s}: {support_dist[s]} variants")

    # 构建 read_name -> variants 反向索引 (按 read 去重, 避免同一 read 多次输出)
    # 每个 read 关联它支持的所有 variant 信息 (含 svtype/pos/var_id_short)
    read_to_variants = defaultdict(list)
    for var_info in variants:
        # var_id_short: 去掉 LoPanSV 前缀, 只留主体部分
        # 例: LoPG.INS.1S0 -> INS.1S0
        raw_id = var_info['var_id']
        var_id_short = raw_id.split('.', 1)[1] if '.' in raw_id else raw_id
        pos_ref = f"{var_info['chrom']}:{var_info['start']}:{var_info['end']}"
        for rn in var_info['rnames']:
            read_to_variants[rn].append({
                'svtype': var_info['svtype'],
                'pos_ref': pos_ref,
                'var_id_short': var_id_short,
            })
    logger.info(f"反向索引构建完成: {len(read_to_variants)} 个唯一 reads "
                f"对应 {len(variants)} 个 variants")
    
    # ==========================================================================
    # 步骤2: 一次遍历BAM，收集所有需要的信息（只存元数据）
    # ==========================================================================
    logger.info("步骤2: 从 BAM 收集 read 信息（仅元数据）")
    
    # read_name -> {'mapq': int, 'ref_start': int, 'cigartuples': list, 'seq': str, 'is_primary': bool}
    read_info = {}
    
    bam = pysam.AlignmentFile(args.bam, threads=args.threads)
    
    reads_found = 0
    for read in bam.fetch():
        if read.query_name not in needed_reads:
            continue
        
        # 跳过 secondary alignments，只保留 primary
        if read.is_secondary:
            continue
        
        # 如果已经记录过这个read，比较MAPQ，保留更高的
        if read.query_name in read_info:
            if read_info[read.query_name]['mapq'] >= read.mapping_quality:
                continue
        
        # 存储必要信息（包括序列）
        read_info[read.query_name] = {
            'mapq': read.mapping_quality,
            'ref_start': read.reference_start,
            'cigartuples': read.cigartuples,
            'seq': read.query_sequence,
            'is_primary': not read.is_supplementary,
        }
        reads_found += 1
        
        if reads_found % 50000 == 0:
            logger.info(f"  已收集 {reads_found}/{len(needed_reads)} reads")
    
    bam.close()
    
    logger.info(f"BAM 遍历完成: 找到 {len(read_info)}/{len(needed_reads)} 个reads")
    
    # ==========================================================================
    # 步骤3: 为每个variant选择最佳reads
    # ==========================================================================
    logger.info("步骤3: 为每个 variant 选择最佳 reads")
    
    skipped_no_reads = 0
    total_selected = 0
    
    for var_info in variants:
        rnames = var_info['rnames']
        if not rnames:
            var_info['selected_reads'] = []
            skipped_no_reads += 1
            continue
        
        # 收集可用的reads及其MAPQ
        candidates = []
        for read_name in rnames:
            if read_name in read_info:
                info = read_info[read_name]
                candidates.append((read_name, info['mapq'], info['is_primary']))
        
        # 按primary优先，然后MAPQ排序
        candidates.sort(key=lambda x: (not x[2], -x[1]))
        
        selected = [c[0] for c in candidates[:MAX_READS_PER_VARIANT]]
        var_info['selected_reads'] = selected
        total_selected += len(selected)
        
        if not selected:
            skipped_no_reads += 1
    
    # 统计选择分布
    selected_dist = defaultdict(int)
    for var_info in variants:
        n = len(var_info.get('selected_reads', []))
        selected_dist[n] += 1

    logger.info(f"  选中的reads总数: {total_selected}")
    logger.info(f"  因无可用reads跳过的variants: {skipped_no_reads}")
    logger.info("  每个variant的reads数量分布:")
    for n in sorted(selected_dist.keys()):
        logger.info(f"    {n}条reads: {selected_dist[n]} variants")
    
    # ==========================================================================
    # 步骤4: 生成FASTA（复用 SVPG main.py:270-310 的截取+补充逻辑）
    # ==========================================================================
    logger.info("步骤4: 生成 FASTA (SVPG logic)")

    if not os.path.exists(args.reference) or not os.path.exists(args.reference + ".fai"):
        logger.error(f"参考基因组或索引不存在: {args.reference}")
        return
    logger.info(f"打开参考基因组: {args.reference}")
    ref_genome = pysam.FastaFile(args.reference)

    output_count = 0
    no_seq_count = 0

    with open(args.output, 'w') as fasta_file:
        # 按 read 去重, 全长 read 一次性输出 (header 含它支持的所有 variant)
        # minigraph 比对需要稳定锚点, 全长 read 比 ±2kb 窗口有充足锚点.
        variant_per_read_dist = defaultdict(int)  # 统计每个 read 关联几个 variant

        for read_name, var_list in read_to_variants.items():
            info = read_info.get(read_name)
            if not info or not info['seq']:
                no_seq_count += 1
                continue

            full_seq = info['seq']  # 全长 read 序列
            seq_len = len(full_seq)
            if seq_len < 50:
                continue

            # header: read_name@SVTYPE@pos_ref@var_id_short|SVTYPE@pos_ref@var_id_short|...
            variant_parts = [
                f"{v['svtype']}@{v['pos_ref']}@{v['var_id_short']}"
                for v in var_list
            ]
            header = f"{read_name}@{VARIANT_SEP.join(variant_parts)}"

            fasta_file.write(f'>{header}\n{full_seq}\n')
            output_count += 1
            variant_per_read_dist[len(var_list)] += 1

            if output_count % 10000 == 0:
                logger.info(f"  已生成 {output_count} 条记录")

        # 统计去重效果
        unique_reads = len(read_to_variants)
        total_variant_slots = sum(len(v) for v in read_to_variants.values())
        dup_saved = total_variant_slots - unique_reads
        avg_vars = total_variant_slots / unique_reads if unique_reads else 0

        logger.info(f"  按 read 去重统计:")
        logger.info(f"    unique reads: {unique_reads}")
        logger.info(f"    total variant slots (去重前): {total_variant_slots}")
        logger.info(f"    节省重复提取: {dup_saved} 条 "
                    f"({dup_saved/total_variant_slots*100:.1f}%)")
        logger.info(f"    平均每 read 支持 variant 数: {avg_vars:.2f}")
        logger.info(f"  单 read 关联 variant 数分布:")
        for n in sorted(variant_per_read_dist.keys()):
            logger.info(f"    {n} 个 variant: {variant_per_read_dist[n]} reads")

    ref_genome.close()

    logger.info(f"完成! 共生成 {output_count} 条 FASTA 记录")
    logger.info(f"输出: {args.output}")
    logger.info("=" * 60)


if __name__ == "__main__":
    main()