#!/usr/bin/env python3
"""
从 LoPanSV VCF 直接生成 signature reads FASTA

内存策略:
    步骤2 遍历 BAM 时不把 read 序列留在内存里, 而是顺序写入一个普通
    (未压缩) 的临时文件, 并记住每条序列在该文件中的偏移。
    步骤4 写出 FASTA 时才按偏移回读, 每次只持有一条 read 的序列。
    峰值内存因此从 O(reads x read长度) 降到 O(reads) 的元数据量级。

速度策略:
    不从 BAM 随机回读序列 —— BAM 是 BGZF 压缩格式, 每次随机定位都要
    解压整个压缩块, 实测 0.74 ms/read (237k reads 需额外 ~3 分钟),
    且 htslib 线程池在随机访问下反而更慢 (threads=4 比 threads=1 慢 53%)。
    改用普通临时文件后, 回读仅 0.007 ms/read, 快约 100 倍, 并且省掉
    第二次扫描 BAM。
"""

import argparse
import logging
import os
import tempfile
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
# 背景: minsupport=1 引入大量 FP, 其中绝大多数来自低支持度 call.
# 后端过滤优先判这一段低支持度候选.
#
# 提取范围按测序平台差异化 (离散支持度集合, 不是连续区间):
#   - HiFi: {1, 2}    (HiFi 错误率 <1%, 1-read 信号可信度高, 覆盖最边缘候选)
#   - ONT:  {1, 2, 3} (ONT 错误率高, support=1 噪声大但仍纳入, 让边缘候选
#                     也走一遍判据)
#
# ⚠️ 本集合必须与后端 sv_pangenome_filter 的 max_support 平台默认对齐,
#    否则该支持度的变异会静默漏网（不过判据、原样留在最终 VCF 里）。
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
    # 保留以兼容既有命令行，但不再使用：原实现打开参考基因组却从未读取
    # （FASTA 输出的是全长 read 序列，不含参考序列片段）。
    parser.add_argument("--reference", "-r", default=None,
                        help="参考基因组（保留兼容，实际不使用）")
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
        logger.info("      sv_pangenome_filter 的 --max-support 默认 2 "
                    "(即只收 SUPPORT <= 2, 会丢弃 support=3).")
        logger.info("      若要让 support=1 和 support=3 都进入下游, "
                    "请显式传 --max-support 3.")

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
        #   hifi → {1, 2}; ont → {1, 2, 3}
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
    # 步骤2: 一次遍历BAM，收集 read 元数据，并把序列写入临时文件
    # ==========================================================================
    logger.info("步骤2: 从 BAM 收集 read 信息（顺序扫描 + 序列落盘）")

    # read_name -> {'mapq': int, 'is_primary': bool}
    read_info = {}

    bam = pysam.AlignmentFile(args.bam, threads=args.threads)

    # 序列暂存文件：普通未压缩文件，按需随机读
    seq_tmp = tempfile.NamedTemporaryFile(
        prefix="svsig_seqs_", suffix=".tmp", delete=False
    )
    seq_tmp_path = seq_tmp.name
    # read_name -> 该 read 序列在 seq_tmp 中的偏移
    seq_offsets = {}

    reads_found = 0
    for read in bam.fetch(until_eof=True):
        if read.query_name not in needed_reads:
            continue

        # 跳过 secondary alignments，只保留 primary
        if read.is_secondary:
            continue

        # 如果已经记录过这个read，比较MAPQ，保留更高的
        if read.query_name in read_info:
            if read_info[read.query_name]['mapq'] >= read.mapping_quality:
                continue


        # 序列写入临时文件，记住偏移；内存里只留元数据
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

        if reads_found % 50000 == 0:
            logger.info(f"  已收集 {reads_found}/{len(needed_reads)} reads")

    bam.close()
    seq_tmp.flush()
    seq_tmp.close()

    logger.info(f"BAM 遍历完成: 找到 {len(read_info)}/{len(needed_reads)} 个reads")
    logger.info(f"序列暂存文件: {seq_tmp_path} "
                f"({os.path.getsize(seq_tmp_path) / 1e6:.1f} MB)")
    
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
    # 步骤4: 生成FASTA
    #
    # 序列从步骤2写好的临时文件里读（纯文件随机读，无压缩、无 htslib
    # 开销），因此这一步很快；同时任意时刻内存里只有一条 read 的序列。
    # ==========================================================================
    logger.info("步骤4: 生成 FASTA (从序列暂存文件读取)")

    output_count = 0
    no_seq_count = 0

    with open(args.output, 'w') as fasta_file:
        # 按 read 去重, 全长 read 一次性输出 (header 含它支持的所有 variant)
        # minigraph 比对需要稳定锚点, 全长 read 比 ±2kb 窗口有充足锚点.
        variant_per_read_dist = defaultdict(int)  # 统计每个 read 关联几个 variant

        with open(seq_tmp_path, 'rb') as seq_file:
            for read_name, var_list in read_to_variants.items():
                info = read_info.get(read_name)
                if not info:
                    no_seq_count += 1
                    continue

                # 按偏移从临时文件读回该 read 的序列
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

                # header: read_name@SVTYPE@pos_ref@var_id_short|SVTYPE@pos_ref@var_id_short|...
                variant_parts = [
                    f"{v['svtype']}@{v['pos_ref']}@{v['var_id_short']}"
                    for v in var_list
                ]
                header = f"{read_name}@{VARIANT_SEP.join(variant_parts)}"

                fasta_file.write(f'>{header}\n{full_seq}\n')
                output_count += 1
                variant_per_read_dist[len(var_list)] += 1

            # 序列用完即弃：清掉引用，避免整轮循环中序列堆积
            full_seq = None

            if output_count % 10000 == 0:
                logger.info(f"  已生成 {output_count} 条记录")

    # 清理序列暂存文件
    try:
        os.remove(seq_tmp_path)
    except OSError as exc:
        logger.warning(f"删除序列暂存文件失败 ({seq_tmp_path}): {exc}")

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

    logger.info(f"完成! 共生成 {output_count} 条 FASTA 记录")
    logger.info(f"输出: {args.output}")
    logger.info("=" * 60)


if __name__ == "__main__":
    main()