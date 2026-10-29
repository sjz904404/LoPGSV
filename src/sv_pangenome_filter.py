#!/usr/bin/env python3
"""
sv_pangenome_filter.py - 端到端泛基因组一致性过滤（双平台版）

使用 subpath_locator.py + subpath_judge.py 双模块作为唯一判据，
对 LoPanSV 输出的候选 SV VCF 做假阳性过滤。

双平台新增（2026-10-08，用户实测决策）:
  --seq-platform {hifi,ont} 平台选择参数（默认 hifi）:
    - hifi: 用当前版过滤逻辑（subpath_judge.SubPathJudge，6 条规则 body 几何）
            padding_bp 默认 0，call_end = POS-1+svlen（body 几何）
    - ont : 用旧版过滤逻辑（subpath_judge.SubPathJudgeLegacy，老版 A/B 规则:
            含 pan 即 TP + 跳过节点 TP + cg 串大 I/D）
            padding_bp 默认 200，call_end 沿用 VCF END（老版解析）
  依据: 用户 HiFi/ONT 数据集实测——新版判据 HiFi 表现较好，老版判据 ONT 表现较好。
  ONT 模式与 backup 三件套（2026-09-24 重构前版本）行为逐条一致（可复现实测结论）。
  --padding-bp 显式传参优先于平台默认（保留复现能力）。

输入:
    --gaf        minigraph 比对 HPRC rGFA 的 GAF 文件
    --gfa        HPRC rGFA 文件
    --input-vcf  待过滤的 VCF（LoPanSV 输出）
    --output-vcf 过滤后的 VCF（.vcf 或 .vcf.gz）

判据（hifi 模式，subpath_judge.SubPathJudge，6 条规则）:
    见 subpath_judge.py 模块 docstring

判据（ont 模式，subpath_judge.SubPathJudgeLegacy，老版 A/B 规则）:
    含 pan 节点                      → TP_PATH_PAN_EVIDENCE
    全 ref + ID 不连续（跳过节点）    → TP_PATH_SHORTCUT_EVIDENCE
    全 ref + 无跳过 + ≥45bp I/D      → TP_PATH_BIG_ID_EVIDENCE
    全 ref + 无跳过 + 无大 I/D       → FP_PATH_NO_EVIDENCE
    call 完全在子路径外               → UNKNOWN_CALL_OUTSIDE_SUBPATH

聚合（同一 var_id 多 read，两平台一致）:
    任一 TP    → TP    （保留）
    全 FP      → FP    （过滤）
    含 UNKNOWN → UNKNOWN（保守保留）

并行（2026-07-20 性能优化）:
    第 4 阶段（逐 variant 跑子路径判据）用 multiprocessing 多进程并行。
    worker 函数自包含，gfa_node/gfa_edges 通过 fork 继承 +
    initializer 注入全局。--processes 1 走单进程兜底（结果与多进程完全一致）。
    Linux fork 下 gfa_node 是 copy-on-write 共享，N 进程不额外占 N 份内存。
    平台选择在 main() 构造 judge 实例时确定（hifi→SubPathJudge /
    ont→SubPathJudgeLegacy），多态注入 worker，判据层无需分支。

作者: LoPanSV Project
日期: 2026-07-17（2026-07-20 性能优化: O(N) 投影 + 多进程）
     2026-09-09: read 多条 GAF 比对记录遍历过滤（scan_gaf 改 List[GafLite]，
                  _judge_read_for_entry 按序取首个明确 verdict）
     2026-09-24: body 几何重构（hifi 模式判据）
     2026-10-08: 双平台版（--seq-platform hifi/ont + SubPathJudgeLegacy）
"""

import argparse
import logging
import os
import re
import subprocess
import sys
import time
import tracemalloc
from collections import defaultdict
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

from cyvcf2 import VCF, Writer  # noqa: E402

# 子模块路径
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from subpath_judge import SubPathJudge, SubPathJudgeLegacy  # noqa: E402
from subpath_locator import SubPathLocator  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# 平台默认 padding（双平台版，2026-10-08）:
#   hifi → 0（body 几何，judge 端严格判定）
#   ont  → 200（老版漂移捕获，与 backup 行为一致）
PLATFORM_DEFAULT_PADDING = {'hifi': 0, 'ont': 200}


# =============================================================================
# SlimNodeAdapter（2026-07-21 hotfix #3）—— 把 slim 3-tuple 包装成 SVPG 节点
# =============================================================================

class SlimNodeAdapter:
    """把 slim 3-tuple (offset, len, sr) 包装成 SVPG 节点兼容的对象

    用途：让 parse_gaf_line（原 SVPG 接口,已内联到本脚本）可以用 slim
    节点，**避免加载 chm13 .seq 字段**。

    内存收益：
      - 旧方案 gfa_node_full (SVPG read_gfa 输出)：~3.4 GB（含 chm13 .seq 序列）
      - 新方案 slim + SlimNodeAdapter：~300 MB（slim 元数据 + adapter 开销微乎其微）
      - 节省 ~3.1 GB / 进程 → 64 GB cgroup 能开 80+ worker

    Why .contig = 'chr1'：
      HPRC rGFA 是基于 chm13 构建的，所有 ref 节点都在 chr1 主路径上。
      parse_gaf_line 用 .contig 主要做 path token 的染色体名匹配，
      固定返回 'chr1' 兼容 99% case。
    """
    __slots__ = ('_tuple',)

    def __init__(self, t: Tuple[int, int, int]):
        self._tuple = t

    @property
    def offset(self) -> int:
        return self._tuple[GFA_OFFSET]

    @property
    def contig(self) -> str:
        return 'chr1'


# =============================================================================
# GAF 行解析（原 svpg.SVPan.parse_gaf_line 内联版）
# =============================================================================

class Gaf:
    """GAF 解析中间结构 —— 由 parse_gaf_line 返回

    本脚本仅使用 query_name/path/mapping_quality/path_start/cigar/query_length
    六个字段（由 GafLite 在 scan_gaf 阶段抽取）。
    """
    def __init__(self):
        self.query_name = ""
        self.query_length = 0
        self.query_start = 0
        self.query_end = 0
        self.strand = ""
        self.path = ""
        self.path_length = 0
        self.path_start = 0
        self.path_end = 0
        self.mapping_quality = 0
        self.is_primary = True
        self.cigar = ""
        self.ds = ""


def parse_gaf_line(tokens, gfa_node):
    """解析一行 GAF（内联自 SVPG/SVPan.py,函数体逐字符等价）

    gfa_node[<path_first_id>] 需暴露 .contig 和 .offset 两个属性 ——
    由本脚本的 SlimNodeAdapter 完全满足。
    """
    gafline = Gaf()

    if '@' in tokens[0]:
        bam_tags = tokens[0].split('@')
        gafline.query_name = bam_tags[0]
        gafline.type = bam_tags[1]
        gafline.pos = bam_tags[2]
        gafline.bam_seq = bam_tags[-1]
    else:
        gafline.query_name = tokens[0]

    gafline.query_length = int(tokens[1])
    gafline.query_start = int(tokens[2])
    gafline.query_end = int(tokens[3])
    gafline.path = re.findall(r'[<>][^<>]+', tokens[5])
    try:
        gafline.strand = '+' if gafline.path[0][0] == '>' else '-'
    except IndexError:
        raise ValueError(
            "Please check the GAF file format. SVPG expects standard GAF format, "
            "refer to readme for GFA and rGFA format."
        )
    gafline.contig = gfa_node[gafline.path[0][1:]].contig.split('#')[-1]
    gafline.offset = gfa_node[gafline.path[0][1:]].offset
    gafline.path_length = int(tokens[6])
    gafline.path_start = int(tokens[7])
    gafline.path_end = int(tokens[8])
    gafline.mapping_quality = int(tokens[11])
    gafline.is_primary = True

    for tok in tokens:
        if "tp:A:" in tok:
            if tok[5:7] != "P":
                gafline.is_primary = False
        if "cg:Z:" in tok:
            gafline.cigar = tok[5:]
        if "ds:Z:" in tok:
            gafline.ds = tok[6:]

    return gafline


# =============================================================================
# 一次性内存诊断探针（2026-07-21）—— MEM_PROBE=1 环境变量启用
# =============================================================================

_tracemalloc_started = False


def _memory_snapshot(label: str, top_n: int = 8):
    """拍内存快照，打印 top N 分配位置（一次性诊断用）

    需要先 MEM_PROBE=1 启动 tracemalloc 才生效，否则静默跳过。
    """
    if not _tracemalloc_started:
        return
    snap = tracemalloc.take_snapshot()
    stats = snap.statistics('filename')
    total = sum(s.size for s in stats)
    logger.info("    [MEM-PROBE] %s 总分配: %.1f MB (top %d)",
                label, total / 1024 / 1024, top_n)
    for s in stats[:top_n]:
        frame = s.traceback[-1]
        logger.info("        %s:%d: %.2f MB (count=%d)",
                    frame.filename.split('/')[-1],
                    frame.lineno,
                    s.size / 1024 / 1024,
                    s.count)


# =============================================================================
# 轻量 GAF 记录（判据实际只用 path/path_start/cigar/query_length 四个字段）
# =============================================================================

@dataclass
class GafLite:
    """判据所需的最小 GAF 字段子集（可 pickle，供多进程 task 携带）"""
    path: List[str]
    path_start: int
    cigar: str
    query_length: int


# =============================================================================
# 阶段 1: 加载 GFA + 有向边（2026-07-21 内存优化：slim 节点 + 精简 edges）
# =============================================================================

# Slim 节点结构: nid -> (offset, len, sr) —— 三元 tuple
# 字段位置常量（避免到处写 magic number，subpath_locator/judge 都引用）
GFA_OFFSET = 0
GFA_LEN = 1
GFA_SR = 2


def read_gfa_slim(gfa_file: str) -> dict:
    """Slim 版 GFA 解析（2026-07-21 内存优化）

    返回: {nid: (offset, len, sr), ...}
      - offset: SO:i: 值（chm13 起点，0-based）
      - len: LN:i: 值（节点长度）
      - sr: SR:i: 值（0=ref, >0=pan）
    """
    gfa_node: Dict[str, Tuple[int, int, int]] = {}
    with open(gfa_file, 'r') as fp:
        for line in fp:
            if not line.startswith('S\t'):
                continue
            toks = line.rstrip('\n').split('\t')
            if len(toks) < 4:
                continue
            nid = toks[1]
            ln = len(toks[2])
            offset = 0
            sr = 0
            for tok in toks[3:]:
                if tok.startswith('LN:i:'):
                    ln = int(tok[5:])
                elif tok.startswith('SO:i:'):
                    offset = int(tok[5:])
                elif tok.startswith('SR:i:'):
                    sr = int(tok[5:])
            gfa_node[nid] = (offset, ln, sr)
    return gfa_node


def read_gfa_with_edges(gfa_file: str):
    """解析 rGFA，返回 (gfa_node, gfa_edges, gfa_node_adapter)

      gfa_node: slim 节点 (offset, len, sr) 3-tuple dict —— 判据阶段用
      gfa_edges: 精简边集，只保留 src/dst 至少一端是 ref 的边
      gfa_node_adapter: {nid: SlimNodeAdapter(...)} —— scan_gaf 阶段用
    """
    gfa_node = read_gfa_slim(gfa_file)
    gfa_edges = set()

    with open(gfa_file, 'r') as fp:
        for line in fp:
            toks = line.strip().split('\t')
            if toks[0] != 'L':
                continue
            src, src_or, dst, dst_or = toks[1], toks[2], toks[3], toks[4]
            src_node = gfa_node.get(src)
            dst_node = gfa_node.get(dst)
            if src_node is None or dst_node is None:
                continue
            if src_node[GFA_SR] != 0 and dst_node[GFA_SR] != 0:
                continue
            gfa_edges.add((src, src_or, dst, dst_or))

    gfa_node_adapter = {
        nid: SlimNodeAdapter(t) for nid, t in gfa_node.items()
    }

    return gfa_node, gfa_edges, gfa_node_adapter


# =============================================================================
# 阶段 2: 扫 GAF 一遍，按 read_name 收集 GafLite
# =============================================================================

def scan_gaf(gaf_file: str, gfa_node: dict, min_mapq: int = 1):
    """扫 GAF 一遍：按 query_name 收集 GafLite（仅保留判据所需字段）

    返回 (read_paths, stat):
      read_paths: {query_name: List[GafLite]} —— 每个 read 的所有 GAF 行按文件
                  原始顺序累积
      stat: 各阶段统计计数
    """
    read_paths: Dict[str, List[GafLite]] = {}
    stat = {
        'total': 0,
        'no_align': 0,
        'low_mapq': 0,
        'invalid': 0,
        'dup_read': 0,
    }

    with open(gaf_file, 'r') as f:
        for line in f:
            stat['total'] += 1
            tokens = line.rstrip('\n').split('\t')

            if len(tokens) < 12 or tokens[4] == '*':
                stat['no_align'] += 1
                continue

            try:
                g = parse_gaf_line(tokens, gfa_node)
            except Exception:
                stat['invalid'] += 1
                continue

            if g.mapping_quality < min_mapq:
                stat['low_mapq'] += 1
                continue

            qname = g.query_name
            read_paths.setdefault(qname, []).append(GafLite(
                path=g.path,
                path_start=getattr(g, 'path_start', 0) or 0,
                cigar=getattr(g, 'cigar', '') or '',
                query_length=getattr(g, 'query_length', 0) or 0,
            ))

    stat['dup_read'] = sum(len(v) - 1 for v in read_paths.values())

    return read_paths, stat


# =============================================================================
# 阶段 3: 扫 VCF 一遍，提取每个 variant 的 call 区间 + RNAMES
# =============================================================================

def parse_var_entry(variant, body_geometry: bool = True) -> Optional[dict]:
    """从 cyvcf2 Variant 提取 call 区间信息（0-based 半开区间）

    返回 dict 含 chrom/start/end/svlen/svtype/raw_id/rnames；
    缺 SVTYPE 时返回 None（视为不可过滤）。

    平台分支（2026-10-08）:
      body_geometry=True  （hifi）: 强制 end = pos + svlen（body 几何，
                                    2026-09-24 重构语义，不依赖 VCF.END）
      body_geometry=False （ont） : 老版解析——VCF END 可用且合法时直接用 END
                                    （INS→1bp 锚点区间；DEL→END 与 body 差 1，
                                    与 backup 老版行为逐条一致）
    """
    svtype = (variant.INFO.get('SVTYPE', '') or '').upper()
    if not svtype:
        return None

    pos = variant.POS - 1  # 0-based

    svlen_raw = variant.INFO.get('SVLEN', 0)
    try:
        svlen = abs(int(svlen_raw))
    except (TypeError, ValueError):
        svlen = 0

    end = variant.INFO.get('END', None)
    if body_geometry:
        # hifi 模式: 强制 body 几何 end=pos+svlen（不依赖 VCF.END；
        # VCF.END 对 DEL 等于 POS+svlen-1，与 body 半开几何不一致）
        end = pos + (svlen if svlen > 0 else 1)
    else:
        # ont 模式: 老版解析——END 缺失/异常时按 svlen 推算，否则沿用 END
        if end is None or int(end) < variant.POS:
            end = pos + (svlen if svlen > 0 else 1)

    rnames_field = variant.INFO.get('RNAMES', None)
    rnames = [r.strip() for r in rnames_field.split(',') if r.strip()] \
        if rnames_field else []

    return {
        'chrom': variant.CHROM,
        'start': int(pos),
        'end': int(end),
        'svlen': int(svlen),
        'svtype': svtype,
        'raw_id': variant.ID,
        'rnames': rnames,
    }


def collect_var_entries(vcf_file: str, max_support: int = 2,
                        body_geometry: bool = True) -> Dict[str, List[dict]]:
    """扫 VCF 一遍：每个 variant 注册到自己 var_id_short 名下

    max_support:
        仅收集 SUPPORT ≤ max_support 的 variant。
        - 默认 2（与 sv_signature_fasta_direct.py 的 --max-support 对齐）
        - SUPPORT > max_support 的 variant 不进 var_entries，阶段 5 走 no_gaf
          路径原样保留（不在过滤范围）

    body_geometry: 透传给 parse_var_entry（平台分支，见其 docstring）
    """
    var_entries: Dict[str, List[dict]] = defaultdict(list)
    seen_var_ids: set = set()
    skipped_high_support = 0
    skipped_no_support = 0

    vcf = VCF(vcf_file)
    for v in vcf:
        raw_id = v.ID
        if not raw_id:
            continue
        short = raw_id.split('.', 1)[1] if '.' in raw_id else raw_id
        if short in seen_var_ids:
            continue
        seen_var_ids.add(short)

        support_raw = v.INFO.get('SUPPORT', None)
        if support_raw is None:
            skipped_no_support += 1
            continue
        try:
            support = int(support_raw)
        except (TypeError, ValueError):
            skipped_no_support += 1
            continue
        if support > max_support:
            skipped_high_support += 1
            continue

        info = parse_var_entry(v, body_geometry=body_geometry)
        if info is None:
            continue
        info['var_id_short'] = short
        var_entries[short].append(info)
    vcf.close()

    if skipped_high_support:
        logger.info("    跳过 SUPPORT>%d 的 variant: %d 条（不在过滤范围，阶段 5 原样保留）",
                    max_support, skipped_high_support)
    if skipped_no_support:
        logger.warning("    跳过无 SUPPORT 字段的 variant: %d 条（格式异常）", skipped_no_support)
    return dict(var_entries)


# =============================================================================
# 阶段 4: 对每个 var_id 跑子路径判据（纯函数，主进程/worker 复用）
# =============================================================================

def _judge_read_for_entry(entry: dict, gaf_list: List[GafLite],
                          locator: SubPathLocator, judge,
                          padding_bp: int) -> Optional[dict]:
    """对单条 entry + 单条 read 的多条 GAF 记录按序遍历，取首个明确 verdict。

    read 在 GAF 里可能有 N 条比对记录（primary + supplementary 等）。
    按 GAF 文件原始顺序（gaf_list 内顺序）逐条调用 locator + judge：
      - 若判据 = TP 或 FP（非 UNKNOWN），立即返回该结果
      - 若判据 = UNKNOWN，继续下一条
      - 所有记录都 UNKNOWN 才返回 None

    judge 参数类型为 SubPathJudge | SubPathJudgeLegacy（多态注入，
        本函数无需感知平台差异——两个类的 judge_read 签名一致，
        svtype/svlen 在 Legacy 端被忽略）。
    """
    call_start = entry['start']
    call_end = entry['end']
    for gaf in gaf_list:
        try:
            start_idx, end_idx, _ = locator.locate_sub_path(
                gaf.path, call_start, call_end, padding_bp=padding_bp
            )
            if start_idx < 0 or end_idx < 0:
                continue  # locator 失败，试下一条 GAF 记录
            result = judge.judge_read(
                gaf, sub_path_idx=(start_idx, end_idx),
                call_start=call_start, call_end=call_end,
                svtype=entry.get('svtype', ''), svlen=entry.get('svlen', 0),
            )
            if result.verdict != 'UNKNOWN':
                return {
                    'verdict': result.verdict,
                    'reason': result.reason,
                    'detail': result.detail,
                }
        except Exception as e:
            logger.debug("judge failed on one GAF record: %s", e)
            continue
    return None


def aggregate_verdict(read_results: List[dict]) -> dict:
    """聚合多 read 判定结果（任一 TP→TP / 全 FP→FP / 含 UNKNOWN→保留）"""
    if not read_results:
        return {
            'final_verdict': 'UNKNOWN',
            'final_reason': 'NO_READ_ALIGNED',
            'kept': True,
        }

    verdicts = [r['verdict'] for r in read_results]
    if 'TP' in verdicts:
        final_reason = next(r['reason'] for r in read_results if r['verdict'] == 'TP')
        return {
            'final_verdict': 'TP',
            'final_reason': final_reason,
            'kept': True,
        }
    if all(v == 'FP' for v in verdicts):
        return {
            'final_verdict': 'FP',
            'final_reason': 'ALL_FP',
            'kept': False,
        }
    return {
        'final_verdict': 'UNKNOWN',
        'final_reason': 'MIXED_OR_UNKNOWN',
        'kept': True,
    }


def judge_variant(var_short_id: str, entries: List[dict],
                  read_paths: Dict[str, List[GafLite]],
                  locator: SubPathLocator,
                  judge,
                  padding_bp: int = 0) -> dict:
    """对单个 var_id 跑子路径判据（主进程单进程路径）

    返回 {final_verdict, final_reason, kept}。
    """
    read_results: List[dict] = []

    for entry in entries:
        candidates = entry.get('rnames') or []
        if not candidates:
            continue

        for rname in candidates:
            if not rname or rname not in read_paths:
                continue
            rr = _judge_read_for_entry(
                entry, read_paths[rname], locator, judge, padding_bp
            )
            if rr is not None:
                read_results.append(rr)

    verdict_info = aggregate_verdict(read_results)
    return verdict_info


# =============================================================================
# 多进程 worker（fork 后通过 initializer 注入共享引用）
# =============================================================================

_W_LOCATOR: Optional[SubPathLocator] = None
_W_JUDGE: Optional[object] = None
_W_PADDING_BP: int = 0


def _worker_init(locator: SubPathLocator, judge, padding_bp: int):
    """Pool initializer: 把主进程构造好的 locator/judge 绑定到 worker 全局。

    judge 可能是 SubPathJudge（hifi）或 SubPathJudgeLegacy（ont），
    均可 pickle? 否——两者都持有 gfa_node dict（CoW 共享），但
    multiprocessing fork 模式下 initializer 的参数通过继承传递，
    无需 pickle（fork 后直接绑定引用）。Linux 下安全。
    """
    global _W_LOCATOR, _W_JUDGE, _W_PADDING_BP
    _W_LOCATOR = locator
    _W_JUDGE = judge
    _W_PADDING_BP = padding_bp


def _judge_one_task(task: Tuple[str, List[Tuple[dict, List[List[GafLite]]]]]) -> Tuple[str, dict]:
    """worker 函数：对单个 var_id 跑判据。

    task = (var_id, pairs)
      pairs: [(entry, [matched_gaf_list, ...]), ...]
    返回 (var_id, verdict_info)。
    """
    var_id, pairs = task
    read_results: List[dict] = []

    for entry, matched_lists in pairs:
        for gaf_list in matched_lists:
            rr = _judge_read_for_entry(
                entry, gaf_list, _W_LOCATOR, _W_JUDGE, _W_PADDING_BP
            )
            if rr is not None:
                read_results.append(rr)

    return var_id, aggregate_verdict(read_results)


def _build_task(var_id: str, entries: List[dict],
                read_paths: Dict[str, List[GafLite]]) -> Optional[Tuple[str, List[Tuple[dict, List[List[GafLite]]]]]]:
    """把一个 var_id 的 entries + 关联 reads 打包成自包含 task。

    若整个 var_id 无可用 read，返回 None（主进程兜底判 UNKNOWN）。
    """
    pairs: List[Tuple[dict, List[List[GafLite]]]] = []
    for entry in entries:
        candidates = entry.get('rnames') or []
        matched = [read_paths[r] for r in candidates if r and r in read_paths]
        if not matched:
            continue
        pairs.append((entry, matched))

    if not pairs:
        return None
    return (var_id, pairs)


# =============================================================================
# 阶段 5: 输出过滤 VCF
# =============================================================================

def filter_vcf(input_vcf: str, output_vcf: str, var_id_to_verdict: dict) -> dict:
    """按 var_id_to_verdict 过滤 VCF

    不在 VCF 上写 INFO 字段（用户决策：简单可靠，过滤理由依赖日志）。
    """
    compress = output_vcf.endswith('.vcf.gz')

    reader = VCF(input_vcf)
    writer = Writer(output_vcf, reader)

    stat = {
        'total': 0,
        'kept': 0,
        'removed': 0,
        'tp': 0,
        'fp': 0,
        'unknown': 0,
        'no_gaf': 0,
    }

    for v in reader:
        stat['total'] += 1
        short = v.ID.split('.', 1)[1] if '.' in v.ID else v.ID
        verdict_info = var_id_to_verdict.get(short)

        if verdict_info is None:
            stat['no_gaf'] += 1
            stat['kept'] += 1
            writer.write_record(v)
        elif verdict_info['kept']:
            stat['kept'] += 1
            writer.write_record(v)
            if verdict_info['final_verdict'] == 'TP':
                stat['tp'] += 1
            else:
                stat['unknown'] += 1
        else:
            stat['fp'] += 1
            stat['removed'] += 1

        if stat['total'] % 10000 == 0:
            logger.info(
                "Processed %d, kept %d, removed %d",
                stat['total'], stat['kept'], stat['removed']
            )

    reader.close()
    writer.close()

    if compress:
        try:
            logger.info("Building index: %s.tbi", output_vcf)
            subprocess.run(['tabix', '-p', 'vcf', output_vcf], check=True)
            logger.info("Index built: %s.tbi", output_vcf)
        except Exception as e:
            logger.warning("Failed to build index: %s", e)

    return stat


# =============================================================================
# 主流程
# =============================================================================

def parse_args():
    parser = argparse.ArgumentParser(
        description="端到端泛基因组一致性过滤（双平台: --seq-platform hifi/ont 选择判据，多进程并行）"
    )
    parser.add_argument(
        "--seq-platform", choices=['hifi', 'ont'], default='hifi',
        help="测序平台（默认 hifi）。hifi=6 条规则 body 几何判据（当前版逻辑）；"
             "ont=老版 A/B 规则判据（backup 逻辑，2026-10-08 用户实测 ONT 表现更好）"
    )
    parser.add_argument(
        "--gaf", required=True,
        help="minigraph 比对 HPRC rGFA 的 GAF 文件"
    )
    parser.add_argument(
        "--gfa", required=True,
        help="HPRC pangenome graph rGFA 文件"
    )
    parser.add_argument(
        "--input-vcf", "-i", required=True,
        help="待过滤的 VCF（LoPanSV 输出）"
    )
    parser.add_argument(
        "--output-vcf", "-o", required=True,
        help="过滤后的 VCF 输出路径（.vcf 或 .vcf.gz）"
    )
    parser.add_argument(
        "--min-mapq", type=int, default=1,
        help="最小 GAF MAPQ（默认 1）"
    )
    parser.add_argument(
        "--padding-bp", type=int, default=None,
        help="subpath_locator 的 call 区间扩增 bp 数。默认 None=按平台解析"
             "（hifi→0，ont→200）；显式传参优先（复现历史行为用）"
    )
    parser.add_argument(
        "--big-indel-threshold", type=int, default=45,
        help="subpath_judge 的大 I/D 阈值（默认 45bp）"
    )
    parser.add_argument(
        "--processes", "-p", type=int, default=max(1, (os.cpu_count() or 2) - 1),
        help="并行进程数（默认 CPU 核数 - 1；传 1 走单进程，结果与多进程一致）"
    )
    parser.add_argument(
        "--max-support", type=int, default=2,
        help="仅处理 SUPPORT≤该值的 variant（与 sv_signature_fasta_direct 默认对齐，默认 2）"
    )
    return parser.parse_args()


def run_judge_phase(var_entries: Dict[str, List[dict]],
                    read_paths: Dict[str, List[GafLite]],
                    locator: SubPathLocator, judge,
                    padding_bp: int, processes: int) -> Dict[str, dict]:
    """第 4 阶段：逐 var_id 跑判据，单/多进程自动选择。

    返回 {var_id: verdict_info}。
    """
    var_id_to_verdict: Dict[str, dict] = {}
    n_with_rnames = 0
    n_without_rnames = 0

    if processes <= 1:
        logger.info("    单进程模式（processes=1）")
        for vid, entries in var_entries.items():
            var_id_to_verdict[vid] = judge_variant(
                vid, entries, read_paths, locator, judge,
                padding_bp=padding_bp,
            )
            if any(e.get('rnames') for e in entries):
                n_with_rnames += 1
            else:
                n_without_rnames += 1
    else:
        import multiprocessing as mp

        tasks: List[Tuple[str, List[Tuple[dict, List[List[GafLite]]]]]] = []
        skipped_no_read: List[str] = []
        for vid, entries in var_entries.items():
            if any(e.get('rnames') for e in entries):
                n_with_rnames += 1
            else:
                n_without_rnames += 1
            task = _build_task(vid, entries, read_paths)
            if task is None:
                var_id_to_verdict[vid] = aggregate_verdict([])
                skipped_no_read.append(vid)
            else:
                tasks.append(task)

        n_tasks = len(tasks)
        chunksize = max(1, n_tasks // (processes * 4))
        logger.info("    多进程模式: %d 进程, %d 个可并行 task, chunksize=%d",
                    processes, n_tasks, chunksize)
        if skipped_no_read:
            logger.info("    %d 个 var_id 无可用 read → 直接 UNKNOWN", len(skipped_no_read))

        ctx = mp.get_context('fork')  # Linux 下 CoW 共享 gfa_node
        done = 0
        with ctx.Pool(
            processes=processes,
            initializer=_worker_init,
            initargs=(locator, judge, padding_bp),
        ) as pool:
            for vid, v_info in pool.imap_unordered(_judge_one_task, tasks, chunksize=chunksize):
                var_id_to_verdict[vid] = v_info
                done += 1
                if done % 20000 == 0:
                    logger.info("    判据进度 %d / %d", done, n_tasks)

    return var_id_to_verdict, n_with_rnames, n_without_rnames


def main():
    args = parse_args()
    t_total = time.perf_counter()

    # ===== 平台解析（2026-10-08）=====
    is_hifi = (args.seq_platform == 'hifi')
    # padding: 显式传参 > 平台默认（hifi→0 / ont→200）
    if args.padding_bp is not None:
        padding_bp = args.padding_bp
        padding_src = 'explicit'
    else:
        padding_bp = PLATFORM_DEFAULT_PADDING[args.seq_platform]
        padding_src = f'platform default ({args.seq_platform})'
    # call 区间解析: hifi=body 几何 / ont=老版 END 沿用
    body_geometry = is_hifi

    if os.environ.get('MEM_PROBE') == '1':
        global _tracemalloc_started
        tracemalloc.start(25)
        _tracemalloc_started = True
        logger.info("[MEM-PROBE] tracemalloc 已启用（25 帧栈深度）")

    logger.info("=" * 60)
    logger.info("Pangenome VCF Filter (双平台判据, 多进程)")
    logger.info("=" * 60)
    logger.info(
        "[platform] seq_platform=%s → 判据=%s, padding_bp=%d (%s), call_end=%s",
        args.seq_platform,
        'SubPathJudge (6 条规则 body 几何)' if is_hifi
        else 'SubPathJudgeLegacy (老版 A/B 规则)',
        padding_bp, padding_src,
        'POS-1+svlen (body)' if body_geometry else 'VCF END 沿用 (老版)',
    )

    # ========== [1] 加载 GFA ==========
    t0 = time.perf_counter()
    logger.info("[1] 加载 GFA: %s", args.gfa)
    gfa_node, gfa_edges, gfa_node_adapter = read_gfa_with_edges(args.gfa)
    logger.info("    GFA nodes (slim): %d, edges (精简): %d", len(gfa_node), len(gfa_edges))
    locator = SubPathLocator(gfa_node, gfa_edges=gfa_edges)
    # 按平台选择判据器（hifi→6 条规则 / ont→老版 A/B）
    judge_cls = SubPathJudge if is_hifi else SubPathJudgeLegacy
    judge = judge_cls(
        gfa_node,
        big_indel_threshold=args.big_indel_threshold,
        sub_path_locator=locator,
    )
    logger.info("    [1] 耗时 %.1fs", time.perf_counter() - t0)
    _memory_snapshot("阶段1后(slim+adapter)")

    # ========== [2] 扫 GAF ==========
    t0 = time.perf_counter()
    logger.info("[2] 扫 GAF: %s", args.gaf)
    read_paths, gaf_stat = scan_gaf(args.gaf, gfa_node_adapter, min_mapq=args.min_mapq)
    logger.info(
        "    总行数=%d  无对齐=%d  低MAPQ=%d  无效=%d  重复read=%d",
        gaf_stat['total'], gaf_stat['no_align'], gaf_stat['low_mapq'],
        gaf_stat['invalid'], gaf_stat['dup_read'],
    )
    logger.info("    唯一 reads=%d", len(read_paths))
    total_gaf_records = sum(len(v) for v in read_paths.values())
    if total_gaf_records != len(read_paths):
        logger.info("    总 GAF 记录=%d (平均每 read %.2f 条)",
                    total_gaf_records, total_gaf_records / len(read_paths))
    logger.info("    [2] 耗时 %.1fs", time.perf_counter() - t0)
    _memory_snapshot("阶段2后(slim+adapter+read_paths)")
    del gfa_node_adapter
    _memory_snapshot("阶段2后(del adapter后，slim+read_paths)")

    # ========== [3] 收集 VCF variant 条目 ==========
    t0 = time.perf_counter()
    logger.info("[3] 扫 VCF: %s", args.input_vcf)
    var_entries = collect_var_entries(args.input_vcf, max_support=args.max_support,
                                      body_geometry=body_geometry)
    logger.info("    总 var_ids=%d", len(var_entries))
    logger.info("    [3] 耗时 %.1fs", time.perf_counter() - t0)
    _memory_snapshot("阶段3后(+var_entries)")

    # ========== [4] 逐 var_id 跑子路径判据 ==========
    t0 = time.perf_counter()
    logger.info("[4] 子路径判据 (platform=%s, padding_bp=%d, big_indel_threshold=%d, processes=%d)",
                args.seq_platform, padding_bp, args.big_indel_threshold, args.processes)
    var_id_to_verdict, n_with_rnames, n_without_rnames = run_judge_phase(
        var_entries, read_paths, locator, judge,
        padding_bp=padding_bp, processes=args.processes,
    )

    n_tp = sum(1 for v in var_id_to_verdict.values() if v['final_verdict'] == 'TP')
    n_fp = sum(1 for v in var_id_to_verdict.values() if v['final_verdict'] == 'FP')
    n_unk = sum(1 for v in var_id_to_verdict.values() if v['final_verdict'] == 'UNKNOWN')
    logger.info(
        "    判定完成: TP=%d FP=%d UNKNOWN=%d (含 RNAMES=%d, 无 RNAMES=%d)",
        n_tp, n_fp, n_unk, n_with_rnames, n_without_rnames,
    )
    logger.info("    [4] 耗时 %.1fs", time.perf_counter() - t0)
    _memory_snapshot("阶段4后(+var_id_to_verdict)")

    # ========== [5] 输出过滤 VCF ==========
    t0 = time.perf_counter()
    logger.info("[5] 输出过滤 VCF: %s", args.output_vcf)
    stat = filter_vcf(args.input_vcf, args.output_vcf, var_id_to_verdict)
    logger.info("    [5] 耗时 %.1fs", time.perf_counter() - t0)

    logger.info("=" * 60)
    logger.info("过滤结果:")
    logger.info("  Total: %d", stat['total'])
    logger.info("  Kept:    %d (%.1f%%)", stat['kept'],
                stat['kept'] / max(1, stat['total']) * 100)
    logger.info("  Removed: %d (%.1f%%)", stat['removed'],
                stat['removed'] / max(1, stat['total']) * 100)
    logger.info("    - TP (保留):      %d", stat['tp'])
    logger.info("    - UNKNOWN (保留): %d", stat['unknown'])
    logger.info("    - NO_GAF (保留):  %d", stat['no_gaf'])
    logger.info("    - FP (过滤):      %d", stat['fp'])
    logger.info("Output: %s", args.output_vcf)
    logger.info("总耗时: %.1fs", time.perf_counter() - t_total)
    logger.info("=" * 60)


if __name__ == "__main__":
    main()
