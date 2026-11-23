#!/usr/bin/env python3
"""
sv_pangenome_filter.py - 泛基因组一致性过滤

对候选 SV VCF 做假阳性过滤：把候选变异的支持 read 提取出来，比对到泛基因组图，
再按平台的判据规则判定每个变异是 TP 还是 FP。

用法:
    sv_pangenome_filter.py --input-vcf candidates.vcf.gz --bam sample.bam \
        --gfa graph.gfa --output-vcf filtered.vcf.gz [-t N] [--seq-platform hifi|ont]

流程:
    signature reads 提取 → minigraph 图比对 → 判据过滤 → 输出 VCF

中间产物保留在输出 VCF 旁边:
    <output-vcf 基名>.sig.fa   signature reads FASTA
    <output-vcf 基名>.gaf      minigraph 比对结果

判据（hifi 模式，subpath_judge.SubPathJudge，6 条规则）:
    见 subpath_judge.py 模块 docstring

判据（ont 模式，subpath_judge.SubPathJudgeLegacy，A/B 规则）:
    含 pan 节点                      → TP_PATH_PAN_EVIDENCE
    全 ref + ID 不连续（跳过节点）    → TP_PATH_SHORTCUT_EVIDENCE
    全 ref + 无跳过 + ≥45bp I/D      → TP_PATH_BIG_ID_EVIDENCE
    全 ref + 无跳过 + 无大 I/D       → FP_PATH_NO_EVIDENCE
    call 完全在子路径外               → UNKNOWN_CALL_OUTSIDE_SUBPATH

聚合（同一 var_id 多 read，两平台一致）:
    任一 TP    → TP    （保留）
    全 FP      → FP    （过滤）
    含 UNKNOWN → UNKNOWN（保守保留）

作者: LoPanSV Project
"""

import argparse
import logging
import os
import re
import subprocess
import sys
import threading
import time
import tracemalloc
from array import array
from collections import defaultdict
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

from cyvcf2 import VCF, Writer  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from subpath_judge import SubPathJudge, SubPathJudgeLegacy  # noqa: E402
from subpath_locator import SubPathLocator  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# 平台默认 padding:
#   hifi → 0（body 几何，judge 端严格判定）
#   ont  → 200（漂移捕获）
PLATFORM_DEFAULT_PADDING = {'hifi': 0, 'ont': 200}

# 平台默认 max_support:
#   hifi → 2
#   ont  → 3
#
# 语义: 后端过滤范围必须与 signature 提取的支持度集合**对齐**——
#   sv_signature_fasta_direct.SUPPORT_ALLOWED: hifi={1,2} / ont={1,2,3}
#   本常量:                                      hifi=2  / ont=3
# 两边一致时, 每个被提取的变异都会真正过一遍判据。
# 不一致的后果:
#   - max_support < 提取上限 → 该支持度的变异**静默漏网**（不过判据、原样留在
#     最终 VCF 里）；
#   - max_support > 提取上限 → 判据对这些变异没有 read 证据，只能判 UNKNOWN
#     保守保留，等于白跑一遍比对。
PLATFORM_DEFAULT_MAX_SUPPORT = {'hifi': 2, 'ont': 3}

# minigraph 默认参数:
#   minigraph -x lr -c --vc -t N -o out.gaf <target.gfa> <query.fa>
MINIGRAPH_DEFAULT_PRESET = 'lr'
MINIGRAPH_DEFAULT_OPTS = ['-c', '--vc']


# --- GAF 行解析 ---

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
    """解析一行 GAF。

    gfa_node[<path_first_id>] 需暴露 .contig 和 .offset 两个属性。
    生产路径不走这里（直接读原始 path 文本），保留供外部脚本/调试引用。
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


# 一次性内存诊断探针 —— MEM_PROBE=1 环境变量启用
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


# --- GAF 记录存储 ---
#
# GafStore 把所有记录的 path / cigar 文本**顺序拼接进一个 bytearray**，
# 元数据（offset/length/path_start/query_length）放进一个 array('q')。
# 相比每个 path token 存一个独立 str 对象（8-10 倍膨胀），每条记录的
# 平均开销降到约 10 字节元数据 + 原始文本长度。
#
# ⚠️ 不变式: blob/meta 必须保持只读。给它们加写操作会破坏 fork 的
# copy-on-write 共享，worker 首次写入即把共享页私有化，内存回升。

# 记录元数据在 array('q') 中的字段偏移
_META_PATH_OFF = 0      # path 文本在 blob 中的起始偏移
_META_PATH_LEN = 1      # path 文本长度
_META_CIGAR_OFF = 2     # cigar 文本在 blob 中的起始偏移（-1 = 无 cigar）
_META_CIGAR_LEN = 3     # cigar 文本长度
_META_PATH_START = 4    # GAF path_start
_META_QUERY_LEN = 5     # GAF query_length
_META_STRIDE = 6        # 每条记录的元数据槽数


class GafStore:
    """GAF 记录的高密度存储（blob + 元数据数组）

    设计目标: 让「GAF 数据常驻内存」这一项的开销接近原始文件大小，
    而不是 Python 对象的 8-10 倍膨胀。

    内存布局:
      blob:  bytearray —— 所有记录的 path/cigar 文本顺序拼接
      meta:  array('q') —— 每条记录 6 个 int64

    线程/进程安全性:
      blob / meta 是**纯只读数据**，fork 后各 worker 共享同一份物理内存。
      读取路径不写入任何共享对象 → 不会触发 copy-on-write 页面私有化
      （这是 32 进程下内存暴涨的关键点）。

    **共享数据与缓存必须分离**:
      解码缓存（_path_cache / _cigar_cache）属于 worker 本地。
      worker 初始化时用 fork_local_view() 造一个「共享 blob/meta +
      全新缓存字典」的 store：blob/meta 是同一个对象（物理内存共享），
      缓存字典是全新对象（写入只发生在私有内存）。
      若缓存与共享 blob 在同一对象里，worker 第一次写缓存就会把 blob
      所在内存页私有化——32 个 worker 各复制一次，优化被完全抵消。
    """

    __slots__ = ('blob', 'meta', '_path_cache', '_cigar_cache', '_cache_max')

    def __init__(self, cache_max: int = 64):
        self.blob = bytearray()
        self.meta = array('q')
        # 小 LRU 缓存: 同一条 read 反复被不同 variant 命中时复用解码结果。
        # 有界（默认 64 条）以免缓存本身变成新的内存大头。
        self._path_cache: Dict[int, List[str]] = {}
        self._cigar_cache: Dict[int, str] = {}
        self._cache_max = cache_max

    def fork_local_view(self) -> 'GafStore':
        """造一个「共享 blob/meta + 私有缓存」的 store（供 worker 使用）"""
        view = GafStore(cache_max=self._cache_max)
        view.blob = self.blob
        view.meta = self.meta
        return view

    def __len__(self) -> int:
        return len(self.meta) // _META_STRIDE

    def add(self, path_text: str, cigar_text: str, path_start: int,
            query_length: int) -> int:
        """追加一条记录，返回其记录号（仅主进程调用）。"""
        idx = len(self)
        path_bytes = path_text.encode('utf-8')
        path_off = len(self.blob)
        self.blob.extend(path_bytes)

        if cigar_text:
            cigar_bytes = cigar_text.encode('utf-8')
            cigar_off = len(self.blob)
            self.blob.extend(cigar_bytes)
            cigar_len = len(cigar_bytes)
        else:
            cigar_off = -1
            cigar_len = 0

        self.meta.extend((path_off, len(path_bytes),
                          cigar_off, cigar_len,
                          path_start, query_length))
        return idx

    def path(self, idx: int) -> List[str]:
        """取第 idx 条记录的 path token 列表（语义同改造前的 GafLite.path）"""
        cached = self._path_cache.get(idx)
        if cached is not None:
            return cached

        base = idx * _META_STRIDE
        off = self.meta[base + _META_PATH_OFF]
        length = self.meta[base + _META_PATH_LEN]
        if length == 0:
            tokens: List[str] = []
        else:
            text = bytes(self.blob[off:off + length]).decode('utf-8')
            tokens = re.findall(r'[<>][^<>]+', text)

        if len(self._path_cache) >= self._cache_max:
            self._path_cache.clear()
        self._path_cache[idx] = tokens
        return tokens

    def cigar(self, idx: int) -> str:
        """取第 idx 条记录的 cigar 字符串（无则返回 ''）"""
        cached = self._cigar_cache.get(idx)
        if cached is not None:
            return cached

        base = idx * _META_STRIDE
        off = self.meta[base + _META_CIGAR_OFF]
        length = self.meta[base + _META_CIGAR_LEN]
        text = ''
        if off >= 0 and length:
            text = bytes(self.blob[off:off + length]).decode('utf-8')

        if len(self._cigar_cache) >= self._cache_max:
            self._cigar_cache.clear()
        self._cigar_cache[idx] = text
        return text

    def path_start(self, idx: int) -> int:
        return self.meta[idx * _META_STRIDE + _META_PATH_START]

    def query_length(self, idx: int) -> int:
        return self.meta[idx * _META_STRIDE + _META_QUERY_LEN]

    def stats(self) -> dict:
        """存储统计（用于日志）"""
        n = len(self)
        blob_bytes = len(self.blob)
        # 对照口径: 每个 path token 一个 str 对象（按 56 字节估）
        # + 列表指针 8 字节 + dataclass 开销约 200 字节
        token_count = 0
        for i in range(n):
            base = i * _META_STRIDE
            length = self.meta[base + _META_PATH_LEN]
            if length:
                text = bytes(self.blob[
                    self.meta[base + _META_PATH_OFF]:
                    self.meta[base + _META_PATH_OFF] + length
                ]).decode('utf-8')
                token_count += len(re.findall(r'[<>][^<>]+', text))
        old_estimate = token_count * 64 + n * 200
        return {
            'records': n,
            'blob_bytes': blob_bytes,
            'tokens': token_count,
            'old_estimate_bytes': old_estimate,
            'ratio': (old_estimate / blob_bytes) if blob_bytes else 0.0,
        }


@dataclass
class GafLite:
    """判据所需的最小 GAF 字段子集（仅供兼容/单测使用）

    生产路径使用 GafStore，本类保留是为了不破坏引用了 GafLite 的
    外部脚本与既有测试。
    """
    path: List[str]
    path_start: int
    cigar: str
    query_length: int


class GafView:
    """GafStore 中一条记录的只读视图（提供给判据层）

    判据层（subpath_judge）按属性访问 GAF 记录:
      .path / .path_start / .cigar / .query_length
    本视图把这些访问转发到 GafStore，并在本地缓存解码结果（视图对象本身
    由 worker 私有持有，不污染共享内存）。
    """

    __slots__ = ('_store', '_idx', '_path', '_cigar')

    def __init__(self, store: 'GafStore', idx: int):
        self._store = store
        self._idx = idx
        self._path: Optional[List[str]] = None
        self._cigar: Optional[str] = None

    @property
    def path(self) -> List[str]:
        if self._path is None:
            self._path = self._store.path(self._idx)
        return self._path

    @property
    def path_start(self) -> int:
        return self._store.path_start(self._idx)

    @property
    def cigar(self) -> str:
        if self._cigar is None:
            self._cigar = self._store.cigar(self._idx)
        return self._cigar

    @property
    def query_length(self) -> int:
        return self._store.query_length(self._idx)

    @property
    def path_end(self) -> int:
        """兼容旧 Gaf 对象：本项目判据不使用该字段，给 0 即可"""
        return 0


# --- 阶段 1: 加载 GFA + 有向边 ---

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
    """解析 rGFA，返回 (gfa_node, gfa_edges)

      gfa_node: slim 节点 (offset, len, sr) 3-tuple dict —— 判据阶段用
      gfa_edges: 精简边集，只保留 src/dst 至少一端是 ref 的边

    2026-11-18 性能优化: 去掉第三个返回值 gfa_node_adapter。
      原来为每个 GFA 节点预建一个 SlimNodeAdapter 对象（百万级节点 ×
      约 100 字节 = 数百 MB），而它只被 scan_gaf 用来取「首 token 的
      offset / contig」——现在 scan_gaf 直接查 slim dict，不再需要。

    另: gfa_edges 的节点 id 字符串与 gfa_node 的 key 做 intern 去重
    （原本是两份独立的字符串对象，浪费内存）。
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
            # intern: 与 gfa_node 的 key 复用同一字符串对象
            src = sys.intern(src)
            dst = sys.intern(dst)
            gfa_edges.add((src, src_or, dst, dst_or))

    return gfa_node, gfa_edges


# --- 阶段 2: 扫 GAF 一遍，按 read_name 收集记录 ---

def _first_path_token_id(path_text: str) -> Optional[str]:
    """取 path 文本第一个 token 的节点 ID（不含方向符）

    GAF path 字段形如 ">s1>s2<s3"。首个 token 从下标 0 的方向符开始，
    到下一个方向符为止。

    用途: 复现改造前 parse_gaf_line 的 "首 token 必须存在于 GFA" 校验
    （原实现是 KeyError → 计为 invalid），但不为此拆分出完整 token 列表。
    """
    if not path_text or path_text[0] not in '<>':
        return None
    end = len(path_text)
    for i in range(1, len(path_text)):
        if path_text[i] in '<>':
            end = i
            break
    return path_text[1:end]


def scan_gaf(gaf_file: str, gfa_node: dict, store: Optional[GafStore] = None,
             needed_reads: Optional[set] = None, min_mapq: int = 1):
    """扫 GAF 一遍：按 query_name 收集记录号

    2026-11-18 性能优化版（语义与改造前逐项一致）:
      - path / cigar 以**原始文本**存入 GafStore，不再逐 token 拆成
        独立 str 对象（原来每 token 约 56 字节，膨胀 8-10 倍）
      - needed_reads: 只保留 VCF 的 RNAMES 引用到的 read，其余直接丢弃。
        判据阶段本来就只按 RNAMES 查 read，故对判定结果**零影响**。
      - 统计口径与改造前完全一致（total / no_align / invalid / low_mapq）

    返回 (read_paths, stat):
      read_paths: {query_name: [record_idx, ...]} —— 每个 read 的所有 GAF 行
                  按文件原始顺序累积（记录号指向 store 内部）
      stat: 各阶段统计计数
    """
    if store is None:
        store = GafStore()

    read_paths: Dict[str, List[int]] = {}
    stat = {
        'total': 0,
        'no_align': 0,
        'low_mapq': 0,
        'invalid': 0,
        'dup_read': 0,
        'skipped_unneeded': 0,
        'stored': 0,
    }

    with open(gaf_file, 'r') as f:
        for line in f:
            stat['total'] += 1
            tokens = line.rstrip('\n').split('\t')

            if len(tokens) < 12 or tokens[4] == '*':
                stat['no_align'] += 1
                continue

            # 原实现在 parse_gaf_line 里对 tokens[1..3,6..8,11] 做 int()、
            # 并要求 path 的首个 token 存在于 GFA；任一失败 → invalid。
            # 这里用等价但更轻的校验复现同一计数口径。
            try:
                query_length = int(tokens[1])
                int(tokens[2])
                int(tokens[3])
                int(tokens[6])
                path_start = int(tokens[7])
                int(tokens[8])
                mapping_quality = int(tokens[11])
            except (ValueError, IndexError):
                stat['invalid'] += 1
                continue

            first_id = _first_path_token_id(tokens[5])
            if first_id is None or first_id not in gfa_node:
                stat['invalid'] += 1
                continue

            if mapping_quality < min_mapq:
                stat['low_mapq'] += 1
                continue

            # query name: 原实现对含 '@' 的 query name 取 '@' 前部分
            qname = tokens[0].split('@', 1)[0]

            if needed_reads is not None and qname not in needed_reads:
                stat['skipped_unneeded'] += 1
                continue

            # cg:Z: 标签（hifi 规则 4 / ont B.2 需要）
            cigar_text = ''
            for tok in tokens:
                if 'cg:Z:' in tok:
                    cigar_text = tok[5:]

            rec_idx = store.add(tokens[5], cigar_text, path_start, query_length)
            bucket = read_paths.get(qname)
            if bucket is None:
                read_paths[qname] = [rec_idx]
            else:
                bucket.append(rec_idx)
            stat['stored'] += 1

    stat['dup_read'] = sum(len(v) - 1 for v in read_paths.values())

    return read_paths, stat


# --- 阶段 3: 扫 VCF 一遍，提取每个 variant 的 call 区间 + RNAMES ---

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
        # ont 模式: END 缺失/异常时按 svlen 推算，否则沿用 END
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
        - 默认 2（与 sv_signature_fasta_direct.py 的提取集合对齐）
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
        # 正常情况下这是「超出过滤范围」的预期行为，不是异常 —— 降到 DEBUG。
        _dbg("    跳过 SUPPORT>%d 的 variant: %d 条（不在过滤范围，原样保留）",
             max_support, skipped_high_support)
    if skipped_no_support:
        # 格式异常，保留 WARNING
        logger.warning("    跳过无 SUPPORT 字段的 variant: %d 条（格式异常）", skipped_no_support)
    return dict(var_entries)


# --- 阶段 4: 对每个 var_id 跑子路径判据（纯函数，主进程/worker 复用） ---

def _judge_read_for_entry(entry: dict, gaf_list: List[Any],
                          locator: SubPathLocator, judge,
                          padding_bp: int) -> Optional[dict]:
    """对单条 entry + 单条 read 的多条 GAF 记录按序遍历，取首个明确 verdict。

    read 在 GAF 里可能有 N 条比对记录（primary + supplementary 等）。
    按 GAF 文件原始顺序（gaf_list 内顺序）逐条调用 locator + judge：
      - 若判据 = TP 或 FP（非 UNKNOWN），立即返回该结果
      - 若判据 = UNKNOWN，继续下一条
      - 所有记录都 UNKNOWN 才返回 None

    gaf_list 元素可以是 GafLite（旧表示）或 GafView（新表示）——
    两者对判据层暴露相同的 .path/.path_start/.cigar/.query_length 属性。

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
                  read_paths: Dict[str, List[Any]],
                  locator: SubPathLocator,
                  judge,
                  padding_bp: int = 0,
                  store: Optional[GafStore] = None) -> dict:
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
            gaf_list = read_paths[rname]
            if store is not None:
                views = [GafView(store, idx) for idx in gaf_list]
            else:
                views = gaf_list
            rr = _judge_read_for_entry(
                entry, views, locator, judge, padding_bp
            )
            if rr is not None:
                read_results.append(rr)

    verdict_info = aggregate_verdict(read_results)
    return verdict_info


# --- 多进程 worker（fork 后通过 initializer 注入共享引用） ---

_W_LOCATOR: Optional[SubPathLocator] = None
_W_JUDGE: Optional[object] = None
_W_PADDING_BP: int = 0
_W_STORE: Optional[GafStore] = None
_W_READ_PATHS: Optional[Dict[str, List[int]]] = None


def _worker_init(locator: SubPathLocator, judge, padding_bp: int,
                 store: Optional[GafStore] = None,
                 read_paths: Optional[Dict[str, List[int]]] = None):
    """Pool initializer: 把主进程构造好的 locator/judge/store 绑定到 worker 全局。

    judge 可能是 SubPathJudge（hifi）或 SubPathJudgeLegacy（ont），
    均可 pickle? 否——两者都持有 gfa_node dict（CoW 共享），但
    multiprocessing fork 模式下 initializer 的参数通过继承传递，
    无需 pickle（fork 后直接绑定引用）。Linux 下安全。

    2026-11-18 性能优化: 追加注入 store / read_paths。
      这两个是**只读大数据**（GAF 全部记录），fork 后各 worker 共享
      同一份物理内存。store 用 fork_local_view() 造「共享 blob/meta +
      私有解码缓存」的副本，保证缓存写入不会把共享页私有化。

      改造前 task 里直接携带 GafLite 数据 → 每个 worker 经 pickle
      拿到**私有副本**（32 进程 = 32 份数据常驻），且主进程的
      feeder 线程还会额外堆一份 pickle 中间态 → 内存爆炸。
      改造后 task 只携带 (var_id, [(entry, [记录号...])])，
      记录号是几个 int，数据留在共享内存里。
    """
    global _W_LOCATOR, _W_JUDGE, _W_PADDING_BP, _W_STORE, _W_READ_PATHS
    _W_LOCATOR = locator
    _W_JUDGE = judge
    _W_PADDING_BP = padding_bp
    _W_STORE = store.fork_local_view() if store is not None else None
    _W_READ_PATHS = read_paths


def _judge_one_task(task: Tuple[str, List[Tuple[dict, List[List[int]]]]]) -> Tuple[str, dict]:
    """worker 函数：对单个 var_id 跑判据。

    task = (var_id, pairs)
      pairs: [(entry, [record_idx, ...]), ...]
    返回 (var_id, verdict_info)。
    """
    var_id, pairs = task
    read_results: List[dict] = []

    store = _W_STORE
    for entry, matched_lists in pairs:
        for gaf_list in matched_lists:
            if store is not None:
                views = [GafView(store, idx) for idx in gaf_list]
            else:
                views = gaf_list
            rr = _judge_read_for_entry(
                entry, views, _W_LOCATOR, _W_JUDGE, _W_PADDING_BP
            )
            if rr is not None:
                read_results.append(rr)

    return var_id, aggregate_verdict(read_results)


def _build_task(var_id: str, entries: List[dict],
                read_paths: Dict[str, List[Any]]) -> Optional[Tuple[str, List[Tuple[dict, List[List[Any]]]]]]:
    """把一个 var_id 的 entries + 关联 reads 打包成自包含 task。

    若整个 var_id 无可用 read，返回 None（主进程兜底判 UNKNOWN）。

    2026-11-18 性能优化: read_paths 的值改为**记录号列表**（int），
    不再把 GAF 数据本体塞进 task。
    """
    pairs: List[Tuple[dict, List[List[Any]]]] = []
    for entry in entries:
        candidates = entry.get('rnames') or []
        matched = [read_paths[r] for r in candidates if r and r in read_paths]
        if not matched:
            continue
        pairs.append((entry, matched))

    if not pairs:
        return None
    return (var_id, pairs)


# --- 阶段 5: 输出过滤 VCF ---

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
            # 进度行降到 DEBUG（写入阶段通常很快，每万条打一次会打断主线阅读）。
            _dbg("Processed %d, kept %d, removed %d",
                 stat['total'], stat['kept'], stat['removed'])

    reader.close()
    writer.close()

    if compress:
        try:
            _dbg("Building index: %s.tbi", output_vcf)
            subprocess.run(['tabix', '-p', 'vcf', output_vcf], check=True)
            _dbg("Index built: %s.tbi", output_vcf)
        except Exception as e:
            logger.warning("Failed to build index: %s", e)

    return stat


# --- signature reads 提取（联动 sv_signature_fasta_direct.py） ---

def _run_streaming(cmd: List[str], stdout=None,
                   stderr_prefix: str = '    | ',
                   stream: bool = True) -> Tuple[int, str]:
    """运行子进程，**实时**把 stderr 逐行透传到终端。

    为什么不直接用 subprocess.run(stderr=PIPE):
        run() 内部走 communicate()，而 communicate() 在子进程运行期间不返回，
        管道内容要等进程结束才交到调用方手上 —— 子进程跑几小时，终端就是
        几小时静默。改用 Popen + 后台线程逐行读取，输出立刻可见。

    参数:
        cmd: 子进程命令
        stdout: stdout 处理方式（默认丢 DEVNULL）
        stderr_prefix: 每行 stderr 的前缀，便于与主脚本日志区分
        stream: True=实时打印到终端；False=只收集不打印（由调用方降级到
            DEBUG 输出）。**注意**: 即使 stream=False 也必须持续 drain 管道,
            否则子进程 stderr 写满 64KB 管道缓冲后会阻塞 → 死锁。

    返回:
        (returncode, stderr 全部内容)
    """
    proc = subprocess.Popen(
        cmd,
        stdout=stdout if stdout is not None else subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,          # 行缓冲
        errors='replace',  # 子进程输出非 UTF-8 时不炸
    )

    collected: List[str] = []

    def _pump():
        assert proc.stderr is not None
        for line in proc.stderr:
            collected.append(line)
            if stream:
                sys.stderr.write(f"{stderr_prefix}{line}")
                sys.stderr.flush()

    t = threading.Thread(target=_pump, daemon=True)
    t.start()
    proc.wait()
    t.join(timeout=5)   # 等待管道读完（正常情况下已读完）
    try:
        if proc.stderr is not None:
            proc.stderr.close()
    except OSError:
        pass

    return proc.returncode, ''.join(collected)


def run_signature_extraction(input_vcf: str, bam_file: str, fa_out: str,
                             sig_script: str, seq_platform: str,
                             threads: int = 4) -> str:
    """调用 sv_signature_fasta_direct.py 从 VCF + BAM 提取 signature reads。

    子进程命令（等价于用户手工分步跑）:
        python sv_signature_fasta_direct.py \
            -i <input_vcf> -b <bam> -o <fa_out> \
            --seq-platform <platform> -t <threads>

    提取支持度集合由 --seq-platform 决定（SUPPORT_ALLOWED）:
        hifi → {1, 2} / ont → {1, 2, 3}
    与本脚本的 max_support 平台默认（hifi→2 / ont→3）自动对齐。

    返回: 提取到的 signature reads 条数；子进程非零退出时抛 RuntimeError
    （含 stderr 摘要）。
    """
    if not os.path.isfile(sig_script):
        raise FileNotFoundError(f"signature 提取脚本不存在: {sig_script}")

    # 按扩展名分派执行方式：.py → 当前解释器；.sh/.可执行 → 直接调用
    if sig_script.endswith('.py'):
        cmd = [sys.executable, sig_script]
    else:
        cmd = [sig_script]
    cmd += [
        '--input-vcf', input_vcf,
        '--bam', bam_file,
        '--output', fa_out,
        '--seq-platform', seq_platform,
        '--threads', str(threads),
    ]
    _dbg("[signature] %s", ' '.join(cmd))
    t0 = time.perf_counter()
    # signature 子脚本有 50+ 行内部实现日志（步骤1/2/3/4、support 分布、
    # reads 分布、去重统计…），对用户是噪音，降级到 DEBUG。
    # ⚠️ 管道仍必须持续 drain，否则子进程写满 64KB 管道缓冲会死锁。
    returncode, stderr_text = _run_streaming(
        cmd, stdout=subprocess.DEVNULL, stderr_prefix='    [signature] ',
        stream=False,
    )
    elapsed = time.perf_counter() - t0

    if returncode != 0:
        stderr_tail = (stderr_text or '').strip()[-2000:]
        raise RuntimeError(
            f"signature 提取退出码 {returncode}\n{stderr_tail}"
        )
    if not os.path.isfile(fa_out) or os.path.getsize(fa_out) == 0:
        raise RuntimeError(
            f"signature 提取正常退出但未产出 FASTA: {fa_out} "
            f"(stderr: {(stderr_text or '').strip()[-500:]})"
        )

    n_records = sum(1 for line in open(fa_out, 'r') if line.startswith('>'))
    _dbg("[signature] 完成: %s (%d 条 reads, %.1fs)",
         fa_out, n_records, elapsed)
    return n_records


# --- minigraph 比对 ---

def run_minigraph(fa_file: str, gfa_file: str, gaf_out: str,
                  minigraph_bin: str = 'minigraph',
                  threads: int = 8) -> str:
    """调用 minigraph 把 signature reads 比到 HPRC rGFA，产出 GAF。

    命令形式（用户长期使用的调用，2026-11-16 确认）:
        minigraph -x lr -c --vc -t <threads> -o <gaf_out> <gfa> <fa>

    返回 gaf_out 路径；minigraph 非零退出时抛 RuntimeError（含 stderr 摘要）。
    """
    if not os.path.isfile(fa_file):
        raise FileNotFoundError(f"signature reads FASTA 不存在: {fa_file}")

    cmd = [
        minigraph_bin,
        '-x', MINIGRAPH_DEFAULT_PRESET,
        *MINIGRAPH_DEFAULT_OPTS,
        '-t', str(threads),
        '-o', gaf_out,
        gfa_file,
        fa_file,
    ]
    _dbg("[minigraph] %s", ' '.join(cmd))
    t0 = time.perf_counter()
    # 实时透传 stderr 到终端。
    # ⚠️ 不要用 subprocess.run(stderr=PIPE)：run() 内部的 communicate() 要等
    # 子进程结束才把管道内容交给调用方，minigraph 运行期间的进度日志会
    # 完全看不到。这里用 Popen + 后台线程逐行读取并实时打印，同时保留
    # 全部内容用于失败时的摘要。stdout 仍丢 DEVNULL（minigraph 的 -c
    # 统计走 stdout）。进度行保留实时透传，命令行回显降级到 DEBUG。
    returncode, stderr_text = _run_streaming(
        cmd, stdout=subprocess.DEVNULL, stderr_prefix='    [minigraph] ',
    )
    elapsed = time.perf_counter() - t0

    if returncode != 0:
        stderr_tail = (stderr_text or '').strip()[-2000:]
        raise RuntimeError(
            f"minigraph 退出码 {returncode}\n{stderr_tail}"
        )
    if not os.path.isfile(gaf_out) or os.path.getsize(gaf_out) == 0:
        raise RuntimeError(
            f"minigraph 正常退出但未产出 GAF: {gaf_out} "
            f"(stderr: {(stderr_text or '').strip()[-500:]})"
        )

    n_lines = sum(1 for _ in open(gaf_out, 'r'))
    _dbg("[minigraph] 完成: %s (%d 行 GAF, %.1fs)",
         gaf_out, n_lines, elapsed)
    return gaf_out


# --- 主流程 ---

def parse_args():
    parser = argparse.ArgumentParser(
        description="Pangenome consistency filtering: candidate VCF + BAM + "
                    "pangenome graph -> filtered VCF")
    parser.add_argument(
        "--input-vcf", "-i", required=True,
        help="Candidate VCF to filter (LoPanSV output)"
    )
    parser.add_argument(
        "--gfa", required=True,
        help="HPRC pangenome graph (rGFA)"
    )
    parser.add_argument(
        "--bam", required=True,
        help="BAM file the candidate VCF was called from"
    )
    parser.add_argument(
        "--output-vcf", "-o", required=True,
        help="Filtered VCF output (.vcf or .vcf.gz). The intermediate "
             "signature FASTA and GAF are written next to it as "
             "<base>.sig.fa and <base>.gaf"
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=8,
        help="Thread count, used both for the minigraph alignment and for "
             "the parallel consistency judgement (default: 8)"
    )
    parser.add_argument(
        "--seq-platform", choices=['hifi', 'ont'], default='hifi',
        help="Sequencing platform of the input data. It selects the "
             "consistency criteria (hifi: 6-rule body geometry / ont: "
             "legacy A-B rules) together with the platform defaults for "
             "padding (0 / 200) and max-support (2 / 3). (default: hifi)"
    )
    return parser.parse_args()


def run_judge_phase(var_entries: Dict[str, List[dict]],
                    read_paths: Dict[str, List[Any]],
                    locator: SubPathLocator, judge,
                    padding_bp: int, processes: int,
                    store: Optional[GafStore] = None) -> Dict[str, dict]:
    """第 4 阶段：逐 var_id 跑判据，单/多进程自动选择。

    返回 {var_id: verdict_info}。
    """
    var_id_to_verdict: Dict[str, dict] = {}
    n_with_rnames = 0
    n_without_rnames = 0

    if processes <= 1:
        _dbg("    单进程模式（processes=1）")
        for vid, entries in var_entries.items():
            var_id_to_verdict[vid] = judge_variant(
                vid, entries, read_paths, locator, judge,
                padding_bp=padding_bp, store=store,
            )
            if any(e.get('rnames') for e in entries):
                n_with_rnames += 1
            else:
                n_without_rnames += 1
    else:
        import multiprocessing as mp

        tasks: List[Tuple[str, List[Tuple[dict, List[List[Any]]]]]] = []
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
        _dbg("    多进程模式: %d 进程, %d 个可并行 task, chunksize=%d",
             processes, n_tasks, chunksize)
        if skipped_no_read:
            _dbg("    %d 个 var_id 无可用 read → 直接 UNKNOWN", len(skipped_no_read))

        ctx = mp.get_context('fork')  # Linux 下 CoW 共享 gfa_node + GAF 数据
        done = 0
        with ctx.Pool(
            processes=processes,
            initializer=_worker_init,
            initargs=(locator, judge, padding_bp, store, read_paths),
        ) as pool:
            for vid, v_info in pool.imap_unordered(_judge_one_task, tasks, chunksize=chunksize):
                var_id_to_verdict[vid] = v_info
                done += 1
                if done % 20000 == 0:
                    _dbg("    判据进度 %d / %d", done, n_tasks)

    return var_id_to_verdict, n_with_rnames, n_without_rnames


def _stage_banner(step: int, total: int, title: str, elapsed: float = None) -> None:
    """打印阶段标题行（形如 `[1/5] Extract signature reads ..... 27.9s`）。

    2026-11-19: 精简输出改造。原来的做法是每个阶段打多行 INFO
    （标题行 + 若干缩进明细行 + 单独的耗时行），信息密度低、噪音大。
    改为「一行标题 + 一行结果」，细节统计降级到 DEBUG。

    同一阶段的开始行与结束行点线长度保持一致（按标题+编号的固定宽度算），
    这样终端里纵向看是齐的。
    """
    prefix = f"[{step}/{total}] {title} "
    # 结束行要额外容纳 " 123.4s"，点线相应缩短，保证两行总宽一致
    width = 58 - len(prefix)
    if elapsed is None:
        logger.info("%s%s", prefix, '.' * max(4, width))
    else:
        tail = f" {elapsed:.1f}s"
        logger.info("%s%s%s", prefix, '.' * max(4, width - len(tail)), tail)


def _dbg(msg: str, *args) -> None:
    """诊断细节的统一出口 —— 默认不显示（DEBUG 级别），需要时用日志级别打开。"""
    logger.debug(msg, *args)


def run_filter(input_vcf: str, output_vcf: str, gfa: str, bam: str,
               threads: int = 8, seq_platform: str = 'hifi',
               announce: bool = True,
               min_mapq: int = 1, big_indel_threshold: int = 45,
               sig_script: Optional[str] = None,
               minigraph_bin: str = 'minigraph') -> dict:
    """执行完整的泛基因组一致性过滤流程。

    流程（7 个阶段）:
        signature reads 提取 → minigraph 图比对 → 加载图 → 收集候选变异
        → 扫 GAF → 判据 → 输出过滤后 VCF

    这个函数是后端过滤模块对外的编程接口 —— `lopg filter` 与 `lopg`（完整
    流程）都通过它调用后端，因此**不需要**再起一个 Python 解释器，判据
    模块也只需在同一个进程里加载一次。

    本脚本同时保留独立可执行的能力（`python sv_pangenome_filter.py ...`），
    两种方式走的是同一份代码，输出逐行一致。

    参数:
        input_vcf:  待过滤的候选 VCF（前端检测模块的输出）
        output_vcf: 过滤后的 VCF
        gfa:         泛基因组图（rGFA）
        bam:         候选 VCF 对应的 BAM（signature 提取要回查 read 序列）
        threads:     minigraph 比对线程数 **兼** 判据多进程数
        seq_platform: 'hifi'（6 条规则 body 几何）/ 'ont'（老版 A/B 规则）
        announce:    是否打印抬头横幅（完整流程里由上层统一打印时可关掉）
        min_mapq / big_indel_threshold: 固定调优值，一般不需要改
        sig_script:  signature 提取脚本路径（默认取同目录下的同名文件）
        minigraph_bin: minigraph 可执行文件（默认从 PATH 查找）

    返回: 过滤统计 dict（total / kept / removed / tp / fp / unknown / no_gaf）
    """
    t_total = time.perf_counter()

    # ===== 平台解析 =====
    is_hifi = (seq_platform == 'hifi')
    padding_bp = PLATFORM_DEFAULT_PADDING[seq_platform]
    max_support = PLATFORM_DEFAULT_MAX_SUPPORT[seq_platform]
    # call 区间解析: hifi=body 几何 / ont=END 沿用
    body_geometry = is_hifi

    # ===== 固定参数 =====
    # 这些原本是对外参数，现已固定为调优值。
    # 若日后确实需要变动，再按需重新暴露。
    processes = threads          # 原 -p；与 -t 共用一个线程数
    if sig_script is None:
        sig_script = os.path.join(       # 原 --sig-script
            os.path.dirname(os.path.abspath(__file__)),
            'sv_signature_fasta_direct.py'
        )

    # ===== 中间产物路径（由输出 VCF 推导）=====
    # 保留中间产物：<output-vcf 基名>.sig.fa 与 <output-vcf 基名>.gaf
    base = output_vcf
    for suffix in ('.vcf.gz', '.vcf'):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
            break
    fa_path = base + '.sig.fa'
    gaf_path = base + '.gaf'

    if os.environ.get('MEM_PROBE') == '1':
        global _tracemalloc_started
        tracemalloc.start(25)
        _tracemalloc_started = True
        logger.info("[MEM-PROBE] tracemalloc 已启用（25 帧栈深度）")

    if announce:
        logger.info("=" * 60)
        logger.info("LoPanSV Pangenome Consistency Filter (%s)",
                    seq_platform.upper())
        logger.info("=" * 60)
        logger.info("Input   VCF   %s", input_vcf)
        logger.info("        BAM   %s", bam)
        logger.info("        Graph %s", gfa)
        logger.info("Output  VCF   %s", output_vcf)
        logger.info("        FASTA %s", fa_path)
        logger.info("        GAF   %s", gaf_path)
        logger.info(
            "Judge   %s | padding=%d | max_support=%d | threads=%d",
            'SubPathJudge (hifi 6-rule)' if is_hifi
            else 'SubPathJudgeLegacy (ont A/B)',
            padding_bp, max_support, threads,
        )
        logger.info("-" * 60)

    # ========== 阶段计数（用于 [n/m] 阶段编号）==========
    # --bam 流程固定 7 个阶段。
    n_stages = 7
    step = 0

    # ========== [1] signature 提取 ==========
    step += 1
    t0 = time.perf_counter()
    _stage_banner(step, n_stages, "Extract signature reads")
    n_reads = run_signature_extraction(
        input_vcf=input_vcf,
        bam_file=bam,
        fa_out=fa_path,
        sig_script=sig_script,
        seq_platform=seq_platform,
        threads=threads,
    )
    _stage_banner(step, n_stages, "Extract signature reads",
                  time.perf_counter() - t0)
    logger.info("      %d reads -> %s", n_reads, os.path.basename(fa_path))

    # ========== [2] minigraph 比对 ==========
    step += 1
    t0 = time.perf_counter()
    _stage_banner(step, n_stages, "Map signature reads to pangenome graph")
    run_minigraph(
        fa_file=fa_path,
        gfa_file=gfa,
        gaf_out=gaf_path,
        minigraph_bin=minigraph_bin,
        threads=threads,
    )
    _stage_banner(step, n_stages, "Map signature reads to pangenome graph",
                  time.perf_counter() - t0)
    logger.info("      %d alignments -> %s",
                sum(1 for _ in open(gaf_path, 'r')), os.path.basename(gaf_path))

    # ========== [3] 加载 GFA ==========
    step += 1
    t0 = time.perf_counter()
    gfa_node, gfa_edges = read_gfa_with_edges(gfa)
    locator = SubPathLocator(gfa_node, gfa_edges=gfa_edges)
    # 按平台选择判据器（hifi→6 条规则 / ont→A/B）
    judge_cls = SubPathJudge if is_hifi else SubPathJudgeLegacy
    judge = judge_cls(
        gfa_node,
        big_indel_threshold=big_indel_threshold,
        sub_path_locator=locator,
    )
    _stage_banner(step, n_stages, "Load pangenome graph",
                  time.perf_counter() - t0)
    logger.info("      %d nodes | %d edges", len(gfa_node), len(gfa_edges))
    _memory_snapshot("阶段1后(slim)")

    # ========== [4] 扫 VCF 收集 variant 条目（先于 GAF 扫描）==========
    # 先扫 VCF 拿到 RNAMES，再扫 GAF 时只保留被 RNAMES 引用的 read ——
    # 不被引用的 read 在判据阶段本来就用不到，丢弃对判定结果**零影响**，
    # 但能省下大量内存与解析时间。
    step += 1
    t0 = time.perf_counter()
    var_entries = collect_var_entries(input_vcf, max_support=max_support,
                                      body_geometry=body_geometry)
    needed_reads = set()
    for _entries in var_entries.values():
        for _e in _entries:
            needed_reads.update(_e.get('rnames') or [])
    _stage_banner(step, n_stages, "Collect candidate variants",
                  time.perf_counter() - t0)
    logger.info("      %d variants | %d reads referenced",
                len(var_entries), len(needed_reads))
    _memory_snapshot("阶段2后(+var_entries)")

    # ========== [5] 扫 GAF ==========
    step += 1
    t0 = time.perf_counter()
    gaf_store = GafStore()
    read_paths, gaf_stat = scan_gaf(
        gaf_path, gfa_node, store=gaf_store,
        needed_reads=needed_reads, min_mapq=min_mapq,
    )
    _stage_banner(step, n_stages, "Scan alignment records",
                  time.perf_counter() - t0)
    total_gaf_records = sum(len(v) for v in read_paths.values())
    logger.info("      %d reads | %d records", len(read_paths), total_gaf_records)
    _dbg("    GAF 统计: 总行数=%d 无对齐=%d 低MAPQ=%d 无效=%d 重复read=%d 未被引用跳过=%d",
         gaf_stat['total'], gaf_stat['no_align'], gaf_stat['low_mapq'],
         gaf_stat['invalid'], gaf_stat['dup_read'], gaf_stat['skipped_unneeded'])
    st = gaf_store.stats()
    _dbg("    GAF 存储: %d 条记录, blob=%.1f MB, path token=%d",
         st['records'], st['blob_bytes'] / 1024 / 1024, st['tokens'])
    _memory_snapshot("阶段3后(+var_entries+gaf_store)")

    # ========== [6] 逐 var_id 跑子路径判据 ==========
    step += 1
    t0 = time.perf_counter()
    var_id_to_verdict, n_with_rnames, n_without_rnames = run_judge_phase(
        var_entries, read_paths, locator, judge,
        padding_bp=padding_bp, processes=processes, store=gaf_store,
    )

    n_tp = sum(1 for v in var_id_to_verdict.values() if v['final_verdict'] == 'TP')
    n_fp = sum(1 for v in var_id_to_verdict.values() if v['final_verdict'] == 'FP')
    n_unk = sum(1 for v in var_id_to_verdict.values() if v['final_verdict'] == 'UNKNOWN')
    _stage_banner(step, n_stages, "Consistency judgement",
                  time.perf_counter() - t0)
    logger.info("      TP %d | FP %d | UNKNOWN %d", n_tp, n_fp, n_unk)
    _dbg("    含 RNAMES=%d, 无 RNAMES=%d", n_with_rnames, n_without_rnames)
    _memory_snapshot("阶段4后(+var_id_to_verdict)")

    # ========== [7] 输出过滤 VCF ==========
    step += 1
    t0 = time.perf_counter()
    stat = filter_vcf(input_vcf, output_vcf, var_id_to_verdict)
    _stage_banner(step, n_stages, "Write filtered VCF",
                  time.perf_counter() - t0)

    # ========== 结果摘要 ==========
    total = max(1, stat['total'])
    logger.info("=" * 60)
    logger.info("Filtering result")
    logger.info("  Total    %d", stat['total'])
    logger.info("  Kept     %d (%.1f%%)  [TP %d / UNKNOWN %d / NO_GAF %d]",
                stat['kept'], stat['kept'] / total * 100,
                stat['tp'], stat['unknown'], stat['no_gaf'])
    logger.info("  Removed  %d (%.1f%%)  [FP %d]",
                stat['removed'], stat['removed'] / total * 100, stat['fp'])
    logger.info("  Output   %s", output_vcf)
    logger.info("  Elapsed  %.1fs", time.perf_counter() - t_total)
    logger.info("=" * 60)

    return stat


def main():
    """独立执行后端过滤（`python sv_pangenome_filter.py ...`）。

    与 `lopg filter` 走的是同一个 run_filter()，输出逐行一致。
    """
    args = parse_args()
    run_filter(
        input_vcf=args.input_vcf,
        output_vcf=args.output_vcf,
        gfa=args.gfa,
        bam=args.bam,
        threads=args.threads,
        seq_platform=args.seq_platform,
    )


if __name__ == "__main__":
    main()
