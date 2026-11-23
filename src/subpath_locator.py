#!/usr/bin/env python3
"""
subpath_locator.py - GAF 路径中 SV 区间子路径定位模块

功能：
  给定一条 read 的 GAF 路径（含 ref 节点和 pan 节点），在路径中定位能完整覆盖
  SV call 的子路径。支持 pan 节点 chm13 投影（SVPG 公式）、空洞检测、
  向外扩张、向外扩展（用 GFA 参考节点 + 邻接边补充）等策略。

双平台说明:
  locator 本身平台无关，HiFi/ONT 差异全部由调用方传参实现：
    - HiFi（--seq-platform hifi）: padding_bp 默认 0（judge 端 body 几何）
    - ONT  (--seq-platform ont） : padding_bp 默认 200（漂移捕获）
  CLI 端（sv_pangenome_filter.py --padding-bp）显式传参优先于平台默认。

核心类：
  PathToken - 单个 path token 的 chm13 投影表示
  SubPathLocator - 子路径定位器

使用示例：
  from subpath_locator import SubPathLocator

  locator = SubPathLocator(gfa_node, gfa_edges=gfa_edges)  # gfa_edges 可选
  start_idx, end_idx, debug_info = locator.locate_sub_path(
      node_list=['>s27', '>s24000', '>s29'],
      call_start=27100,
      call_end=27300,
      padding_bp=0  # body 几何由 judge 端负责，locator 不再扩增
  )
  # 返回子路径在 node_list 中的 [start_idx, end_idx]（含）

定位策略：
  1. padding_bp 参数：call 区间先向左右各扩 N bp 再进入定位流程，
     目的是捕获被 minigraph 漂移到 call 区间外的 pan 节点。
  2. 端点落在 pan 空洞中时，定位方向从"向内收敛"改为"向外扩张"——
     向 start 端点的左 / end 端点的右方向找下一个 ref 节点，
     且该 ref 节点必须满足覆盖扩增 call 边界。
  3. 当 path 端点（最左/最右 token）全是 pan 节点时，
     通过 GFA edges 反查邻接 ref 节点作为子路径边界（兜底）。

作者: LoPanSV Project
"""

import sys
import bisect
from dataclasses import dataclass
from typing import List, Tuple, Optional, Dict, Any, Set

# PathToken 用 slots 打包（省掉每个实例的 __dict__，约 100 字节/token）。
# slots 需要 Python 3.10+；低版本自动退回普通 dataclass。
_DATACLASS_SLOTS = {'slots': True} if sys.version_info >= (3, 10) else {}

# Slim 节点字段位置常量（与 sv_pangenome_filter.read_gfa_slim 保持一致）
# 节点结构: nid -> (offset, len, sr) —— 三元 tuple
GFA_OFFSET = 0
GFA_LEN = 1
GFA_SR = 2


def _node_offset(node) -> int:
    """取 slim 节点的 offset（SO:i:）

    支持两种节点结构（2026-07-21 内存优化后兼容老代码 / 单测 MockNode）：
      1. 3-tuple (offset, len, sr) —— 生产路径（read_gfa_slim 输出）
      2. 带 .offset 属性的对象 —— 单测 MockNode / SVPG 完整节点
    """
    if isinstance(node, tuple):
        return node[GFA_OFFSET]
    return getattr(node, 'offset', 0) or 0


def _node_len(node) -> int:
    """取 slim 节点的 len（LN:i:）

    兼容 3-tuple 和带 .len 属性的对象。
    """
    if isinstance(node, tuple):
        return node[GFA_LEN]
    return getattr(node, 'len', 0) or 0


def _node_sr(node) -> int:
    """取 slim 节点的 sr（SR:i:，0=ref, >0=pan）

    兼容 3-tuple 和带 .sr 属性的对象。
    """
    if isinstance(node, tuple):
        return node[GFA_SR]
    return getattr(node, 'sr', 0) or 0


@dataclass(**_DATACLASS_SLOTS)
class PathToken:
    """单个 path token 的 chm13 投影表示"""
    idx: int                      # 在原始 node_list 中的索引
    nid: str                      # 节点 ID（不含方向符号）
    strand: str                   # '+' 或 '-'
    token_str: str                # 原始 token 字符串，如 '>s27' 或 '<s28'
    chm13_start: int              # chm13 起点（含）
    chm13_end: int                # chm13 终点（含）
    sr_tag: int                   # SR:i: 值（0=ref, >0=pan）
    ln: int                       # 节点长度（LN:i:）


class SubPathLocator:
    """
    GAF 路径子路径定位器

    在一条 read 的完整 path 中，定位能覆盖 SV call 区间的子路径。
    支持以下策略：
      1. 严格覆盖：call 端点落在 ref 节点内部
      2. 向外扩张：call 端点落在 pan 节点造成的空洞中，
         向外（远离 call）方向找下一个 ref 节点，且必须覆盖扩增 call 边界
      3. 向外扩展：call 端点完全在 path 跨度外，在 GFA 全局补充 ref 节点
      4. GFA edges 兜底：当 path 端点全是 pan 节点时，
         通过 GFA edges 反查邻接 ref 节点
    """

    def __init__(self, gfa_node: Dict[str, Any],
                 all_ref_nodes: Optional[List] = None,
                 gfa_edges: Optional[Set[Tuple[str, str, str, str]]] = None,
                 projection_cache_size: int = 256):
        """
        初始化定位器

        参数:
          gfa_node: 从 GFA 解析的节点字典，key=节点名（如 's27'），value=节点对象
                    节点对象需包含属性: offset (SO:i:), len (LN:i:), sr (SR:i:)
          all_ref_nodes: GFA 中所有 ref 节点的排序列表（用于向外扩展）
                          格式: [(nid, chm13_start, chm13_end), ...]
          gfa_edges: GFA 有向边集合，用于 path 端点都是 pan 时的兜底
                     格式: {(src_nid, src_orient, dst_nid, dst_orient), ...}
                     例如 {('s27', '+', 's24000', '+'), ...}
                     不传时降级为不反查（端点全 pan 时子路径边界保持原 path 边界）
          projection_cache_size: path 投影结果的 LRU 缓存条数（0 = 关闭）。
                     同一条 read 常被多个 variant 命中（signature read 的
                     设计就是一条 read 支持多个 variant），缓存可让投影只算一次。
                     有界以免缓存本身成为内存负担。
        """
        self.gfa_node = gfa_node
        self.all_ref_nodes = all_ref_nodes or self._build_all_ref_nodes()
        self.gfa_edges = gfa_edges
        # 投影缓存: path token 列表（tuple，key）→ 投影结果（tuple of PathToken）
        # 用 tuple 做 key 避免持有可变 list；缓存条目数有界。
        self._proj_cache: Dict[Any, Tuple[PathToken, ...]] = {}
        self._proj_cache_max = projection_cache_size
        # ref 节点的 chm13 起点数组（供 bisect 用），与 all_ref_nodes 同序
        self._ref_starts = [r[1] for r in self.all_ref_nodes]

    def _build_all_ref_nodes(self) -> List[Tuple[str, int, int]]:
        """从 gfa_node 构建所有 ref 节点列表"""
        ref_nodes = []
        for nid, node in self.gfa_node.items():
            if _node_sr(node) == 0:
                start = _node_offset(node)
                end = _node_offset(node) + _node_len(node)
                ref_nodes.append((nid, start, end))
        # 按 chm13 起点排序
        ref_nodes.sort(key=lambda x: x[1])
        return ref_nodes

    def project_path_to_chm13(self, node_list: List[str]) -> List[PathToken]:
        """
        将 path tokens 投影到 chm13 区间（O(N) 单趟实现 + LRU 缓存）

        规则（与 SVPG 公式完全等价）:
          - ref 节点 (SR=0): chm13 = [offset, offset+LN]
          - pan 节点 (SR>0): pan_node.chm13_offset = next_ref_node.offset
                            - (Σ pan_len 从自身到该 ref，含自身)

        实现说明（2026-07-20 性能优化）:
          原实现 _pan_node_offset 对每个 pan 节点都从自身向后线性扫描找首个 ref，
          整体 O(N²)。现改为**从右向左单趟扫描**，维护两个状态量:
            - next_ref_offset: 当前 token 右侧第一个 ref 的 offset（未遇到 ref 时为 None）
            - cumulative_pan_len: 当前 token 右侧、到 next_ref 之间的所有 pan 长度之和
          遇到 ref 时重置累计；遇到 pan 时用公式算 offset 再累加自身长度。
          语义与旧版逐位一致（见 11 个单元测试）。

        缓存说明（2026-11-18 性能优化）:
          同一条 read 常被多个 variant 命中（signature read 的一条 read
          支持多个 variant 是设计常态），而投影是 O(len(path)) 的重活。
          这里对「path token 列表 → 投影结果」做有界 LRU 缓存，
          命中时直接返回，输出与不缓存时逐字节一致。
          缓存 key 用 tuple(node_list)（内容相等即可命中），
          缓存值用 tuple(PathToken)（不可变，避免调用方误改）。

        参数:
          node_list: GAF path 节点列表，如 ['>s27', '>s24000', '>s29']

        返回:
          List[PathToken]: 每个 token 的投影结果（顺序与 node_list 一致）
        """
        if self._proj_cache_max <= 0:
            return list(self._project_uncached(node_list))

        key = tuple(node_list)
        cached = self._proj_cache.get(key)
        if cached is not None:
            return list(cached)

        result = tuple(self._project_uncached(node_list))

        # 有界缓存: 超限时整体清空（简单策略，避免维护 LRU 链表的开销）
        if len(self._proj_cache) >= self._proj_cache_max:
            self._proj_cache.clear()
        self._proj_cache[key] = result
        return list(result)

    def _project_uncached(self, node_list: List[str]) -> List[PathToken]:
        """实际的投影计算（无缓存路径）"""
        # 预取节点信息（跳过不在 gfa_node 的 token，但保留原索引）
        raw = []  # [(orig_idx, tok, nid, node, sr, ln)]
        for i, tok in enumerate(node_list):
            nid = tok[1:]
            node = self.gfa_node.get(nid)
            if node is None:
                continue
            sr_tag = _node_sr(node)
            ln = _node_len(node)
            raw.append((i, tok, nid, node, sr_tag, ln))

        # 从右向左扫，算每个 token 的 chm13 区间
        # 注意：raw 仍是正序，这里先倒序填进 tmp 再反转
        tmp = [None] * len(raw)
        next_ref_offset = None      # 右侧首个 ref 的 offset（SVPG 公式锚点）
        cumulative_pan_len = 0      # 当前 token 与 next_ref 之间的 pan 累计长度（不含自身）

        for k in range(len(raw) - 1, -1, -1):
            orig_idx, tok, nid, node, sr_tag, ln = raw[k]
            if sr_tag == 0:
                # ref 节点：chm13 = [offset, offset+LN]，重置累计
                chm13_start = _node_offset(node)
                chm13_end = _node_offset(node) + ln
                next_ref_offset = _node_offset(node)
                cumulative_pan_len = 0
            else:
                # pan 节点：SVPG 公式 pan.offset = next_ref.offset - Σpan_len(含自身)
                if next_ref_offset is None:
                    # 右侧没有 ref（path 末端全 pan）→ 兜底 0
                    chm13_start = 0
                    chm13_end = 0
                else:
                    chm13_start = next_ref_offset - cumulative_pan_len - ln
                    # chm13_start==0 时 chm13_end 也强制为 0
                    chm13_end = (chm13_start + ln) if chm13_start else 0
                cumulative_pan_len += ln

            tmp[k] = PathToken(
                idx=orig_idx,
                nid=nid,
                strand='+' if tok[0] == '>' else '-',
                token_str=tok,
                chm13_start=chm13_start,
                chm13_end=chm13_end,
                sr_tag=sr_tag,
                ln=ln,
            )

        return tmp

    def compute_path_span(self, node_list: List[str]) -> Tuple[int, int]:
        """
        计算 path 在 chm13 上的跨度 [start, end)

        规则（2026-07-14 修复）：
          path 的首/尾 token 若是 pan 节点，其 chm13 投影可能是错的
          （_pan_node_offset 在 path 末端全是 pan 时找不到后续 ref 兜底，返回 0）。
          所以计算跨度时：
            - 起点 = 从 path 最左开始向右找的第一个 ref 节点的 chm13_start
            - 终点 = 从 path 最右开始向左找的第一个 ref 节点的 chm13_end
          即"首尾若为 pan，则向内（向 path 中央）搜索直到找到第一个 ref 节点"。

        参数:
          node_list: GAF path 节点列表

        返回:
          (path_start, path_end)：chm13 跨度。
          path 中完全没有 ref 节点时返回 (0, 0)。
        """
        tokens = self.project_path_to_chm13(node_list)
        ref_tokens = [t for t in tokens if t.sr_tag == 0]
        if not ref_tokens:
            return 0, 0
        return ref_tokens[0].chm13_start, ref_tokens[-1].chm13_end

    def locate_sub_path(self, node_list: List[str], call_start: int, call_end: int,
                        padding_bp: int = 0) -> Tuple[int, int, Dict]:
        """
        在 path 中定位覆盖 call 的子路径

        完整规则（2026-07-13 改造后）：
          0. 扩增：call 区间向左右各扩 padding_bp（默认 0；2026-09-24 重构后归零，
             body 几何由 judge 端用 entry['start']/entry['end'] 严格判定）
          A. 严格覆盖：端点落在 ref 节点内部 → 用该 ref 节点
          B. 向外扩张：端点落在 pan 空洞中 → 向远离 call 方向找 path 内下一个 ref 节点，
             且该 ref 必须满足覆盖扩增 call 边界
          C. 向外扩展：端点完全在 path 跨度外 → 在 GFA 全局补充 ref 节点
          D. GFA edges 兜底：path 端点全 pan → 从 gfa_edges 反查邻接 ref 节点
          E. 两端都找不到 → 整个 path

        参数:
          node_list: GAF path 节点列表
          call_start: SV call 起点（chm13 坐标，0-based）
          call_end: SV call 终点（chm13 坐标，不含）
          padding_bp: call 区间向左右各扩的 bp 数（默认 0；2026-09-24 重构后归零）

        返回:
          (start_idx, end_idx, debug_info)
          - start_idx, end_idx: 子路径在 node_list 中的索引（含）
          - debug_info: dict，记录定位过程详细信息
        """
        # Step 0: 扩增 call 区间
        padded_start = max(0, call_start - padding_bp)
        padded_end = call_end + padding_bp

        debug_info = {
            'call_start': call_start,
            'call_end': call_end,
            'padded_start': padded_start,
            'padded_end': padded_end,
            'padding_bp': padding_bp,
            'method': 'normal',
            'start_reason': 'inside',
            'end_reason': 'inside'
        }

        # Step 1: 投影所有 token
        tokens = self.project_path_to_chm13(node_list)
        if not tokens:
            return -1, -1, {**debug_info, 'method': 'empty_path'}

        # Step 2: 提取 ref 节点
        ref_tokens = [t for t in tokens if t.sr_tag == 0]
        if not ref_tokens:
            # path 中没有 ref 节点（极端情况）
            # 尝试用 GFA edges 找邻接 ref 节点
            ext_start, ext_end, edge_debug = self._extend_via_gfa_edges(node_list)
            debug_info['gfa_edges_debug'] = edge_debug
            if ext_start is not None and ext_end is not None:
                # 子路径用 0 / 最后一个 token 索引（path 全 pan 时退化为整个 path）
                return 0, len(node_list) - 1, {**debug_info, 'method': 'all_pan_gfa_edges'}
            return -1, -1, {**debug_info, 'method': 'no_ref_in_path'}

        # Step 3: 尝试严格覆盖（在 path 内的 ref 中找覆盖扩增边界的 token）
        start_token = self._find_strict_cover(ref_tokens, padded_start)
        end_token = self._find_strict_cover(ref_tokens, padded_end)

        # Step 4: 严格覆盖成功
        if start_token and end_token and start_token.idx <= end_token.idx:
            return start_token.idx, end_token.idx, debug_info

        # Step 5: 路径跨度判断（call 是否在 path 跨度外）
        path_left = ref_tokens[0]
        path_right = ref_tokens[-1]
        path_min_start = path_left.chm13_start
        path_max_end = path_right.chm13_end

        # 判断是否需要"用 GFA 全局 ref 补充"——call 跨越 path 跨度边界
        need_extend = (
            padded_end <= path_min_start or           # 完全在左
            padded_start >= path_max_end or           # 完全在右
            padded_start < path_min_start or          # start 在左外
            padded_end > path_max_end                 # end 在右外
        )

        if need_extend:
            debug_info['method'] = 'extended'
            ext_left, ext_right, ext_debug = self._extend_call_coverage(
                padded_start, padded_end, ref_tokens)
            debug_info['extend_debug'] = ext_debug

            # 用扩展后的边界作为子路径
            # 但是这些 ref 节点不在 path 中（idx=-1）
            # 子路径还是用 path 内的边界（path_left, path_right）
            # 扩展的部分作为"上下文信息"记录在 debug 中
            return path_left.idx, path_right.idx, debug_info

        # Step 6: call 在 path 内但有空洞 → 向外扩张
        # 端点未严格覆盖时（start_token/end_token 为 None），
        # 在所有 path tokens（含 pan）上找"第一个越过 target 的 token"，
        # 扩张后的子路径从该 token 开始/结束，包含中间全部 pan 节点
        if start_token is None:
            start_token, debug_info['start_reason'] = self._find_ref_leftward(
                tokens, padded_start)
        if end_token is None:
            end_token, debug_info['end_reason'] = self._find_ref_rightward(
                tokens, padded_end)

        # Step 7: path 内没找到 ref（如 path 端点全 pan）→ GFA edges 兜底
        if start_token is None or end_token is None:
            ext_start, ext_end, edge_debug = self._extend_via_gfa_edges(node_list)
            debug_info['gfa_edges_debug'] = edge_debug
            if ext_start is not None and ext_end is not None:
                # 子路径边界取 GFA edges 反查到的 ref 邻接位置
                # 但这些 ref 不在 path 中，需要特殊处理：这里返回 path 边界 + 标注
                # 实际行为：path 端点全 pan 时，子路径 = 整个 path
                debug_info['method'] = 'gfa_edges_fallback'
                return path_left.idx, path_right.idx, debug_info

        # Step 8: 最终检查
        if start_token is None or end_token is None:
            return -1, -1, {**debug_info, 'method': 'failed'}

        # 检查是否是"两端都向外失败"（索引矛盾）
        if start_token.idx >= 0 and end_token.idx >= 0 and start_token.idx > end_token.idx:
            # 两端都在 path 内但矛盾，取整个 path 的 ref 范围
            return (ref_tokens[0].idx, ref_tokens[-1].idx,
                    {**debug_info, 'method': 'both_hollow_expand_full'})

        # 如果一端在 path 外（idx=-1），另一端在 path 内
        # 用 path 内的那端作为子路径
        if start_token.idx == -1:
            return end_token.idx, end_token.idx, {**debug_info, 'method': 'external_start'}
        if end_token.idx == -1:
            return start_token.idx, start_token.idx, {**debug_info, 'method': 'external_end'}

        return start_token.idx, end_token.idx, debug_info

    def _find_strict_cover(self, ref_tokens: List[PathToken], target: int) -> Optional[PathToken]:
        """找严格覆盖 target 的 ref 节点（chm13_start ≤ target < chm13_end）"""
        for token in ref_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token
        return None

    def _find_ref_leftward(self, all_tokens: List[PathToken], target: int) -> Tuple[Optional[PathToken], str]:
        """
        向左扩张子路径起点（端点向外扩张，2026-07-16 确认语义）

        场景：start 端点 target 落在 ref-ref 间隙（pan 空洞或 chm13 gap）中时，
              向 path 左方向找下一个 **ref 节点** 作为子路径起点边界。
              返回的 ref 在原 path 中的 idx 自动包含它与 call 之间的全部 pan 节点
              （即子路径区间会包含中间 pan，如 [s1449, s447125, s1459]）。

        关键：扩张的**边界**必须是 ref（pan 不算），但子路径区间会自然包含中间的 pan。

        参数:
          all_tokens: 全部 path tokens（仅用于 inside 兜底检查）；
                      扩张边界跳过 pan（sr_tag != 0），只在 ref 上取

        返回: (token, reason)
          - 'inside': target 严格落在某个 token 内部（Step A 兜底，含 pan）
          - 'leftward': 端点向左扩张到该 ref
          - 'not_found': path 中所有 ref 的 chm13_end 都 < target（应被 Step 5 need_extend 接走）
        """
        # 1) 优先检查是否其实严格落在某个 token 内部
        for token in all_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token, 'inside'

        # 2) 向左扩张：在 ref tokens 上找第一个 chm13_end >= target 的 ref
        #    扩张边界必须是 ref（pan 不算）；子路径区间自动包含中间 pan
        for token in all_tokens:
            if token.sr_tag != 0:
                continue  # 跳过 pan
            if token.chm13_end >= target:
                return token, 'leftward'

        # 3) 找不到 → target 已在所有 token 之外
        return None, 'not_found'

    def _find_ref_rightward(self, all_tokens: List[PathToken], target: int) -> Tuple[Optional[PathToken], str]:
        """
        向右扩张子路径终点（端点向外扩张，2026-07-16 确认语义）

        场景：end 端点 target 落在 ref-ref 间隙中时，
              向 path 右方向找下一个 **ref 节点** 作为子路径终点边界。
              子路径区间会自动包含该 ref 之前的全部 pan 节点。

        关键：扩张边界必须是 ref（pan 不算）。

        返回: (token, reason)
        """
        # 1) 优先检查是否其实严格落在某个 token 内部
        for token in all_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token, 'inside'

        # 2) 向右扩张：在 ref tokens 上找第一个 chm13_start >= target 的 ref
        #    扩张边界必须是 ref（pan 不算）；子路径区间自动包含中间 pan
        for token in all_tokens:
            if token.sr_tag != 0:
                continue  # 跳过 pan
            if token.chm13_start >= target:
                return token, 'rightward'

        # 3) 找不到 → target 已在 path 最右 token 之外（应该被 Step 5 need_extend 接走）
        return None, 'not_found'

    def _extend_via_gfa_edges(self, node_list: List[str]) -> Tuple[Optional[PathToken], Optional[PathToken], Dict]:
        """
        通过 GFA edges 反查 path 端点邻接的 ref 节点（兜底）

        场景：path 最左/最右 token 是 pan 节点，path 内没有 ref
        处理：从 GFA edges 反查邻接的 ref 节点，作为子路径的"虚拟边界"
              返回的 PathToken idx=-1，标记为外部补充

        参数:
          node_list: GAF path 节点列表

        返回: (left_ref, right_ref, debug_info)
          - left_ref: 邻接 path 第 0 个 token 的 ref 节点（如有），否则 None
          - right_ref: 邻接 path 最后 token 的 ref 节点（如有），否则 None
          - debug_info: {'left_found': nid/None, 'right_found': nid/None}
        """
        debug_info = {'left_found': None, 'right_found': None, 'method': 'gfa_edges'}

        if self.gfa_edges is None:
            debug_info['skipped'] = 'no_gfa_edges'
            return None, None, debug_info

        if not node_list:
            return None, None, debug_info

        left_ref = None
        right_ref = None

        # 找 path 最左 token 的"左侧邻接 ref"
        first_tok = node_list[0]
        first_nid = first_tok[1:]
        # path 中 '>' 表示正向（+），'<' 表示反向（-）
        first_orient = '+' if first_tok[0] == '>' else '-'

        # 从 edges 中找 dst == first_nid 的边，src 就是 first_nid 的"前驱"
        # 即 (src, src_orient, first_nid, first_orient) → src 是左侧邻接
        for edge in self.gfa_edges:
            if len(edge) != 4:
                continue
            src, src_or, dst, dst_or = edge
            if dst == first_nid and dst_or == first_orient:
                # 检查 src 是否是 ref（SR=0）
                if src in self.gfa_node:
                    node = self.gfa_node[src]
                    if _node_sr(node) == 0:
                        left_ref = PathToken(
                            idx=-1, nid=src, strand='+',
                            token_str=f'>{src}',
                            chm13_start=_node_offset(node),
                            chm13_end=_node_offset(node) + _node_len(node),
                            sr_tag=0, ln=_node_len(node)
                        )
                        debug_info['left_found'] = src
                        break

        # 找 path 最右 token 的"右侧邻接 ref"
        last_tok = node_list[-1]
        last_nid = last_tok[1:]
        # path 中 '>' 表示正向（+），'<' 表示反向（-）
        last_orient = '+' if last_tok[0] == '>' else '-'

        for edge in self.gfa_edges:
            if len(edge) != 4:
                continue
            src, src_or, dst, dst_or = edge
            if src == last_nid and src_or == last_orient:
                if dst in self.gfa_node:
                    node = self.gfa_node[dst]
                    if _node_sr(node) == 0:
                        right_ref = PathToken(
                            idx=-1, nid=dst, strand='+',
                            token_str=f'>{dst}',
                            chm13_start=_node_offset(node),
                            chm13_end=_node_offset(node) + _node_len(node),
                            sr_tag=0, ln=_node_len(node)
                        )
                        debug_info['right_found'] = dst
                        break

        return left_ref, right_ref, debug_info

    def _extend_ref_in_gfa(self, target: int, side: str, ref_boundary: int = None) -> Tuple[Optional[PathToken], str]:
        """
        在 GFA 全局 ref 节点中补充（用参考路径补充）

        规则（修正版）：
          - side='left': 沿 chm13 坐标减小方向找 ref 节点
            找 chm13_end >= target 且 chm13_start <= target（严格覆盖）的 ref 节点
            如果没有严格覆盖的，找 chm13_end < target 但最接近 target 的 ref（即相邻的 ref）
          - side='right': 沿 chm13 坐标增大方向找 ref 节点
            找 chm13_start <= target < chm13_end（严格覆盖）的 ref 节点
            如果没有严格覆盖的，找 chm13_start > target 但最接近 target 的 ref

        性能（2026-11-18）:
          原实现每次都从头线性扫全图 ref 节点列表（百万级），
          O(N) per call。all_ref_nodes 已按 chm13_start 排序且 ref 节点
          互不重叠（chm13_end > 下一个的 chm13_start），故可用 bisect
          直接定位 → O(log N)。

          严格覆盖的查找：bisect_right(starts, target) - 1 给出
          「最后一个 start <= target」的 ref，其 end 若 > target 则严格覆盖。
          注意需要额外检查"该 ref 是否 start <= target"——
          bisect 给的下标天然满足。

        参数:
          target: 目标 chm13 坐标
          side: 'left' 或 'right'
          ref_boundary: path 内最左/最右 ref 的边界值（用于判断是否需要继续找）

        返回: (token, reason)
        """
        if not self.all_ref_nodes:
            return None, 'no_gfa_refs'

        if side == 'left':
            # 优先找严格覆盖 target 的 ref 节点
            hit = self._find_ref_covering(target)
            if hit is not None:
                return hit, 'external_left'

            # 没有严格覆盖的：找 chm13_end < target 但最接近 target 的 ref
            # （即"紧接着 path 左侧"的 ref 节点）
            # ref 节点互不重叠且按 start 排序 → 最后一个 end <= target 的
            # ref 就是"start <= target 且 end <= target"中 start 最大的那个。
            # 由于 end 递增性与 start 递增性一致（不重叠），
            # 找最后一个 start <= target 的 ref，再校验其 end <= target。
            i = bisect.bisect_right(self._ref_starts, target) - 1
            if i >= 0:
                nid, start, end = self.all_ref_nodes[i]
                if end <= target:
                    # 只在它确实比 path 内最左 ref 更左时采用
                    if ref_boundary is None or end < ref_boundary:
                        return PathToken(
                            idx=-1, nid=nid, strand='+', token_str=f'>{nid}',
                            chm13_start=start, chm13_end=end,
                            sr_tag=0, ln=end-start
                        ), 'external_left'

        elif side == 'right':
            # 优先找严格覆盖 target 的 ref 节点
            hit = self._find_ref_covering(target)
            if hit is not None:
                return hit, 'external_right'

            # 没有严格覆盖的：找 chm13_start > target 但最接近 target 的 ref
            i = bisect.bisect_right(self._ref_starts, target)
            if i < len(self.all_ref_nodes):
                nid, start, end = self.all_ref_nodes[i]
                if ref_boundary is None or start > ref_boundary:
                    return PathToken(
                        idx=-1, nid=nid, strand='+', token_str=f'>{nid}',
                        chm13_start=start, chm13_end=end,
                        sr_tag=0, ln=end-start
                    ), 'external_right'

        return None, 'not_found'

    def _find_ref_covering(self, target: int) -> Optional[PathToken]:
        """找严格覆盖 target 的全局 ref 节点（chm13_start ≤ target < chm13_end）

        用 bisect 在排序的 start 数组上定位 → O(log N)。
        ref 节点在 chm13 上互不重叠，故「最后一个 start <= target 的 ref」
        是唯一可能严格覆盖 target 的候选。
        """
        i = bisect.bisect_right(self._ref_starts, target) - 1
        if i < 0:
            return None
        nid, start, end = self.all_ref_nodes[i]
        if start <= target < end:
            return PathToken(
                idx=-1, nid=nid, strand='+', token_str=f'>{nid}',
                chm13_start=start, chm13_end=end,
                sr_tag=0, ln=end-start
            )
        return None

    def _extend_call_coverage(self, call_start: int, call_end: int,
                              ref_tokens: List[PathToken]) -> Tuple[Optional[PathToken], Optional[PathToken], Dict]:
        """
        用 GFA ref 节点补充，直到完全覆盖 call 区间

        返回: (left_ref, right_ref, debug_info)
          - left_ref, right_ref: 补充后的边界 ref 节点
          - debug_info: {'left_extended': bool, 'right_extended': bool, 'method': str}
        """
        debug_info = {'left_extended': False, 'right_extended': False, 'method': 'no_extend'}
        path_left = ref_tokens[0]
        path_right = ref_tokens[-1]

        extended_left = path_left
        extended_right = path_right

        # 情况 1: call 完全在 path 左侧（call_end <= path_left.chm13_start）
        if call_end <= path_left.chm13_start:
            # 从 path 最左 ref 向左找
            extended_left, _ = self._extend_ref_in_gfa(call_start, 'left', ref_boundary=path_left.chm13_start)
            if extended_left is None:
                extended_left = path_left
            else:
                debug_info['left_extended'] = True

        # 情况 2: call 完全在 path 右侧（call_start >= path_right.chm13_end）
        elif call_start >= path_right.chm13_end:
            # 从 path 最右 ref 向右找
            extended_right, _ = self._extend_ref_in_gfa(call_end, 'right', ref_boundary=path_right.chm13_end)
            if extended_right is None:
                extended_right = path_right
            else:
                debug_info['right_extended'] = True

        # 情况 3: call 一端在 path 外
        else:
            # call_start < path_left.chm13_start（start 在左外）
            if call_start < path_left.chm13_start:
                extended_left, _ = self._extend_ref_in_gfa(call_start, 'left', ref_boundary=path_left.chm13_start)
                if extended_left is None:
                    extended_left = path_left
                else:
                    debug_info['left_extended'] = True

            # call_end > path_right.chm13_end（end 在右外）
            if call_end > path_right.chm13_end:
                extended_right, _ = self._extend_ref_in_gfa(call_end, 'right', ref_boundary=path_right.chm13_end)
                if extended_right is None:
                    extended_right = path_right
                else:
                    debug_info['right_extended'] = True

        if debug_info['left_extended'] or debug_info['right_extended']:
            debug_info['method'] = 'extended'
        return extended_left, extended_right, debug_info


# =============================================================================
# 单元测试 / 示例验证
# =============================================================================

def run_test_cases():
    """运行测试用例验证算法正确性"""

    # 模拟 GFA 节点
    class MockNode:
        def __init__(self, nid, offset, ln, sr):
            self.nid = nid
            self.offset = offset
            self.len = ln
            self.sr = sr

    # =========================================================
    # 测试用例
    # =========================================================

    print("=" * 60)
    print("Test Case 1: start 落在 s7/s8 空洞中（向外扩张）")
    gfa_node = {
        's7': MockNode('s7', 20000, 5000, 0),      # [20000, 25000)
        's23998': MockNode('s23998', 591451, 1000, 1),  # pan, 嵌入 s7/s8 之间
        's8': MockNode('s8', 26000, 9000, 0),     # [26000, 35000)
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s7', '>s23998', '>s8']
    call_start = 25500  # 落在 [25000, 26000] 空洞中
    call_end = 32000    # 落在 s8 内部

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    # 扩增后：padded = [25300, 32200]
    # start=25300 未严格覆盖（s7: [20000,25000)）
    # 新语义：在 path tokens（含 pan）上找 chm13_end >= 25300 的第一个 →
    #   s23998.end = 26000 ≥ 25300 ✓ → idx=1 (pan s23998)
    # end=32200 严格覆盖：s8 → idx=2
    # 子路径 [s23998, s8] 包含中间 pan 节点
    assert start_idx == 1 and end_idx == 2, f"Expected [1,2] (s23998,s8), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 2: end 落在 s27/s28 空洞中（向外扩张）")
    gfa_node = {
        's27': MockNode('s27', 20000, 7000, 0),    # [20000, 27000)
        's24000': MockNode('s24000', 591451, 500, 1),  # pan, 嵌入 s27/s28 之间
        's28': MockNode('s28', 27500, 7500, 0),    # [27500, 35000)
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s27', '>s24000', '>s28']
    call_start = 21000
    call_end = 27300

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    # 扩增后：padded = [20800, 27500]
    # start=20800 严格覆盖：s27
    # end=27500 未严格覆盖（s27_end=27000, s28_start=27500）
    # _find_ref_rightward 找 chm13_start <= 27500 的 ref → s27(20000), s28(27500)
    # 取 chm13_start 最大 → s28
    # start_idx=0, end_idx=2
    assert start_idx == 0 and end_idx == 2, f"Expected [0,2] (s27-s28), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 3: 两端都落在 s27/s29 空洞中（向外扩张到整个 path）")
    gfa_node = {
        's27': MockNode('s27', 20000, 7000, 0),    # [20000, 27000)
        's24000': MockNode('s24000', 591451, 400, 1),
        's24001': MockNode('s24001', 591851, 600, 1),
        's29': MockNode('s29', 28000, 7000, 0),    # [28000, 35000)
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s27', '>s24000', '>s24001', '>s29']
    call_start = 27100
    call_end = 27900

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    # 扩增后：padded = [26900, 28100]
    # 严格覆盖：s27 [20000,27000) 包含 26900，s29 [28000,35000) 包含 28100
    assert start_idx == 0 and end_idx == 3, f"Expected [0,3], got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 4: call 部分在 path 外，触发 extended")
    gfa_node = {
        's100': MockNode('s100', 10000, 5000, 0),
        's101': MockNode('s101', 20000, 5000, 0),
        's102': MockNode('s102', 30000, 5000, 0),
        's103': MockNode('s103', 38000, 7000, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s100', '>s101', '>s102']
    call_start = 28000
    call_end = 40000

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1] if start_idx >= 0 else 'N/A'}")
    print(f"  debug: {debug}")
    # 扩增后：padded = [27800, 40200]
    # path_max_end = 35000 < padded_end=40200 → need_extend
    assert debug['method'] == 'extended', f"Expected method='extended', got {debug['method']}"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 5: call 完全在 path 左侧，向左补充")
    gfa_node = {
        's124305': MockNode('s124305', 98133000, 800, 0),
        's124306': MockNode('s124306', 98133800, 700, 0),
        's124307': MockNode('s124307', 98134522, 112, 0),
        's124308': MockNode('s124308', 98134634, 23216, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s124307', '>s124308']
    call_start = 98133795
    call_end = 98133852

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1] if start_idx >= 0 else 'N/A'}")
    print(f"  debug: {debug}")
    assert debug['method'] == 'extended', f"Expected method='extended', got {debug['method']}"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 6: 漂移捕获 - call 全在 s6 内部但扩增后不改变")
    gfa_node = {
        's3': MockNode('s3', 3696, 8000, 0),
        's5': MockNode('s5', 11728, 6367, 0),
        's238062': MockNode('s238062', 591451, 100, 1),
        's6': MockNode('s6', 18095, 6230, 0),
        's7': MockNode('s7', 24325, 5000, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s3', '>s5', '>s238062', '>s6', '>s7']
    call_start = 22000
    call_end = 23000

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    # call 全在 s6 内，扩增后仍在 s6 内 → 子路径 = [s6]
    assert start_idx == 3 and end_idx == 3, f"Expected [3,3] (s6), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 7: 7/1 case 复现 - call 在 s6/s7 边界，扩增后覆盖 s6+s7")
    gfa_node = {
        's5': MockNode('s5', 11728, 6367, 0),
        's238062': MockNode('s238062', 591451, 100, 1),
        's6': MockNode('s6', 18095, 6230, 0),
        's7': MockNode('s7', 24325, 5000, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s5', '>s238062', '>s6', '>s7']
    call_start = 23300
    call_end = 24241

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    assert start_idx == 2 and end_idx == 3, f"Expected [2,3] (s6,s7), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 8: start 端点向外扩张（向左找 ref）")
    gfa_node = {
        's27': MockNode('s27', 20000, 7000, 0),
        's24000': MockNode('s24000', 591451, 500, 1),
        's28': MockNode('s28', 27500, 7500, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s27', '>s24000', '>s28']
    call_start = 27200
    call_end = 30000

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    # padded = [27000, 30200]
    # start=27000: s24000.chm13_start=27000（s28.offset - LN_s24000 = 27500 - 500）
    #              s24000.chm13_end=27500
    #              strict inside: 27000 ≤ 27000 < 27500 ✓ → start_token=s24000 (idx=1, pan)
    # end=30200: strict inside s28 → idx=2
    # 新语义下端点向外扩张包含中间 pan，子路径 = [s24000, s28]
    assert start_idx == 1 and end_idx == 2, f"Expected [1,2] (s24000,s28), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 9: end 端点向外扩张（向右找 ref）")
    gfa_node = {
        's27': MockNode('s27', 20000, 7000, 0),
        's24000': MockNode('s24000', 591451, 500, 1),
        's28': MockNode('s28', 27500, 7500, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s27', '>s24000', '>s28']
    call_start = 21000
    call_end = 27300

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    assert start_idx == 0 and end_idx == 2, f"Expected [0,2], got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 10: path 端点全 pan，GFA edges 兜底")
    gfa_node = {
        's100': MockNode('s100', 10000, 5000, 0),
        's238062': MockNode('s238062', 591451, 100, 1),
        's23998': MockNode('s23998', 591551, 200, 1),
        's101': MockNode('s101', 20000, 5000, 0),
    }
    gfa_edges = {
        ('s100', '+', 's238062', '+'),
        ('s23998', '+', 's101', '+'),
    }
    locator = SubPathLocator(gfa_node, gfa_edges=gfa_edges)
    node_list = ['>s238062', '>s23998']
    call_start = 12000
    call_end = 18000

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1] if start_idx >= 0 else 'N/A'}")
    print(f"  debug: {debug}")
    assert start_idx == 0 and end_idx == 1, f"Expected [0,1], got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 11: padding_bp=0 时回到旧行为（边界验证）")
    gfa_node = {
        's7': MockNode('s7', 20000, 5000, 0),
        's23998': MockNode('s23998', 591451, 1000, 1),
        's8': MockNode('s8', 26000, 9000, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s7', '>s23998', '>s8']
    call_start = 25500
    call_end = 32000

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end, padding_bp=0)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}], padding=0")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    # padded = [25500, 32000], padding=0
    # s23998.chm13_start = 25000, chm13_end = 26000
    # start=25500: strict inside s23998（25500 ∈ [25000, 26000)）→ idx=1 (pan)
    # end=32000: strict inside s8 → idx=2
    # 新语义下端点扩张包含中间 pan → 子路径 [s23998, s8]
    assert start_idx == 1 and end_idx == 2, f"Expected [1,2] (s23998,s8), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("All test cases passed!")


if __name__ == '__main__':
    run_test_cases()
