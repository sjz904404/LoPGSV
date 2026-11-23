#!/usr/bin/env python3
"""
subpath_judge.py - 子路径 TP/FP 过滤判据模块（双平台版）

功能:
  给定一条 read 的 GAF 比对结果 + call 区间（含 svtype/svlen），
  按平台选择判据器判 TP / FP:

  【SubPathJudge —— HiFi 模式判据（6 条规则）】

    规则 6: body 整体落在 path ref 跨度外 → FP_PATH_NO_EVIDENCE
    规则 5: body 完全落入 path ref 跨度内单个 gap
            - svtype == DEL → TP_PATH_SHORTCUT_EVIDENCE
            - 其它          → FP_PATH_NO_EVIDENCE
    规则 2: 两端均 ref 严格覆盖且同节点 → FP_PATH_NO_EVIDENCE
    规则 3 完善版: 两端均 ref 严格覆盖 + 不同节点 + 子路径含 pan 或 ref 跳过
                  → TP_PATH_SHORTCUT_EVIDENCE
    规则 4: 两端均 ref 严格覆盖 + 不同节点 + 子路径既无 pan 也无 ref 跳过
            → FP_PATH_NO_EVIDENCE
    规则 7: 一端 ref 严格覆盖 + 另一端 None + svtype==INS
            pan run 真实总长度 Σpan vs svlen
            - |Σpan − svlen| / max(Σpan, svlen) ≤ 0.3 → TP_PATH_PAN_LENGTH_MATCH
            - 其它                                    → FP_PATH_NO_EVIDENCE
    规则 8: 一端 ref 严格覆盖 + 另一端 None + svtype==DEL
            另一端所在 gap 由 "ref id gap > 1" 造成
            → TP_PATH_SHORTCUT_EVIDENCE
    其它: UNKNOWN 保守保留

    几何基础:
      - body = [POS-1, POS-1+svlen)（0-based 半开，padding 归零）
      - 端点定位只看 ref 严格覆盖（pan 投影挤压不影响端点）

  【SubPathJudgeLegacy —— ONT 模式判据（A/B 规则）】

    A. 子路径含 pan 节点 → TP_PATH_PAN_EVIDENCE
    B. 子路径全 ref 节点:
       B.1 若子路径内相邻 ref token 的节点 ID 不连续（即存在跳过节点）
           → TP_PATH_SHORTCUT_EVIDENCE
       B.2 否则扫 cg 串:
              把 call 区间在子路径内的部分映射到 read 区间，
              找出 read 区间内 ≥ BIG_INDEL_THRESHOLD 的 I / D 操作:
                - 有   → TP_PATH_BIG_ID_EVIDENCE
                - 无   → FP_PATH_NO_EVIDENCE

  双平台背景:
    6 条规则判据（body 严格几何）在 HiFi 数据集上表现较好；
    A/B 判据（子路径宽窗口 + "含 pan 即 TP"）在 ONT 数据集上表现较好。
    两套判据按 --seq-platform 选择: hifi→SubPathJudge / ont→SubPathJudgeLegacy。
    SubPathJudgeLegacy 继承 SubPathJudge（工具函数全部复用），
    仅覆写 judge_read 主分支（svtype/svlen 参数保留在签名里但内部忽略
    ——A/B 判据不使用 svtype/svlen）。

输入/输出:
  见 SubPathJudge 类 docstring。

依赖:
  - subpath_locator.SubPathLocator（用于子路径 chm13 投影 / path span 计算）
  - GAF 行解析来自 sv_pangenome_filter.parse_gaf_line（外部传入）

作者: LoPanSV Project
日期: 2026-10-08（双平台版）
历史: 2026-07-14（首版 A/B 分支），2026-09-09（多 read GAF 适配），
      2026-09-24（6 条规则重构），2026-10-08（+ SubPathJudgeLegacy）
"""

import re
import os
import sys
from dataclasses import dataclass, field
from typing import List, Tuple, Optional, Dict, Any

# 复用 subpath_locator 的 slim 节点字段访问工具
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from subpath_locator import SubPathLocator, _node_offset, _node_len, _node_sr  # noqa: E402

# 默认 cg 大 I/D 阈值（bp）—— 按用户描述固定 45
DEFAULT_BIG_INDEL_THRESHOLD = 45

# 复用 sv_pangenome_filter.py 的 CIGAR 正则
CIGAR_PATTERN = re.compile(r'(\d+)([MIDNSHP=X])')

# 方向符号
DIR_FORWARD = '+'
DIR_REVERSE = '-'


@dataclass
class JudgeResult:
    """单条 read 的子路径判据结果"""
    verdict: str                           # 'TP' / 'FP' / 'UNKNOWN'
    reason: str                            # 详见模块 docstring 的判据名
    detail: str = ''                       # 人类可读诊断信息
    has_pan: bool = False
    has_shortcut: bool = False             # 是否有跳过节点
    big_indels: List[Tuple[str, int, int]] = field(default_factory=list)
    #                                          [(op_type, length, read_pos), ...]
    sub_path_start: Optional[int] = None   # 子路径 chm13 起点
    sub_path_end: Optional[int] = None     # 子路径 chm13 终点
    call_in_sub_start: Optional[int] = None  # call 在子路径内的起点
    call_in_sub_end: Optional[int] = None    # call 在子路径内的终点


class SubPathJudge:
    """子路径 TP/FP 判据器（单 read，HiFi 模式，6 条规则版）

    使用示例:
      from subpath_judge import SubPathJudge

      judge = SubPathJudge(gfa_node)
      # gaf 来自 parse_gaf_line；sub_path_idx 来自 subpath_locator
      result = judge.judge_read(
          gaf=g,
          sub_path_idx=(start_idx, end_idx),
          call_start=23300,
          call_end=24241,
      )
      print(result.verdict, result.reason, result.detail)
    """

    def __init__(self, gfa_node: Dict[str, Any],
                 big_indel_threshold: int = DEFAULT_BIG_INDEL_THRESHOLD,
                 sub_path_locator=None):
        """
        参数:
          gfa_node: 从 GFA 解析的节点字典。key=节点名（如 's27'），value=节点对象，
                    节点对象需含属性: sr (SR:i:), len (LN:i:)
          big_indel_threshold: call 区间内 I/D 操作判定为大 I/D 的长度阈值（默认 45bp）
          sub_path_locator: 可选，传入已构造的 SubPathLocator 实例。
                           传 None 则内部新建一个（仅需 path 投影能力）。
        """
        self.gfa_node = gfa_node
        self.big_indel_threshold = big_indel_threshold
        if sub_path_locator is not None:
            self._locator = sub_path_locator
        else:
            self._locator = SubPathLocator(gfa_node)

    # ============================================================
    # 主 API
    # ============================================================

    def judge_read(self, gaf, sub_path_idx: Tuple[int, int],
                   call_start: int, call_end: int,
                   svtype: str = '', svlen: int = 0) -> JudgeResult:
        """
        判单条 read 的子路径 TP/FP（2026-09-24 重构版，HiFi 模式判据）

        参数:
          gaf: GAF 行解析后的对象（parse_gaf_line 输出）。
               需含属性: .path (List[str]) / .path_start (int) /
                         .path_end (int) / .cigar (str) / .query_length (int)
          sub_path_idx: (start_idx, end_idx) —— subpath_locator 在 gaf.path 中的输出
          call_start, call_end: body 区间（0-based, chm13, 半开）= [POS-1, POS-1+svlen)
          svtype: 'INS' / 'DEL' / ''（其它类型暂走 UNKNOWN 保守保留）
          svlen: 变异绝对长度（规则 7 用）

        返回:
          JudgeResult
        """
        # 0. 基础校验
        if not gaf.path:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_EMPTY_PATH',
                detail='GAF path 为空'
            )
        # sub_path_idx 是可选的——6 条规则的主分支不依赖子路径索引
        # （规则 5/6/7/8 只用 path 全集的几何，规则 2/3/4 才用子路径）
        if sub_path_idx is None:
            start_idx, end_idx = None, None
            sub_tokens_str = None
        else:
            start_idx, end_idx = sub_path_idx
            if start_idx < 0 or end_idx < 0 or start_idx > end_idx:
                return JudgeResult(
                    verdict='UNKNOWN',
                    reason='UNKNOWN_BAD_SUBPATH_IDX',
                    detail=f'sub_path_idx=({start_idx}, {end_idx}) 不合法'
                )
            if end_idx >= len(gaf.path):
                return JudgeResult(
                    verdict='UNKNOWN',
                    reason='UNKNOWN_SUBPATH_OUT_OF_PATH',
                    detail=f'end_idx={end_idx} >= len(path)={len(gaf.path)}'
                )
            sub_tokens_str = gaf.path[start_idx:end_idx + 1]

        # ============ 6 条规则主分支 ============
        node_list = gaf.path

        # 1. 投影整条 path 到 chm13（规则 5/6/7/8 用全集）
        all_tokens = self._locator.project_path_to_chm13(node_list)
        ref_tokens_all = [t for t in all_tokens if t.sr_tag == 0]
        # path 跨度直接由已有的 ref_tokens_all 推出，**不再重复调用
        # compute_path_span**（后者内部会再做一次完整投影——每次 judge_read
        # 只投影 1 遍）。
        # 语义等价: compute_path_span 返回 ref_tokens[0].chm13_start 与
        # ref_tokens[-1].chm13_end（全 ref 时为 (0,0)），与此完全一致。
        if ref_tokens_all:
            path_min, path_max = ref_tokens_all[0].chm13_start, ref_tokens_all[-1].chm13_end
        else:
            path_min, path_max = 0, 0

        # 2. 规则 6: body 整体在 path ref 跨度外（贴边 FP）
        if path_min > 0 and (call_end <= path_min or call_start >= path_max):
            return JudgeResult(
                verdict='FP',
                reason='FP_PATH_NO_EVIDENCE',
                detail=(
                    f'规则6: body=[{call_start},{call_end}) 完全在 path ref 跨度 '
                    f'[{path_min},{path_max}) 外 (贴边 FP)'
                ),
            )

        # 3. 规则 5: body 完全落入跨度内单个 gap（DEL→TP / 其它→FP）
        ref_gaps = self._find_ref_gaps(ref_tokens_all)
        for gap_info in ref_gaps:
            gap_start, gap_end = gap_info[0], gap_info[1]
            if gap_start <= call_start and call_end <= gap_end:
                if svtype == 'DEL':
                    return JudgeResult(
                        verdict='TP',
                        reason='TP_PATH_SHORTCUT_EVIDENCE',
                        detail=(
                            f'规则5(DEL→TP): body=[{call_start},{call_end}) '
                            f'完全落入 gap=[{gap_start},{gap_end})'
                        ),
                    )
                else:
                    return JudgeResult(
                        verdict='FP',
                        reason='FP_PATH_NO_EVIDENCE',
                        detail=(
                            f'规则5({svtype or "?"}→FP): body=[{call_start},{call_end}) '
                            f'完全落入 gap=[{gap_start},{gap_end})'
                        ),
                    )

        # 4. 端点 ref 严格覆盖检查
        start_token = self._find_strict_cover(ref_tokens_all, call_start)
        end_token = self._find_strict_cover(ref_tokens_all, call_end)

        # 5. 规则 2/3/4: 两端均被 ref 严格覆盖
        if start_token is not None and end_token is not None:
            if start_token.idx == end_token.idx:
                # 规则 2: 两端同 ref → FP
                return JudgeResult(
                    verdict='FP',
                    reason='FP_PATH_NO_EVIDENCE',
                    detail=(
                        f'规则2: 两端均落在同一 ref 节点 {start_token.nid} '
                        f'[{start_token.chm13_start},{start_token.chm13_end}) → FP'
                    ),
                )

            # 规则 3/4: 两端不同 ref → 子路径扫描
            s_idx = min(start_token.idx, end_token.idx)
            e_idx = max(start_token.idx, end_token.idx)
            sub_tokens_str_rule34 = node_list[s_idx:e_idx + 1]
            sub_tokens = self._project_sub_path(sub_tokens_str_rule34)
            has_pan_sub = any(self._get_sr(t) > 0 for t in sub_tokens_str_rule34)
            shortcut = self._detect_shortcut_in_subpath(sub_tokens_str_rule34)

            sub_path_start = sub_tokens[0][1]
            sub_path_end = sub_tokens[-1][2]
            call_in_sub_start = max(call_start, sub_path_start)
            call_in_sub_end = min(call_end, sub_path_end)
            base = JudgeResult(
                verdict='UNKNOWN',
                reason='',
                has_pan=has_pan_sub,
                sub_path_start=sub_path_start,
                sub_path_end=sub_path_end,
                call_in_sub_start=call_in_sub_start if call_in_sub_end > call_in_sub_start else None,
                call_in_sub_end=call_in_sub_end if call_in_sub_end > call_in_sub_start else None,
            )

            if has_pan_sub or shortcut['has_shortcut']:
                # 规则 3 完善版: 子路径含 pan 或 ref 跳过 → TP
                base.verdict = 'TP'
                base.reason = 'TP_PATH_SHORTCUT_EVIDENCE'
                base.has_shortcut = shortcut['has_shortcut']
                base.detail = (
                    f'规则3: 两端 ref 不同 + 子路径含 pan={has_pan_sub} 或 '
                    f'跳过节点={shortcut["has_shortcut"]} → TP. 子路径 chm13='
                    f'[{sub_path_start},{sub_path_end})'
                )
                return base

            # 规则 4: fallback 到 cg 串大 I/D 检测
            if call_in_sub_end <= call_in_sub_start:
                base.verdict = 'UNKNOWN'
                base.reason = 'UNKNOWN_CALL_OUTSIDE_SUBPATH'
                base.detail = (
                    f'规则4: 两端 ref 不同 + 子路径 chm13=[{sub_path_start},'
                    f'{sub_path_end}) 与 body=[{call_start},{call_end}) 不相交'
                )
                return base

            read_start, read_end, map_debug = self._map_chm13_to_read(
                call_in_sub_start, call_in_sub_end, gaf, sub_tokens, s_idx
            )
            if read_start is None:
                base.verdict = 'UNKNOWN'
                base.reason = 'UNKNOWN_READ_MAPPING_FAILED'
                base.detail = f'call→read 映射失败: {map_debug}'
                return base

            # 解析 cg 串，找 call 区间内的大 I/D（规则 4 fallback）
            cigar = getattr(gaf, 'cigar', '') or ''
            cg_ops = self._parse_cg_into_ops(cigar)

            big_indels = self._find_big_indels_in_read_range(
                cg_ops, read_start, read_end, self.big_indel_threshold
            )
            base.big_indels = big_indels

            if big_indels:
                ops_str = ', '.join(f'{op}{ln}@{rp}' for op, ln, rp in big_indels)
                base.verdict = 'TP'
                base.reason = 'TP_PATH_BIG_ID_EVIDENCE'
                base.detail = (
                    f'规则4 fallback: 子路径全 ref 无跳过 + cg 在 read=[{read_start}, {read_end}) '
                    f'内有 ≥{self.big_indel_threshold}bp 的 I/D → TP. 大操作: {ops_str}'
                )
            else:
                base.verdict = 'FP'
                base.reason = 'FP_PATH_NO_EVIDENCE'
                base.detail = (
                    f'规则4 fallback: 子路径全 ref 无跳过 + cg 在 read=[{read_start}, {read_end}) '
                    f'内无 ≥{self.big_indel_threshold}bp 的 I/D → FP'
                )
            return base

        # 6. 规则 7/8: 混合端点（一端 ref 一端 None）
        if (start_token is None) ^ (end_token is None):
            none_side = 'start' if start_token is None else 'end'
            ref_side_token = end_token if start_token is None else start_token

            if svtype == 'INS':
                # 规则 7: pan run 真实总长度 vs svlen
                pan_run_len = self._find_pan_run_length(
                    node_list, all_tokens, ref_side_token, none_side
                )
                if pan_run_len is None or svlen <= 0:
                    return JudgeResult(
                        verdict='UNKNOWN',
                        reason='UNKNOWN_MIXED_ENDPOINT_NO_PAN_RUN',
                        detail=(
                            f'规则7: svtype=INS 但 None 端无 pan run '
                            f'(pan_run_len={pan_run_len}, svlen={svlen})'
                        ),
                    )
                ratio = abs(pan_run_len - svlen) / max(pan_run_len, svlen)
                if ratio <= 0.3:
                    return JudgeResult(
                        verdict='TP',
                        reason='TP_PATH_PAN_LENGTH_MATCH',
                        detail=(
                            f'规则7: INS + pan run 长度={pan_run_len}, svlen={svlen}, '
                            f'ratio={ratio:.3f} ≤ 0.3 → TP'
                        ),
                    )
                return JudgeResult(
                    verdict='FP',
                    reason='FP_PATH_NO_EVIDENCE',
                    detail=(
                        f'规则7: INS + pan run 长度={pan_run_len}, svlen={svlen}, '
                        f'ratio={ratio:.3f} > 0.3 → FP'
                    ),
                )

            if svtype == 'DEL':
                # 规则 8: gap 由 ref id gap > 1 造成（且无 pan）→ TP
                if self._cause_ref_skip(all_tokens, ref_side_token, none_side):
                    return JudgeResult(
                        verdict='TP',
                        reason='TP_PATH_SHORTCUT_EVIDENCE',
                        detail=(
                            f'规则8: DEL + None 端所在 gap 由 ref id gap > 1 造成 → TP'
                        ),
                    )
                return JudgeResult(
                    verdict='UNKNOWN',
                    reason='UNKNOWN_MIXED_ENDPOINT_DEL_NOT_REF_SKIP',
                    detail=(
                        f'规则8: DEL + None 端所在 gap 不是由 ref id gap > 1 造成 '
                        f'(pan 造成的 gap 暂留白) → UNKNOWN'
                    ),
                )

            # svtype 其它（INV/BND/...）→ UNKNOWN 保守保留
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_MIXED_ENDPOINT_UNSUPPORTED_SVTYPE',
                detail=(
                    f'混合端点 + svtype={svtype or "?"} 暂不支持 → UNKNOWN'
                ),
            )

        # 7. 两端 None → UNKNOWN 保守保留（留白 B）
        return JudgeResult(
            verdict='UNKNOWN',
            reason='UNKNOWN_BOTH_ENDPOINTS_UNCOVERED',
            detail=(
                f'两端均无 ref 严格覆盖 → UNKNOWN. path ref 跨度 '
                f'[{path_min},{path_max}), body=[{call_start},{call_end})'
            ),
        )

    # ============================================================
    # 内部工具
    # ============================================================

    def _get_sr(self, token_str: str) -> int:
        """取 path token 的 SR 标签（0=ref, >0=pan）"""
        nid = token_str[1:]
        node = self.gfa_node.get(nid)
        if node is None:
            return 0
        return _node_sr(node)

    def _find_strict_cover(self, ref_tokens, target: int):
        """找严格覆盖 target 的 ref 节点（chm13_start ≤ target < chm13_end）

        复用 SubPathLocator 同名方法（语义完全一致）。
        ref_tokens: List[PathToken]
        """
        for token in ref_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token
        return None

    def _find_ref_gaps(self, ref_tokens):
        """在 ref 节点按 chm13_start 排序后，找所有 ref-ref gap。
        返回: List[(gap_start, gap_end, left_ref_id, right_ref_id)]
        仅 gap_end > gap_start 时才计入（ref 邻接不算 gap）。
        """
        if len(ref_tokens) < 2:
            return []
        sorted_refs = sorted(ref_tokens, key=lambda t: t.chm13_start)
        gaps = []
        for i in range(len(sorted_refs) - 1):
            a, b = sorted_refs[i], sorted_refs[i + 1]
            if b.chm13_start > a.chm13_end:
                gaps.append((a.chm13_end, b.chm13_start, a, b))
        return gaps

    def _find_pan_run_length(self, node_list, all_tokens, ref_side_token, none_side: str):
        """规则 7 用: 找 None 端所在 gap 的连续 pan 节点真实长度之和（PathToken.ln）。

        参数:
          node_list: gaf.path（字符串列表）
          all_tokens: project_path_to_chm13(node_list) 的输出
          ref_side_token: 被严格覆盖的那一端的 ref token
          none_side: 'start' / 'end' —— 表示未覆盖端在 path 中的方向
        返回:
          pan 节点真实长度之和（int），无 pan 时返回 0
        """
        # 找 ref_side_token 在 node_list 中的索引
        ref_idx_in_all = None
        for i, t in enumerate(all_tokens):
            if t.idx == ref_side_token.idx and t.nid == ref_side_token.nid:
                ref_idx_in_all = i
                break
        if ref_idx_in_all is None:
            return 0

        if none_side == 'end':
            # None 端在 ref_side 之后（path 顺序上）—— 向右扫
            pan_run = 0
            for t in all_tokens[ref_idx_in_all + 1:]:
                if t.sr_tag == 0:
                    break  # 遇到下一个 ref 即停
                pan_run += t.ln
            return pan_run
        else:  # 'start'
            # None 端在 ref_side 之前 —— 向左扫
            pan_run = 0
            for t in reversed(all_tokens[:ref_idx_in_all]):
                if t.sr_tag == 0:
                    break
                pan_run += t.ln
            return pan_run

    def _cause_ref_skip(self, all_tokens, ref_side_token, none_side: str) -> bool:
        """规则 8 用: None 端所在 gap 是否由 ref 跳过造成（且 path 中该 gap 内无 pan 节点）。

        条件:
          - 紧邻 ref_side_token 的下一个（或上一个）ref token 与之 id 数字差 > 1（ref 跳过）
          - 两个 ref 之间的 path tokens 全部为 ref（不允许夹 pan）

        参数:
          all_tokens: project_path_to_chm13(node_list) 全集
          ref_side_token: 被严格覆盖那一端的 ref token
          none_side: 'start' / 'end'
        """
        # 找 ref_side_token 在 all_tokens 中的位置
        idx_in_all = None
        for i, t in enumerate(all_tokens):
            if t.idx == ref_side_token.idx and t.nid == ref_side_token.nid:
                idx_in_all = i
                break
        if idx_in_all is None:
            return False

        if none_side == 'end':
            # 向右找下一个 ref token, 同时检查之间是否有 pan
            next_ref = None
            between_has_pan = False
            for t in all_tokens[idx_in_all + 1:]:
                if t.sr_tag == 0:
                    next_ref = t
                    break
                between_has_pan = True
            if next_ref is None:
                return False  # 右侧无 ref
            if between_has_pan:
                return False  # 之间夹了 pan, 不是纯 ref 跳过
            # 检查 id 数字差
            a_id = self._parse_node_id('>' + ref_side_token.nid)
            b_id = self._parse_node_id('>' + next_ref.nid)
            if a_id is None or b_id is None:
                return False
            return (b_id - a_id) > 1
        else:  # 'start'
            # 向左找上一个 ref token
            prev_ref = None
            between_has_pan = False
            for t in reversed(all_tokens[:idx_in_all]):
                if t.sr_tag == 0:
                    prev_ref = t
                    break
                between_has_pan = True
            if prev_ref is None:
                return False
            if between_has_pan:
                return False
            a_id = self._parse_node_id('>' + prev_ref.nid)
            b_id = self._parse_node_id('>' + ref_side_token.nid)
            if a_id is None or b_id is None:
                return False
            return (b_id - a_id) > 1

    def _project_sub_path(self, sub_tokens_str: List[str]) -> List[Tuple[str, int, int, int]]:
        """
        投影子路径到 chm13.
        返回: [(token_str, chm13_start, chm13_end, sr_tag), ...]

        与 subpath_locator.project_path_to_chm13 同样的规则:
          - ref: [offset, offset+LN]
          - pan: 用 SVPG 公式 (next_ref.offset - 累计pan长度)
        """
        all_tokens = self._locator.project_path_to_chm13(sub_tokens_str)
        return [(t.token_str, t.chm13_start, t.chm13_end, t.sr_tag) for t in all_tokens]

    def _detect_shortcut_in_subpath(self, sub_tokens_str: List[str]) -> Dict[str, Any]:
        """
        检测子路径内是否有跳过节点

        规则: 子路径内相邻 token 都是 ref token 时，比较它们的节点 ID:
              - 提取 ID 数字部分（去掉 's' 前缀，忽略方向符号）
              - 若 id_B == id_A + 1 → 连续，无跳过
              - 否则 → 存在跳过节点（记录跳过的 ID 列表）
              若相邻 token 是 pan / ID 解析失败 → 视为无跳过（保守）

        返回: {'has_shortcut': bool, 'skipped_ids': [int, ...]}
        """
        skipped = []
        prev_id = None
        for tok in sub_tokens_str:
            cur_id = self._parse_node_id(tok)
            if cur_id is None:
                # 非数字 ID → 视为连续（不打断）
                continue
            if prev_id is not None:
                gap = cur_id - prev_id
                if gap == 1:
                    pass  # 连续
                elif gap > 1:
                    # 跳过了中间的 ID
                    for missing in range(prev_id + 1, cur_id):
                        skipped.append(missing)
                # gap < 0 (ID 回退) → 也视为跳过（异常 case）
                elif gap < 0:
                    skipped.append(cur_id)
            prev_id = cur_id
        return {
            'has_shortcut': len(skipped) > 0,
            'skipped_ids': skipped,
        }

    @staticmethod
    def _parse_node_id(token_str: str) -> Optional[int]:
        """解析 path token 的节点 ID 数字部分（如 '>s12345' → 12345）。
        解析失败返回 None（视为连续）。"""
        nid = token_str[1:]  # 去掉方向符
        # 兼容 's12345' 和 'sUTG12345' 之类带前缀
        m = re.match(r'^s(\d+)$', nid)
        if m:
            return int(m.group(1))
        # 其他非纯数字 ID 视为连续
        return None

    def _parse_cg_into_ops(self, cigar: str) -> List[Tuple[str, int, int, int]]:
        """
        把 cg 串解析成 op 列表.

        返回: [(op, length, read_pos_start, read_pos_end), ...]
          其中 read_pos 是 op 在 read 上的累计起点（read_pos_end 是 read 上的结束位置，不含）。

        I 操作只推进 read，D 只推进 ref（这里只关心 read 坐标，所以 D 的 read 区间长度为 0）。
        """
        ops = []
        read_pos = 0
        parsed = CIGAR_PATTERN.findall(cigar)
        for length_str, op in parsed:
            length = int(length_str)
            if op in ('M', '=', 'X'):
                ops.append((op, length, read_pos, read_pos + length))
                read_pos += length
            elif op == 'I':
                ops.append((op, length, read_pos, read_pos + length))
                read_pos += length
            elif op == 'D':
                # D 不推进 read，所以 read 区间长度为 0；但记录位置便于后续扩展
                ops.append((op, length, read_pos, read_pos))
                # read_pos 不变
            # 其他 op (S/H/P/N) 忽略
        return ops

    def _find_big_indels_in_read_range(
            self, cg_ops: List[Tuple[str, int, int, int]],
            read_start: int, read_end: int,
            threshold: int
    ) -> List[Tuple[str, int, int]]:
        """
        找出 cg 操作列表中落在 [read_start, read_end) 内且 length ≥ threshold 的 I / D.

        返回: [(op, length, read_pos), ...] —— 长度按"完整 op 长度"（如果 op 部分重叠区间也算）。
        """
        result = []
        for op, length, rs, re_ in cg_ops:
            if op not in ('I', 'D'):
                continue
            if length < threshold:
                continue
            # op 与 read 区间是否有交集
            if re_ <= read_start or rs >= read_end:
                continue
            result.append((op, length, rs))
        return result

    def _map_chm13_to_read(
            self, chm13_start: int, chm13_end: int,
            gaf, sub_tokens: List[Tuple[str, int, int, int]],
            sub_start_idx_in_path: int
    ) -> Tuple[Optional[int], Optional[int], str]:
        """
        把 chm13 区间映射到 read 区间.

        思路:
          gaf.path_start = read 在 path 第 0 个 token 上的起点偏移
          子路径在原 path 中的位置 [sub_start_idx_in_path, sub_start_idx_in_path + len(sub_tokens) - 1]
          子路径第 i 个 token 在 read 上的累计起点 =
              gaf.path_start + Σ(子路径前 i 个 token 中 'ref / pan' 在 read 上的累计长度)

        但更简单实用的近似:
          子路径在 read 上的总长度 = query_length - 2*clipped（不算 clipped，因为我们没解析它）
          子路径 chm13 跨度 = chm13_end - chm13_start
          子路径内任一 chm13 位置的 read 偏移 =
              (chm13 位置 - sub_path_start) * (子路径 read 长度 / 子路径 chm13 跨度)
          + read 在子路径起点的偏移 = gaf.path_start + 子路径第 0 个 token 之前的 read 长度

        实际更精确做法（先实现简化版，后续如有问题再升级）:
          read_in_sub_start = gaf.path_start  (假设子路径第 0 个 token 是 read 在 path 上的起点)
          然后按 chm13 跨度等比例缩放。

        返回: (read_start, read_end, debug_msg)
          失败时返回 (None, None, debug_msg)
        """
        # 取子路径在 read 上的累计区间
        path_start = getattr(gaf, 'path_start', 0) or 0
        query_length = getattr(gaf, 'query_length', 0) or 0

        if not sub_tokens:
            return None, None, 'empty sub_tokens'

        sub_path_start = sub_tokens[0][1]
        sub_path_end = sub_tokens[-1][2]
        sub_chm13_span = sub_path_end - sub_path_start
        if sub_chm13_span <= 0:
            return None, None, f'bad sub chm13 span: {sub_chm13_span}'

        # 单趟扫描 path[0 : sub_start_idx + len(sub_tokens))，同时累加
        #   sub_first_token_read_start（前 sub_start_idx 个 token 的累计 read 长度）
        #   sub_read_total_len（子路径内 token 的累计 read 长度）
        sub_len = len(sub_tokens)
        sub_end_exclusive = sub_start_idx_in_path + sub_len
        accum_before = 0       # 子路径之前累计
        sub_read_total_len = 0  # 子路径内累计
        path = gaf.path
        gfa_node = self.gfa_node
        for i in range(min(sub_end_exclusive, len(path))):
            node = gfa_node.get(path[i][1:])
            if node is None:
                continue
            ln_i = _node_len(node)
            if i < sub_start_idx_in_path:
                accum_before += ln_i
            else:
                sub_read_total_len += ln_i

        sub_first_token_read_start = path_start + accum_before
        if sub_read_total_len <= 0:
            return None, None, f'bad sub read len: {sub_read_total_len}'

        scale = sub_read_total_len / sub_chm13_span

        rel_s = (chm13_start - sub_path_start) * scale
        rel_e = (chm13_end - sub_path_start) * scale

        read_start = int(sub_first_token_read_start + rel_s)
        read_end = int(sub_first_token_read_start + rel_e)

        # 裁剪到 query_length
        read_start = max(0, min(read_start, query_length))
        read_end = max(0, min(read_end, query_length))

        debug = (
            f'sub_path chm13=[{sub_path_start}, {sub_path_end}) '
            f'read_total={sub_read_total_len} scale={scale:.4f} '
            f'-> read=[{read_start}, {read_end})'
        )
        return read_start, read_end, debug


# ============================================================
# SubPathJudgeLegacy —— ONT 模式判据（A/B 规则）
# ============================================================

class SubPathJudgeLegacy(SubPathJudge):
    """子路径 TP/FP 判据器（单 read，ONT 模式，老版 A/B 规则）

    用途（2026-10-08 用户实测决策）:
      老版 A/B 判据在 ONT 数据集上表现较好，作为 --seq-platform ont 的判据器。
      判据逻辑照搬 backup/subpath_judge.py（2026-07-14 版）:
        A.  子路径含 pan 节点 → TP_PATH_PAN_EVIDENCE
        B.1 子路径全 ref + ID 不连续（跳过节点）→ TP_PATH_SHORTCUT_EVIDENCE
        B.2 子路径全 ref + 无跳过 + cg 串 ≥45bp I/D → TP / 无 → FP

    与新版判据的关键差异:
      - 考察对象是 locator 定位的子路径（配合 padding_bp=200 宽窗口），
        不是 body 区间在整条 path 上的几何
      - "含 pan 即 TP"（A 规则宽松）——新版已废除该规则
      - 不使用 svtype/svlen
      - cg 串大 I/D 是主力判定通道——新版仅作规则 4 兜底

    继承复用: _get_sr / _project_sub_path / _detect_shortcut_in_subpath /
              _parse_node_id / _parse_cg_into_ops / _find_big_indels_in_read_range /
              _map_chm13_to_read（两版这些函数逐字节相同）

    使用示例:
      from subpath_judge import SubPathJudgeLegacy
      judge = SubPathJudgeLegacy(gfa_node)
      result = judge.judge_read(gaf, sub_path_idx=(s, e),
                                call_start=..., call_end=...)
    """

    def judge_read(self, gaf, sub_path_idx: Tuple[int, int],
                   call_start: int, call_end: int,
                   svtype: str = '', svlen: int = 0) -> JudgeResult:
        """
        判单条 read 的子路径 TP/FP（老版 A/B 规则，ONT 模式）

        参数:
          gaf / sub_path_idx / call_start / call_end: 同 SubPathJudge.judge_read
          svtype / svlen: 仅为统一调用签名保留，老版判据不使用（忽略）

        返回:
          JudgeResult
        """
        # 0. 基础校验（sub_path_idx 必须合法——A/B 判据完全依赖子路径索引）
        if not gaf.path:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_EMPTY_PATH',
                detail='GAF path 为空'
            )
        if sub_path_idx is None:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_BAD_SUBPATH_IDX',
                detail='老版判据依赖 sub_path_idx，但传入 None'
            )
        start_idx, end_idx = sub_path_idx
        if start_idx < 0 or end_idx < 0 or start_idx > end_idx:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_BAD_SUBPATH_IDX',
                detail=f'sub_path_idx=({start_idx}, {end_idx}) 不合法'
            )
        if end_idx >= len(gaf.path):
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_SUBPATH_OUT_OF_PATH',
                detail=f'end_idx={end_idx} >= len(path)={len(gaf.path)}'
            )

        node_list = gaf.path
        sub_tokens_str = node_list[start_idx:end_idx + 1]

        # 1. 投影子路径到 chm13
        sub_tokens = self._project_sub_path(sub_tokens_str)

        # 2. 统计 has_pan
        has_pan = any(self._get_sr(t) > 0 for t in sub_tokens_str)

        # 3. 取子路径 chm13 范围
        sub_path_start = sub_tokens[0][1]
        sub_path_end = sub_tokens[-1][2]

        # 4. call 在子路径内的部分（半开区间求交）
        call_in_sub_start = max(call_start, sub_path_start)
        call_in_sub_end = min(call_end, sub_path_end)

        base = JudgeResult(
            verdict='UNKNOWN',
            reason='',
            has_pan=has_pan,
            sub_path_start=sub_path_start,
            sub_path_end=sub_path_end,
            call_in_sub_start=call_in_sub_start if call_in_sub_end > call_in_sub_start else None,
            call_in_sub_end=call_in_sub_end if call_in_sub_end > call_in_sub_start else None,
        )

        # 5. A 分支：含 pan 节点 → TP
        if has_pan:
            base.verdict = 'TP'
            base.reason = 'TP_PATH_PAN_EVIDENCE'
            base.detail = (
                f'子路径含 pan 节点 → TP. 子路径 chm13=[{sub_path_start}, {sub_path_end}), '
                f'call=[{call_start}, {call_end})'
            )
            return base

        # 6. B 分支：全 ref
        # 6.1 检测跳过节点
        shortcut = self._detect_shortcut_in_subpath(sub_tokens_str)
        if shortcut['has_shortcut']:
            base.verdict = 'TP'
            base.reason = 'TP_PATH_SHORTCUT_EVIDENCE'
            base.has_shortcut = True
            base.detail = (
                f'子路径全 ref 且存在跳过节点 → TP. 跳过 ID: {shortcut["skipped_ids"]}, '
                f'子路径 chm13=[{sub_path_start}, {sub_path_end})'
            )
            return base

        # 6.2 扫 cg 串
        # call_in_sub 为空（call 完全在子路径外）→ UNKNOWN
        if call_in_sub_end <= call_in_sub_start:
            base.verdict = 'UNKNOWN'
            base.reason = 'UNKNOWN_CALL_OUTSIDE_SUBPATH'
            base.detail = (
                f'call=[{call_start}, {call_end}) 与子路径 chm13=[{sub_path_start}, '
                f'{sub_path_end}) 不相交'
            )
            return base

        # 把 call_in_sub 映射到 read 区间
        read_start, read_end, map_debug = self._map_chm13_to_read(
            call_in_sub_start, call_in_sub_end, gaf, sub_tokens, start_idx
        )
        if read_start is None:
            base.verdict = 'UNKNOWN'
            base.reason = 'UNKNOWN_READ_MAPPING_FAILED'
            base.detail = f'call→read 映射失败: {map_debug}'
            return base

        # 解析 cg 串，找 call 区间内的大 I/D
        cigar = getattr(gaf, 'cigar', '') or ''
        cg_ops = self._parse_cg_into_ops(cigar)

        big_indels = self._find_big_indels_in_read_range(
            cg_ops, read_start, read_end, self.big_indel_threshold
        )
        base.big_indels = big_indels

        if big_indels:
            ops_str = ', '.join(f'{op}{ln}@{rp}' for op, ln, rp in big_indels)
            base.verdict = 'TP'
            base.reason = 'TP_PATH_BIG_ID_EVIDENCE'
            base.detail = (
                f'子路径全 ref 无跳过 + cg 在 read=[{read_start}, {read_end}) '
                f'内有 ≥{self.big_indel_threshold}bp 的 I/D → TP. 大操作: {ops_str}'
            )
        else:
            base.verdict = 'FP'
            base.reason = 'FP_PATH_NO_EVIDENCE'
            base.detail = (
                f'子路径全 ref 无跳过 + cg 在 read=[{read_start}, {read_end}) '
                f'内无 ≥{self.big_indel_threshold}bp 的 I/D → FP'
            )
        return base


# =============================================================================
# 单元测试（HiFi 6 条规则 17 条 + ONT A/B 5 条）
# =============================================================================

def run_test_cases():
    """运行测试用例验证判据正确性（双平台: HiFi 17 条 + ONT Legacy 5 条）"""

    class MockNode:
        def __init__(self, nid, offset, ln, sr):
            self.nid = nid
            self.offset = offset
            self.len = ln
            self.sr = sr

    class MockGaf:
        def __init__(self, path, path_start=0, query_length=20000, cigar=''):
            self.path = path
            self.path_start = path_start
            self.query_length = query_length
            self.cigar = cigar

    # ================= HiFi 模式: SubPathJudge（6 条规则 17 条） =================

    # ---- Test 1: 全 ref + 无跳过 + 无大 I/D → 规则4 fallback → FP ----
    print("=" * 60)
    print("Test 1: [HiFi] 规则4 fallback: 全 ref + 无跳过 + 无大 I/D → FP")
    gfa_node = {
        's3': MockNode('s3', 3000, 5000, 0),     # [3000, 8000)
        's4': MockNode('s4', 8000, 3000, 0),     # [8000, 11000)
        's5': MockNode('s5', 11000, 4000, 0),    # [11000, 15000)
    }
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='100=100=100=100=100=100=100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 2: 全 ref + 无跳过 + 有 50bp D → 规则4 fallback → TP ----
    print("\n" + "=" * 60)
    print("Test 2: [HiFi] 规则4 fallback: 全 ref + 50bp D → TP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='2050=50D100=100=100=100=100=100=100=100=100=100=100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_BIG_ID_EVIDENCE', \
        f'Expected TP/TP_PATH_BIG_ID_EVIDENCE, got {r.verdict}/{r.reason}'
    assert any(op == 'D' and ln >= 45 for op, ln, _ in r.big_indels)
    print("  PASSED")

    # ---- Test 3: 全 ref + 无跳过 + 大 D 在 call 外 → 规则4 fallback → FP ----
    print("\n" + "=" * 60)
    print("Test 3: [HiFi] 规则4 fallback: 大 D 在 call 外 → FP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='50D300=200=200=200=200=200=200=200=200=200=200=200=200=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 4: 规则 3 完善版: 两端 ref 严格覆盖 + 子路径含 ref 跳过 → TP ----
    print("\n" + "=" * 60)
    print("Test 4: [HiFi] 规则3完善版: s3→s5 跳过 s4 + 两端 ref 严格覆盖 → TP")
    gfa_node2 = {
        's3': MockNode('s3', 3000, 5000, 0),     # [3000, 8000)
        's4': MockNode('s4', 8000, 3000, 0),     # [8000, 11000)
        's5': MockNode('s5', 11000, 4000, 0),    # [11000, 15000)
    }
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1), call_start=5000, call_end=12000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 5: 规则 5 DEL: body 完全落入 ref-ref gap → TP ----
    print("\n" + "=" * 60)
    print("Test 5: [HiFi] 规则5(DEL): body 完全落入 ref-ref gap → TP_PATH_SHORTCUT_EVIDENCE")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=8500, call_end=9500,
                          svtype='DEL', svlen=1000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 6: 规则 5 INS: body 完全落入 ref-ref gap → FP ----
    print("\n" + "=" * 60)
    print("Test 6: [HiFi] 规则5(INS): body 完全落入 ref-ref gap → FP_PATH_NO_EVIDENCE")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=8500, call_end=8501,
                          svtype='INS', svlen=1)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 7: 规则 6: body 整体在 path ref 跨度外 → FP ----
    print("\n" + "=" * 60)
    print("Test 7: [HiFi] 规则6: body 完全在 path ref 跨度外 → FP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'], cigar='100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=20000, call_end=21000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 8: 规则 7 INS 长度匹配: pan run ≈ svlen → TP ----
    print("\n" + "=" * 60)
    print("Test 8: [HiFi] 规则7: INS + pan run 长度匹配 (ratio=0.12) → TP")
    gfa_node_pan = {
        's3': MockNode('s3', 3000, 5000, 0),     # [3000, 8000)
        's100': MockNode('s100', 0, 100, 1),     # pan, ln=100
        's101': MockNode('s101', 0, 50, 1),      # pan, ln=50
        's5': MockNode('s5', 11000, 4000, 0),    # [11000, 15000)
    }
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=7500, call_end=8200,
                          svtype='INS', svlen=170)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_PAN_LENGTH_MATCH', \
        f'Expected TP/TP_PATH_PAN_LENGTH_MATCH, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 9: 规则 7 INS 长度不匹配: pan run ≫ svlen → FP ----
    print("\n" + "=" * 60)
    print("Test 9: [HiFi] 规则7: INS + pan run 长度不匹配 (ratio=0.91) → FP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=7500, call_end=8200,
                          svtype='INS', svlen=13)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 10: 规则 8 DEL: 混合端点 + gap 由 ref 跳过造成 → TP ----
    print("\n" + "=" * 60)
    print("Test 10: [HiFi] 规则8: DEL + None 端所在 gap 由 ref 跳过造成 → TP")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=7900, call_end=8500,
                          svtype='DEL', svlen=600)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 11: 规则 8 DEL: gap 由 pan 造成（留白 C） → UNKNOWN ----
    print("\n" + "=" * 60)
    print("Test 11: [HiFi] 规则8 留白: DEL + None 端所在 gap 由 pan 造成 → UNKNOWN")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=7900, call_end=8200,
                          svtype='DEL', svlen=300)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN' and r.reason == 'UNKNOWN_MIXED_ENDPOINT_DEL_NOT_REF_SKIP', \
        f'Expected UNKNOWN/UNKNOWN_MIXED_ENDPOINT_DEL_NOT_REF_SKIP, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 12: 规则 7 INS 反向（call_start 在 gap, call_end 在 ref）→ TP ----
    print("\n" + "=" * 60)
    print("Test 12: [HiFi] 规则7 反向: call_start 在 gap, call_end 在 ref → TP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=9000, call_end=12000,
                          svtype='INS', svlen=170)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_PAN_LENGTH_MATCH', \
        f'Expected TP/TP_PATH_PAN_LENGTH_MATCH, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 13: 规则 2: 两端同 ref → FP ----
    print("\n" + "=" * 60)
    print("Test 13: [HiFi] 规则2: 两端 ref 同节点 → FP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=4000, call_end=5000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 14: 规则 3 完善版 OR: 含 pan（即便无 ref 跳过）→ TP ----
    print("\n" + "=" * 60)
    print("Test 14: [HiFi] 规则3完善版: 两端 ref 不同 + 子路径含 pan → TP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3), call_start=6000, call_end=11500)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 15: 留白: call 完全落入 gap（非 DEL） → 规则 5 FP（无 svtype） ----
    print("\n" + "=" * 60)
    print("Test 15: [HiFi] 留白B 边界: body 完全落入 gap 但无 svtype → 规则5 → FP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3), call_start=8200, call_end=10500)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 16: 留白 C: DEL + 混合端点 + gap 由 pan 造成 → UNKNOWN ----
    print("\n" + "=" * 60)
    print("Test 16: [HiFi] 留白C（重复 Test 11）")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=7900, call_end=8200,
                          svtype='DEL', svlen=300)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN', f'Expected UNKNOWN, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 17: 留白: 混合端点 + svtype 其它（如 INV）→ UNKNOWN ----
    print("\n" + "=" * 60)
    print("Test 17: [HiFi] 留白: 混合端点 + svtype=INV → UNKNOWN")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=7900, call_end=8500,
                          svtype='INV', svlen=600)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN' and r.reason == 'UNKNOWN_MIXED_ENDPOINT_UNSUPPORTED_SVTYPE', \
        f'Expected UNKNOWN/UNKNOWN_MIXED_ENDPOINT_UNSUPPORTED_SVTYPE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ============ ONT 模式: SubPathJudgeLegacy（A/B 规则 5 条） ============

    # ---- Test 18 (Legacy 1): 全 ref + 无跳过 + 无大 I/D → FP_PATH_NO_EVIDENCE ----
    print("\n" + "=" * 60)
    print("Test 18: [ONT Legacy] 全 ref + 无跳过 + 无大 I/D → FP_PATH_NO_EVIDENCE")
    judge_l = SubPathJudgeLegacy(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='100=100=100=100=100=100=100=100=100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 19 (Legacy 2): 全 ref + 无跳过 + 有 50bp D → TP_PATH_BIG_ID_EVIDENCE ----
    print("\n" + "=" * 60)
    print("Test 19: [ONT Legacy] 全 ref + 50bp D → TP_PATH_BIG_ID_EVIDENCE")
    judge_l = SubPathJudgeLegacy(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='2050=50D100=100=100=100=100=100=100=100=100=100=100=100=100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_BIG_ID_EVIDENCE', \
        f'Expected TP/TP_PATH_BIG_ID_EVIDENCE, got {r.verdict}/{r.reason}'
    assert any(op == 'D' and ln >= 45 for op, ln, _ in r.big_indels), \
        f'Expected big D (≥45bp) in big_indels, got {r.big_indels}'
    print("  PASSED")

    # ---- Test 20 (Legacy 3): A 规则: 子路径含 pan → TP_PATH_PAN_EVIDENCE ----
    print("\n" + "=" * 60)
    print("Test 20: [ONT Legacy] A 规则: 子路径含 pan → TP_PATH_PAN_EVIDENCE")
    gfa_node3 = {
        's3': MockNode('s3', 3000, 5000, 0),
        's238062': MockNode('s238062', 999999, 100, 1),  # pan
        's5': MockNode('s5', 11000, 4000, 0),
    }
    judge_l = SubPathJudgeLegacy(gfa_node3)
    gaf = MockGaf(['>s3', '>s238062', '>s5'], cigar='100=100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=8000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_PAN_EVIDENCE', \
        f'Expected TP/TP_PATH_PAN_EVIDENCE, got {r.verdict}/{r.reason}'
    assert r.has_pan is True
    print("  PASSED")

    # ---- Test 21 (Legacy 4): B.1 规则: 全 ref + s3→s5 跳过 s4 → TP_PATH_SHORTCUT_EVIDENCE ----
    print("\n" + "=" * 60)
    print("Test 21: [ONT Legacy] B.1 规则: s3→s5 跳过 s4 → TP_PATH_SHORTCUT_EVIDENCE")
    judge_l = SubPathJudgeLegacy(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 1), call_start=5000, call_end=8000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    assert r.has_shortcut is True and '4' in r.detail, \
        f'Expected skipped id 4 mentioned, got {r.detail}'
    print("  PASSED")

    # ---- Test 22 (Legacy 5): call 完全在子路径外 → UNKNOWN_CALL_OUTSIDE_SUBPATH ----
    print("\n" + "=" * 60)
    print("Test 22: [ONT Legacy] call 完全在子路径外 → UNKNOWN_CALL_OUTSIDE_SUBPATH")
    judge_l = SubPathJudgeLegacy(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'], cigar='100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 2), call_start=20000, call_end=21000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN' and r.reason == 'UNKNOWN_CALL_OUTSIDE_SUBPATH', \
        f'Expected UNKNOWN/UNKNOWN_CALL_OUTSIDE_SUBPATH, got {r.verdict}/{r.reason}'
    print("  PASSED")

    # ---- Test 23 (加验): 同一“含 pan”case 两判据器结果差异 ----
    # （HiFi 规则5: INS body 落 gap → FP；ONT A 规则: 子路径含 pan → TP）
    # 体现两套判据语义差异，锁住双平台设计意图
    print("\n" + "=" * 60)
    print("Test 23: [双平台对照] 同 case: HiFi 判 FP / ONT Legacy 判 TP")
    judge_hifi = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r_hifi = judge_hifi.judge_read(gaf, sub_path_idx=(0, 3),
                                    call_start=8500, call_end=8501,
                                    svtype='INS', svlen=1)
    judge_ont = SubPathJudgeLegacy(gfa_node_pan)
    r_ont = judge_ont.judge_read(gaf, sub_path_idx=(0, 3),
                                  call_start=8500, call_end=8501,
                                  svtype='INS', svlen=1)
    print(f"  HiFi verdict={r_hifi.verdict} reason={r_hifi.reason}")
    print(f"  ONT verdict={r_ont.verdict} reason={r_ont.reason}")
    assert r_hifi.verdict == 'FP', f'Expected HiFi FP, got {r_hifi.verdict}/{r_hifi.reason}'
    assert r_ont.verdict == 'TP' and r_ont.reason == 'TP_PATH_PAN_EVIDENCE', \
        f'Expected ONT TP/TP_PATH_PAN_EVIDENCE, got {r_ont.verdict}/{r_ont.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("All test cases passed! (HiFi 17 + ONT Legacy 5 + 双平台对照 1 = 23)")


if __name__ == '__main__':
    run_test_cases()
