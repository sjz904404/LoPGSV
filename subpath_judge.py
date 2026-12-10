"""Variant criteria.

Given the GAF alignment of one read and the interval of a variant call,
decides whether the read supports the variant (true positive) or contradicts
it (false positive).

Two sets of criteria are available and selected with --seq-platform:

``SubPathJudge`` (hifi)
    Six rules on the geometry of the call body against the span of the path.
``SubPathJudgeLegacy`` (ont)
    Two rules (A/B) on the composition of the sub-path: a pan node or a
    skipped reference node is evidence for the variant, otherwise the cigar
    string decides.

Both give UNKNOWN when the evidence is insufficient; UNKNOWN is kept.
"""

import re
import os
import sys
from dataclasses import dataclass, field
from typing import List, Tuple, Optional, Dict, Any

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from subpath_locator import SubPathLocator, _node_offset, _node_len, _node_sr

DEFAULT_BIG_INDEL_THRESHOLD = 45

CIGAR_PATTERN = re.compile(r'(\d+)([MIDNSHP=X])')

DIR_FORWARD = '+'
DIR_REVERSE = '-'


@dataclass
class JudgeResult:
    verdict: str
    reason: str
    detail: str = ''
    has_pan: bool = False
    has_shortcut: bool = False
    big_indels: List[Tuple[str, int, int]] = field(default_factory=list)
    sub_path_start: Optional[int] = None
    sub_path_end: Optional[int] = None
    call_in_sub_start: Optional[int] = None
    call_in_sub_end: Optional[int] = None


class SubPathJudge:

    def __init__(self, gfa_node: Dict[str, Any],
                 big_indel_threshold: int = DEFAULT_BIG_INDEL_THRESHOLD,
                 sub_path_locator=None):
        self.gfa_node = gfa_node
        self.big_indel_threshold = big_indel_threshold
        if sub_path_locator is not None:
            self._locator = sub_path_locator
        else:
            self._locator = SubPathLocator(gfa_node)


    def judge_read(self, gaf, sub_path_idx: Tuple[int, int],
                   call_start: int, call_end: int,
                   svtype: str = '', svlen: int = 0) -> JudgeResult:
        if not gaf.path:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_EMPTY_PATH',
                detail='GAF path is empty'
            )
        if sub_path_idx is None:
            start_idx, end_idx = None, None
            sub_tokens_str = None
        else:
            start_idx, end_idx = sub_path_idx
            if start_idx < 0 or end_idx < 0 or start_idx > end_idx:
                return JudgeResult(
                    verdict='UNKNOWN',
                    reason='UNKNOWN_BAD_SUBPATH_IDX',
                    detail=f'sub_path_idx=({start_idx}, {end_idx}) is invalid'
                )
            if end_idx >= len(gaf.path):
                return JudgeResult(
                    verdict='UNKNOWN',
                    reason='UNKNOWN_SUBPATH_OUT_OF_PATH',
                    detail=f'end_idx={end_idx} >= len(path)={len(gaf.path)}'
                )
            sub_tokens_str = gaf.path[start_idx:end_idx + 1]

        node_list = gaf.path

        all_tokens = self._locator.project_path_to_chm13(node_list)
        ref_tokens_all = [t for t in all_tokens if t.sr_tag == 0]
        if ref_tokens_all:
            path_min, path_max = ref_tokens_all[0].chm13_start, ref_tokens_all[-1].chm13_end
        else:
            path_min, path_max = 0, 0

        if path_min > 0 and (call_end <= path_min or call_start >= path_max):
            return JudgeResult(
                verdict='FP',
                reason='FP_PATH_NO_EVIDENCE',
                detail=(
                    f'Rule 6: body=[{call_start},{call_end}) lies entirely '
                    f'outside the path ref span [{path_min},{path_max}) '
                    f'(flush against the edge -> FP)'
                ),
            )

        ref_gaps = self._find_ref_gaps(ref_tokens_all)
        for gap_info in ref_gaps:
            gap_start, gap_end = gap_info[0], gap_info[1]
            if gap_start <= call_start and call_end <= gap_end:
                if svtype == 'DEL':
                    return JudgeResult(
                        verdict='TP',
                        reason='TP_PATH_SHORTCUT_EVIDENCE',
                        detail=(
                            f'Rule 5 (DEL->TP): body=[{call_start},{call_end}) '
                            f'falls entirely into gap=[{gap_start},{gap_end})'
                        ),
                    )
                else:
                    return JudgeResult(
                        verdict='FP',
                        reason='FP_PATH_NO_EVIDENCE',
                        detail=(
                            f'Rule 5 ({svtype or "?"}->FP): '
                            f'body=[{call_start},{call_end}) '
                            f'falls entirely into gap=[{gap_start},{gap_end})'
                        ),
                    )

        start_token = self._find_strict_cover(ref_tokens_all, call_start)
        end_token = self._find_strict_cover(ref_tokens_all, call_end)

        if start_token is not None and end_token is not None:
            if start_token.idx == end_token.idx:
                return JudgeResult(
                    verdict='FP',
                    reason='FP_PATH_NO_EVIDENCE',
                    detail=(
                        f'Rule 2: both ends fall into the same ref node '
                        f'{start_token.nid} '
                        f'[{start_token.chm13_start},{start_token.chm13_end}) '
                        f'-> FP'
                    ),
                )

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
                base.verdict = 'TP'
                base.reason = 'TP_PATH_SHORTCUT_EVIDENCE'
                base.has_shortcut = shortcut['has_shortcut']
                base.detail = (
                    f'Rule 3: the two ends are on different refs + the '
                    f'subpath contains pan={has_pan_sub} or '
                    f'skipped node={shortcut["has_shortcut"]} -> TP. '
                    f'subpath chm13='
                    f'[{sub_path_start},{sub_path_end})'
                )
                return base

            if call_in_sub_end <= call_in_sub_start:
                base.verdict = 'UNKNOWN'
                base.reason = 'UNKNOWN_CALL_OUTSIDE_SUBPATH'
                base.detail = (
                    f'Rule 4: the two ends are on different refs + the subpath '
                    f'chm13=[{sub_path_start},'
                    f'{sub_path_end}) does not intersect the body '
                    f'[{call_start},{call_end})'
                )
                return base

            read_start, read_end, map_debug = self._map_chm13_to_read(
                call_in_sub_start, call_in_sub_end, gaf, sub_tokens, s_idx
            )
            if read_start is None:
                base.verdict = 'UNKNOWN'
                base.reason = 'UNKNOWN_READ_MAPPING_FAILED'
                base.detail = f'call->read mapping failed: {map_debug}'
                return base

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
                    f'Rule 4 fallback: the subpath is all ref without a '
                    f'skipped node + the cg has an I/D of '
                    f'>={self.big_indel_threshold}bp within '
                    f'read=[{read_start}, {read_end}) -> TP. '
                    f'Large operations: {ops_str}'
                )
            else:
                base.verdict = 'FP'
                base.reason = 'FP_PATH_NO_EVIDENCE'
                base.detail = (
                    f'Rule 4 fallback: the subpath is all ref without a '
                    f'skipped node + the cg has no I/D of '
                    f'>={self.big_indel_threshold}bp within '
                    f'read=[{read_start}, {read_end}) -> FP'
                )
            return base

        if (start_token is None) ^ (end_token is None):
            none_side = 'start' if start_token is None else 'end'
            ref_side_token = end_token if start_token is None else start_token

            if svtype == 'INS':
                pan_run_len = self._find_pan_run_length(
                    node_list, all_tokens, ref_side_token, none_side
                )
                if pan_run_len is None or svlen <= 0:
                    return JudgeResult(
                        verdict='UNKNOWN',
                        reason='UNKNOWN_MIXED_ENDPOINT_NO_PAN_RUN',
                        detail=(
                            f'Rule 7: svtype=INS but the None end has no pan '
                            f'run (pan_run_len={pan_run_len}, svlen={svlen})'
                        ),
                    )
                ratio = abs(pan_run_len - svlen) / max(pan_run_len, svlen)
                if ratio <= 0.3:
                    return JudgeResult(
                        verdict='TP',
                        reason='TP_PATH_PAN_LENGTH_MATCH',
                        detail=(
                            f'Rule 7: INS + pan run length={pan_run_len}, '
                            f'svlen={svlen}, '
                            f'ratio={ratio:.3f} <= 0.3 -> TP'
                        ),
                    )
                return JudgeResult(
                    verdict='FP',
                    reason='FP_PATH_NO_EVIDENCE',
                    detail=(
                        f'Rule 7: INS + pan run length={pan_run_len}, '
                        f'svlen={svlen}, '
                        f'ratio={ratio:.3f} > 0.3 -> FP'
                    ),
                )

            if svtype == 'DEL':
                if self._cause_ref_skip(all_tokens, ref_side_token, none_side):
                    return JudgeResult(
                        verdict='TP',
                        reason='TP_PATH_SHORTCUT_EVIDENCE',
                        detail=(
                            f'Rule 8: DEL + the gap at the None end is caused '
                            f'by a ref id gap > 1 -> TP'
                        ),
                    )
                return JudgeResult(
                    verdict='UNKNOWN',
                    reason='UNKNOWN_MIXED_ENDPOINT_DEL_NOT_REF_SKIP',
                    detail=(
                        f'Rule 8: DEL + the gap at the None end is not caused '
                        f'by a ref id gap > 1 (a gap caused by pan is left '
                        f'open) -> UNKNOWN'
                    ),
                )

            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_MIXED_ENDPOINT_UNSUPPORTED_SVTYPE',
                detail=(
                    f'Mixed endpoints + svtype={svtype or "?"} are not '
                    f'supported -> UNKNOWN'
                ),
            )

        return JudgeResult(
            verdict='UNKNOWN',
            reason='UNKNOWN_BOTH_ENDPOINTS_UNCOVERED',
            detail=(
                f'Neither end is strictly covered by a ref -> UNKNOWN. '
                f'path ref span '
                f'[{path_min},{path_max}), body=[{call_start},{call_end})'
            ),
        )


    def _get_sr(self, token_str: str) -> int:
        nid = token_str[1:]
        node = self.gfa_node.get(nid)
        if node is None:
            return 0
        return _node_sr(node)

    def _find_strict_cover(self, ref_tokens, target: int):
        for token in ref_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token
        return None

    def _find_ref_gaps(self, ref_tokens):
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
        ref_idx_in_all = None
        for i, t in enumerate(all_tokens):
            if t.idx == ref_side_token.idx and t.nid == ref_side_token.nid:
                ref_idx_in_all = i
                break
        if ref_idx_in_all is None:
            return 0

        if none_side == 'end':
            pan_run = 0
            for t in all_tokens[ref_idx_in_all + 1:]:
                if t.sr_tag == 0:
                    break
                pan_run += t.ln
            return pan_run
        else:
            pan_run = 0
            for t in reversed(all_tokens[:ref_idx_in_all]):
                if t.sr_tag == 0:
                    break
                pan_run += t.ln
            return pan_run

    def _cause_ref_skip(self, all_tokens, ref_side_token, none_side: str) -> bool:
        idx_in_all = None
        for i, t in enumerate(all_tokens):
            if t.idx == ref_side_token.idx and t.nid == ref_side_token.nid:
                idx_in_all = i
                break
        if idx_in_all is None:
            return False

        if none_side == 'end':
            next_ref = None
            between_has_pan = False
            for t in all_tokens[idx_in_all + 1:]:
                if t.sr_tag == 0:
                    next_ref = t
                    break
                between_has_pan = True
            if next_ref is None:
                return False
            if between_has_pan:
                return False
            a_id = self._parse_node_id('>' + ref_side_token.nid)
            b_id = self._parse_node_id('>' + next_ref.nid)
            if a_id is None or b_id is None:
                return False
            return (b_id - a_id) > 1
        else:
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
        all_tokens = self._locator.project_path_to_chm13(sub_tokens_str)
        return [(t.token_str, t.chm13_start, t.chm13_end, t.sr_tag) for t in all_tokens]

    def _detect_shortcut_in_subpath(self, sub_tokens_str: List[str]) -> Dict[str, Any]:
        skipped = []
        prev_id = None
        for tok in sub_tokens_str:
            cur_id = self._parse_node_id(tok)
            if cur_id is None:
                continue
            if prev_id is not None:
                gap = cur_id - prev_id
                if gap == 1:
                    pass
                elif gap > 1:
                    for missing in range(prev_id + 1, cur_id):
                        skipped.append(missing)
                elif gap < 0:
                    skipped.append(cur_id)
            prev_id = cur_id
        return {
            'has_shortcut': len(skipped) > 0,
            'skipped_ids': skipped,
        }

    @staticmethod
    def _parse_node_id(token_str: str) -> Optional[int]:
        nid = token_str[1:]
        m = re.match(r'^s(\d+)$', nid)
        if m:
            return int(m.group(1))
        return None

    def _parse_cg_into_ops(self, cigar: str) -> List[Tuple[str, int, int, int]]:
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
                ops.append((op, length, read_pos, read_pos))
        return ops

    def _find_big_indels_in_read_range(
            self, cg_ops: List[Tuple[str, int, int, int]],
            read_start: int, read_end: int,
            threshold: int
    ) -> List[Tuple[str, int, int]]:
        result = []
        for op, length, rs, re_ in cg_ops:
            if op not in ('I', 'D'):
                continue
            if length < threshold:
                continue
            if re_ <= read_start or rs >= read_end:
                continue
            result.append((op, length, rs))
        return result

    def _map_chm13_to_read(
            self, chm13_start: int, chm13_end: int,
            gaf, sub_tokens: List[Tuple[str, int, int, int]],
            sub_start_idx_in_path: int
    ) -> Tuple[Optional[int], Optional[int], str]:
        path_start = getattr(gaf, 'path_start', 0) or 0
        query_length = getattr(gaf, 'query_length', 0) or 0

        if not sub_tokens:
            return None, None, 'empty sub_tokens'

        sub_path_start = sub_tokens[0][1]
        sub_path_end = sub_tokens[-1][2]
        sub_chm13_span = sub_path_end - sub_path_start
        if sub_chm13_span <= 0:
            return None, None, f'bad sub chm13 span: {sub_chm13_span}'

        sub_len = len(sub_tokens)
        sub_end_exclusive = sub_start_idx_in_path + sub_len
        accum_before = 0
        sub_read_total_len = 0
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

        read_start = max(0, min(read_start, query_length))
        read_end = max(0, min(read_end, query_length))

        debug = (
            f'sub_path chm13=[{sub_path_start}, {sub_path_end}) '
            f'read_total={sub_read_total_len} scale={scale:.4f} '
            f'-> read=[{read_start}, {read_end})'
        )
        return read_start, read_end, debug


class SubPathJudgeLegacy(SubPathJudge):

    def judge_read(self, gaf, sub_path_idx: Tuple[int, int],
                   call_start: int, call_end: int,
                   svtype: str = '', svlen: int = 0) -> JudgeResult:
        if not gaf.path:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_EMPTY_PATH',
                detail='GAF path is empty'
            )
        if sub_path_idx is None:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_BAD_SUBPATH_IDX',
                detail='the legacy criteria need sub_path_idx, but None was given'
            )
        start_idx, end_idx = sub_path_idx
        if start_idx < 0 or end_idx < 0 or start_idx > end_idx:
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_BAD_SUBPATH_IDX',
                detail=f'sub_path_idx=({start_idx}, {end_idx}) is invalid'
            )
        if end_idx >= len(gaf.path):
            return JudgeResult(
                verdict='UNKNOWN',
                reason='UNKNOWN_SUBPATH_OUT_OF_PATH',
                detail=f'end_idx={end_idx} >= len(path)={len(gaf.path)}'
            )

        node_list = gaf.path
        sub_tokens_str = node_list[start_idx:end_idx + 1]

        sub_tokens = self._project_sub_path(sub_tokens_str)

        has_pan = any(self._get_sr(t) > 0 for t in sub_tokens_str)

        sub_path_start = sub_tokens[0][1]
        sub_path_end = sub_tokens[-1][2]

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

        if has_pan:
            base.verdict = 'TP'
            base.reason = 'TP_PATH_PAN_EVIDENCE'
            base.detail = (
                f'The subpath contains a pan node -> TP. '
                f'subpath chm13=[{sub_path_start}, {sub_path_end}), '
                f'call=[{call_start}, {call_end})'
            )
            return base

        shortcut = self._detect_shortcut_in_subpath(sub_tokens_str)
        if shortcut['has_shortcut']:
            base.verdict = 'TP'
            base.reason = 'TP_PATH_SHORTCUT_EVIDENCE'
            base.has_shortcut = True
            base.detail = (
                f'The subpath is all ref and contains a skipped node -> TP. '
                f'Skipped IDs: {shortcut["skipped_ids"]}, '
                f'subpath chm13=[{sub_path_start}, {sub_path_end})'
            )
            return base

        if call_in_sub_end <= call_in_sub_start:
            base.verdict = 'UNKNOWN'
            base.reason = 'UNKNOWN_CALL_OUTSIDE_SUBPATH'
            base.detail = (
                f'call=[{call_start}, {call_end}) does not intersect the '
                f'subpath chm13=[{sub_path_start}, '
                f'{sub_path_end})'
            )
            return base

        read_start, read_end, map_debug = self._map_chm13_to_read(
            call_in_sub_start, call_in_sub_end, gaf, sub_tokens, start_idx
        )
        if read_start is None:
            base.verdict = 'UNKNOWN'
            base.reason = 'UNKNOWN_READ_MAPPING_FAILED'
            base.detail = f'call->read mapping failed: {map_debug}'
            return base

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
                f'The subpath is all ref without a skipped node + the cg has '
                f'an I/D of >={self.big_indel_threshold}bp within '
                f'read=[{read_start}, {read_end}) -> TP. '
                f'Large operations: {ops_str}'
            )
        else:
            base.verdict = 'FP'
            base.reason = 'FP_PATH_NO_EVIDENCE'
            base.detail = (
                f'The subpath is all ref without a skipped node + the cg has '
                f'no I/D of >={self.big_indel_threshold}bp within '
                f'read=[{read_start}, {read_end}) -> FP'
            )
        return base


def run_test_cases():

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


    print("=" * 60)
    print("Test 1: [HiFi] Rule 4 fallback: all ref + no skipped node + no large I/D -> FP")
    gfa_node = {
        's3': MockNode('s3', 3000, 5000, 0),
        's4': MockNode('s4', 8000, 3000, 0),
        's5': MockNode('s5', 11000, 4000, 0),
    }
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='100=100=100=100=100=100=100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 2: [HiFi] Rule 4 fallback: all ref + 50bp D -> TP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='2050=50D100=100=100=100=100=100=100=100=100=100=100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_BIG_ID_EVIDENCE', \
        f'Expected TP/TP_PATH_BIG_ID_EVIDENCE, got {r.verdict}/{r.reason}'
    assert any(op == 'D' and ln >= 45 for op, ln, _ in r.big_indels)
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 3: [HiFi] Rule 4 fallback: the large D lies outside the call -> FP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='50D300=200=200=200=200=200=200=200=200=200=200=200=200=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 4: [HiFi] Rule 3 refined: s3->s5 skips s4 + both ends strictly covered by a ref -> TP")
    gfa_node2 = {
        's3': MockNode('s3', 3000, 5000, 0),
        's4': MockNode('s4', 8000, 3000, 0),
        's5': MockNode('s5', 11000, 4000, 0),
    }
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1), call_start=5000, call_end=12000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 5: [HiFi] Rule 5 (DEL): the body falls entirely into a ref-ref gap -> TP_PATH_SHORTCUT_EVIDENCE")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=8500, call_end=9500,
                          svtype='DEL', svlen=1000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 6: [HiFi] Rule 5 (INS): the body falls entirely into a ref-ref gap -> FP_PATH_NO_EVIDENCE")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=8500, call_end=8501,
                          svtype='INS', svlen=1)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 7: [HiFi] Rule 6: the body lies entirely outside the path ref span -> FP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'], cigar='100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=20000, call_end=21000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 8: [HiFi] Rule 7: INS + pan run length matches (ratio=0.12) -> TP")
    gfa_node_pan = {
        's3': MockNode('s3', 3000, 5000, 0),
        's100': MockNode('s100', 0, 100, 1),
        's101': MockNode('s101', 0, 50, 1),
        's5': MockNode('s5', 11000, 4000, 0),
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

    print("\n" + "=" * 60)
    print("Test 9: [HiFi] Rule 7: INS + pan run length does not match (ratio=0.91) -> FP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=7500, call_end=8200,
                          svtype='INS', svlen=13)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 10: [HiFi] Rule 8: DEL + the gap at the None end is caused by a ref skip -> TP")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=7900, call_end=8500,
                          svtype='DEL', svlen=600)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 11: [HiFi] Rule 8 boundary: DEL + the gap at the None end is caused by pan -> UNKNOWN")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=7900, call_end=8200,
                          svtype='DEL', svlen=300)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN' and r.reason == 'UNKNOWN_MIXED_ENDPOINT_DEL_NOT_REF_SKIP', \
        f'Expected UNKNOWN/UNKNOWN_MIXED_ENDPOINT_DEL_NOT_REF_SKIP, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 12: [HiFi] Rule 7 boundary: call_start in the gap, call_end on a ref -> TP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=9000, call_end=12000,
                          svtype='INS', svlen=170)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_PAN_LENGTH_MATCH', \
        f'Expected TP/TP_PATH_PAN_LENGTH_MATCH, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 13: [HiFi] Rule 2: both ends on the same ref node -> FP")
    judge = SubPathJudge(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 2), call_start=4000, call_end=5000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 14: [HiFi] Rule 3 refined: the two ends are on different refs + the subpath contains pan -> TP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3), call_start=6000, call_end=11500)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 15: [HiFi] Rule B boundary: the body falls entirely into a gap but svtype is not DEL -> Rule 5 -> FP")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3), call_start=8200, call_end=10500)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 16: [HiFi] Rule C repeats Test 11.")
    judge = SubPathJudge(gfa_node_pan)
    gaf = MockGaf(['>s3', '>s100', '>s101', '>s5'], cigar='100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 3),
                          call_start=7900, call_end=8200,
                          svtype='DEL', svlen=300)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN', f'Expected UNKNOWN, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 17: [HiFi] Criteria: mixed endpoints + svtype=INV -> UNKNOWN")
    judge = SubPathJudge(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=100=')
    r = judge.judge_read(gaf, sub_path_idx=(0, 1),
                          call_start=7900, call_end=8500,
                          svtype='INV', svlen=600)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN' and r.reason == 'UNKNOWN_MIXED_ENDPOINT_UNSUPPORTED_SVTYPE', \
        f'Expected UNKNOWN/UNKNOWN_MIXED_ENDPOINT_UNSUPPORTED_SVTYPE, got {r.verdict}/{r.reason}'
    print("  PASSED")


    print("\n" + "=" * 60)
    print("Test 18: [ONT Legacy] all ref + no skipped node + no large I/D -> FP_PATH_NO_EVIDENCE")
    judge_l = SubPathJudgeLegacy(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'],
                  cigar='100=100=100=100=100=100=100=100=100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 2), call_start=5000, call_end=14000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'FP' and r.reason == 'FP_PATH_NO_EVIDENCE', \
        f'Expected FP/FP_PATH_NO_EVIDENCE, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 19: [ONT Legacy] all ref + 50bp D -> TP_PATH_BIG_ID_EVIDENCE")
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

    print("\n" + "=" * 60)
    print("Test 20: [ONT Legacy] Rule A: the subpath contains pan -> TP_PATH_PAN_EVIDENCE")
    gfa_node3 = {
        's3': MockNode('s3', 3000, 5000, 0),
        's238062': MockNode('s238062', 999999, 100, 1),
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

    print("\n" + "=" * 60)
    print("Test 21: [ONT Legacy] Rule B.1: s3->s5 skips s4 -> TP_PATH_SHORTCUT_EVIDENCE")
    judge_l = SubPathJudgeLegacy(gfa_node2)
    gaf = MockGaf(['>s3', '>s5'], cigar='100=100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 1), call_start=5000, call_end=8000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'TP' and r.reason == 'TP_PATH_SHORTCUT_EVIDENCE', \
        f'Expected TP/TP_PATH_SHORTCUT_EVIDENCE, got {r.verdict}/{r.reason}'
    assert r.has_shortcut is True and '4' in r.detail, \
        f'Expected skipped id 4 mentioned, got {r.detail}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 22: [ONT Legacy] the call does not intersect the subpath -> UNKNOWN_CALL_OUTSIDE_SUBPATH")
    judge_l = SubPathJudgeLegacy(gfa_node)
    gaf = MockGaf(['>s3', '>s4', '>s5'], cigar='100=100=100=')
    r = judge_l.judge_read(gaf, sub_path_idx=(0, 2), call_start=20000, call_end=21000)
    print(f"  verdict={r.verdict} reason={r.reason}")
    assert r.verdict == 'UNKNOWN' and r.reason == 'UNKNOWN_CALL_OUTSIDE_SUBPATH', \
        f'Expected UNKNOWN/UNKNOWN_CALL_OUTSIDE_SUBPATH, got {r.verdict}/{r.reason}'
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test 23: [both platforms] the same case: HiFi says FP / ONT Legacy says TP")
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
    print("All test cases passed! (HiFi 17 + ONT Legacy 5 + both platforms 1 = 23)")


if __name__ == '__main__':
    run_test_cases()
