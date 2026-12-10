"""Sub-path location.

Given the GAF path of one read (reference nodes and pan nodes), locates the
part of that path which covers a variant call.

The locator itself is platform independent; the HiFi/ONT differences are
passed in by the caller through the padding_bp argument.
"""

import sys
import bisect
from dataclasses import dataclass
from typing import List, Tuple, Optional, Dict, Any, Set

_DATACLASS_SLOTS = {'slots': True} if sys.version_info >= (3, 10) else {}

# The layout of a slim GFA node: nid -> (offset, length, sr).
# These positions are shared with sv_pangenome_filter.read_gfa_slim.
GFA_OFFSET = 0
GFA_LEN = 1
GFA_SR = 2


def _node_offset(node) -> int:
    if isinstance(node, tuple):
        return node[GFA_OFFSET]
    return getattr(node, 'offset', 0) or 0


def _node_len(node) -> int:
    if isinstance(node, tuple):
        return node[GFA_LEN]
    return getattr(node, 'len', 0) or 0


def _node_sr(node) -> int:
    if isinstance(node, tuple):
        return node[GFA_SR]
    return getattr(node, 'sr', 0) or 0


@dataclass(**_DATACLASS_SLOTS)
class PathToken:
    idx: int
    nid: str
    strand: str
    token_str: str
    chm13_start: int
    chm13_end: int
    sr_tag: int
    ln: int


class SubPathLocator:

    def __init__(self, gfa_node: Dict[str, Any],
                 all_ref_nodes: Optional[List] = None,
                 gfa_edges: Optional[Set[Tuple[str, str, str, str]]] = None,
                 projection_cache_size: int = 256):
        self.gfa_node = gfa_node
        self.all_ref_nodes = all_ref_nodes or self._build_all_ref_nodes()
        self.gfa_edges = gfa_edges
        self._proj_cache: Dict[Any, Tuple[PathToken, ...]] = {}
        self._proj_cache_max = projection_cache_size
        self._ref_starts = [r[1] for r in self.all_ref_nodes]

    def _build_all_ref_nodes(self) -> List[Tuple[str, int, int]]:
        ref_nodes = []
        for nid, node in self.gfa_node.items():
            if _node_sr(node) == 0:
                start = _node_offset(node)
                end = _node_offset(node) + _node_len(node)
                ref_nodes.append((nid, start, end))
        ref_nodes.sort(key=lambda x: x[1])
        return ref_nodes

    def project_path_to_chm13(self, node_list: List[str]) -> List[PathToken]:
        if self._proj_cache_max <= 0:
            return list(self._project_uncached(node_list))

        key = tuple(node_list)
        cached = self._proj_cache.get(key)
        if cached is not None:
            return list(cached)

        result = tuple(self._project_uncached(node_list))

        if len(self._proj_cache) >= self._proj_cache_max:
            self._proj_cache.clear()
        self._proj_cache[key] = result
        return list(result)

    def _project_uncached(self, node_list: List[str]) -> List[PathToken]:
        raw = []
        for i, tok in enumerate(node_list):
            nid = tok[1:]
            node = self.gfa_node.get(nid)
            if node is None:
                continue
            sr_tag = _node_sr(node)
            ln = _node_len(node)
            raw.append((i, tok, nid, node, sr_tag, ln))

        tmp = [None] * len(raw)
        next_ref_offset = None
        cumulative_pan_len = 0

        for k in range(len(raw) - 1, -1, -1):
            orig_idx, tok, nid, node, sr_tag, ln = raw[k]
            if sr_tag == 0:
                chm13_start = _node_offset(node)
                chm13_end = _node_offset(node) + ln
                next_ref_offset = _node_offset(node)
                cumulative_pan_len = 0
            else:
                if next_ref_offset is None:
                    chm13_start = 0
                    chm13_end = 0
                else:
                    chm13_start = next_ref_offset - cumulative_pan_len - ln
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
        tokens = self.project_path_to_chm13(node_list)
        ref_tokens = [t for t in tokens if t.sr_tag == 0]
        if not ref_tokens:
            return 0, 0
        return ref_tokens[0].chm13_start, ref_tokens[-1].chm13_end

    def locate_sub_path(self, node_list: List[str], call_start: int, call_end: int,
                        padding_bp: int = 0) -> Tuple[int, int, Dict]:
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

        tokens = self.project_path_to_chm13(node_list)
        if not tokens:
            return -1, -1, {**debug_info, 'method': 'empty_path'}

        ref_tokens = [t for t in tokens if t.sr_tag == 0]
        if not ref_tokens:
            ext_start, ext_end, edge_debug = self._extend_via_gfa_edges(node_list)
            debug_info['gfa_edges_debug'] = edge_debug
            if ext_start is not None and ext_end is not None:
                return 0, len(node_list) - 1, {**debug_info, 'method': 'all_pan_gfa_edges'}
            return -1, -1, {**debug_info, 'method': 'no_ref_in_path'}

        start_token = self._find_strict_cover(ref_tokens, padded_start)
        end_token = self._find_strict_cover(ref_tokens, padded_end)

        if start_token and end_token and start_token.idx <= end_token.idx:
            return start_token.idx, end_token.idx, debug_info

        path_left = ref_tokens[0]
        path_right = ref_tokens[-1]
        path_min_start = path_left.chm13_start
        path_max_end = path_right.chm13_end

        need_extend = (
            padded_end <= path_min_start or
            padded_start >= path_max_end or
            padded_start < path_min_start or
            padded_end > path_max_end
        )

        if need_extend:
            debug_info['method'] = 'extended'
            ext_left, ext_right, ext_debug = self._extend_call_coverage(
                padded_start, padded_end, ref_tokens)
            debug_info['extend_debug'] = ext_debug

            return path_left.idx, path_right.idx, debug_info

        if start_token is None:
            start_token, debug_info['start_reason'] = self._find_ref_leftward(
                tokens, padded_start)
        if end_token is None:
            end_token, debug_info['end_reason'] = self._find_ref_rightward(
                tokens, padded_end)

        if start_token is None or end_token is None:
            ext_start, ext_end, edge_debug = self._extend_via_gfa_edges(node_list)
            debug_info['gfa_edges_debug'] = edge_debug
            if ext_start is not None and ext_end is not None:
                debug_info['method'] = 'gfa_edges_fallback'
                return path_left.idx, path_right.idx, debug_info

        if start_token is None or end_token is None:
            return -1, -1, {**debug_info, 'method': 'failed'}

        if start_token.idx >= 0 and end_token.idx >= 0 and start_token.idx > end_token.idx:
            return (ref_tokens[0].idx, ref_tokens[-1].idx,
                    {**debug_info, 'method': 'both_hollow_expand_full'})

        if start_token.idx == -1:
            return end_token.idx, end_token.idx, {**debug_info, 'method': 'external_start'}
        if end_token.idx == -1:
            return start_token.idx, start_token.idx, {**debug_info, 'method': 'external_end'}

        return start_token.idx, end_token.idx, debug_info

    def _find_strict_cover(self, ref_tokens: List[PathToken], target: int) -> Optional[PathToken]:
        for token in ref_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token
        return None

    def _find_ref_leftward(self, all_tokens: List[PathToken], target: int) -> Tuple[Optional[PathToken], str]:
        for token in all_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token, 'inside'

        for token in all_tokens:
            if token.sr_tag != 0:
                continue
            if token.chm13_end >= target:
                return token, 'leftward'

        return None, 'not_found'

    def _find_ref_rightward(self, all_tokens: List[PathToken], target: int) -> Tuple[Optional[PathToken], str]:
        for token in all_tokens:
            if token.chm13_start <= target < token.chm13_end:
                return token, 'inside'

        for token in all_tokens:
            if token.sr_tag != 0:
                continue
            if token.chm13_start >= target:
                return token, 'rightward'

        return None, 'not_found'

    def _extend_via_gfa_edges(self, node_list: List[str]) -> Tuple[Optional[PathToken], Optional[PathToken], Dict]:
        debug_info = {'left_found': None, 'right_found': None, 'method': 'gfa_edges'}

        if self.gfa_edges is None:
            debug_info['skipped'] = 'no_gfa_edges'
            return None, None, debug_info

        if not node_list:
            return None, None, debug_info

        left_ref = None
        right_ref = None

        first_tok = node_list[0]
        first_nid = first_tok[1:]
        first_orient = '+' if first_tok[0] == '>' else '-'

        for edge in self.gfa_edges:
            if len(edge) != 4:
                continue
            src, src_or, dst, dst_or = edge
            if dst == first_nid and dst_or == first_orient:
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

        last_tok = node_list[-1]
        last_nid = last_tok[1:]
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
        if not self.all_ref_nodes:
            return None, 'no_gfa_refs'

        if side == 'left':
            hit = self._find_ref_covering(target)
            if hit is not None:
                return hit, 'external_left'

            i = bisect.bisect_right(self._ref_starts, target) - 1
            if i >= 0:
                nid, start, end = self.all_ref_nodes[i]
                if end <= target:
                    if ref_boundary is None or end < ref_boundary:
                        return PathToken(
                            idx=-1, nid=nid, strand='+', token_str=f'>{nid}',
                            chm13_start=start, chm13_end=end,
                            sr_tag=0, ln=end-start
                        ), 'external_left'

        elif side == 'right':
            hit = self._find_ref_covering(target)
            if hit is not None:
                return hit, 'external_right'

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
        debug_info = {'left_extended': False, 'right_extended': False, 'method': 'no_extend'}
        path_left = ref_tokens[0]
        path_right = ref_tokens[-1]

        extended_left = path_left
        extended_right = path_right

        if call_end <= path_left.chm13_start:
            extended_left, _ = self._extend_ref_in_gfa(call_start, 'left', ref_boundary=path_left.chm13_start)
            if extended_left is None:
                extended_left = path_left
            else:
                debug_info['left_extended'] = True

        elif call_start >= path_right.chm13_end:
            extended_right, _ = self._extend_ref_in_gfa(call_end, 'right', ref_boundary=path_right.chm13_end)
            if extended_right is None:
                extended_right = path_right
            else:
                debug_info['right_extended'] = True

        else:
            if call_start < path_left.chm13_start:
                extended_left, _ = self._extend_ref_in_gfa(call_start, 'left', ref_boundary=path_left.chm13_start)
                if extended_left is None:
                    extended_left = path_left
                else:
                    debug_info['left_extended'] = True

            if call_end > path_right.chm13_end:
                extended_right, _ = self._extend_ref_in_gfa(call_end, 'right', ref_boundary=path_right.chm13_end)
                if extended_right is None:
                    extended_right = path_right
                else:
                    debug_info['right_extended'] = True

        if debug_info['left_extended'] or debug_info['right_extended']:
            debug_info['method'] = 'extended'
        return extended_left, extended_right, debug_info


def run_test_cases():

    class MockNode:
        def __init__(self, nid, offset, ln, sr):
            self.nid = nid
            self.offset = offset
            self.len = ln
            self.sr = sr


    print("=" * 60)
    print("Test Case 1: start falls into the s7/s8 gap (expanded outwards)")
    gfa_node = {
        's7': MockNode('s7', 20000, 5000, 0),
        's23998': MockNode('s23998', 591451, 1000, 1),
        's8': MockNode('s8', 26000, 9000, 0),
    }
    locator = SubPathLocator(gfa_node)
    node_list = ['>s7', '>s23998', '>s8']
    call_start = 25500
    call_end = 32000

    start_idx, end_idx, debug = locator.locate_sub_path(node_list, call_start, call_end)
    print(f"  path: {node_list}")
    print(f"  call: [{call_start}, {call_end}]")
    print(f"  padded: [{debug['padded_start']}, {debug['padded_end']}]")
    print(f"  result: start_idx={start_idx}, end_idx={end_idx}")
    print(f"  subpath: {node_list[start_idx:end_idx+1]}")
    print(f"  debug: {debug}")
    assert start_idx == 1 and end_idx == 2, f"Expected [1,2] (s23998,s8), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 2: end falls into the s27/s28 gap (expanded outwards)")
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
    assert start_idx == 0 and end_idx == 2, f"Expected [0,2] (s27-s28), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 3: both ends fall into the s27/s29 gap "
          "(expanded outwards over the whole path)")
    gfa_node = {
        's27': MockNode('s27', 20000, 7000, 0),
        's24000': MockNode('s24000', 591451, 400, 1),
        's24001': MockNode('s24001', 591851, 600, 1),
        's29': MockNode('s29', 28000, 7000, 0),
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
    assert start_idx == 0 and end_idx == 3, f"Expected [0,3], got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 4: the call lies partly outside the path, "
          "which triggers the extended method")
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
    assert debug['method'] == 'extended', f"Expected method='extended', got {debug['method']}"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 5: the call lies entirely left of the path, "
          "which extends it to the left")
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
    print("Test Case 6: drift capture - the call lies entirely inside s6 "
          "and the expansion does not change it")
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
    assert start_idx == 3 and end_idx == 3, f"Expected [3,3] (s6), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 7: reproduction of the 7/1 case - the call lies on the "
          "s6/s7 boundary and covers s6+s7 after the expansion")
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
    print("Test Case 8: the start endpoint is expanded outwards "
          "(a ref is looked for to the left)")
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
    assert start_idx == 1 and end_idx == 2, f"Expected [1,2] (s24000,s28), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("Test Case 9: the end endpoint is expanded outwards "
          "(a ref is looked for to the right)")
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
    print("Test Case 10: the path ends are pan only, "
          "the GFA edges serve as the fallback")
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
    print("Test Case 11: padding_bp=0 falls back to the old behaviour "
          "(boundary check)")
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
    assert start_idx == 1 and end_idx == 2, f"Expected [1,2] (s23998,s8), got [{start_idx},{end_idx}]"
    print("  PASSED")

    print("\n" + "=" * 60)
    print("All test cases passed!")


if __name__ == '__main__':
    run_test_cases()
