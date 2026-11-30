"""Pangenome consistency filter.

Extracts the reads supporting a candidate variant, aligns them to the
pangenome graph, and judges every variant as true positive or false
positive with the criteria of the selected sequencing platform.

Usage:
    sv_pangenome_filter.py --input-vcf candidates.vcf.gz --bam sample.bam \
        --gfa graph.gfa --output-vcf filtered.vcf.gz [-t N] \
        [--seq-platform hifi|ont|cyclone]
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

from cyvcf2 import VCF, Writer

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import platform_profile
from subpath_judge import SubPathJudge, SubPathJudgeLegacy
from subpath_locator import SubPathLocator

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# The call interval is widened by this many bases before it is located.
PLATFORM_DEFAULT_PADDING = {
    platform_profile.PROFILE_HIFI: 0,
    platform_profile.PROFILE_ONT: 200,
}

# The upper bound on the support of the variants that are filtered.
# It must match the support set of sv_signature_fasta_direct.py: if it is
# lower, the variants above it are kept without ever being judged; if it is
# higher, the judgement has no read evidence for them.
PLATFORM_DEFAULT_MAX_SUPPORT = {
    platform_profile.PROFILE_HIFI: 2,
    platform_profile.PROFILE_ONT: 3,
}

MINIGRAPH_DEFAULT_PRESET = 'lr'
MINIGRAPH_DEFAULT_OPTS = ['-c', '--vc']


class Gaf:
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


_tracemalloc_started = False


def _memory_snapshot(label: str, top_n: int = 8):
    if not _tracemalloc_started:
        return
    snap = tracemalloc.take_snapshot()
    stats = snap.statistics('filename')
    total = sum(s.size for s in stats)
    logger.info("    [MEM-PROBE] %s total allocated: %.1f MB (top %d)",
                label, total / 1024 / 1024, top_n)
    for s in stats[:top_n]:
        frame = s.traceback[-1]
        logger.info("        %s:%d: %.2f MB (count=%d)",
                    frame.filename.split('/')[-1],
                    frame.lineno,
                    s.size / 1024 / 1024,
                    s.count)


# The layout of the metadata array; subpath_locator and subpath_judge
# read the same fields.
_META_PATH_OFF = 0
_META_PATH_LEN = 1
_META_CIGAR_OFF = 2
_META_CIGAR_LEN = 3
_META_PATH_START = 4
_META_QUERY_LEN = 5
_META_STRIDE = 6


class GafStore:
    """The GAF records of one run, kept in two flat buffers.

    The path and cigar texts of every record are concatenated into a single
    bytearray, and the offsets into it are kept in an array of integers.
    Storing one string per path token instead would inflate the memory use
    by roughly a factor of ten.

    blob and meta are shared between the processes and must stay read only:
    the decoded views keep their caches in separate objects, so that a
    worker writing to its cache does not turn the shared pages into private
    copies.
    """

    __slots__ = ('blob', 'meta', '_path_cache', '_cigar_cache', '_cache_max')

    def __init__(self, cache_max: int = 64):
        self.blob = bytearray()
        self.meta = array('q')
        self._path_cache: Dict[int, List[str]] = {}
        self._cigar_cache: Dict[int, str] = {}
        self._cache_max = cache_max

    def fork_local_view(self) -> 'GafStore':
        view = GafStore(cache_max=self._cache_max)
        view.blob = self.blob
        view.meta = self.meta
        return view

    def __len__(self) -> int:
        return len(self.meta) // _META_STRIDE

    def add(self, path_text: str, cigar_text: str, path_start: int,
            query_length: int) -> int:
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
        n = len(self)
        blob_bytes = len(self.blob)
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
    path: List[str]
    path_start: int
    cigar: str
    query_length: int


class GafView:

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
        return 0


GFA_OFFSET = 0
GFA_LEN = 1
GFA_SR = 2


def read_gfa_slim(gfa_file: str) -> dict:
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
            src = sys.intern(src)
            dst = sys.intern(dst)
            gfa_edges.add((src, src_or, dst, dst_or))

    return gfa_node, gfa_edges


def _first_path_token_id(path_text: str) -> Optional[str]:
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

            qname = tokens[0].split('@', 1)[0]

            if needed_reads is not None and qname not in needed_reads:
                stat['skipped_unneeded'] += 1
                continue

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


def parse_var_entry(variant, body_geometry: bool = True) -> Optional[dict]:
    svtype = (variant.INFO.get('SVTYPE', '') or '').upper()
    if not svtype:
        return None

    pos = variant.POS - 1

    svlen_raw = variant.INFO.get('SVLEN', 0)
    try:
        svlen = abs(int(svlen_raw))
    except (TypeError, ValueError):
        svlen = 0

    end = variant.INFO.get('END', None)
    if body_geometry:
        end = pos + (svlen if svlen > 0 else 1)
    else:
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
        _dbg("    Skipped %d variants with SUPPORT>%d "
             "(outside the filtering range, kept as they are)",
             skipped_high_support, max_support)
    if skipped_no_support:
        logger.warning("    Skipped %d variants without a SUPPORT field "
                       "(malformed)", skipped_no_support)
    return dict(var_entries)


def _judge_read_for_entry(entry: dict, gaf_list: List[Any],
                          locator: SubPathLocator, judge,
                          padding_bp: int) -> Optional[dict]:
    call_start = entry['start']
    call_end = entry['end']
    for gaf in gaf_list:
        try:
            start_idx, end_idx, _ = locator.locate_sub_path(
                gaf.path, call_start, call_end, padding_bp=padding_bp
            )
            if start_idx < 0 or end_idx < 0:
                continue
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


_W_LOCATOR: Optional[SubPathLocator] = None
_W_JUDGE: Optional[object] = None
_W_PADDING_BP: int = 0
_W_STORE: Optional[GafStore] = None
_W_READ_PATHS: Optional[Dict[str, List[int]]] = None


def _worker_init(locator: SubPathLocator, judge, padding_bp: int,
                 store: Optional[GafStore] = None,
                 read_paths: Optional[Dict[str, List[int]]] = None):
    global _W_LOCATOR, _W_JUDGE, _W_PADDING_BP, _W_STORE, _W_READ_PATHS
    _W_LOCATOR = locator
    _W_JUDGE = judge
    _W_PADDING_BP = padding_bp
    _W_STORE = store.fork_local_view() if store is not None else None
    _W_READ_PATHS = read_paths


def _judge_one_task(task: Tuple[str, List[Tuple[dict, List[List[int]]]]]) -> Tuple[str, dict]:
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


def filter_vcf(input_vcf: str, output_vcf: str, var_id_to_verdict: dict) -> dict:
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


def _strip_log_prefix(line: str) -> str:
    """Reduce a child process log line to its message.

    The child scripts log through the logging module, which prefixes
    every line with a timestamp and a level name.  Those are noise once
    the line is relayed under its own stage banner, so only the message
    is kept.
    """
    parts = line.strip().split(' - ', 2)
    if len(parts) == 3 and parts[1] in ('DEBUG', 'INFO', 'WARNING',
                                        'ERROR', 'CRITICAL'):
        return parts[2] + '\n'
    return line


def _run_streaming(cmd: List[str], stdout=None,
                   stderr_prefix: str = '    | ',
                   stream: bool = True,
                   strip_log_prefix: bool = False) -> Tuple[int, str]:
    proc = subprocess.Popen(
        cmd,
        stdout=stdout if stdout is not None else subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,
        errors='replace',
    )

    collected: List[str] = []

    def _pump():
        assert proc.stderr is not None
        for line in proc.stderr:
            collected.append(line)
            if stream:
                text = _strip_log_prefix(line) if strip_log_prefix else line
                sys.stderr.write(f"{stderr_prefix}{text}")
                sys.stderr.flush()

    t = threading.Thread(target=_pump, daemon=True)
    t.start()
    proc.wait()
    t.join(timeout=5)
    try:
        if proc.stderr is not None:
            proc.stderr.close()
    except OSError:
        pass

    return proc.returncode, ''.join(collected)


def run_signature_extraction(input_vcf: str, bam_file: str, fa_out: str,
                             sig_script: str, seq_platform: str,
                             threads: int = 4) -> str:
    if not os.path.isfile(sig_script):
        raise FileNotFoundError(f"signature extraction script not found: "
                                f"{sig_script}")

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
    returncode, stderr_text = _run_streaming(
        cmd, stdout=subprocess.DEVNULL, stderr_prefix='    [signature] ',
        stream=True, strip_log_prefix=True,
    )
    elapsed = time.perf_counter() - t0

    if returncode != 0:
        stderr_tail = (stderr_text or '').strip()[-2000:]
        raise RuntimeError(
            f"signature extraction exited with code {returncode}\n{stderr_tail}"
        )
    if not os.path.isfile(fa_out) or os.path.getsize(fa_out) == 0:
        raise RuntimeError(
            f"signature extraction finished without producing the FASTA: "
            f"{fa_out} "
            f"(stderr: {(stderr_text or '').strip()[-500:]})"
        )

    n_records = sum(1 for line in open(fa_out, 'r') if line.startswith('>'))
    _dbg("[signature] done: %s (%d reads, %.1fs)",
         fa_out, n_records, elapsed)
    return n_records


def run_minigraph(fa_file: str, gfa_file: str, gaf_out: str,
                  minigraph_bin: str = 'minigraph',
                  threads: int = 8) -> str:
    if not os.path.isfile(fa_file):
        raise FileNotFoundError(f"signature reads FASTA not found: {fa_file}")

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
    returncode, stderr_text = _run_streaming(
        cmd, stdout=subprocess.DEVNULL, stderr_prefix='    [minigraph] ',
    )
    elapsed = time.perf_counter() - t0

    if returncode != 0:
        stderr_tail = (stderr_text or '').strip()[-2000:]
        raise RuntimeError(
            f"minigraph exited with code {returncode}\n{stderr_tail}"
        )
    if not os.path.isfile(gaf_out) or os.path.getsize(gaf_out) == 0:
        raise RuntimeError(
            f"minigraph finished without producing the GAF: {gaf_out} "
            f"(stderr: {(stderr_text or '').strip()[-500:]})"
        )

    n_lines = sum(1 for _ in open(gaf_out, 'r'))
    _dbg("[minigraph] done: %s (%d GAF lines, %.1fs)",
         gaf_out, n_lines, elapsed)
    return gaf_out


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
        "--seq-platform", choices=list(platform_profile.PLATFORMS),
        default='hifi',
        help="Sequencing platform of the input data. Required: always pass the "
             "platform your data comes from. "
             "Accepted platforms: hifi, ont, cyclone. (default: hifi)"
    )
    return parser.parse_args()


def run_judge_phase(var_entries: Dict[str, List[dict]],
                    read_paths: Dict[str, List[Any]],
                    locator: SubPathLocator, judge,
                    padding_bp: int, processes: int,
                    store: Optional[GafStore] = None) -> Dict[str, dict]:
    var_id_to_verdict: Dict[str, dict] = {}
    n_with_rnames = 0
    n_without_rnames = 0

    if processes <= 1:
        _dbg("    Single process mode (processes=1)")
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
        _dbg("    Multi process mode: %d processes, %d parallelisable tasks, "
             "chunksize=%d", processes, n_tasks, chunksize)
        if skipped_no_read:
            _dbg("    %d var_ids without a usable read -> UNKNOWN directly",
                 len(skipped_no_read))

        ctx = mp.get_context('fork')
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
                    _dbg("    Judgement progress %d / %d", done, n_tasks)

    return var_id_to_verdict, n_with_rnames, n_without_rnames


def _stage_banner(step: int, total: int, title: str, elapsed: float = None) -> None:
    prefix = f"[{step}/{total}] {title} "
    width = 58 - len(prefix)
    if elapsed is None:
        logger.info("%s%s", prefix, '.' * max(4, width))
    else:
        tail = f" {elapsed:.1f}s"
        logger.info("%s%s%s", prefix, '.' * max(4, width - len(tail)), tail)


def _dbg(msg: str, *args) -> None:
    logger.debug(msg, *args)


def run_filter(input_vcf: str, output_vcf: str, gfa: str, bam: str,
               threads: int = 8, seq_platform: str = 'hifi',
               announce: bool = True,
               min_mapq: int = 1, big_indel_threshold: int = 45,
               sig_script: Optional[str] = None,
               minigraph_bin: str = 'minigraph') -> dict:
    t_total = time.perf_counter()

    profile = platform_profile.profile_of(seq_platform)
    is_hifi = platform_profile.is_hifi_profile(profile)
    padding_bp = PLATFORM_DEFAULT_PADDING[profile]
    max_support = PLATFORM_DEFAULT_MAX_SUPPORT[profile]
    body_geometry = is_hifi

    processes = threads
    if sig_script is None:
        sig_script = os.path.join(
            os.path.dirname(os.path.abspath(__file__)),
            'sv_signature_fasta_direct.py'
        )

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
        logger.info("[MEM-PROBE] tracemalloc enabled (25 frames of stack depth)")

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
            "Criteria  %s | padding=%d | max_support=%d | threads=%d",
            seq_platform,
            padding_bp, max_support, threads,
        )
        logger.info("-" * 60)

    n_stages = 7
    step = 0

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

    step += 1
    t0 = time.perf_counter()
    gfa_node, gfa_edges = read_gfa_with_edges(gfa)
    locator = SubPathLocator(gfa_node, gfa_edges=gfa_edges)
    judge_cls = SubPathJudge if is_hifi else SubPathJudgeLegacy
    judge = judge_cls(
        gfa_node,
        big_indel_threshold=big_indel_threshold,
        sub_path_locator=locator,
    )
    _stage_banner(step, n_stages, "Load pangenome graph",
                  time.perf_counter() - t0)
    logger.info("      %d nodes | %d edges", len(gfa_node), len(gfa_edges))
    _memory_snapshot("after stage 1 (slim)")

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
    _memory_snapshot("after stage 2 (+var_entries)")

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
    _dbg("    GAF statistics: total=%d unaligned=%d low MAPQ=%d invalid=%d "
         "duplicate read=%d skipped as unreferenced=%d",
         gaf_stat['total'], gaf_stat['no_align'], gaf_stat['low_mapq'],
         gaf_stat['invalid'], gaf_stat['dup_read'], gaf_stat['skipped_unneeded'])
    st = gaf_store.stats()
    _dbg("    GAF storage: %d records, blob=%.1f MB, path tokens=%d",
         st['records'], st['blob_bytes'] / 1024 / 1024, st['tokens'])
    _memory_snapshot("after stage 3 (+var_entries+gaf_store)")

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
    _dbg("    with RNAMES=%d, without RNAMES=%d",
         n_with_rnames, n_without_rnames)
    _memory_snapshot("after stage 4 (+var_id_to_verdict)")

    step += 1
    t0 = time.perf_counter()
    stat = filter_vcf(input_vcf, output_vcf, var_id_to_verdict)
    _stage_banner(step, n_stages, "Write filtered VCF",
                  time.perf_counter() - t0)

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
