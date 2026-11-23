#!/usr/bin/env python3
#
# LoPanSV
# Low-depth Pangenome-based Structural Variant caller
#
# Signal extraction layer: turns raw alignment records into "leads", i.e.
# candidate structural-variant observations carried by individual reads.
#
# Modified distribution: LoPanSV project (low-depth pangenome SV calling)
#

from dataclasses import dataclass
import itertools
import os
import re
import sys

import pysam

import util
import sv


# ---------------------------------------------------------------------------
# Tunables of the signal extraction layer.
#
# These are deliberately kept as module-level constants (rather than being
# threaded through the config object) because they define the *granularity* of
# the evidence model: how coarse a breakpoint is allowed to be before it is
# promoted to a reportable observation, and how far apart two observations on
# the same read may sit and still be considered one event.
# ---------------------------------------------------------------------------
MIN_EVENT_BP = 1            # shortest indel run considered at all
LARGE_INS_CLIP_BP = 1250    # soft-clip length implying a large insertion
REPORT_MIN_BP = 40          # merged length required to emit a lead
FRAGMENT_SPAN_BP = 500      # max distance between merged fragments
MAX_BRIDGE_MATCH_BP = 200   # longest aligned block absorbable between fragments


@dataclass
class Lead:
    """A single read-level observation of a candidate structural variant.

    Field order is part of the public contract: callers construct these
    positionally.
    """
    read_id: int = None
    read_qname: str = None
    contig: str = None
    ref_start: int = None
    ref_end: int = None
    qry_start: int = None
    qry_end: int = None
    strand: str = None
    mapq: int = None
    nm: float = None
    source: str = None
    svtype: str = None
    svlen: int = None
    seq: str = None
    svtypes_starts_lens: list = None


# ---------------------------------------------------------------------------
# CIGAR interpretation
# ---------------------------------------------------------------------------

# Per-operation effect on the read and reference cursors, and whether the
# operation is a candidate event carrier.
_OP_CURSOR = {
    pysam.CMATCH: (1, 1, True),
    pysam.CEQUAL: (1, 1, True),
    pysam.CDIFF: (1, 1, True),
    pysam.CINS: (1, 0, True),
    pysam.CDEL: (0, 1, True),
    pysam.CREF_SKIP: (0, 1, False),
    pysam.CSOFT_CLIP: (1, 0, True),
    pysam.CHARD_CLIP: (0, 0, False),
    pysam.CPAD: (0, 0, False),
}

# Dense lookup table so the hot loop avoids dict lookups.
_OP_TABLE = [(0, 0, False)] * (max(_OP_CURSOR) + 1)
for _code, _spec in _OP_CURSOR.items():
    _OP_TABLE[int(_code)] = _spec

# Operations that advance the read cursor, and those that advance the
# reference cursor.  ``=`` and ``X`` advance both; ``I`` advances the read
# only; ``D``/``N`` advance the reference only.
_READ_ADVANCING = frozenset("MI=X")
_REFERENCE_ADVANCING = frozenset("MDN=X")
_CLIPPING = frozenset("SH")


def _measure_cigar(cigar):
    """Summarise a CIGAR string.

    Returns ``(clip_start, clip_length, reference_span, read_span)``.

    ``clip_start`` marks where clipping begins, counted in clipped bases.  A
    read that is clipped only at its very beginning (nothing aligned yet at the
    time the clip is seen) is treated as fully clipped at the front, so the
    returned clip length covers the whole clipping.
    """
    total_clipped = 0
    clip_start = None
    reference_span = 0
    read_span = 0
    pending = ""

    for symbol in cigar:
        if symbol.isnumeric():
            pending += symbol
            continue

        length = int(pending)
        pending = ""

        if symbol in _READ_ADVANCING:
            read_span += length
        if symbol in _REFERENCE_ADVANCING:
            reference_span += length

        if symbol in _CLIPPING:
            if clip_start is None and read_span + reference_span > 0:
                clip_start = total_clipped
            total_clipped += length
        elif symbol not in _READ_ADVANCING and symbol not in _REFERENCE_ADVANCING:
            raise ValueError(f"Unknown CIGAR operation: '{symbol}'")

    if clip_start is None:
        clip_start = total_clipped

    return clip_start, total_clipped - clip_start, reference_span, read_span


def CIGAR_analyze(cigar):
    """Backwards-compatible wrapper around :func:`_measure_cigar`."""
    return _measure_cigar(cigar)


def _collect_events(read, use_clips):
    """Walk the CIGAR once and collect candidate events with their offsets.

    Every event is a ``(kind, ref_offset, read_offset, length)`` tuple where
    the offsets are the positions *at which* the operation starts.
    """
    events = []
    read_cursor = 0
    ref_cursor = read.reference_start

    for operation, length in read.cigartuples:
        read_step, ref_step, is_event = _OP_TABLE[operation]

        if operation == pysam.CINS and length >= MIN_EVENT_BP:
            events.append(("INS", ref_cursor, read_cursor, length))
        elif operation == pysam.CDEL and length >= MIN_EVENT_BP:
            events.append(("DEL", ref_cursor, read_cursor, length))
        elif use_clips and operation == pysam.CSOFT_CLIP and length >= LARGE_INS_CLIP_BP:
            events.append(("SOFT_CLIP", ref_cursor, read_cursor, length))
        elif is_event:
            events.append(("M", ref_cursor, read_cursor, length))

        read_cursor += read_step * length
        ref_cursor += ref_step * length

    return events


class _FragmentGroup:
    """Accumulates the fragments of one event type seen on a single read.

    Fragments are the small indel runs that a low-depth aligner scatters
    around the true breakpoint.  They are summed per type and, once the
    accumulated length crosses the reporting threshold, collapsed into a
    single lead.
    """

    __slots__ = ("kind", "total", "ref_offsets", "read_offsets", "lengths")

    def __init__(self, kind, ref_offset, read_offset, length):
        self.kind = kind
        self.total = length
        self.ref_offsets = [ref_offset]
        self.read_offsets = [read_offset]
        self.lengths = [length]

    def add(self, ref_offset, read_offset, length):
        self.total += length
        self.ref_offsets.append(ref_offset)
        self.read_offsets.append(read_offset)
        self.lengths.append(length)

    def centre(self):
        """Fragment-weighted centre, truncated towards zero.

        The midpoint of each fragment is averaged; the result is truncated
        rather than rounded, matching the convention used for breakpoint
        placement throughout LoPanSV.
        """
        total = 0.0
        for offset, length in zip(self.ref_offsets, self.lengths):
            total += offset + length / 2
        ref_centre = int(total / len(self.ref_offsets))

        total = 0.0
        for offset, length in zip(self.read_offsets, self.lengths):
            total += offset + length / 2
        read_centre = int(total / len(self.read_offsets))

        return ref_centre, read_centre

    def span(self):
        """Deletion span in reference coordinates.

        The reference start of a deletion is its *right* edge and the
        reference end its *left* edge; downstream code recovers the left edge
        by combining the start with the (negative) length.
        """
        left_edge = self.ref_offsets[0]
        right_edge = self.ref_offsets[-1] + self.lengths[-1]
        return right_edge, left_edge


def read_iterindels(read_id, read, contig, config, use_clips, read_nm):
    """Yield the indel leads carried by a single alignment.

    Large indels are reported directly.  Small ones are gathered into
    fragment groups: runs of small indel operations separated by short
    aligned blocks that still describe one and the same event.  A group is
    only reported once its accumulated length is large enough to be called a
    structural variant rather than alignment noise.

    The grouping can be switched off (``config.merge_fragments``).  In that
    case every indel operation stands on its own: it is reported when its
    own length reaches the reporting threshold, and dropped otherwise.  No
    length is ever summed up across operations.
    """
    sequence_cache_limit = config.dev_seq_cache_maxlen
    merge_fragments = getattr(config, "merge_fragments", True)
    qname = read.query_name
    mapq = read.mapping_quality
    strand = "-" if read.is_reverse else "+"

    events = _collect_events(read, use_clips)
    if not events:
        return

    index = 0
    total_events = len(events)

    while index < total_events:
        kind, ref_offset, read_offset, length = events[index]

        if kind == "M":
            index += 1
            continue

        if length >= REPORT_MIN_BP or kind == "SOFT_CLIP":
            # --- Directly reportable observation -----------------------------
            if kind == "INS":
                sequence = None
                if length <= sequence_cache_limit:
                    sequence = read.query_sequence[read_offset:read_offset + length]
                yield Lead(read_id, qname, contig, ref_offset, ref_offset,
                           read_offset, read_offset + length, strand, mapq, read_nm,
                           "INLINE", "INS", length, seq=sequence)

            elif kind == "DEL":
                # A deletion is anchored by its right edge as the reference
                # start and its left edge as the reference end.
                yield Lead(read_id, qname, contig,
                           ref_offset + length, ref_offset,
                           read_offset, read_offset, strand, mapq, read_nm,
                           "INLINE", "DEL", -length)

            else:  # SOFT_CLIP -> a large insertion clipped off the read end
                yield Lead(read_id, qname, contig, ref_offset, ref_offset,
                           read_offset, read_offset + length, strand, mapq, read_nm,
                           "INLINE", "INS", length, seq=None)

            index += 1
            continue

        if not merge_fragments:
            # --- Fragment merging disabled -------------------------------------
            # The operation is too short to be reported on its own.  Without
            # merging there is nothing left to report: the operation is
            # dropped, exactly as it would be by the reporting threshold.
            index += 1
            continue

        # --- Fragment accumulation -------------------------------------------
        insertion = _FragmentGroup("INS", ref_offset, read_offset, length) \
            if kind == "INS" else None
        deletion = _FragmentGroup("DEL", ref_offset, read_offset, length) \
            if kind == "DEL" else None

        cursor = index + 1

        while cursor < total_events:
            next_kind, next_ref, next_read, next_length = events[cursor]

            # Distance is measured from the *first* fragment of the group.
            if next_ref - ref_offset >= FRAGMENT_SPAN_BP or next_read - read_offset >= FRAGMENT_SPAN_BP:
                break

            # A reportable indel terminates the group: it is an event of its own.
            if next_kind in ("INS", "DEL") and next_length >= REPORT_MIN_BP:
                break

            if next_kind == "INS":
                if insertion is None:
                    insertion = _FragmentGroup("INS", next_ref, next_read, next_length)
                else:
                    insertion.add(next_ref, next_read, next_length)
            elif next_kind == "DEL":
                if deletion is None:
                    deletion = _FragmentGroup("DEL", next_ref, next_read, next_length)
                else:
                    deletion.add(next_ref, next_read, next_length)
            elif next_kind == "M" and next_length <= MAX_BRIDGE_MATCH_BP:
                # A short aligned block between two fragments does not
                # separate them; absorb it and keep looking.
                pass
            else:
                break

            cursor += 1

        if insertion is not None and insertion.total >= REPORT_MIN_BP:
            centre_ref, centre_read = insertion.centre()
            sequence = None
            if insertion.total <= sequence_cache_limit:
                sequence = read.query_sequence[centre_read:centre_read + insertion.total]
            yield Lead(read_id, qname, contig, centre_ref, centre_ref,
                       centre_read, centre_read + insertion.total, strand, mapq, read_nm,
                       "INLINE", "INS", insertion.total, seq=sequence)

        if deletion is not None and deletion.total >= REPORT_MIN_BP:
            span_start, span_end = deletion.span()
            yield Lead(read_id, qname, contig, span_start, span_end,
                       read_offset, read_offset, strand, mapq, read_nm,
                       "INLINE", "DEL", -deletion.total)

        index = cursor


def get_cigar_indels(read_id, read, contig, config, use_clips, read_nm):
    """Total inserted and deleted bases present in the alignment."""
    inserted = 0
    deleted = 0
    read_cursor = 0
    ref_cursor = read.reference_start

    for operation, length in read.cigartuples:
        read_step, ref_step, _ = _OP_TABLE[operation]
        if operation == pysam.CINS:
            inserted += length
        elif operation == pysam.CDEL:
            deleted += length
        read_cursor += read_step * length
        ref_cursor += ref_step * length

    return inserted, deleted


# ---------------------------------------------------------------------------
# Split (supplementary alignment) handling
# ---------------------------------------------------------------------------

def _split_records(read):
    """Parse the SA tag into its individual alignment records."""
    raw = read.get_tag("SA")
    return [part.split(",") for part in raw.split(";") if len(part) > 0]


def _split_budget_exceeded(supplementary_records, read, config):
    """Whether a read carries more splits than the configured budget allows.

    The budget scales with the read length: a long read is allowed to be
    fragmented into more pieces than a short one.
    """
    permitted = config.max_splits_base + config.max_splits_kb * (read.query_length / 1000.0)
    return len(supplementary_records) > permitted


def _lead_from_supplementary(record, refname, read_nm, read_name):
    """Build the lead describing one supplementary alignment.

    Returns ``None`` when the record carries an unparsable CIGAR string.
    """
    _refname, position, strand, cigar, mapq, _nm = record

    try:
        clip_fwd, clip_rev, ref_span, read_span = _measure_cigar(cigar)
    except Exception as exc:
        util.error(
            f"Malformed CIGAR '{cigar}' with pos {position} of read "
            f"'{read_name}' ({exc}). Skipping."
        )
        return None

    reversed_read = strand == "-"
    anchor = clip_rev if reversed_read else clip_fwd
    zero_based = int(position) - 1

    return Lead(
        read_id=None,
        read_qname=None,
        contig=refname,
        ref_start=zero_based,
        ref_end=zero_based + ref_span,
        qry_start=anchor,
        qry_end=anchor + read_span,
        strand=strand,
        mapq=int(mapq),
        nm=read_nm,
        source="SPLIT_SUP",
        svtype="?",
    )


def _primary_lead(read, contig, read_nm, source, read_id=None):
    """Lead describing the read's own (primary) alignment."""
    if read.is_reverse:
        query_start = read.query_length - read.query_alignment_end
    else:
        query_start = read.query_alignment_start

    return Lead(
        read_id=read_id,
        read_qname=read.query_name,
        contig=contig,
        ref_start=read.reference_start,
        ref_end=read.reference_start + read.reference_length,
        qry_start=query_start,
        qry_end=query_start + read.query_alignment_length,
        strand="-" if read.is_reverse else "+",
        mapq=read.mapping_quality,
        nm=read_nm,
        source=source,
        svtype="?",
    )


def _bnd_lead(template, svtype, svstart, arg, config):
    """Build the lead describing a breakend call."""
    bnd = Lead(
        read_id=template.read_id,
        read_qname=template.read_qname,
        contig=template.contig,
        ref_start=svstart,
        ref_end=svstart,
        qry_start=template.qry_start,
        qry_end=template.qry_end,
        strand=template.strand,
        mapq=template.mapq,
        nm=template.nm,
        source=template.source,
        svtype=svtype,
        svlen=config.bnd_cluster_length,
        seq=None,
    )
    bnd.bnd_info = arg
    return bnd


def read_itersplits(read_id, read, contig, config, read_nm):
    """Yield the leads implied by the supplementary alignments of a read.

    The read's own alignment is combined with every alignment listed in its
    SA tag; the resulting set of alignments is then classified into
    candidate events by :func:`sv.classify_splits`.
    """
    supplementary_records = _split_records(read)

    if _split_budget_exceeded(supplementary_records, read, config):
        return

    alignments = [_primary_lead(read, contig, read_nm, "SPLIT_PRIM", read_id)]

    for record in supplementary_records:
        lead = _lead_from_supplementary(record, record[0], read_nm, read.query_name)
        if lead is None:
            return
        lead.read_id = read_id
        lead.read_qname = read.query_name
        alignments.append(lead)

    sv.classify_splits(read, alignments, config, contig)

    for position, alignment in enumerate(alignments):
        neighbour = alignments[position - 1] if position > 0 else alignment
        lowest_mapq = min(alignment.mapq, neighbour.mapq)

        if not config.dev_keep_lowqual_splits and lowest_mapq < config.mapq:
            continue

        for svtype, svstart, arg in alignment.svtypes_starts_lens:
            if svtype == "BND":
                yield _bnd_lead(alignment, svtype, svstart, arg, config)

            elif svtype != "NOSV":
                length = arg
                yield Lead(
                    read_id=alignment.read_id,
                    read_qname=alignment.read_qname,
                    contig=alignment.contig,
                    ref_start=svstart,
                    ref_end=svstart + length if length is not None and svtype != "INS" else svstart,
                    qry_start=alignment.qry_start,
                    qry_end=alignment.qry_end,
                    strand=alignment.strand,
                    mapq=alignment.mapq,
                    nm=alignment.nm,
                    source=alignment.source,
                    svtype=svtype,
                    svlen=length,
                    seq=alignment.seq if svtype == "INS" else None,
                )


def read_itersplits_bnd(read_id, read, contig, config, read_nm):
    """Yield the breakend leads implied by a supplementary alignment.

    Supplementary alignments are processed only once per reference sequence:
    the first alignment that touches a sequence owns the call, which prevents
    the same breakend from being reported several times.
    """
    assert read.is_supplementary

    supplementary_records = _split_records(read)

    if _split_budget_exceeded(supplementary_records, read, config):
        return

    primary_record = supplementary_records[0]
    if primary_record[0] == contig:
        # The primary alignment sits on the same sequence as well.
        return

    positions = [read.reference_start]
    positions.extend(
        int(record[1]) for record in supplementary_records if record[0] == contig
    )
    if min(positions) < read.reference_start:
        # This sequence was already covered by an earlier alignment.
        return

    alignments = [_primary_lead(read, contig, read_nm, "SPLIT_SUP", read_id)]

    for record in supplementary_records:
        lead = _lead_from_supplementary(record, record[0], read_nm, read.query_name)
        if lead is None:
            return
        lead.read_id = read_id
        lead.read_qname = read.query_name
        alignments.append(lead)

    sv.classify_splits(read, alignments, config, contig)

    for alignment in alignments:
        for svtype, svstart, arg in alignment.svtypes_starts_lens:
            if svtype == "BND":
                yield _bnd_lead(alignment, svtype, svstart, arg, config)


# ---------------------------------------------------------------------------
# Lead collection across a genomic region
# ---------------------------------------------------------------------------

class LeadProvider:
    """Collects the leads of a region and indexes them for clustering.

    Leads are bucketed by the genomic bin they start in, so that the
    clustering stage can work on nearby candidates without scanning the
    whole region.
    """

    def __init__(self, config, read_id_offset):
        self.config = config

        self.leadtab = {}
        self.leadcounts = {}

        for svtype in sv.TYPES:
            self.leadtab[svtype] = {}
            self.leadcounts[svtype] = 0

        self.covrtab_fwd = {}
        self.covrtab_rev = {}
        self.covrtab_min_bin = None

        self.read_id = read_id_offset
        self.read_count = 0

        self.contig = None
        self.start = None
        self.end = None

    def record_lead(self, ld, pos_leadtab):
        """File a lead under its type and bin.

        Once a bin holds more reads than the consensus builder can use, the
        cached sequence is dropped to keep memory bounded.
        """
        bucket = self.leadtab[ld.svtype]

        if pos_leadtab in bucket:
            bucket[pos_leadtab].append(ld)
            if len(bucket[pos_leadtab]) > self.config.consensus_max_reads_bin:
                ld.seq = None
        else:
            bucket[pos_leadtab] = [ld]

        self.leadcounts[ld.svtype] += 1

    def build_leadtab(self, contig, start, end, bam):
        """Collect and index all leads of the given region.

        Leads that start outside the region but are produced by reads inside
        it are returned to the caller so that they can be carried over into
        the neighbouring region.
        """
        if self.config.dev_cache:
            cached = self.dev_load_leadtab(contig, start, end)
            if cached is not False:
                return cached

        assert self.contig is None
        assert self.start is None
        assert self.end is None

        self.contig = contig
        self.start = start
        self.end = end

        # Anchor the coverage window before any read is processed: the
        # coverage bookkeeping below relies on it being a number.
        self.covrtab_min_bin = int(self.start / self.config.coverage_binsize) * self.config.coverage_binsize

        spillover = []
        bin_size = self.config.cluster_binsize

        for ld in self.iter_region(bam, contig, start, end):
            inside = (
                contig == ld.contig
                and ld.ref_start >= start
                and ld.ref_start < end
            )
            if inside:
                self.record_lead(ld, int(ld.ref_start / bin_size) * bin_size)
            else:
                spillover.append(ld)

        if self.config.dev_cache:
            self.dev_store_leadtab(contig, start, end, spillover)

        return spillover

    def iter_region(self, bam, contig, start=None, end=None):
        """Walk the reads of a region and yield their leads.

        Also maintains the stranded coverage profile of the region, which the
        QC stage uses to judge whether a call sits in a well covered area.
        """
        bin_size = self.config.coverage_binsize
        shift_bins = self.config.coverage_shift_bins
        shift_min_length = self.config.coverage_shift_bins_min_aln_length
        measure_nm = self.config.qc_nm_measure
        phase = self.config.phase
        needs_tags = measure_nm or phase
        min_mapq = self.config.mapq
        min_alignment_length = self.config.min_alignment_length

        nm_total = 0
        nm_reads = 0

        for read in bam.fetch(contig, start, end, until_eof=False):
            if read.reference_start < start or read.reference_start >= end:
                continue

            self.read_id += 1
            self.read_count += 1

            alignment_length = read.query_alignment_length
            if (read.mapping_quality < min_mapq
                    or read.is_secondary
                    or alignment_length < min_alignment_length):
                continue

            has_splits = read.has_tag("SA")
            # Clipped ends only betray a large insertion when the read was
            # aligned as a whole; a split read is handled through its SA tag.
            use_clips = (
                self.config.detect_large_ins
                and not read.is_supplementary
                and not has_splits
            )

            mismatch = -1
            current_read_id = self.read_id

            if needs_tags:
                if measure_nm and read.has_tag("NM"):
                    raw_mismatches = read.get_tag("NM")
                    inserted, deleted = get_cigar_indels(
                        current_read_id, read, contig, self.config, use_clips, read_nm=mismatch
                    )
                    adjusted = raw_mismatches - (inserted + deleted)
                    mismatch = adjusted / float(read.query_alignment_length + 1)
                    nm_total += mismatch
                    nm_reads += 1

                if phase:
                    haplotype = str(read.get_tag("HP")) if read.has_tag("HP") else "NULL"
                    phase_set = str(read.get_tag("PS")) if read.has_tag("PS") else "NULL"
                    current_read_id = (self.read_id, haplotype, phase_set)

            for lead in read_iterindels(
                current_read_id, read, contig, self.config, use_clips, read_nm=mismatch
            ):
                yield lead

            if has_splits:
                if read.is_supplementary:
                    for lead in read_itersplits_bnd(
                        current_read_id, read, contig, self.config, read_nm=mismatch
                    ):
                        yield lead
                else:
                    for lead in read_itersplits(
                        current_read_id, read, contig, self.config, read_nm=mismatch
                    ):
                        yield lead

            # --- Coverage profile -------------------------------------------
            read_end = read.reference_start + read.reference_length
            assert read_end == read.reference_end

            profile = self.covrtab_rev if read.is_reverse else self.covrtab_fwd

            shifted = alignment_length >= shift_min_length
            start_bin = (int(read.reference_start / bin_size) + shift_bins * shifted) * bin_size
            end_bin = (int(read_end / bin_size) - shift_bins * shifted) * bin_size

            if end_bin > start_bin:
                self.covrtab_min_bin = min(self.covrtab_min_bin, start_bin)
                profile[start_bin] = profile.get(start_bin, 0) + 1

                if read_end <= self.end:
                    profile[end_bin] = profile.get(end_bin, 0) - 1

        self.config.average_regional_nm = nm_total / float(max(1, nm_reads))
        self.config.qc_nm_threshold = self.config.average_regional_nm

    def dev_leadtab_filename(self, contig, start, end):
        scriptloc = os.path.dirname(os.path.realpath(sys.argv[0]))
        if self.config.dev_cache_dir is None:
            cache_dir = f"{scriptloc}/cache"
        else:
            cache_dir = self.config.dev_cache_dir
        return f"{cache_dir}/{os.path.basename(self.config.input)}_{contig}_{start}_{end}.pickle"

