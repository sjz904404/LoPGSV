#!/usr/bin/env python3
#
# LoPanSV
# Low-depth Pangenome-based Structural Variant caller
#
# This module was independently re-implemented for LoPanSV. The upstream
# Sniffles2 lineage is acknowledged in the LICENSE file shipped alongside
# this distribution; the behaviour reproduced here is documented in
# SPEC_leadprov_rewrite.md.
#
# Modified distribution: LoPanSV project (low-depth pangenome SV calling)
#

"""Turning clusters of read observations into variant records.

A *cluster* is a group of leads that were judged to describe the same
structural variant.  This module decides where exactly that variant sits,
how long it is, how many reads back it, and what genotype the sample
carries.  It also classifies the splits reported by the signal extraction
layer into insertions, deletions, duplications, inversions and breakends.
"""

from dataclasses import dataclass

import util


# The variant classes the caller reports.
TYPES = ["INS", "DEL", "DUP", "INV", "BND"]


@dataclass
class SVCallBNDInfo:
    """Description of the far end of a breakend."""
    mate_contig: str
    mate_ref_start: int
    is_first: bool
    is_reverse: bool


@dataclass
class SVCallPostprocessingInfo:
    """Bookkeeping attached to a call while it is being finalised."""
    cluster: list


@dataclass
class SVCall:
    """A single reported structural variant."""
    contig: str
    pos: int
    id: str
    ref: str
    alt: str
    qual: int
    filter: str
    info: dict

    svtype: str
    svlen: int
    end: int
    genotypes: dict

    precise: bool
    support: int
    rnames: list

    qc: bool
    nm: float
    postprocess: SVCallPostprocessingInfo

    fwd: int = None
    rev: int = None

    coverage_upstream: int = None
    coverage_downstream: int = None
    coverage_start: int = None
    coverage_center: int = None
    coverage_end: int = None

    def set_info(self, key, value):
        self.info[key] = value

    def get_info(self, key):
        return self.info[key] if key in self.info else None

    def has_info(self, key):
        return key in self.info

    def finalize(self):
        """Drop the internal state that is not written to the output."""
        self.postprocess = None


@dataclass
class SVGroup:
    """A group of candidates that were merged across samples."""
    candidates: list
    pos_mean: float
    len_mean: float
    included_samples: set
    coverages_nonincluded: dict


def calculate_bounds(svtype, ref_start_mode, svlen_mode):
    """Reference span of a variant.

    Deletions are anchored by their *right* edge: the start of the call is
    the position of the last deleted base and the end is the position of
    the first deleted base, so that the deleted stretch is described by
    ``[end, start]``.  Everything else is anchored by its left edge.
    """
    if svtype == "INS":
        return ref_start_mode, ref_start_mode
    if svtype == "DEL":
        return ref_start_mode + svlen_mode, ref_start_mode
    return ref_start_mode, ref_start_mode + abs(svlen_mode)


def call_from(cluster, config, keep_qc_fails, task):
    """Produce the variant record(s) described by a cluster."""
    return _call_from_single_type(cluster.leads, cluster.svtype, cluster, config, keep_qc_fails, task)


def _call_from_single_type(leads, svtype, cluster, config, keep_qc_fails, task):
    """Build the variant record of a single-type cluster.

    Leads without a known length carry no positional information and are
    ignored for the geometry of the call; for long insertions they still
    count as supporting evidence.
    """
    located = [lead for lead in leads if lead.svlen is not None]
    if not located:
        return iter([])

    # The candidate is only rejected here when the quality filters are
    # switched off; the actual filtering happens later.
    qc = True
    svlen = util.center(lead.svlen for lead in located)

    if abs(svlen) < config.minsvlen_screen:
        return iter([])

    # A read that was split across several alignments contributes one lead
    # per alignment, so the number of leads is the number of observations.
    if svtype == "INS" and svlen >= config.long_ins_length:
        clipped_reads = set()
        long_leads = getattr(cluster, "leads_long", None)
        if long_leads:
            clipped_reads = set(lead.read_qname for lead in long_leads)
        support = len(located) + len(clipped_reads)
        support_long = len(clipped_reads)
    else:
        support = len(located)
        support_long = 0

    ref_start = util.center(lead.ref_start for lead in located)
    stdev_pos = util.stdev(util.trim(lead.ref_start for lead in located))

    if svtype != "BND":
        stdev_len = util.stdev(util.trim(lead.svlen for lead in located))
        precise = (stdev_pos + stdev_len < config.precise)
    else:
        stdev_len = None
        precise = (stdev_pos < config.precise)

    svstart, svend = calculate_bounds(svtype, ref_start, svlen)
    qual = int(util.mean(lead.mapq for lead in located))

    support_fwd = sum(1 for lead in located if lead.strand == "+")
    support_rev = len(located) - support_fwd

    if config.qc_nm_measure:
        nm_mean = util.mean(lead.nm for lead in located)
    else:
        nm_mean = -1

    if not config.no_qc and not keep_qc_fails and not qc:
        return iter([])

    rnames = None
    if config.output_rnames or config.snf is not None:
        rnames = list(set(lead.read_qname for lead in located))

    svcall = SVCall(
        contig=cluster.contig,
        pos=svstart,
        id=f"{svtype}.{task.sv_id:X}S{task.id:X}",
        ref="N",
        alt=f"<{svtype}>",
        qual=qual,
        filter="PASS",
        info=dict(),
        svtype=svtype,
        svlen=svlen,
        end=svend,
        genotypes=dict(),
        precise=precise,
        support=support,
        rnames=rnames,
        postprocess=SVCallPostprocessingInfo(cluster=cluster),
        qc=True,
        nm=nm_mean,
        fwd=support_fwd,
        rev=support_rev,
    )

    if svtype == "BND":
        resolve_bnd(svcall, cluster, config)
    elif svtype == "INS":
        svcall.set_info("SUPPORT_LONG", support_long)

    if stdev_pos is not None:
        svcall.set_info("STDEV_POS", stdev_pos)
    if stdev_len is not None:
        svcall.set_info("STDEV_LEN", stdev_len)

    task.sv_id += 1

    yield svcall


def merge_inner_bounds(leads, config):
    """Collapse several leads of the same read into one span.

    Returns the position, the length and the two spread measures of the
    collapsed set.
    """
    length_bin_size = 25
    per_read_length = {}
    per_read_start = {}

    for lead in leads:
        if lead.read_id not in per_read_length:
            per_read_length[lead.read_id] = 0
            per_read_start[lead.read_id] = lead.ref_start
        per_read_length[lead.read_id] += lead.svlen
        per_read_start[lead.read_id] = min(lead.ref_start, per_read_start[lead.read_id])

    length = util.center(value for value in per_read_length.values())
    position = util.center(value for value in per_read_start.values())

    per_read_bin = {}
    for read_id, value in per_read_length.items():
        bucket = int(value / length_bin_size) * length_bin_size
        per_read_bin.setdefault(bucket, []).append((read_id, value))

    return (
        position,
        length,
        util.stdev(util.trim(value for value in per_read_start.values())),
        util.stdev(util.trim(value for value in per_read_length.values())),
    )


def resolve_bnd(svcall, cluster, config):
    """Reduce a breakend cluster to its majority mate.

    The ALT representation follows the VCF 4.2 specification, where the
    bracketed part names the mate location.
    """
    mate_contig = util.most_common_top([lead.bnd_info.mate_contig for lead in cluster.leads])
    on_mate = [lead for lead in cluster.leads if lead.bnd_info.mate_contig == mate_contig]

    mate_ref_start = util.center([lead.bnd_info.mate_ref_start for lead in on_mate])
    is_first = util.most_common_top([lead.bnd_info.is_first for lead in on_mate])
    is_reverse = util.most_common_top([lead.bnd_info.is_reverse for lead in on_mate])

    svcall.alt = (
        ("N" if is_first else "")
        + ("]" if is_reverse else "[")
        + f"{mate_contig}:{mate_ref_start}"
        + ("]" if is_reverse else "[")
        + ("N" if not is_first else "")
    )
    svcall.support = len(set(lead.read_qname for lead in on_mate))
    cluster.leads = on_mate
    svcall.bnd_info = SVCallBNDInfo(
        mate_contig=mate_contig,
        mate_ref_start=mate_ref_start,
        is_first=is_first,
        is_reverse=is_reverse,
    )
    svcall.set_info("CHR2", mate_contig)


def call_groups(svgroups, config, task):
    """Turn merged cross-sample groups into variant records."""
    for group in svgroups:
        svcall = call_group(group, config, task)
        if svcall is not None:
            yield svcall


def call_group(svgroup, config, task):
    """Build the variant record of a cross-sample group.

    A group is only reported when enough of the contributing samples
    support it and at least one of them passed all quality filters.
    """
    leader = svgroup.candidates[0]

    sample_count = float(len(config.snf_input_info))
    known_samples = set(sample["internal_id"] for sample in config.snf_input_info)
    participating = len(svgroup.included_samples)
    passing = sum(1 for candidate in svgroup.candidates if candidate.qc is True)

    qc = (
        (passing > 0 and passing / sample_count >= config.combine_high_confidence)
        or (
            participating / sample_count >= config.combine_low_confidence
            and participating >= config.combine_low_confidence_abs
        )
    )

    if not qc:
        return None

    if not config.combine_output_filtered:
        if not any(candidate.qc and candidate.filter == "PASS" for candidate in svgroup.candidates):
            return None

    rnames = [] if config.output_rnames else None

    genotypes = {}
    for candidate in svgroup.candidates:
        if config.output_rnames and candidate.rnames is not None:
            rnames.extend(candidate.rnames)
        if 0 not in candidate.genotypes:
            candidate.genotypes[0] = (".", ".", 0, 0, candidate.support, None)

        sample_id = candidate.sample_internal_id
        if sample_id in genotypes:
            a, b, gt_qual, dr, dv, ps = candidate.genotypes[0]
            cur_a, cur_b, cur_qual, cur_dr, cur_dv, cur_ps, cur_id = genotypes[sample_id]
            joined_id = cur_id + "," + config.id_prefix + candidate.id
            if (cur_a == ".") or (a != "." and (a, b) >= (cur_a, cur_b)):
                genotypes[sample_id] = (a, b, gt_qual, dr, dv, ps, joined_id)
            else:
                genotypes[sample_id] = (cur_a, cur_b, cur_qual, cur_dr, cur_dv, cur_ps, joined_id)
        else:
            a, b, gt_qual, dr, dv, ps = candidate.genotypes[0]
            genotypes[sample_id] = (a, b, gt_qual, dr, dv, ps, config.id_prefix + candidate.id)

    for sample_id in known_samples:
        if sample_id in genotypes:
            continue
        coverage = svgroup.coverages_nonincluded[sample_id]
        if coverage >= config.combine_null_min_coverage:
            genotypes[sample_id] = (0, 0, 0, coverage, 0, None, "NULL")
        else:
            genotypes[sample_id] = (".", ".", 0, coverage, 0, None, "NULL")

    if config.combine_consensus:
        tally = {}
        for a, b, gt_qual, dr, dv in genotypes.values():
            entry = tally.setdefault((a, b), {"count": 0, "qual": [], "dr": [], "dv": []})
            entry["count"] += 1
            entry["qual"].append(gt_qual)
            entry["dr"].append(dr)
            entry["dv"].append(dv)

        top_count = max(entry["count"] for entry in tally.values())
        tied = sorted(key for key, entry in tally.items() if entry["count"] == top_count)
        consensus_a, consensus_b = tied[-1]
        chosen = tally[(consensus_a, consensus_b)]

        genotypes = {
            0: (
                consensus_a,
                consensus_b,
                int(sum(chosen["qual"]) / chosen["count"]),
                sum(chosen["dr"]),
                sum(chosen["dv"]),
            )
        }

        if consensus_a != 1 and consensus_b != 1:
            return None

    if config.combine_pair_relabel:
        strongest = (0, 0)
        for sample_id in genotypes:
            a, b, qual, dr, dv, ps, joined_id = genotypes[sample_id]
            if qual > config.combine_pair_relabel_threshold and a != ".":
                strongest = max(strongest, (a, b))

        if strongest != (0, 0):
            for sample_id in genotypes:
                a, b, qual, dr, dv, ps, joined_id = genotypes[sample_id]
                if qual < config.combine_pair_relabel_threshold and a != ".":
                    genotypes[sample_id] = (strongest[0], strongest[1], qual, dr, dv, ps, joined_id)

    call_pos = int(util.median(candidate.pos for candidate in svgroup.candidates))
    call_svlen = int(util.median(candidate.svlen for candidate in svgroup.candidates))

    # Prefer the ALT representation whose length is closest to the call.
    call_alt = leader.alt
    alt_distance = abs(len(call_alt) - call_svlen)
    if leader.svtype == "INS":
        call_end = call_pos
        for candidate in svgroup.candidates:
            distance = abs(len(candidate.alt) - call_svlen)
            if distance < alt_distance:
                alt_distance = distance
                call_alt = candidate.alt
    else:
        call_end = call_pos + abs(call_svlen)

    svcall = SVCall(
        contig=leader.contig,
        pos=call_pos,
        id=f"{leader.svtype}.{task.sv_id:X}M{task.id:X}",
        ref="N",
        alt=call_alt,
        qual=round(util.mean(int(candidate.qual) for candidate in svgroup.candidates)),
        filter="PASS",
        info=dict(),
        svtype=leader.svtype,
        svlen=call_svlen,
        end=call_end,
        genotypes=genotypes,
        precise=(
            sum(int(candidate.precise) for candidate in svgroup.candidates)
            / float(len(svgroup.candidates)) > 0.5
        ),
        support=round(util.mean(candidate.support for candidate in svgroup.candidates)),
        rnames=rnames,
        postprocess=None,
        qc=True,
        nm=-1,
        fwd=sum(candidate.fwd for candidate in svgroup.candidates),
        rev=sum(candidate.rev for candidate in svgroup.candidates),
        coverage_upstream=util.mean_or_none_round(
            candidate.coverage_upstream for candidate in svgroup.candidates if candidate.coverage_upstream is not None
        ),
        coverage_start=util.mean_or_none_round(
            candidate.coverage_start for candidate in svgroup.candidates if candidate.coverage_start is not None
        ),
        coverage_center=util.mean_or_none_round(
            candidate.coverage_center for candidate in svgroup.candidates if candidate.coverage_center is not None
        ),
        coverage_end=util.mean_or_none_round(
            candidate.coverage_end for candidate in svgroup.candidates if candidate.coverage_end is not None
        ),
        coverage_downstream=util.mean_or_none_round(
            candidate.coverage_downstream for candidate in svgroup.candidates if candidate.coverage_downstream is not None
        ),
    )

    svcall.set_info("STDEV_POS", util.stdev(candidate.pos for candidate in svgroup.candidates))
    svcall.set_info("STDEV_LEN", util.stdev(candidate.svlen for candidate in svgroup.candidates))

    if abs(svcall.svlen) < config.minsvlen_screen:
        return None

    task.sv_id += 1

    return svcall


def classify_splits(read, leads, config, main_contig):
    """Interpret the alignment set of a read as candidate events.

    The alignments are walked in query order.  Depending on whether the
    reference advances faster or slower than the query between two
    consecutive alignments, the pair is read as an insertion, a deletion,
    a duplication, an inversion, or — when the reference sequence changes
    altogether — a breakend.

    Each alignment is annotated in place with a list of
    ``(svtype, start, length_or_info)`` tuples.
    """
    screen = config.minsvlen_screen
    reach = screen * config.dev_split_max_query_distance_mult
    min_breakend_span = config.bnd_min_split_length

    leads.sort(key=lambda lead: lead.qry_start)

    previous = leads[0]
    previous.svtypes_starts_lens = []

    if previous.qry_start >= config.long_ins_length * 0.5:
        previous.svtypes_starts_lens.append(("INS", previous.ref_start, None))

    for index in range(1, len(leads)):
        current = leads[index]
        current.svtypes_starts_lens = []
        query_gap = abs(current.qry_start - previous.qry_end)

        if current.contig == previous.contig:
            reverse = current.strand == "-"
            forward = not reverse

            if current.strand == previous.strand:
                _classify_same_strand(current, previous, forward, reverse, screen, reach, config, read)
            elif query_gap < reach:
                _classify_opposite_strand(current, previous, forward, reverse, screen)

        elif query_gap < reach:
            _classify_breakend(current, previous, main_contig, min_breakend_span)

        previous = current


def _classify_same_strand(current, previous, forward, reverse, screen, reach, config, read):
    """Interpret two alignments on the same reference that share a strand."""
    query_advance = current.qry_start - previous.qry_end
    reference_advance = current.ref_start - previous.ref_end
    reverse_reference_advance = previous.ref_start - current.ref_end

    if (forward
            and query_advance >= screen
            and reference_advance < reach
            and query_advance - reference_advance >= screen):
        # The query grew faster than the reference: inserted sequence.
        length = query_advance
        if length <= config.dev_seq_cache_maxlen:
            current.seq = read.query_sequence[previous.qry_end:current.qry_start]
        else:
            current.seq = None
        current.svtypes_starts_lens.append(("INS", current.ref_start, length))

    elif (reverse
          and query_advance >= screen
          and reverse_reference_advance < reach
          and query_advance - reverse_reference_advance >= screen):
        # Mirror image of the above on the opposite strand.
        length = query_advance
        if length <= config.dev_seq_cache_maxlen:
            current.seq = read.query_sequence[previous.qry_end:current.qry_start]
        else:
            current.seq = None
        current.svtypes_starts_lens.append(("INS", previous.ref_start, length))

    elif (forward
          and reference_advance >= screen
          and abs(current.qry_start - previous.qry_end) < reach
          and reference_advance - query_advance >= screen):
        # The reference grew faster than the query: deleted sequence.
        current.svtypes_starts_lens.append(
            ("DEL", current.ref_start, -(current.ref_start - previous.ref_end))
        )

    elif (reverse
          and reverse_reference_advance >= screen
          and abs(current.qry_start - previous.qry_end) < reach
          and reverse_reference_advance - query_advance >= screen):
        current.svtypes_starts_lens.append(
            ("DEL", previous.ref_start, -(previous.ref_start - current.ref_end))
        )

    elif forward and current.ref_start <= previous.ref_end:
        # The alignments overlap on the reference: duplicated sequence.
        if abs(current.qry_start - previous.qry_end) < reach:
            length = previous.ref_end - current.ref_start
            if length >= screen:
                current.svtypes_starts_lens.append(("DUP", current.ref_start, length))

    elif reverse and previous.ref_start <= current.ref_end:
        if abs(current.qry_start - previous.qry_end) < reach:
            length = current.ref_end - previous.ref_start
            if length >= screen:
                current.svtypes_starts_lens.append(("DUP", previous.ref_start, length))


def _classify_opposite_strand(current, previous, forward, reverse, screen):
    """Interpret two alignments on the same reference with opposite strands.

    The reference interval between them is traversed in opposite
    directions, which is the signature of an inversion.
    """
    query_gap = abs(current.qry_start - previous.qry_end)

    if forward and current.ref_start <= previous.ref_start:
        length = previous.ref_start - current.ref_start
        if length >= screen:
            current.svtypes_starts_lens.append(("INV", current.ref_start, length))

    elif forward and current.ref_start > previous.ref_start:
        length = current.ref_start - previous.ref_start
        if length >= screen:
            current.svtypes_starts_lens.append(("INV", previous.ref_start, length))

    elif reverse and current.ref_end >= previous.ref_end:
        length = current.ref_end - previous.ref_end
        if length >= screen:
            current.svtypes_starts_lens.append(("INV", previous.ref_end, length))

    elif reverse and current.ref_end < previous.ref_end:
        length = previous.ref_end - current.ref_end
        if length >= screen:
            current.svtypes_starts_lens.append(("INV", current.ref_end, length))


def _classify_breakend(current, previous, main_contig, min_span):
    """Interpret two alignments on different references as a breakend."""
    if current.contig == main_contig:
        near, far = current, previous
    else:
        near, far = previous, current

    if near.contig != main_contig:
        return
    if abs(previous.qry_end - previous.qry_start) < min_span:
        return
    if abs(current.qry_end - current.qry_start) < min_span:
        return

    near_first = near.qry_start < far.qry_start
    if near_first:
        start = near.ref_end if near.strand == "+" else near.ref_start
    else:
        start = near.ref_start if near.strand == "+" else near.ref_end

    near.svtypes_starts_lens.append((
        "BND",
        start,
        SVCallBNDInfo(far.contig, far.ref_start, near_first, near.strand != far.strand),
    ))
