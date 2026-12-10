"""Insertion consensus.

Several reads may span the same insertion and each carries its own version
of the inserted sequence.  This module derives a single consensus sequence
from those observations.
"""

from collections import Counter

import util


class Group:

    def __init__(self, anchors, mappings, consensus_min, consensus_max,
                 start_len, origin, support):
        self.anchors = anchors
        self.mappings = mappings
        self.consensus_min = consensus_min
        self.consensus_max = consensus_max
        self.start_len = start_len
        self.origin = origin
        self.support = support

    def flatten(self, frameshift_origin=False, return_debug=False):
        # An indel present in fewer than this fraction of the alignments
        # is treated as noise.
        indel_majority = 0.6

        consensus = ""
        origin_view = ""
        insertion_view = ""
        deletion_view = ""
        mapping_view = ""

        hold_until = self.consensus_min - 1

        for position in range(self.consensus_min, self.consensus_max + 1):
            if position not in self.mappings:
                origin_view += "-"
                insertion_view += "-"
                deletion_view += "-"
                mapping_view += "-"
                continue

            fragments = {"M": [], "I": [], "D": []}
            for maptype, maplen, map_last_i, map_i, map_j, map_lead in self.mappings[position]:
                fragments[maptype].append((maplen, map_lead.seq[map_last_i:map_i]))

            chosen = max(("M", "I", "D"), key=lambda kind: len(fragments[kind]))

            if chosen == "I" and fragments["M"] and fragments["I"] and (
                len(fragments["I"]) / float(len(fragments["M"]) + len(fragments["I"])) < indel_majority
            ):
                chosen = "N"

            if chosen == "D" and fragments["M"] and fragments["D"] and (
                len(fragments["D"]) / float(len(fragments["M"]) + len(fragments["D"])) < indel_majority
            ):
                chosen = "N"

            if chosen == "M":
                if len(fragments["M"]) < 3:
                    base, votes = fragments["M"][0][1][0], 1
                else:
                    base, votes = Counter(fragment[1][0] for fragment in fragments["M"]).most_common(1)[0]

                if position > hold_until:
                    consensus += base
                    origin_view += base
                else:
                    origin_view += "-"
                insertion_view += "-"
                deletion_view += "-"
                mapping_view += str(min(9, votes))

            elif chosen == "N":
                base = fragments["M"][0][1][0]
                votes = 1

                if position > hold_until:
                    consensus += base
                    origin_view += base
                else:
                    origin_view += "-"
                insertion_view += "-"
                deletion_view += "-"
                mapping_view += str(min(9, votes))

            elif frameshift_origin and chosen == "I":
                lengths = Counter(fragment[0] for fragment in fragments["I"])
                common_length, votes = lengths.most_common(1)[0]

                sizes = Counter(
                    len(fragment[1]) for fragment in fragments["I"]
                    if fragment[0] == common_length
                )
                common_size, _ = sizes.most_common(1)[0]

                origin_view += "^"
                insertion_view += str(min(9, common_length))
                deletion_view += "-"
                mapping_view += str(min(9, votes))

                candidates = [
                    fragment[1] for fragment in fragments["I"]
                    if fragment[0] == common_length and len(fragment[1]) == common_size
                ]

                for offset in range(common_size):
                    base, _ = Counter(fragment[offset] for fragment in candidates).most_common(1)[0]
                    consensus += base

                hold_until = position + common_size + common_length - 1

            elif frameshift_origin and chosen == "D":
                deletion_view = deletion_view[:-1] + str(min(9, fragments["D"][0][0]))

        if not return_debug:
            return consensus
        return origin_view, insertion_view, deletion_view, mapping_view, consensus


def make_group(lead, klen, skip, repetitive_kmers):
    anchors = {}
    for offset, kmer in iter_kmers(lead.seq, klen, skip):
        if kmer in repetitive_kmers:
            continue
        anchors.setdefault(kmer, []).append(offset)

    return Group(
        anchors=anchors,
        mappings={offset: [("M", 1, offset, offset + 1, offset, lead)] for offset in range(len(lead.seq))},
        consensus_min=0,
        consensus_max=len(lead.seq) - 1,
        start_len=len(lead.seq),
        origin=lead,
        support=[lead],
    )


def iter_kmers(seq, klen, skip):
    for offset in range(0, len(seq) - klen, skip):
        yield offset, seq[offset:offset + klen]


def from_leads(leads, initial_lead, max_grp=3, klen=15, skip=1,
               skip_repetitive=1, extend=False):
    # A k-mer that occurs more often than this is considered repetitive
    # and is not used as an anchor.
    repetitive_limit = len(leads) + 2

    counts = {}
    for offset, kmer in iter_kmers(initial_lead.seq, klen=klen, skip=skip_repetitive):
        counts[kmer] = counts.get(kmer, 0) + 1
    repetitive_kmers = {kmer for kmer, count in counts.items() if count > repetitive_limit}

    ordered = sorted(leads, key=lambda lead: len(lead.seq))
    groups = [make_group(initial_lead, klen, skip, repetitive_kmers)]

    for lead in ordered:
        if lead.seq is None:
            continue

        placed = False

        for group in groups[:max_grp]:
            last_offset = None
            last_anchor = None
            ambiguous = False
            first_offset = None
            first_anchor = None

            for offset, kmer in iter_kmers(lead.seq, klen=klen, skip=skip):
                if kmer not in group.anchors:
                    continue

                if len(set(group.anchors[kmer])) > 1:
                    if last_anchor is None:
                        continue

                    anchor = group.anchors[kmer][0]
                    for candidate in group.anchors[kmer][1:]:
                        if abs(candidate - (last_anchor + 1)) < abs(anchor - (last_anchor + 1)):
                            anchor = candidate
                    ambiguous = True
                else:
                    anchor = group.anchors[kmer][0]

                if first_offset is None and first_anchor is None:
                    first_offset = offset
                    first_anchor = anchor

                if last_offset is not None and last_anchor is not None:
                    lead_distance = offset - last_offset
                    group_distance = anchor - last_anchor

                    if not ambiguous and lead_distance > group_distance:
                        _record_gap(group, last_anchor, "D", group_distance - lead_distance,
                                    last_offset, offset, anchor, lead)
                    elif not ambiguous and lead_distance < group_distance:
                        _record_gap(group, last_anchor, "I", group_distance - lead_distance,
                                    last_offset, offset, anchor, lead)
                    else:
                        _record_match(group, last_anchor, last_offset, offset, lead)

                placed = True
                last_offset = offset
                last_anchor = anchor
                ambiguous = False

            if placed:
                group.support.append(lead)
                placed = True
                read_length = len(lead.seq)

                if extend and first_offset - (first_anchor - group.consensus_min) > 0:
                    for offset in range(first_offset, -1, -1):
                        position = first_anchor - (first_offset - offset)
                        if position <= group.consensus_min:
                            kmer = lead.seq[offset:offset + klen]
                            if kmer not in repetitive_kmers:
                                group.anchors[kmer] = [position]
                            group.consensus_min -= 1
                            group.mappings.setdefault(position, []).append(
                                ("M", 1, offset, offset + 1, first_anchor, lead)
                            )

                if extend and last_anchor + (read_length - last_offset) > group.consensus_max:
                    for offset in range(last_offset, read_length):
                        position = last_anchor + (offset - last_offset)
                        if position + klen >= group.consensus_max:
                            kmer = lead.seq[offset:offset + klen]
                            if kmer not in repetitive_kmers:
                                group.anchors[kmer] = [position]
                            group.consensus_max += 1
                            group.mappings.setdefault(position, []).append(
                                ("M", 1, offset, offset + 1, last_anchor, lead)
                            )
                break

        if not placed:
            groups.append(make_group(lead, klen, skip, repetitive_kmers))

    return groups


def _record_gap(group, position, maptype, maplen, last_offset, offset, anchor, lead):
    group.mappings.setdefault(position, []).append(
        (maptype, maplen, last_offset, offset, anchor, lead)
    )


def _record_match(group, position, last_offset, offset, lead):
    maplen = last_offset - offset
    anchor = position
    for step in range(last_offset, offset):
        group.mappings.setdefault(anchor, []).append(
            ("M", maplen, step, step + 1, position, lead)
        )
        anchor += 1


def novel_from_reads(best_lead, other_leads, klen, skip, skip_repetitive, debug=False):
    # A column may only deviate from the reference when at least this many
    # reads agree on the alternative, when the agreeing reads cover at least
    # this fraction of the alignments, when the aligned stretch covers at
    # least this fraction of the reference and is at least this similar, when
    # it contains at least this many identical bases, and when the winning
    # alternative beats the runner-up by this margin.
    min_votes = 2
    min_fraction = 0.25
    min_span = 0.2
    min_identity = 0.5
    min_identity_count = 5
    min_margin = 3

    reference = best_lead.seq

    anchors = {}
    taboo = set()
    for offset, kmer in iter_kmers(reference, klen=klen, skip=skip_repetitive):
        if kmer in taboo:
            continue
        if kmer in anchors:
            del anchors[kmer]
            taboo.add(kmer)
            continue
        anchors[kmer] = offset

    alignments = []

    for lead in other_leads:
        last_offset = None
        last_anchor = None
        aligned = ""
        span = 0

        for offset, kmer in iter_kmers(lead.seq, klen=klen, skip=skip):
            if kmer not in anchors:
                continue

            anchor = anchors[kmer]
            if abs(anchor - offset) > klen:
                continue
            if last_offset is not None and anchor <= last_offset:
                continue

            if last_offset is None:
                if offset > 0:
                    aligned = "-" * anchor
            else:
                step_anchor = anchor - last_anchor
                step_lead = offset - last_offset

                if len(aligned) + step_anchor > len(reference):
                    step_anchor = len(reference) - len(aligned)

                if step_anchor == step_lead and step_anchor > 0:
                    span += (offset - last_offset)
                    identical = 0
                    for step in range(1, (offset - last_offset) + 1):
                        if lead.seq[last_anchor + step] == reference[last_offset + step]:
                            identical += 1
                    identity = identical / float(offset - last_offset)

                    if identity >= min_identity:
                        aligned += lead.seq[last_anchor:offset][:step_anchor]
                    else:
                        aligned += "-" * step_anchor
                else:
                    aligned += "-" * step_anchor

            last_offset = anchor
            last_anchor = offset

        if len(aligned) < len(reference):
            aligned += "-" * (len(reference) - len(aligned))

        refined = []
        position = 0
        while position < len(reference):
            if aligned[position] == "-":
                refined.append("-")
                position += 1
                continue

            stretch = []
            identical = 0
            while position < len(reference) and aligned[position] != "-":
                identical += (reference[position] == aligned[position])
                stretch.append(aligned[position])
                position += 1

            if identical / float(len(stretch)) > min_identity and identical > min_identity_count:
                refined.append("".join(stretch))
            else:
                refined.append("-" * len(stretch))

        aligned = "".join(refined)

        if span / float(len(reference)) > min_span:
            alignments.append(aligned)

    depth = 1
    for position in range(len(reference)):
        depth = max(depth, len([reference[position]] + [a[position] for a in alignments if a[position] not in "^_"]))
    depth = float(depth)

    consensus = ""
    for position in range(len(reference)):
        observed = [a[position] for a in alignments if a[position] != "-"]

        if len(observed) < min_votes or len(observed) / depth < min_fraction:
            consensus += reference[position]
            continue

        ranked = util.most_common([reference[position]] + observed)
        if len(ranked) > 1 and ranked[0][0] - ranked[1][0] >= min_margin:
            consensus += ranked[0][1]
        else:
            consensus += reference[position]

    return consensus
