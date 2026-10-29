#!/usr/bin/env python3
#
# LoPanSV
# Low-depth Pangenome-based Structural Variant caller
#
# This module was independently re-implemented for LoPanSV. The upstream
# Sniffles2 lineage is acknowledged in the LICENSE file shipped alongside
# this distribution.
#
# Modified distribution: LoPanSV project (low-depth pangenome SV calling)
#

"""Grouping read observations into candidate variants.

The signal extraction layer produces *leads*: one observation per read of
a possible structural variant.  This module collects the leads of a region
into *clusters* of mutually consistent observations, and prepares them for
the calling stage.

The clustering proceeds in two steps:

1. *Seeding* — the leads are bucketed by the genomic bin they start in,
   and each bucket becomes a first approximation of a cluster.
2. *Merging* — neighbouring buckets are joined when their positions are
   consistent with the spread observed inside them.  Merging is
   deliberately conservative: a hard distance limit prevents two distinct
   variants from being collapsed into one.
"""

from dataclasses import dataclass
import math
import statistics

import sv


# Beyond this distance two clusters are never merged, regardless of how
# wide their internal spread is.
MAX_CLUSTER_SPAN_BP = 1000


@dataclass
class Cluster:
    """A group of leads believed to describe one structural variant."""
    id: str
    svtype: str
    contig: str
    start: int
    end: int
    seed: int
    leads: list
    repeat: bool
    leads_long: list

    def compute_metrics(self, max_n=100):
        """Derive the spread measures used for merging and QC.

        The measures are computed on a capped subsample of the leads so
        that a cluster with thousands of reads stays cheap to process.
        """
        self.span = self.end - self.start

        sample_size = min(len(self.leads), max_n)
        if sample_size == 0:
            self.mean_svlen = 0
            self.stdev_start = 0
            return

        stride = int(len(self.leads) / sample_size)

        sampled = [self.leads[i] for i in range(0, len(self.leads), stride)]

        lengths = [lead.svlen for lead in sampled if lead.svlen is not None]
        self.mean_svlen = sum(lengths) / float(len(lengths)) if lengths else 0

        if sample_size > 1:
            self.stdev_start = statistics.stdev(lead.ref_start for lead in sampled)
        else:
            self.stdev_start = 0


def merge_inner(cluster, threshold):
    """Merge the leads of one read that describe the same event.

    A read may carry several observations of the same variant — for
    instance a deletion split over two alignment blocks.  Those are folded
    into a single lead.  Observations of *different* types are never
    folded together; they split the group instead.

    A threshold of -1 disables the distance check entirely, which is what
    tandem repeat regions need.
    """
    per_read = {}
    for lead in cluster.leads:
        per_read.setdefault(lead.read_qname, []).append(lead)

    merged = []

    for read_name in per_read:
        observations = per_read[read_name]
        observations.sort(key=lambda lead: lead.ref_start)

        current = observations[0]
        previous = observations[0]

        for observation in observations[1:]:
            if threshold == -1:
                close = True
            else:
                close = (
                    (abs(observation.ref_start - previous.ref_end) < threshold
                     or abs(observation.ref_start - previous.ref_start) < threshold)
                    and
                    (abs(observation.qry_start - previous.qry_end) < threshold
                     or abs(observation.qry_start - previous.qry_start) < threshold)
                )

            if close and current.svtype == observation.svtype:
                current.svlen += observation.svlen
                if observation.seq is None or current.seq is None:
                    current.seq = None
                else:
                    current.seq += observation.seq
            else:
                merged.append(current)
                current = observation

            previous = observation

        merged.append(current)

    cluster.leads = merged
    return cluster


def resplit(cluster, prop, binsize, merge_threshold_min, merge_threshold_frac):
    """Split a cluster that turned out to hold more than one variant.

    The leads are bucketed by the value of ``prop``; buckets that are
    closer to each other than the given threshold are joined again.
    """
    buckets = {}
    for lead in cluster.leads:
        value = prop(lead)
        if value is None:
            continue
        bucket = int(abs(value) / binsize) * binsize
        buckets.setdefault(bucket, []).append(lead)

    ordered = sorted(buckets.keys())

    index = 1
    while len(ordered) > 1 and index < len(ordered):
        earlier = ordered[index - 1]
        later = ordered[index]

        threshold = max(merge_threshold_min, min(later, earlier) * merge_threshold_frac)
        if abs(later - earlier) <= threshold:
            buckets[later].extend(buckets[earlier])
            ordered.pop(index - 1)
            index = max(0, index - 2)
        else:
            index += 1

    for bucket in ordered:
        yield Cluster(
            id=f"{cluster.id}.{bucket}",
            svtype=cluster.svtype,
            contig=cluster.contig,
            start=cluster.start,
            end=cluster.end,
            seed=cluster.seed,
            leads=buckets[bucket],
            repeat=cluster.repeat,
            leads_long=cluster.leads_long,
        )


def resplit_bnd(cluster, merge_threshold):
    """Split a breakend cluster by the location of its mate.

    Breakends pointing at different mates are obviously different events,
    and breakends pointing at nearby positions of the same mate are
    treated as one event.
    """
    by_mate = {}

    for lead in cluster.leads:
        mate = lead.bnd_info.mate_contig
        positions = by_mate.setdefault(mate, {})

        if merge_threshold > 0:
            bucket = int(lead.bnd_info.mate_ref_start / merge_threshold) * merge_threshold
        else:
            bucket = 0

        positions.setdefault(bucket, []).append(lead)

    for mate in by_mate:
        buckets = sorted(by_mate[mate])
        current = list(by_mate[mate][buckets[0]])
        previous_bucket = buckets[0]

        for bucket in buckets[1:]:
            if bucket - previous_bucket <= merge_threshold:
                current.extend(by_mate[mate][bucket])
            else:
                if current:
                    yield Cluster(
                        id=f"{cluster.id}.CHR2.{mate}.POS2.{bucket}",
                        svtype=cluster.svtype,
                        contig=cluster.contig,
                        start=cluster.start,
                        end=cluster.end,
                        seed=cluster.seed,
                        leads=list(current),
                        repeat=cluster.repeat,
                        leads_long=None,
                    )
                current = list(by_mate[mate][bucket])

            previous_bucket = bucket

        if current:
            yield Cluster(
                id=f"{cluster.id}.CHR2.{mate}.POS2.{buckets[-1]}",
                svtype=cluster.svtype,
                contig=cluster.contig,
                start=cluster.start,
                end=cluster.end,
                seed=cluster.seed,
                leads=list(current),
                repeat=cluster.repeat,
                leads_long=None,
            )


def resolve(svtype, leadtab_provider, config, tr):
    """Build the clusters of one variant type in the current region.

    Yields the clusters in ascending order of their position.
    """
    leadtab = leadtab_provider.leadtab[svtype]
    seeds = sorted(leadtab)

    if not seeds:
        return

    # Tandem repeat regions need special treatment: leads inside them are
    # merged much more aggressively, because a repeat tends to scatter a
    # single event over a wide range of positions.
    repeat_index = 0
    if tr is not None:
        if not tr:
            tr = None
        else:
            repeat_start, repeat_end = tr[repeat_index]

    clusters = []

    for seed_index, seed in enumerate(seeds):
        if config.dev_call_region is not None:
            if seed < config.dev_call_region["start"] or seed > config.dev_call_region["end"]:
                continue

        in_repeat = False
        if tr is not None and repeat_index < len(tr):
            while repeat_end < seed and repeat_index + 1 < len(tr):
                repeat_index += 1
                repeat_start, repeat_end = tr[repeat_index]
            if repeat_start < seed < repeat_end:
                in_repeat = True

        if svtype == "INS":
            # Insertions reported without a length (soft-clipped reads) are
            # kept apart: they support the call but carry no geometry.
            leads = [lead for lead in leadtab[seed] if lead.svlen is not None]
            leads_long = [lead for lead in leadtab[seed] if lead.svlen is None]
        else:
            leads = leadtab[seed]
            leads_long = None

        cluster = Cluster(
            id=f"CL.{svtype}.{leadtab_provider.contig}.{leadtab_provider.start}.{seed_index}",
            svtype=svtype,
            contig=leadtab_provider.contig,
            start=seed,
            end=seed + config.cluster_binsize,
            seed=seed,
            leads=leads,
            repeat=in_repeat or config.repeat,
            leads_long=leads_long,
        )

        cluster.compute_metrics()
        clusters.append(cluster)

    # --- Merge neighbouring clusters --------------------------------------
    index = 0
    while index < len(clusters) - 1:
        current = clusters[index]
        following = clusters[index + 1]

        gap = following.start - current.end
        span = following.end - current.start

        # Two clusters may be merged when the distance between them is
        # within the spread observed inside them ...
        by_spread = gap <= min(current.stdev_start, following.stdev_start) * config.cluster_r
        # ... and never when they are simply too far apart.
        within_limit = gap <= MAX_CLUSTER_SPAN_BP
        merge = by_spread and within_limit

        # Inside a tandem repeat the length of the variant is a better
        # guide than its position.
        if (config.repeat or current.repeat or following.repeat) and span <= min(
            config.cluster_repeat_h_max,
            (abs(current.mean_svlen) + abs(following.mean_svlen)) * config.cluster_repeat_h,
        ):
            merge = True

        if svtype == "BND" and gap <= config.cluster_merge_bnd:
            merge = True

        if merge:
            clusters.pop(index + 1)
            current.leads += following.leads
            if svtype == "INS" and current.leads_long is not None and following.leads_long is not None:
                current.leads_long += following.leads_long
            current.end = following.end
            current.repeat = current.repeat or following.repeat
            current.compute_metrics()
            index = max(0, index - 2)

        index += 1

    if config.dev_trace_read:
        for cluster in clusters:
            for lead in cluster.leads:
                if lead.read_qname == config.dev_trace_read:
                    print(f"[DEV_TRACE_READ [2/4] [cluster.resolve] Read lead {lead} is in "
                          f"cluster {cluster.id}, containing a total of {len(cluster.leads)} leads")

    if config.dev_dump_clusters:
        filename = (f"{config.input}.clusters.{svtype}.{leadtab_provider.contig}."
                    f"{leadtab_provider.start}.{leadtab_provider.end}.bed")
        print(f"Dumping clusters to {filename}")
        with open(filename, "w") as handle:
            for cluster in clusters:
                description = f"ID={cluster.id}, #LEADS={len(cluster.leads)}; "
                for lead in cluster.leads:
                    description += (f"(ref_start={lead.ref_start},svlen={lead.svlen},"
                                    f"source={lead.source}); ")
                handle.write(f"{cluster.contig}\t{cluster.start}\t{cluster.end}\t\"{description}\"\n")

    # --- Finalise the clusters --------------------------------------------
    for cluster in clusters:
        if not cluster.leads:
            continue

        if svtype == "BND":
            if config.dev_no_resplit:
                yield cluster
            else:
                for split in resplit_bnd(cluster, merge_threshold=config.cluster_merge_bnd):
                    yield split
            continue

        if svtype in ("INS", "DEL"):
            # Inside a repeat the observations of one read are merged no
            # matter how far apart they are.
            threshold = -1 if cluster.repeat else config.cluster_merge_pos
            merge_inner(cluster, threshold)

        if not config.dev_no_resplit_repeat and not config.dev_no_resplit:
            for split in resplit(
                cluster,
                prop=lambda lead: lead.svlen,
                binsize=config.cluster_resplit_binsize,
                merge_threshold_min=config.minsvlen,
                merge_threshold_frac=config.cluster_merge_len,
            ):
                yield split
        else:
            yield cluster


def resolve_block_groups(svtype, svcands, groups_initial, config):
    """Group candidates coming from different samples.

    Used when several samples are combined: candidates that describe the
    same variant are collected into one group so that a single call can be
    emitted for them.
    """
    groups = groups_initial

    for candidate in sorted(svcands, key=lambda item: item.support, reverse=True):
        best_group = None
        best_distance = math.inf

        if svtype == "BND":
            mate_contig = candidate.bnd_info.mate_contig
            mate_position = candidate.bnd_info.mate_ref_start

            for group in groups:
                distance = (abs(group.pos_mean - candidate.pos)
                            + abs(group.bnd_mate_ref_start_mean - mate_position))
                if (distance < best_distance
                        and distance <= config.cluster_merge_bnd * 2
                        and group.bnd_mate_contig == mate_contig):
                    if (not config.combine_separate_intra
                            or candidate.sample_internal_id not in group.included_samples):
                        best_group = group
                        best_distance = distance
        else:
            for group in groups:
                distance = (abs(group.pos_mean - candidate.pos)
                            + abs(abs(group.len_mean) - abs(candidate.svlen)))
                shortest = float(min(abs(group.len_mean), abs(candidate.svlen)))
                if (shortest > 0
                        and distance < best_distance
                        and distance <= config.combine_match * math.sqrt(shortest)
                        and distance <= config.combine_match_max):
                    if (not config.combine_separate_intra
                            or candidate.sample_internal_id not in group.included_samples):
                        best_group = group
                        best_distance = distance

        if best_group is None:
            group = sv.SVGroup(
                candidates=[candidate],
                pos_mean=float(candidate.pos),
                len_mean=float(abs(candidate.svlen)),
                included_samples=set([candidate.sample_internal_id]),
                coverages_nonincluded=dict(),
            )
            if svtype == "BND":
                group.bnd_mate_contig = mate_contig
                group.bnd_mate_ref_start_mean = mate_position
            groups.append(group)
        else:
            # Update the running means of the group.
            group_size = len(best_group.candidates)
            best_group.pos_mean = (best_group.pos_mean * group_size + candidate.pos) / (group_size + 1)
            best_group.len_mean = (best_group.len_mean * group_size + abs(candidate.svlen)) / (group_size + 1)

            if svtype == "BND":
                best_group.bnd_mate_ref_start_mean = (
                    best_group.bnd_mate_ref_start_mean * group_size + mate_position
                ) / (group_size + 1)

            best_group.candidates.append(candidate)
            best_group.included_samples.add(candidate.sample_internal_id)

    return groups
