"""Cross-read clustering.

Groups the leads of a region into clusters of mutually consistent
observations, and prepares them for the calling stage.
"""

from dataclasses import dataclass
import math
import statistics

import sv


MAX_CLUSTER_SPAN_BP = 1000


@dataclass
class Cluster:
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
    leadtab = leadtab_provider.leadtab[svtype]
    seeds = sorted(leadtab)

    if not seeds:
        return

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

    index = 0
    while index < len(clusters) - 1:
        current = clusters[index]
        following = clusters[index + 1]

        gap = following.start - current.end
        span = following.end - current.start

        by_spread = gap <= min(current.stdev_start, following.stdev_start) * config.cluster_r
        within_limit = gap <= MAX_CLUSTER_SPAN_BP
        merge = by_spread and within_limit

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
