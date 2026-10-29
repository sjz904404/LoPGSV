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

"""Distributing the work over several processes.

The genome is cut into regions; every region is processed by exactly one
worker.  The workers exchange their results with the main process through
a pipe, and each of them keeps its own copy of the configuration.

A worker performs four steps for a region:

1. collect the read observations of the region,
2. turn them into clusters and candidate variants,
3. apply the quality filters,
4. hand the surviving candidates back to the main process.
"""

from dataclasses import dataclass
import gc
import math

import pysam

import leadprov
import cluster
import sv
import postprocessing
import snf
import util


@dataclass
class Task:
    """One unit of work: a genomic region."""
    id: int
    sv_id: int
    contig: str
    start: int
    end: int
    assigned_process_id: int = None
    lead_provider: object = None
    bam: object = None
    tandem_repeats: list = None
    genotype_svs: list = None

    def build_leadtab(self, config):
        """Collect the read observations of the region."""
        assert self.lead_provider is None

        self.bam = pysam.AlignmentFile(config.input, config.input_mode, require_index=True)
        self.lead_provider = leadprov.LeadProvider(config, self.id * config.task_read_id_offset_mult)
        spillover = self.lead_provider.build_leadtab(self.contig, self.start, self.end, self.bam)

        return spillover, self.lead_provider.read_count

    def call_candidates(self, keep_qc_fails, config):
        """Turn the observations of the region into candidate variants."""
        candidates = []

        for svtype in sv.TYPES:
            for svcluster in cluster.resolve(svtype, self.lead_provider, config, self.tandem_repeats):
                for svcall in sv.call_from(svcluster, config, keep_qc_fails, self):
                    if config.dev_trace_read is not False:
                        if any(lead.read_qname == config.dev_trace_read for lead in svcluster.leads):
                            import copy
                            trace = copy.deepcopy(svcall)
                            trace.postprocess = None
                            print(f"[DEV_TRACE_READ] [3/4] [Task.call_candidates] "
                                  f"Read {config.dev_trace_read} -> Cluster {svcluster.id} -> "
                                  f"preliminary SVCall {trace}")
                    candidates.append(svcall)

        self.coverage_average_fwd, self.coverage_average_rev = postprocessing.coverage(
            candidates, self.lead_provider, config
        )
        self.coverage_average_total = self.coverage_average_fwd + self.coverage_average_rev

        return candidates

    def finalize_candidates(self, candidates, keep_qc_fails, config):
        """Apply the quality filters to the candidates of the region."""
        passed = []

        for svcall in candidates:
            svcall.qc = svcall.qc and postprocessing.qc_sv(svcall, config)
            if not keep_qc_fails and not svcall.qc:
                continue

            svcall.qc = svcall.qc and postprocessing.qc_sv_support(
                svcall, self.coverage_average_total, config
            )
            if not keep_qc_fails and not svcall.qc:
                continue

            postprocessing.annotate_sv(svcall, config)

            svcall.qc = svcall.qc and postprocessing.qc_sv_post_annotate(svcall, config)

            if config.dev_trace_read is not False:
                if any(lead.read_qname == config.dev_trace_read
                       for lead in svcall.postprocess.cluster.leads):
                    import copy
                    trace = copy.deepcopy(svcall)
                    trace.postprocess = None
                    print(f"[DEV_TRACE_READ] [4/4] [Task.finalize_candidates] "
                          f"Read {config.dev_trace_read} -> Cluster "
                          f"{svcall.postprocess.cluster.id} -> finalized SVCall, "
                          f"QC={trace.qc}: {trace}")

            if not keep_qc_fails and not svcall.qc:
                continue

            # Variants that are far too long to be credible are dropped.
            if abs(svcall.svlen) > 50000:
                continue

            # The internal state is not part of the output.
            svcall.finalize()
            passed.append(svcall)

        return passed

    def combine(self, config):
        """Merge the candidates of several samples into joint calls.

        The samples are read block by block so that only the relevant
        part of every file has to be held in memory.
        """
        samples = {}
        for snf_info in config.snf_input_info:
            handle = open(snf_info["filename"], "rb")
            snf_in = snf.SNFile(config, handle, filename=snf_info["filename"])
            snf_in.read_header()
            samples[snf_info["internal_id"]] = (snf_info["filename"], snf_in.header, snf_in)

            if config.combine_close_handles:
                snf_in.close()

        svcalls = []

        # Candidates are gathered in position bins before they are grouped,
        # so that the grouping never has to look at the whole sample.
        bin_size = config.combine_min_size
        bin_limit = max(25, int(len(config.snf_input_info) * 0.5))
        overlap = config.combine_overlap_abs

        sample_ids = set(internal_id for internal_id in samples)

        # Groups that are still open at the end of a block are carried over
        # to the next one, so that a variant spanning a block border is
        # not reported twice.
        open_groups = {svtype: [] for svtype in sv.TYPES}
        candidates_processed = 0

        for block_index in range(self.start, self.end + config.snf_block_size, config.snf_block_size):
            sample_blocks = {}
            for internal_id, (filename, header, sample_snf) in samples.items():
                sample_blocks[internal_id] = sample_snf.read_blocks(self.contig, block_index)

            for svtype in sv.TYPES:
                bins = {}

                for internal_id, (filename, header, sample_snf) in samples.items():
                    blocks = sample_blocks[internal_id]
                    if blocks is None:
                        continue
                    for block in blocks:
                        for candidate in block[svtype]:
                            candidate.sample_internal_id = internal_id

                            bucket = int(candidate.pos / bin_size) * bin_size
                            bins.setdefault(bucket, []).append(candidate)
                        candidates_processed += len(block[svtype])

                if not bins:
                    continue

                carried = []
                carried_size = 0
                keep = open_groups[svtype]

                ordered_bins = sorted(bins)
                for bucket in ordered_bins:
                    carried.extend(bins[bucket])
                    carried_size += bin_size

                    if (not config.combine_exhaustive and len(carried) >= bin_limit) \
                            or bucket == ordered_bins[-1]:
                        if not carried:
                            carried_size = 0
                            continue

                        groups = cluster.resolve_block_groups(svtype, carried, keep, config)
                        ready = []
                        keep = []

                        for group in groups:
                            coverage_bin = (int(group.pos_mean / config.coverage_binsize_combine)
                                            * config.coverage_binsize_combine)

                            for missing in sample_ids - group.included_samples:
                                blocks = sample_blocks[missing]
                                if blocks is not None and coverage_bin in blocks[0]["_COVERAGE"]:
                                    coverage = blocks[0]["_COVERAGE"][coverage_bin]
                                else:
                                    coverage = 0

                                if missing in group.coverages_nonincluded:
                                    group.coverages_nonincluded[missing] = max(
                                        coverage, group.coverages_nonincluded[missing]
                                    )
                                else:
                                    group.coverages_nonincluded[missing] = coverage

                            if abs(group.pos_mean - bucket) < max(carried_size * 0.5, overlap):
                                keep.append(group)
                            else:
                                ready.append(group)

                        svcalls.extend(sv.call_groups(ready, config, self))
                        carried_size = 0
                        carried = []

                open_groups[svtype] = keep

        for svtype in sv.TYPES:
            svcalls.extend(sv.call_groups(open_groups[svtype], config, self))

        return svcalls, candidates_processed


@dataclass
class Process:
    """A worker process and the pipe it communicates over."""
    id: int
    process: object = None
    pipe_main: object = None
    externals: list = None


def Main(proc_id, config, pipe):
    """Entry point of a worker process."""
    try:
        if config.dev_profile:
            import cProfile
            cProfile.runctx("Main_Internal(proc_id,config,pipe)", globals(), locals(), sort="cumulative")
        else:
            Main_Internal(proc_id, config, pipe)
    except Exception as exc:
        pipe.send(["worker_exception", ""])
        raise exc


def Main_Internal(proc_id, config, pipe):
    """The command loop of a worker process."""
    while True:
        command, argument = pipe.recv()

        if command == "call_sample":
            task = argument
            result = {}

            # Candidates are kept even when they fail the quality filters
            # when the result has to be written to an intermediate file.
            qc = False if (config.snf is not None or config.no_qc) else True

            _, read_count = task.build_leadtab(config)
            candidates = task.call_candidates(qc, config)
            calls = task.finalize_candidates(candidates, not qc, config)

            if config.no_qc:
                result["svcalls"] = calls
            else:
                result["svcalls"] = [call for call in calls if call.qc]

            if config.snf is not None:
                snf_filename = f"{config.snf}.tmp_{task.id}.snf"

                with open(snf_filename, "wb") as handle:
                    snf_out = snf.SNFile(config, handle)
                    for candidate in candidates:
                        snf_out.store(candidate)
                    snf_out.annotate_block_coverages(task.lead_provider)
                    snf_out.write_and_index()
                    handle.close()

                result["snf_filename"] = snf_filename
                result["snf_index"] = snf_out.get_index()
                result["snf_total_length"] = snf_out.get_total_length()
                result["snf_candidate_count"] = len(candidates)
                result["has_snf"] = True
            else:
                result["has_snf"] = False

            result["task_id"] = task.id
            result["processed_read_count"] = read_count
            result["coverage_average_total"] = task.coverage_average_total
            pipe.send(["return_call_sample", result])

            del task
            gc.collect()

        elif command == "genotype_vcf":
            task = argument
            result = {}

            qc = False
            _, read_count = task.build_leadtab(config)
            candidates = task.call_candidates(qc, config=config)
            task.finalize_candidates(candidates, not qc, config=config)

            # The known variants are bucketed so that each candidate only
            # has to be compared with the variants nearby.
            bin_size = 5000
            edge = int(bin_size / 10)
            known_bins = {svtype: {} for svtype in sv.TYPES}

            for known in task.genotype_svs:
                known.genotype_match_sv = None
                known.genotype_match_dist = math.inf

                if known.svtype not in known_bins:
                    continue

                buckets = [int(known.pos / bin_size) * bin_size]
                if known.pos % bin_size < edge:
                    buckets.append((int(known.pos / bin_size) - 1) * bin_size)
                if known.pos % bin_size > bin_size - edge:
                    buckets.append((int(known.pos / bin_size) + 1) * bin_size)

                for bucket in buckets:
                    known_bins[known.svtype].setdefault(bucket, []).append(known)

            for candidate in candidates:
                bucket = int(candidate.pos / bin_size) * bin_size
                if bucket not in known_bins[candidate.svtype]:
                    continue

                if candidate.svtype == "BND":
                    for known in known_bins[candidate.svtype][bucket]:
                        distance = abs(known.pos - candidate.pos)
                        if distance < known.genotype_match_dist and distance <= config.cluster_merge_bnd:
                            if candidate.bnd_info.mate_contig == known.bnd_info.mate_contig:
                                known.genotype_match_sv = candidate
                                known.genotype_match_dist = distance
                else:
                    for known in known_bins[candidate.svtype][bucket]:
                        distance = (abs(known.pos - candidate.pos)
                                    + abs(abs(known.svlen) - abs(candidate.svlen)))
                        shortest = float(min(abs(known.svlen), abs(candidate.svlen)))
                        if (shortest > 0
                                and distance < known.genotype_match_dist
                                and distance <= config.combine_match * math.sqrt(shortest)
                                and distance <= config.combine_match_max):
                            known.genotype_match_sv = candidate
                            known.genotype_match_dist = distance

            postprocessing.coverage(task.genotype_svs, task.lead_provider, config)

            # Variants that no candidate matched are reported as absent.
            for known in task.genotype_svs:
                probes = [known.coverage_start, known.coverage_center, known.coverage_end]
                probes = [value for value in probes if value is not None]
                if not probes:
                    return

                coverage = round(sum(probes) / len(probes))
                known.genotypes = {}
                if coverage > 0:
                    known.genotypes[0] = (0, 0, 0, coverage, 0, None)
                else:
                    known.genotypes[0] = config.genotype_none

            result = {}
            result["task_id"] = task.id
            result["processed_read_count"] = read_count
            result["svcalls"] = task.genotype_svs
            pipe.send(["return_genotype_vcf", result])

            del task
            gc.collect()

        elif command == "combine":
            task = argument
            result = {}

            result["svcalls"], candidates_processed = task.combine(config)

            result["task_id"] = task.id
            result["processed_read_count"] = candidates_processed
            pipe.send(["return_combine", result])

            del task
            gc.collect()

        elif command == "finalize":
            return
