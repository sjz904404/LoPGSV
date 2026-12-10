#!/usr/bin/env python3
"""Command line entry point of LoPanSV.

Three modes:

``lopg call``
    Detection only: an alignment file in, a candidate variant set out.
``lopg filter``
    Pangenome consistency filter only: a candidate set in, the filtered set out.
``lopg``
    Both, one after the other.
"""

import json
import math
import multiprocessing
import os
import sys
import time

import pysam

import config
import parallel
import snf
import util
import vcf


DEV_MONITOR_MEM = False


def _worker_memory_mb():
    if not DEV_MONITOR_MEM:
        return 0.0
    try:
        import psutil
    except ImportError:
        return 0.0
    try:
        current = psutil.Process(os.getpid())
        total = current.memory_info().rss
        for child in current.children(recursive=True):
            total += child.memory_info().rss
        return total / (1000.0 * 1000.0)
    except Exception:
        return 0.0


def _determine_mode(config):
    extensions = [path.split(".")[-1].lower() for path in config.input]

    if len(set(extensions)) > 1:
        util.fatal_error_main(
            "Please specify either: a single .bam/.cram file - OR - one or more "
            ".snf files - OR - a single .tsv file containing a list of .snf files "
            f"and optional sample ids as input. (supplied were: {list(set(extensions))})"
        )

    if "bam" in extensions or "cram" in extensions:
        if extensions.count("bam") + extensions.count("cram") > 1:
            util.fatal_error_main(
                f"Please specify max 1 .bam/.cram file as input "
                f"(got {extensions.count('bam') + extensions.count('cram')})"
            )

        config.input = config.input[0]
        config.mode = "genotype_vcf" if config.genotype_vcf is not None else "call_sample"

        config.input_is_cram = False
        if "bam" in extensions:
            config.input_mode = "rb"
        elif "cram" in extensions:
            config.input_mode = "rc"
            config.input_is_cram = True

    elif "snf" in extensions or "tsv" in extensions:
        config.mode = "combine"

    else:
        util.fatal_error_main(
            "Failed to determine run mode from input. Please specify either: a "
            "single .bam file - OR - one or more .snf files - OR - a single .tsv "
            "file containing a list of .snf files and optional sample ids as input."
        )

    if config.mode != "call_sample" and config.snf is not None:
        util.fatal_error_main(f"--snf cannot be used with run mode {config.mode}")

    if config.vcf is None and config.snf is None:
        util.fatal_error_main(
            "Please specify at least one of: --vcf or --snf for output "
            "(both may be used at the same time)"
        )


def _prepare_sample_names(config):
    if config.mode == "call_sample":
        if config.sample_id is None:
            config.sample_ids_vcf = [(0, "SAMPLE")]
        else:
            config.sample_ids_vcf = [(0, config.sample_id)]

    elif config.mode == "combine":
        config.sample_id = None
        if config.combine_consensus:
            config.sample_ids_vcf = [(0, "CONSENSUS")]
        else:
            config.sample_ids_vcf = []


def _announce(config):
    print(f"Running {config.version}, build {config.build}")
    print(f"  Run Mode: {config.mode}")
    print(f"  Start on: {config.start_date}")
    print(f"  Working dir: {config.workdir}")
    print(f"  Used command: {config.command}")
    print(f"  Seq platform: {config.seq_platform}")
    print(f"  Merge fragments: {config.merge_fragments} "
          f"({config.merge_fragments_source})")
    print("==============================")


def _open_alignment_file(config):
    print(f"Opening for reading: {config.input}")
    bam_in = pysam.AlignmentFile(config.input, config.input_mode)

    try:
        if not bam_in.check_index():
            raise ValueError
    except ValueError:
        util.fatal_error_main(
            f"Unable to load index for input file '{config.input}'. Please verify "
            "that your input file is sorted + indexed and that the index .bai file "
            "is valid and in the right location."
        )

    contig_repeats = {}
    if config.tandem_repeats is not None:
        contig_repeats = util.load_tandem_repeats(
            config.tandem_repeats, config.tandem_repeat_region_pad
        )
        print(f"Opening for reading: {config.tandem_repeats} (tandem repeat "
              f"annotations for {len(contig_repeats)} contigs)")

    return bam_in, contig_repeats


def _read_genotype_targets(config):
    path, extension = os.path.splitext(config.genotype_vcf)
    extension = extension.lower()

    if extension == ".gz":
        handle = pysam.BGZFile(config.genotype_vcf, "rb")
    elif extension == ".vcf":
        handle = open(config.genotype_vcf, "r")
    else:
        util.fatal_error_main(
            "Expected a .vcf or .vcf.gz file for genotyping using --genotype-vcf"
        )

    reader = vcf.VCF(config, handle)

    order = []
    by_line = {}
    by_contig = {}

    for svcall in reader.read_svs_iter():
        if svcall.contig not in by_contig:
            by_contig[svcall.contig] = []
        assert svcall.raw_vcf_line_index not in by_line
        order.append(svcall.raw_vcf_line_index)
        by_line[svcall.raw_vcf_line_index] = svcall
        by_contig[svcall.contig].append(svcall)

    print(f"Opening for reading: {config.genotype_vcf} "
          f"(read {len(by_line)} SVs to be genotyped)")

    return reader, order, by_line, by_contig


def _open_output(config):
    config.vcf_output_bgz = False
    vcf_out = None
    snf_out = None
    snf_parts = []

    if config.vcf is not None:
        path, extension = os.path.splitext(config.vcf)
        if extension in (".gz", ".bgz"):
            config.vcf_output_bgz = True

        traits = []
        traits.append("multi-sample" if config.mode == "combine" else "single-sample")
        if config.sort:
            traits.append("sorted")
        if config.vcf_output_bgz:
            traits.append("bgzipped")
            traits.append("tabix-indexed")
        traits_str = f"({', '.join(traits)})"

        if os.path.exists(config.vcf) and not config.allow_overwrite:
            util.fatal_error_main(
                f"Output file '{config.vcf}' already exists! Use --allow-overwrite "
                "to ignore this check and overwrite."
            )
        else:
            if config.vcf_output_bgz:
                if not config.sort:
                    util.fatal_error_main(
                        ".gz (bgzip) output is only supported with sorting enabled"
                    )
                handle = pysam.BGZFile(config.vcf, "w")
            else:
                handle = open(config.vcf, "w")
            vcf_out = vcf.VCF(config, handle)

        if config.mode in ("call_sample", "combine"):
            if config.reference is not None:
                print(f"Opening for reading: {config.reference}")
            vcf_out.open_reference()

        print(f"Opening for writing: {config.vcf} {traits_str}")

    if config.snf is not None:
        print(f"Opening for writing: {config.snf}")

        if os.path.exists(config.snf) and not config.allow_overwrite:
            util.fatal_error_main(
                f"Output file '{config.snf}' already exists! Use --allow-overwrite "
                "to ignore this check and overwrite."
            )
        else:
            snf_out = snf.SNFile(config, open(config.snf, "wb"))

    return vcf_out, snf_out, snf_parts


def _plan_sample_tasks(config, bam_in, contig_repeats, genotype_contig_svs):
    total_mapped = bam_in.mapped

    if (config.threads == 1 and not config.low_memory) or config.task_count_multiplier == 0:
        reads_per_task = total_mapped
    else:
        reads_per_task = max(1, math.floor(total_mapped / (config.threads * config.task_count_multiplier)))

    if total_mapped == 0:
        # The identifiers of the reads are offset per task so that the
        # workers never hand out the same identifier twice.  A CRAM file
        # does not store the number of mapped reads, so the offset cannot
        # be derived from it.
        config.task_read_id_offset_mult = 10 ** 9
    else:
        config.task_read_id_offset_mult = 10 ** math.ceil(math.log(total_mapped) + 1)

    contig_lengths = []
    contig_coverages = {}
    repeats_covered = 0

    tasks_list = []
    contig_tasks_intervals = {}
    task_id = 0

    for contig in bam_in.get_index_statistics():
        if reads_per_task == 0:
            task_count = 1
        else:
            task_count = max(1, math.ceil(contig.mapped / float(reads_per_task)))

        contig_name = str(contig.contig)
        contig_length = bam_in.get_reference_length(contig_name)
        contig_lengths.append((contig_name, contig_length))
        contig_coverages[contig_name] = []

        repeats_covered += int(contig_name in contig_repeats)

        task_length = math.floor(contig_length / float(task_count))
        start = 0

        while start < contig_length - 1:
            end = min(contig_length - 1, start + task_length)

            if config.genotype_vcf is not None:
                if contig_name in genotype_contig_svs:
                    targets = [
                        target for target in genotype_contig_svs[contig_name]
                        if start <= target.pos < end
                    ]
                else:
                    targets = []
            else:
                targets = None

            task = parallel.Task(
                id=task_id,
                contig=contig_name,
                start=start,
                end=end,
                assigned_process_id=None,
                tandem_repeats=(contig_repeats[contig_name]
                                if contig_name in contig_repeats else None),
                genotype_svs=targets,
                sv_id=0,
            )
            tasks_list.append(task)
            contig_tasks_intervals.setdefault(contig_name, []).append((task.start, task.end, task))

            start += task_length
            task_id += 1

    config.contig_lengths = contig_lengths

    if repeats_covered < len(contig_lengths) and config.tandem_repeats is not None:
        print(f"Info: {repeats_covered} of {len(contig_lengths)} contigs in the input "
              "sample have associated tandem repeat annotations.")
        if repeats_covered == 0:
            util.fatal_error_main(
                "A tandem repeat annotations file was provided, but no matching "
                "annotations were found for any contig in the sample input file. "
                "Please check if the contig naming scheme in the tandem repeat "
                "annotations matches with the one in the input sample file."
            )

    return tasks_list, contig_tasks_intervals, contig_coverages, total_mapped


def _read_snf_list(config, extensions):
    if len(config.input) == 1 and extensions[0] == "tsv":
        print(f"Opening for reading: {config.input[0]} (loading list of .snf files "
              "and associated sample ids)")
        entries = []
        with open(config.input[0], "r") as handle:
            for line_index, line in enumerate(handle.readlines()):
                stripped = line.strip()
                if stripped == "" or stripped[0] == "#":
                    continue
                parts = stripped.split("\t")
                if len(parts) == 1:
                    entries.append((parts[0], None))
                elif len(parts) == 2:
                    entries.append((parts[0], parts[1]))
                else:
                    util.fatal_error_main(
                        f"Invalid sample list .tsv : {config.input[0]} : Line "
                        f"{line_index + 1} - expected either one or two columns "
                        "(first column: .snf filename, second column: optional "
                        "sample id to overrule the one specified in the .snf file)"
                    )
        return entries

    if extensions[0] == "snf":
        return [(item, None) for item in config.input]

    util.fatal_error_main(
        "Failed to determine .snf files to be combined. Please specify either one "
        "or more .snf files OR a single .tsv file as input for multi-calling."
    )


def _plan_combine_tasks(config, extensions):
    config.snf_input_info = []
    total_mapped = 0
    contig_lengths = []

    entries = _read_snf_list(config, extensions)

    for filename, sample_id in entries:
        reader = snf.SNFile(config, open(filename, "rb"), filename=filename)
        reader.read_header()
        total_mapped += reader.header["snf_candidate_count"]
        contig_lengths = reader.header["config"]["contig_lengths"]

        if not config.dev_skip_snf_validation:
            if config.snf_block_size != reader.header["config"]["snf_block_size"]:
                util.fatal_error_main(f"SNF block size differs for {filename}")
            if config.snf_format_version != reader.header["config"]["snf_format_version"]:
                util.fatal_error_main(
                    f"SNF format version for {filename} is not supported"
                )

        if sample_id is None:
            if reader.header["config"]["sample_id"] is not None:
                sample_id = reader.header["config"]["sample_id"]
            else:
                sample_id = os.path.splitext(os.path.basename(filename))[0]

        config.snf_input_info.append({
            "internal_id": len(config.snf_input_info),
            "sample_id": sample_id,
            "filename": filename,
        })
        reader.close()

    if not config.combine_consensus:
        for info in config.snf_input_info:
            config.sample_ids_vcf.append((info["internal_id"], info["sample_id"]))

    tasks_list = []
    contig_tasks_intervals = {}

    for contig_name, contig_length in contig_lengths:
        task = parallel.Task(
            id=len(tasks_list),
            contig=contig_name,
            start=0,
            end=contig_length - 1,
            assigned_process_id=None,
            sv_id=0,
        )
        tasks_list.append(task)
        contig_tasks_intervals.setdefault(contig_name, []).append((task.start, task.end, task))

    print(f"Verified headers for {len(config.input)} .snf files.")
    print("The following samples will be processed in multi-calling:")
    for info in config.snf_input_info:
        print(f"    {info['filename']} (sample ID in output VCF='{info['sample_id']}')")

    return tasks_list, contig_tasks_intervals, total_mapped


class _Progress:

    def __init__(self, config, total_mapped):
        self.config = config
        self.total_mapped = total_mapped
        self.processed = 0
        self.tasks_done = 0
        self.sv_count = 0
        self.snf_candidate_count = 0
        self.last_reported = 0
        self.started = time.time()

    def show(self, tasks_total, busy_count, worker_count):
        if self.config.no_progress:
            return

        if self.processed > 1000:
            if self.config.mode in ("call_sample", "genotype_vcf"):
                unit = "alignments"
            else:
                unit = "candidates"
            text = (f"{str(self.processed).rjust(len(str(self.total_mapped)))}/"
                    f"{self.total_mapped} {unit} processed "
                    f"({int(100 * float(self.processed / self.total_mapped))}%, "
                    f"{int(self.processed / (time.time() - self.started))}/s); ")
        else:
            text = "(Estimating progress); "

        memory = f" [DEV: Total memory usage={_worker_memory_mb():.2f}MB]" if DEV_MONITOR_MEM else ""

        counts = ""
        if self.config.mode == "call_sample" and self.config.snf is not None:
            counts += f" {self.snf_candidate_count} candidates."
        if (self.config.mode == "call_sample" and self.config.vcf is not None) \
                or self.config.mode == "combine":
            counts += f" {self.sv_count} SVs."

        print(f"{text}{self.tasks_done}/{tasks_total} tasks done; "
              f"parallel {busy_count}/{worker_count};{counts} {memory}")


def _run_workers(config, processes, tasks_list, contig_tasks_intervals,
                 vcf_out, snf_out, snf_parts, contig_coverages, total_mapped,
                 genotype_lineindex_order, genotype_lineindex_svcalls_returned):
    for worker in range(config.threads):
        pipe_main, pipe_worker = multiprocessing.Pipe()
        processes.append(parallel.Process(
            id=worker,
            process=multiprocessing.Process(target=parallel.Main, args=(worker, config, pipe_worker)),
            pipe_main=pipe_main,
            externals=[],
        ))

    idle = list(processes)
    busy = []
    pending = list(tasks_list)

    calls_per_task = {}

    for worker in processes:
        worker.process.start()

    print("")
    if config.mode in ("call_sample", "genotype_vcf"):
        if config.input_is_cram:
            print("Analyzing alignments... (progress display disabled for CRAM input)")
        else:
            print(f"Analyzing {total_mapped} alignments total...")
    elif config.mode == "combine":
        print(f"Calling SVs across {len(config.input)} samples "
              f"({total_mapped} candidates total)...")
    print("")

    progress = _Progress(config, total_mapped)
    started = time.time()

    seed = 100
    last_pending = len(pending)

    while pending or busy:
        while idle and pending:
            if config.low_memory:
                seed = (seed * 1103515245 + 12345) % (2 ** 31)
                task = pending.pop(seed % len(pending))
            else:
                task = pending.pop()

            worker = idle.pop()
            busy.append(worker)
            assert task.assigned_process_id is None
            task.assigned_process_id = worker.id
            worker.pipe_main.send([config.mode, task])

        if total_mapped > 0:
            percentage = int(100 * float(progress.processed / total_mapped))
            if len(pending) != last_pending and percentage - progress.last_reported >= 5:
                progress.last_reported = percentage
                progress.show(len(tasks_list), len(busy), len(processes))
                last_pending = len(pending)

        for worker in list(busy):
            if worker.pipe_main.poll(0.01) is not True:
                continue

            command, result = worker.pipe_main.recv()
            if command == "worker_exception":
                util.fatal_error_main(
                    "An exception occured in a worker process (see surrounding error messages)"
                )
            assert command == "return_" + config.mode

            progress.processed += result["processed_read_count"]
            busy.remove(worker)
            idle.append(worker)
            progress.tasks_done += 1

            task_id = result["task_id"]
            task = tasks_list[task_id]
            assert task.id == task_id

            if config.mode in ("call_sample", "combine"):
                if config.vcf is not None:
                    calls = result["svcalls"]
                    progress.sv_count += len(calls)

                    if config.sort:
                        calls_per_task.setdefault(task_id, []).extend(calls)
                    else:
                        for svcall in calls:
                            vcf_out.write_call(svcall)

            elif config.mode == "genotype_vcf":
                for svcall in result["svcalls"]:
                    assert svcall.raw_vcf_line_index not in genotype_lineindex_svcalls_returned
                    genotype_lineindex_svcalls_returned[svcall.raw_vcf_line_index] = svcall

            if config.mode == "call_sample":
                if config.snf is not None and result["has_snf"]:
                    progress.snf_candidate_count += result["snf_candidate_count"]
                    snf_parts.append({
                        "task": task,
                        "snf_filename": result["snf_filename"],
                        "snf_index": result["snf_index"],
                        "snf_total_length": result["snf_total_length"],
                    })
                    contig_coverages[task.contig].append(result["coverage_average_total"])

    if total_mapped > 0:
        progress.show(len(tasks_list), len(busy), len(processes))
    print(f"Took {time.time() - started:.2f}s.")
    print("")

    return calls_per_task


def _write_sorted_calls(config, tasks_list, contig_tasks_intervals, calls_per_task, vcf_out):
    moved = 0
    dropped = 0

    for task in tasks_list:
        if task.id not in calls_per_task:
            continue
        for call in sorted(calls_per_task[task.id], key=lambda item: item.pos):
            if call.pos < task.start or call.pos >= task.end or call.contig != task.contig:
                targets = [
                    candidate for start, end, candidate in contig_tasks_intervals[call.contig]
                    if start <= call.pos < end
                ]
                if len(targets) != 1:
                    print(f"WARNING: Unable to assign call at {call.contig}:{call.pos} "
                          f"to unambiguous task. (got {len(targets)} intervals). "
                          f"SVCall={call}")
                    if not targets:
                        continue

                target_id = targets[0].id
                calls_per_task.setdefault(target_id, []).append(call)
                moved += 1

    for task in tasks_list:
        if task.id not in calls_per_task:
            continue
        for call in sorted(calls_per_task[task.id], key=lambda item: item.pos):
            if call.pos < task.start or call.pos >= task.end or call.contig != task.contig:
                dropped += 1
            else:
                vcf_out.write_call(call)

    if moved != dropped:
        print(f"ERROR: {dropped} calls ignored, but only {moved} were reassigned "
              "to correct tasks")


def _merge_intermediate_files(config, snf_out, snf_parts, contig_coverages, progress):
    for contig in contig_coverages:
        values = contig_coverages[contig]
        contig_coverages[contig] = sum(values) / len(values) if values else 0
    config.contig_coverages = contig_coverages

    index = {}
    offset = 0

    for part in sorted(snf_parts, key=lambda item: item["task"].id):
        contig = part["task"].contig
        blocks = index.setdefault(contig, {})
        for block, (block_start, block_length) in part["snf_index"].items():
            blocks.setdefault(block, []).append((block_start + offset, block_length))
        offset += part["snf_total_length"]

    header = {
        "config": config.__dict__,
        "index": index,
        "snf_candidate_count": progress.snf_candidate_count,
    }
    snf_out.handle.write((json.dumps(header, default=lambda obj: "<Unstored_Object>") + "\n").encode())

    for part in sorted(snf_parts, key=lambda item: item["task"].id):
        with open(part["snf_filename"], "rb") as handle:
            payload = handle.read()
        snf_out.handle.write(payload)
        os.remove(part["snf_filename"])

    snf_out.close()


def run(config, processes):
    extensions = [path.split(".")[-1].lower() for path in config.input]

    _determine_mode(config)
    _prepare_sample_names(config)
    _announce(config)

    bam_in = None
    contig_repeats = {}
    genotype_reader = None
    genotype_lineindex_order = []
    genotype_lineindex_svcalls_returned = {}

    if config.mode in ("call_sample", "genotype_vcf"):
        bam_in, contig_repeats = _open_alignment_file(config)

    if config.mode == "genotype_vcf":
        genotype_reader, genotype_lineindex_order, _by_line, genotype_contig_svs = \
            _read_genotype_targets(config)
    else:
        genotype_contig_svs = {}

    vcf_out, snf_out, snf_parts = _open_output(config)

    if config.mode in ("call_sample", "genotype_vcf"):
        (tasks_list, contig_tasks_intervals,
         contig_coverages, total_mapped) = _plan_sample_tasks(
            config, bam_in, contig_repeats, genotype_contig_svs)
    else:
        (tasks_list, contig_tasks_intervals,
         total_mapped) = _plan_combine_tasks(config, extensions)
        contig_coverages = {}

    if config.mode != "genotype_vcf" and config.vcf is not None:
        vcf_out.write_header(config.contig_lengths if config.mode != "combine"
                             else _combine_contig_lengths(config))

    calls_per_task = _run_workers(
        config, processes, tasks_list, contig_tasks_intervals,
        vcf_out, snf_out, snf_parts, contig_coverages, total_mapped,
        genotype_lineindex_order, genotype_lineindex_svcalls_returned,
    )

    if config.mode in ("call_sample", "combine") and config.vcf is not None and config.sort:
        _write_sorted_calls(config, tasks_list, contig_tasks_intervals, calls_per_task, vcf_out)

    if config.mode == "call_sample" and config.snf is not None:
        _merge_intermediate_files(config, snf_out, snf_parts, contig_coverages,
                                  _Progress(config, total_mapped))

    if DEV_MONITOR_MEM:
        print(f"[DEV: Total memory usage={_worker_memory_mb():.2f}MB]")

    if config.mode == "genotype_vcf":
        vcf_out.rewrite_header_genotype(genotype_reader.header_str)
        for line_index in genotype_lineindex_order:
            if line_index in genotype_lineindex_svcalls_returned:
                vcf_out.rewrite_genotype(genotype_lineindex_svcalls_returned[line_index])

    if config.vcf is not None:
        vcf_out.close()
        if config.vcf_output_bgz:
            started = time.time()
            print(f"Generating index for {config.vcf}...")
            pysam.tabix_index(config.vcf, preset="vcf", force=True)
            print(f"Indexing VCF output took {time.time() - started:.2f}s.")

    print("Done.")

    if (config.mode in ("call_sample", "combine")) and config.vcf is not None:
        print(f"Wrote {vcf_out.call_count} called SVs to {config.vcf}")

    for worker in processes:
        worker.pipe_main.send(["finalize", None])

    for worker in processes:
        worker.process.join()


def _combine_contig_lengths(config):
    for info in config.snf_input_info:
        reader = snf.SNFile(config, open(info["filename"], "rb"), filename=info["filename"])
        reader.read_header()
        lengths = reader.header["config"]["contig_lengths"]
        reader.close()
        return lengths
    return []


def _run_detection(config, processes, vcf_path):
    if vcf_path is not None:
        config.vcf = vcf_path
    run(config, processes)
    return vcf_path


def _run_filter(cfg, input_vcf, output_vcf):
    import sv_pangenome_filter

    sv_pangenome_filter.run_filter(
        input_vcf=input_vcf,
        output_vcf=output_vcf,
        gfa=cfg.gfa,
        bam=_resolve_bam(cfg),
        threads=cfg.threads,
        seq_platform=cfg.seq_platform,
    )


def _resolve_bam(cfg):
    """The alignment file the backend reads the signature reads from.

    In the full pipeline the detection stage and the filter stage work on
    the same alignment file, so the BAM given with --input is reused.  The
    standalone filter mode has no --input and needs --bam instead.
    """
    if cfg.bam:
        return cfg.bam
    if getattr(cfg, "input", None):
        return cfg.input
    util.fatal_error_main(
        "No alignment file given. The signature reads are looked up in the "
        "alignment file the candidates were called from; give it with "
        "--bam."
    )


def _unfiltered_path(output_vcf):
    base = output_vcf
    for suffix in ('.vcf.gz', '.vcf'):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
            break
    return base + '.unfiltered.vcf.gz'


def main():
    cfg = config.from_cmdline()

    if cfg.subcommand == config.SUBCOMMAND_FILTER:
        _run_filter(cfg, cfg.filter_input_vcf, cfg.filter_output_vcf)
        return

    if cfg.subcommand == config.SUBCOMMAND_CALL:
        processes = []
        try:
            _run_detection(cfg, processes, cfg.vcf)
        except util.LoPGExit:
            _shutdown_workers(processes)
            exit(1)
        return

    if cfg.vcf is None:
        util.fatal_error_main(
            "The full pipeline needs an output file name in --vcf.\n"
            "If you only want the detected variants, use:\n"
            "    lopg call -i <input.bam> -v <output.vcf>"
        )

    candidates = _unfiltered_path(cfg.vcf)
    final_vcf = cfg.vcf

    print("")
    print("=" * 60)
    print("LoPanSV full pipeline")
    print("=" * 60)
    print("Stage 1/2: detection")
    print(f"  Candidates  {candidates}")
    print(f"  Filtered    {final_vcf}")
    print("")

    processes = []
    try:
        _run_detection(cfg, processes, candidates)
    except util.LoPGExit:
        _shutdown_workers(processes)
        exit(1)

    print("")
    print("=" * 60)
    print("Stage 2/2: pangenome consistency filter")
    print("=" * 60)

    _run_filter(cfg, candidates, final_vcf)


def _shutdown_workers(processes):
    if processes:
        print("LoPanSV: Shutting down workers")
        time.sleep(10)
    for worker in processes:
        try:
            worker.process.terminate()
        except Exception:
            pass
    for worker in processes:
        try:
            worker.process.join()
        except Exception:
            pass


if __name__ == "__main__":
    main()
