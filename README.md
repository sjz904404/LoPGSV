# LoPanSV

**Low-depth Pangenome-based Structural Variant caller**
A pangenome consistency SV detection system for low-depth long-read sequencing data

Source code and issue tracker:
<https://github.com/sjz904404/LoPGSV>

---

## Overview

LoPanSV is a **two-stage** structural variant detection tool for low-depth
HiFi / ONT / Cyclone long-read data:

```
Low-depth BAM ─▶ Detection ─▶ Candidate set ─▶ Pangenome filter ─▶ High-quality VCF
               (recall first)  (loose set)   (HPRC graph)
```

- The **front end** collects the low-support signals from the alignment, with
  recall as the priority;
- The **back end** takes these candidate variants to the Human Pangenome
  Reference Consortium (HPRC) graph and verifies them again, using the
  structural evidence of the graph space to remove the false positives.

The two stages are **decoupled in their duties**: the front end does not chase
precision, the back end does not give up recall.

---

## Installation

### With conda (recommended)

LoPanSV is available as the conda package **`lopan`**. It pulls in everything
the tool needs at runtime — Python, `pysam`, `cyvcf2` and `minigraph` — so
nothing has to be built by hand:

```bash
conda create -n lopan -c conda-forge -c bioconda -c shijunzhe lopan
conda activate lopan
```

If you have the package file at hand, it can be installed directly:

```bash
conda install lopan-1.0-py_0.conda
```

Either way, the tool is available as a single command — the **command is
`lopg`**, the **package is `lopan`**:

```bash
lopg --help
```

> The conda package is `noarch: python` — it runs on any platform for which
> the dependencies are available (Linux, macOS).

### From the source directory

The dependencies have to be present:

| Component | Version | Purpose |
|---|---|---|
| Python | ≥ 3.8 | — |
| [pysam](https://pysam.readthedocs.io/) | ≥ 0.20 | read the BAM |
| [cyvcf2](https://brentp.github.io/cyvcf2/) | ≥ 0.20 | read and write VCF in the back end |
| [minigraph](https://github.com/lh3/minigraph) | any recent version | align the signature reads to the pangenome graph |

```bash
pip install pysam cyvcf2
# minigraph has to be compiled and installed separately; make sure it is in PATH
#   conda install -c bioconda minigraph
```

Clone the repository — the tool files are in the repository root, so it is
ready to use straight away:

```bash
git clone https://github.com/sjz904404/LoPGSV.git
cd LoPGSV
chmod +x lopg          # only needed if the executable bit was lost in transfer
./lopg --help
```

`lopg` is the only entry point, and it runs from within that directory. Call it
by its **full path** (or add the directory to `PATH`), for example:

```bash
/path/to/LoPGSV/lopg call -i sample.bam -v calls.vcf.gz --seq-platform hifi
```

If the executable bit is missing, run it through the interpreter instead —
the two forms are equivalent:

```bash
python3 /path/to/LoPGSV/lopg call -i sample.bam -v calls.vcf.gz --seq-platform hifi
```

### Directory layout

```
LoPGSV/
├── lopg                          # the single entry point: parses the command line
│
├── ── Front end: SV detection ─────────────────────────────
├── config.py                     #   command line parsing and the fixed parameters
├── platform_profile.py           #   the platform name given with --seq-platform, mapped to the settings it selects
├── leadprov.py                   #   signal extraction: candidate observations from the alignments
├── cluster.py                    #   clustering: merges cross-read observations into candidates
├── sv.py                         #   variant typing: position, length and genotype
├── postprocessing.py             #   quality control: filters candidates, builds the insertion consensus
├── consensus.py                  #   insertion consensus: derives the inserted sequence from several reads
├── vcf.py                        #   VCF input and output
├── parallel.py                   #   parallel execution: the genome is split over several processes
├── snf.py                        #   intermediate file format (used to combine several samples)
├── util.py                       #   shared helper functions
├── __init__.py                   #   package declaration
│
├── ── Back end: pangenome consistency filter ──────────────
├── sv_pangenome_filter.py        #   back end main program: signature extraction, alignment and criteria
├── sv_signature_fasta_direct.py  #   signature read extraction: looks the supporting reads up in the BAM
├── subpath_locator.py            #   sub-path location: finds the part of the path that covers the variant
├── subpath_judge.py              #   criteria: decides true or false from the graph space evidence
│
├── conda/                        #   the recipe and the built package (see conda/README.md)
├── README.md
└── LICENSE
```

The **13 front end files** (`lopg` plus 12 modules) together perform one
detection run: `lopg` parses the command line and dispatches, `leadprov`
extracts the signals from the alignment records, `cluster` merges the
cross-read signals into candidates, `sv` types the variants, `postprocessing`
does the quality control and the consensus, `vcf` writes the result, and
`parallel` runs the work across processes. `platform_profile` holds the
platform name given with `--seq-platform` and the settings it selects.

The **4 back end files** together perform one filtering run:
`sv_pangenome_filter` is the main program, `sv_signature_fasta_direct` fetches
the supporting reads of the candidate variants back from the BAM,
`subpath_locator` locates the part of the alignment path that covers the
variant, and `subpath_judge` gives the verdict from the graph space evidence
of that path.

The `conda/` directory holds the packaging material — the recipe, the
generated feedstock and the built `.conda` file. It is not needed to run the
tool.

---

## Usage

### The three modes

```bash
# ① front end detection only — BAM → the unfiltered candidate set
lopg call -i sample.bam -v candidates.vcf.gz --seq-platform hifi -t 32

# ② back end filtering only — candidate set → filtered VCF
lopg filter -i candidates.vcf.gz -o filtered.vcf.gz \
    --gfa hprc-v1.0-minigraph-chm13.gfa --bam sample.bam \
    --seq-platform hifi -t 32

# ③ the full pipeline — BAM → filtered VCF
lopg -i sample.bam -v filtered.vcf.gz \
    --gfa hprc-v1.0-minigraph-chm13.gfa --seq-platform hifi -t 32
```

The full pipeline is equivalent to running `lopg call` and `lopg filter` one
after the other, and produces exactly the same files. The two stages read the
same BAM, the one given with `--input`.

### Parameters

#### `lopg call` (front end detection)

| Parameter | Default | Description |
|---|---|---|
| `-i, --input` | required | a coordinate-sorted and indexed `.bam` / `.cram` |
| `-v, --vcf` | required | the output VCF (bgzipped and tabix indexed automatically when the name ends with `.gz`) |
| `--seq-platform` | **required** (defaults to `hifi`) | the sequencing platform of the data: `hifi` / `ont` / `cyclone` |
| `-t, --threads` | 4 | number of parallel threads |
| `--minsupport` | `auto` | minimum number of supporting reads. `auto` = chosen from the platform; an explicit value is used as given |
| `--minsvlen` | 45 | minimum SV length (bp) |
| `--merge-fragments` | `auto` | `auto` / `on` / `off` — whether the fragments of one indel event, scattered over the alignment, are merged into a single observation |

#### `lopg filter` (back end filtering)

| Parameter | Default | Description |
|---|---|---|
| `-i, --input-vcf` | required | the candidate VCF to filter |
| `-o, --output-vcf` | required | the filtered VCF |
| `--gfa` | required | the HPRC pangenome graph (rGFA) |
| `--bam` | required | the BAM the candidate variants were called from |
| `--seq-platform` | **required** (defaults to `hifi`) | the sequencing platform of the data: `hifi` / `ont` / `cyclone` |
| `-t, --threads` | 8 | used **both** for the minigraph alignment and for the parallel criteria evaluation |

> `--bam` cannot be left out: the signature read extraction has to look the
> read sequences up in the BAM, using `INFO/RNAMES` of the candidate VCF.

**The candidate VCF must carry `INFO/RNAMES`.** Every variant record needs
an `RNAMES` field listing the names of the reads that support it — that is
how the tool locates the reads of a variant and fetches their sequences back
from the BAM.

A variant without `RNAMES` has no read evidence to verify, so it cannot be
judged: it stays in the output as `UNKNOWN` instead of being called true or
false. The run log reports how many variants were affected:

```
[signature]   Variants skipped for lack of usable reads: 1
```

The candidate set produced by `lopg call` already satisfies this. It matters
when the candidate VCF comes from somewhere else — add the field to every
record before running the filter:

```
##INFO=<ID=RNAMES,Number=.,Type=String,Description="Names of supporting reads">
```

The read names have to match the query names in the BAM that is given with
`--bam`.

#### `lopg` (the full pipeline)

The parameters are those of `lopg call` plus `--gfa`.

Calling `lopg` without a subcommand **means the full pipeline**. The old
`lopg -i x.bam -v y.vcf` form (detection only) is no longer accepted — without
`--gfa` the tool reports an error and points at `lopg call`.

The full pipeline reads a single BAM: both the detection stage and the
filtering stage read the same file, the one given with `--input`.

### Which `--seq-platform` to use

`--seq-platform` states which sequencing platform the data comes from and
**must be given on every run**. The tool determines its processing parameters
from the platform given, and confirms the platform in effect in the run log.

| Data | What to pass |
|---|---|
| HiFi | `--seq-platform hifi` |
| ONT | `--seq-platform ont` |
| Cyclone | `--seq-platform cyclone` |

### Output files

The full pipeline (`-o filtered.vcf.gz`) leaves four files in the working
directory:

| File | Content |
|---|---|
| `filtered.vcf.gz` (+ `.tbi`) | **the final product** — the filtered variant set |
| `filtered.unfiltered.vcf.gz` | the candidate set found by the front end (not filtered) |
| `filtered.sig.fa` | the signature reads (the supporting read sequences of the candidates, fetched back from the BAM) |
| `filtered.gaf` | the result of aligning the signature reads to the pangenome graph |

The intermediate files are kept so that the intermediate state can be
inspected, or so that the filtering can be repeated **without running the
front end again**.

### Run log

While it runs, the tool prints the progress of the stages and a summary of the
results. The log reflects the **run progress** and the **final statistics**,
and does not print implementation details (internal class names, parameter
tables, the profile mechanism, and so on).

The back end filtering runs in 7 stages, each of which prints its elapsed
time and the key counts of that stage:

```
[1/7] Extract signature reads .................................. 245.9s
    [signature]   Scanned 300000 alignments, matched 31000/50000 reads
[2/7] Map signature reads to pangenome graph ..................... 812.3s
[3/7] Load pangenome graph ...................................... 21.4s
...
[7/7] Write filtered VCF ......................................... 3.8s
============================================================
Filtering result
  Total    176096
  Kept     98342 (55.9%)  [TP 70112 / UNKNOWN 22140 / NO_GAF 6090]
  Removed  77754 (44.1%)  [FP 77754]
  Elapsed  1083.4s
============================================================
```

**Stage 1 (the signature read extraction) taking a long time is normal** — it
has to scan the whole BAM sequentially to look up the supporting reads of the
candidate variants. On a large file this stage can take up most of the time,
and the progress lines show the number of alignments scanned and the number of
reads matched meanwhile.

---

## License

This project is released under the MIT License; the full text is in the
`LICENSE` file distributed with the package.

```
Copyright (c) 2026 LoPanSV project
```
