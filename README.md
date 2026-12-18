# parabricks-fq2bam-bqsr

Nextflow pipeline for GPU alignment and base quality score recalibration with NVIDIA
Parabricks. Starting from FASTQs (the main entry point) or from an existing alignment plus
its BQSR table, it applies BQSR genome-wide with `pbrun applybqsr` (never restricted to
intervals, so unmapped and off-target reads are recalibrated too) and can replicate GATK
`ApplyBQSR`'s static quality-score quantization, a step Parabricks does not provide.
Measured on a 105x WGS sample: 7.2h / $6.99, against 3d15h / $115.80 for sarek/CPU on the
same sample.

```
FASTQ samplesheet                          alignment + table samplesheet
      │                                          │
FASTP (per lane: read counts, read QC,           │
       optional trimming)                        │
      │                                          │
PARABRICKS_FQ2BAM (per sample, GPU:              │
  alignment, duplicate marking, BQSR table)      │
      │                                          │
POSTALT (optional, --postalt: alt-aware MAPQ,    │
  CPU, only the reads it can change)             │
      │                                          │
      ├─ known sites, apply_bqsr ─▶ PARABRICKS_APPLYBQSR (GPU, genome-wide) ◀─┘
      │                        │
      │                QUANTIZE_QUALS or SAMTOOLS_FINALIZE
      │                        └─▶ preprocessing/recalibrated/<s>/<s>.recal.<cram|bam>
      └─ no known sites, or apply_bqsr=false ─▶ QUANTIZE_QUALS or SAMTOOLS_FINALIZE
                               └─▶ preprocessing/markduplicates/<s>/<s>.md.<cram|bam>

QC: samtools stats, mosdepth (skipped for CRAM 3.1), read-count checks, MultiQC
```

## Usage

Requires Nextflow 26.04.0 or later.

```bash
nextflow run main.nf --input fastq_samplesheet.csv
nextflow run main.nf --input alignment_samplesheet.csv --quantize_quals_enabled false --output_fmt bam
```

`--input` is the only required parameter. The samplesheet header selects the entry point:
a `fastq_1` column means FASTQ input, an `alignment` column with a `recal_table` column
means alignment + table input, and an `alignment` column without `recal_table` means
quantize only; `fastq_1` together with `alignment` is an error. Invalid parameters, missing samplesheet values,
nonexistent paths and mismatched reference files fail at startup with a message naming
the problem.

`--input` may be local or `s3://`; a relative `--input` resolves against the launch
directory. Paths inside samplesheets may be `s3://` and are checked at startup. Use
absolute or `s3://` paths inside samplesheets for AWS Batch runs: relative row paths
resolve against the pipeline directory (`projectDir`), which suits the test fixtures only.

### FASTQ samplesheet

One row per lane. See `assets/samplesheet_fastq.csv`.

| Column | Required | Meaning |
| --- | --- | --- |
| `patient` | yes | Groups samples; embedded in the read group `SM` as `<patient>_<sample>`. |
| `sample` | yes | Sample ID. |
| `status` | no (defaults to `0`) | `0` normal, `1` tumor (adds BWA `-B 3`). |
| `lane` | no | Lane identifier, unique within a sample. When blank, a sample's lanes are numbered from `0`, pairs first, then single-end reads, each in path order. Set it on every row of a sample or on none. |
| `fastq_1` | yes, unless `fastq_singleton` is set | Read 1, or the single-end FASTQ. |
| `fastq_2` | no | Read 2; empty means single-end. |
| `fastq_singleton` | no | Unpaired reads for the lane, such as orphans left after trimming. Give it with a pair, or alone with `fastq_1` and `fastq_2` blank, which gives one extra single-end lane. With an explicit `lane` the extra lane is named `<lane>_singleton`. It cannot be combined with a `fastq_1` that has no `fastq_2`. |

Read groups follow nf-core/sarek: `ID` and `PU` are `<flowcell>.<sample>.<lane>` (flowcell
from the first Illumina read header, `unknown` otherwise), `SM` is `<patient>_<sample>`,
`LB` is `<sample>`, `PL` is `--seq_platform`. All lanes of a sample go into one `fq2bam`
call, giving one alignment and one BQSR table per sample. A sample may mix paired lanes and
single-end lanes (e.g. singletons left over from a BAM-to-FASTQ conversion); they share the
sample's `SM` and `LB`, and `--markdups_se_mode` applies to the single-end reads. `fq2bam`
takes one input kind per call, so such a sample is aligned in two `fq2bam` calls (paired,
single-end) without duplicate marking. The two are merged and queryname-sorted (`bamsort`), then
duplicates are marked once across all reads (`markdup`, matching `fq2bam`'s GATK
MarkDuplicates behaviour). The BQSR table (`bqsr`) and QC metrics (`collectmultiplemetrics`)
are built from that file. Outputs match a single `fq2bam` call.

### Alignment + table samplesheet

One row per sample. See `assets/samplesheet.csv`.

| Column | Meaning |
| --- | --- |
| `sample` | Sample ID; unique within the samplesheet. |
| `alignment` | Pre-BQSR BAM or CRAM, e.g. the fq2bam output of `sarek_align`. |
| `alignment_index` | Its `.bai` / `.crai`. |
| `recal_table` | The BQSR table for that alignment. |

The alignment header contigs must match the selected genome; otherwise the task stops
before `applybqsr` runs.

### Quantize-only samplesheet

One row per sample: `sample`, `alignment`, `alignment_index`. There is no `recal_table` column,
and `applybqsr` does not run. Each alignment goes straight to quantization, so this entry suits
recalibrated, unquantized alignments (the `--quantize_quals_enabled false` output of an earlier
run), which then match a full quantized run without repeating `applybqsr`. The files are not
checked for prior recalibration or quantization. `--quantize_quals_enabled false` is an error
here. The read-count check and `samtools stats` are skipped: no earlier record count exists, and
quantization changes only quality bytes, which the quantizer log and its MultiQC plot already
report. `flagstat` and `mosdepth` still run.

### Genomes

`--genome` selects a built-in genome; explicit parameters override its defaults.

- **`--genome GATK.GRCh38` (default):** FASTA, BWA index, known sites (dbSNP 146, Mills
  and 1000G gold-standard indels, known indels) and WGS calling intervals from iGenomes
  under `--igenomes_base` (default `s3://ngi-igenomes/igenomes/`).
- **Custom genome (`--genome null`):** `--ref_fasta` (and `--ref_fasta_fai`, default
  `<fasta>.fai`), `--bwa_index` (directory holding a classic BWA index of that FASTA),
  optional `--known_sites` (comma-separated `.vcf.gz`), optional `--intervals`.

**Resolution:** every reference takes the explicit parameter if given, else the genome
default. `--no_intervals` turns intervals off, including a genome default; combining it
with an explicit `--intervals` is an error.

**Known sites:** only the `.vcf.gz` files are passed to `fq2bam`. A VCF without a `.tbi`
is indexed automatically (it must be bgzip-compressed). With no known sites, BQSR is
skipped and outputs are published as `.md` files under `preprocessing/markduplicates/`.

**Intervals** restrict BQSR table building only; reads outside them are still aligned,
output and recalibrated. Without intervals the table is built genome-wide, with a warning.

**Startup checks** (headers and index files only): the BWA index matches the FASTA; each
known-sites VCF and the intervals share contig names with the FASTA (zero overlap fails;
partial VCF overlap warns).

### GPU

`PARABRICKS_FQ2BAM` requests `--fq2bam_gpus` GPUs (default 2); `PARABRICKS_APPLYBQSR`
requests `--applybqsr_gpus` (default 1; `pbrun applybqsr` accepts only 1 or 2). On AWS Batch, `accelerator` places
the task on a GPU compute environment; with the local executor and Docker, `--gpus all`
is added. Local runs need a Linux host with an NVIDIA GPU.

`--applybqsr_gpus` stays at 1 by default. Use 2 for 60x and deeper coverage: in a test on 60x–70x
samples, the `pbrun applybqsr` step ran about 20% faster and cost about 15–18% less per sample. On
roughly 30x samples it was only slightly faster and cost 30–40% more, so keep 1 there.

### Settings by sequencing depth

`fq2bam` is the costly step. Its host memory peaks in its last phase (duplicate marking,
BQSR table, writing), and that peak grows with depth, not with `--fq2bam_gpus` or
`--fq2bam_low_memory` (those change BWA speed and BWA memory only). A memory kill restarts
`fq2bam` from the beginning; retries use 2× then 3× the memory.

BWA streams are set from the memory request, so no setting depends on the GPU type. Parabricks
auto mode runs 4 BWA streams per GPU on 46 GB cards (L40S) and 2 on 23 GB cards (A10G, L4), and each
stream holds host memory. Below 176 GB per GPU the pipeline passes `--bwa-nstreams 2`, which is what auto
mode picks on the 23 GB cards. At 176 GB per GPU or more, auto mode is left alone. A retry that
multiplies the memory can therefore also raise the stream count. `--fq2bam_bwa_streams` changes this:
`automatic` (default) is the rule above, `parabricks` always leaves it to auto mode (pair it with enough
memory), and `manual` uses `--fq2bam_bwa_nstreams` (1–8). On Cirro the form shows *BWA streams per GPU*
with the count appearing for `manual`. For deep samples, set
`--fq2bam_memory_gb` (on Cirro: *fq2bam memory override*) so the first attempt succeeds
instead of paying for one that doesn't.

| Depth (WGS) | GPUs | Low-memory | `--fq2bam_memory_gb` |
|---|---|---|---|
| Low-pass (≤5x) | 1 | off | unset (64 GB) |
| About 20–30x | 2 (default) | off | unset (88 GB) |
| About 60x | 2 | off | 176 (estimate) |
| About 100x and deeper | 4 | off | unset (176) |

Placement on g5: a g5.12xlarge has 4 GPUs, 48 vCPUs and 192 GB. At 2 GPUs, `fq2bam` peaked at 103–135 GB
on samples from 1.8 to 5.4 billion reads, so 176 GB covers the deepest sample measured and a larger override buys
nothing. The 4-GPU default is also 176 GB, so deep samples at 4 GPUs need no memory override. At 2 GPUs,
`fq2bam` took about one hour per billion reads. The speed at 4 GPUs has not been measured on a sample that does not
split.

Samples with singleton reads run as split steps. The singleton `fq2bam` part always takes 1 GPU, 16 CPUs
and 64 GB, because it ran 1 to 3 minutes and peaked at 59 to 68 GB on samples with 20 to 30x of paired
reads. `markdup` takes 1 GPU, 16 CPUs and 112 GB on the first attempt whatever `--fq2bam_gpus` and
`--fq2bam_memory_gb` are, so it fits a single-GPU instance: at 352 GB it filled a whole 4-GPU
g5.24xlarge and accounted for most of the GPU cost of a run. A retry after a memory kill multiplies the 112 GB
by the attempt number.

### Parameters

| Parameter | Default | Meaning |
| --- | --- | --- |
| `--outdir` | `./results` | Output directory. |
| `--genome` | `GATK.GRCh38` | Built-in genome, or `null` for a custom genome. |
| `--igenomes_base` | `s3://ngi-igenomes/igenomes/` | Base path for built-in genome files. |
| `--ref_fasta`, `--ref_fasta_fai`, `--bwa_index`, `--known_sites`, `--intervals` | from `--genome` | Explicit reference overrides. |
| `--no_intervals` | `false` | Build the BQSR table genome-wide. |
| `--seq_platform` | `ILLUMINA` | Read group `PL`. |
| `--trim_fastq` | `false` | Enable fastp adapter trimming and clipping (fastp always runs for counts and QC). |
| `--clip_r1`, `--clip_r2` | `0` | Bases removed from the 5′ end of read 1 / read 2. |
| `--three_prime_clip_r1`, `--three_prime_clip_r2` | `0` | Bases removed from the 3′ end. |
| `--poly_g_trimming` | `auto` | Poly-G tail trimming by fastp, applied whether or not `--trim_fastq` is set: `auto` (fastp detects two-colour instruments such as NovaSeq and NextSeq), `on` or `off`. When not `off`, fq2bam aligns fastp's output instead of the original FASTQs. |
| `--length_required` | `15` | Minimum read length after trimming (including poly-G trimming). |
| `--save_trimmed` | `false` | Publish trimmed FASTQs. |
| `--markdups_se_mode` | `5prime` | Single-end duplicate marking: `5prime` (standard) or `start-end` (adapter-trimmed short fragments such as cfDNA). |
| `--optical_duplicate_pixel_distance` | `100` | Optical-duplicate metrics only; 2500 is usual for patterned flowcells. |
| `--applybqsr_gpus` | `1` | GPUs for applying BQSR, 1 or 2. Recommended: 2 for 60x and deeper coverage, 1 for shallower samples. Memory and CPUs do not scale with it. |
| `--fq2bam_gpus` | `2` | GPUs for alignment, 1–4; set 1 to minimise cost, more for speed. CPUs and memory scale with it: 12 CPUs and 44 GB per GPU, at least 16 CPUs / 64 GB. |
| `--fq2bam_low_memory` | `false` | `--low-memory` for fq2bam (one BWA stream per GPU). Turn on if a smaller GPU runs out of memory. |
| `--fq2bam_gpuwrite` | `true` | `--gpuwrite` for fq2bam. Turn off if fq2bam fails with "Index buffer is too small for the maximum possible alignments in this batch"; runtime is unchanged. |
| `--fq2bam_intermediate_fmt` | `bam` | Format of the duplicate-marked alignment passed from fq2bam (or markdup) to applybqsr: `bam` or `cram`. Not published; final outputs follow `--output_fmt`. Not shown on the Cirro form. |
| `--fq2bam_memory_gb` | unset | Override the first-attempt host memory in GB (16–768) of `fq2bam`, and of the paired split `fq2bam` part used for samples with singleton reads; retries multiply it by the attempt number and `--memory-limit` stays at half. Unset: 44 GB per GPU, at least 64. See *Settings by sequencing depth*. |
| `--apply_bqsr` | `true` | FASTQ entry with known sites: run `applybqsr` (and quantization) in this same run. `false` aligns only, publishing the markduplicates alignment and BQSR table as this run's output, to apply BQSR later with a separate alignment-entry run against them. No effect without known sites, or on the alignment entry (which always applies BQSR). |
| `--postalt` | `false` | FASTQ entry: run `postalt_rs` (a port of `bwa-postalt.js`) after fq2bam on the reads it can change; see *Alt-aware postalt*. Needs a `*.alt` file in the BWA index directory. |
| `--postalt_container` | `ghcr.io/break-through-cancer/parabricks-fq2bam-bqsr-postalt:0.2.8` | Postalt image (samtools, `postalt_rs`, which is GPL-3.0); see `tools/postalt/`, *Licensing*. |
| `--output_fmt` | `bam` | `bam` or `cram`. |
| `--cram_version` | `3.0` | CRAM version for CRAM output. `3.0` is readable by essentially all tools; `3.1` is smaller, but older HTSlib builds and htsjdk-based tools may not read it, and mosdepth coverage QC is skipped. |
| `--publish_markduplicates` | `false` | FASTQ entry with known sites only: also publish the pre-BQSR, duplicate-marked alignment as an indexed file in `--output_fmt`, alongside the BQSR table that's already published there. Lets a later alignment-entry run apply BQSR without repeating alignment. No effect without known sites. |
| `--quantize_quals_enabled` | `true` | Quantize quality scores; `false` publishes unquantized output. |
| `--static_quantized_quals` | `10,20,30` | Comma-separated static bins. |
| `--preserve_qscores_less_than` | `6` | Qualities below this value remain unchanged. |
| `--round_down_quantized` | `false` | Round down to a bin instead of the nearest bin in probability space. |
| `--quantize_quals_container` | `ghcr.io/break-through-cancer/parabricks-fq2bam-bqsr:0.1.2` | Quantizer image; see `tools/quantize_quals/README.md`. |

Parameters are declared in `nextflow_schema.json` (nf-schema); the startup log prints the
parameters that differ from their defaults, as nf-core pipelines do. A new parameter must be
added to both `nextflow.config` and the schema; `tests/config` checks they match.

Quality filtering in fastp is always disabled: GATK discourages quality trimming, as base
qualities are handled by soft-clipping, BQSR and the variant callers. Poly-G tails are
different: on two-colour instruments "no signal" is called as a high-quality G, producing
tails that alignment does not clip and that materially affect mapping and duplicate rates
untrimmed (see `--poly_g_trimming`). `--length_required` is the only filter that removes
reads (pairs emptied by trimming), and the read checks count fastp's output whenever fq2bam
aligns it.

When fq2bam aligns fastp's output, it waits for fastp to finish (a CPU task; no GPU is
held meanwhile). fastp runs with 16 threads, the most fastp 0.24 uses, and fast output
compression (`-z 1`).

### Alt-Aware Postalt

The iGenomes GATK GRCh38 BWA index ships a `.alt` file, and fq2bam's BWA reads it (the
"Read 3171 alt contigs" line in the fq2bam log), but nothing runs BWA's `bwa-postalt.js` step.
Without it, a read that maps equally well to a primary contig and its ALT haplotype keeps an
unadjusted MAPQ. `--postalt true` runs `postalt_rs`, a Rust port of `bwa-postalt.js` (r985), on the
duplicate-marked alignment, between fq2bam (or markdup) and applybqsr:

1. Reads whose name has a record on, or an `XA` hit on, a contig named in the `.alt` file
   are selected in one pass over the alignment. The `.alt` file lists `_alt`, `HLA-` and
   `_decoy` contigs, and postalt treats all three as ALT, so a read whose supplementary
   alignment lands on a decoy is selected too. The run stops if the `.alt` file lists a
   contig outside those three name classes.
2. Selected and unselected records are split in one more pass. Unselected records are
   unchanged by postalt, by its own logic.
3. The selected records are grouped by read name, run through `postalt_rs` (parallel
   processes), sorted, and merged back into the alignment.

The pipeline uses `postalt_rs` instead of the original script because the original, run under
the current `k8` interpreter, leaves the sequence and quality of the generated opposite-strand
records unreversed. On two samples that was 8.3% and 9.0% of the generated records. `postalt_rs`
was correct on all of them, matched the script byte for byte in its `--k8-1.2-compat` mode, and
used about a tenth of the CPU time.

On one 451-million-record sample (an 11.7 GB CRAM) this selected 5% of the records, took about
30 minutes on 10 CPUs, and a postalt run over a random 2% of the unselected names changed
nothing. The step requests 16 CPUs and 32 GB (more memory on retry, from `conf/base.config`); scratch use was about six
times the input alignment.

What changes in the alignment: reads' positions, flags, and duplicate marks stay as they are
(so duplicates are not re-marked); MAPQ drops or rises for reads postalt re-scores, with an
`om` tag holding the original; and supplementary records are added on ALT and decoy contigs
(`lt` tag), 3% more records on the sample above. Check that your downstream callers accept
supplementary alignments before relying on it. The published `.md` alignment (and the
recalibrated one, when BQSR runs) is postalted. `READ_CHECKS` accounts for the added records.

Validation so far covers structural variant callers only. On one tumor-normal pair (chromosome 6 and
its ALT contigs), five callers and a consensus step ran on the alignment with and without postalt.
Manta and GRIDSS output did not change; SvABA and Delly lost low-support calls in the MHC, and the
high-support consensus calls were retained. Read-level checks of the calls removed in the MHC found
the same discordant-pair evidence in the normal sample, with no split reads. SNV and indel callers
have not been compared, and CRAM input to the callers was not tested.

For FASTQs that were already recalibrated when first aligned, run without known sites (or
with `--apply_bqsr false`): postalt then feeds quantization or the final conversion directly.
Set `--quantize_quals_enabled false` as well if the qualities should stay untouched.

Postalt runs on the FASTQ entry only; the alignment entries do not carry the `XA` tags it
needs. Build, test and pinned versions: `tools/postalt/README.md`.

### Outputs

```
preprocessing/recalibrated/<s>/<s>.recal.<cram|bam> (+ index)   BQSR ran
preprocessing/markduplicates/<s>/<s>.md.<cram|bam> (+ index)    no known sites, --apply_bqsr false, or --publish_markduplicates
preprocessing/recal_table/<s>/<s>.table                          FASTQ entry with known sites
preprocessing/fastp/<s>/                                         --save_trimmed only
reports/fastp/<s>/, reports/markduplicates/<s>/, reports/parabricks_qc/<s>/,
reports/samtools/<s>/ (<s>.stats, <s>.flagstat), reports/mosdepth/<s>/, reports/quantize/<s>/,
reports/postalt/<s>/<s>.md.postalt.json                          --postalt only
multiqc/multiqc_report.html
pipeline_info/
```

The layout matches nf-core/sarek, so sarek-based variant calling (including Cirro's
`sarek_call_variants`) recognises the outputs. The intermediate `applybqsr` BAM is never
published. With `--apply_bqsr false` (known sites, FASTQ entry), the `fq2bam`/`markdup`
alignment and BQSR table *are* this run's output; otherwise that alignment is published only
via `--publish_markduplicates`, or discarded once BQSR has run.

When the alignment to publish is already in `--output_fmt` with no quantization pending, the
step that produced it indexes and publishes it directly; `SAMTOOLS_FINALIZE` then does not
appear in that run's task list at all. This is expected, not an error.

`reports/samtools/<s>/<s>.stats` reads the pre-quantization alignment rather than the
published file (BQSR and quantization only rewrite quality bytes), while `<s>.flagstat`
reads the true published file and backs the read-count check below. MultiQC also plots the
quality-score distribution before and after quantization (Before/After tabs, one stacked
bar per sample), from the `reports/quantize/<s>/` log.

### Read-count checks

Each run fails if reads go missing:
- **FASTQ → final:** fastp read total (before filtering, or after filtering when trimming)
  equals the final file's primary reads (`samtools flagstat` primary count, on the true
  published file).
- **Before → final:** records in the `fq2bam` output (FASTQ entry) or the input alignment
  (alignment entry) equal the final file's records.

The FASTQ check names `fq2bam`'s 480 bp maximum read length and zero-length reads as the
likely causes of a mismatch. Results appear in the log and in MultiQC.

## Testing

```bash
make -C tools/quantize_quals test      # C unit tests + CLI tests (needs HTSlib, samtools)
nf-test test                           # modules, subworkflows, pipeline (needs Docker)
python -m pytest tests/config .cirro   # GPU config checks, Cirro preprocess (needs nextflow, pandas)
```

Each nf-test case pays its own Nextflow engine start-up (several seconds), so the full suite
is slower than its test count suggests. `scripts/test-parallel.sh [N]` splits it across N
parallel `nf-test --shard` processes (default 4) for a full local run; extra arguments pass
through to nf-test, e.g. `scripts/test-parallel.sh 4 --tag quantize`. For fast iteration on a
single change, prefer `nf-test test --changedSince HEAD` or `--relatedTests` over a full run.

Parabricks steps run under `-stub` locally; real execution needs an NVIDIA GPU. nf-test
pulls the quantizer image from GHCR; to test local changes to the tool, build and tag it
under the same name first:

```bash
docker build --platform linux/amd64 -t ghcr.io/break-through-cancer/parabricks-fq2bam-bqsr:0.1.2 tools/quantize_quals
```

The postalt tool has its own container and tests (`tools/postalt/`):

```bash
make -C tools/postalt test     # builds the linux/amd64 image and runs the fixture tests inside it
```

Output content is decoded inside nf-test with the
[nft-bam](https://github.com/nvnieuwk/nft-bam) plugin. All fixtures are small synthetic
files (`tests/fixtures/make_fixtures.sh` regenerates the genome and FASTQ fixtures).

## Cirro

Two process registrations come from this repository:

| Directory | Entry point | Input dataset |
| --- | --- | --- |
| `.cirro/align/` | FASTQ | FASTQ files picked into a samplesheet table on the form, from any datasets |
| `.cirro/applybqsr_quantize/` | alignment + table, or quantize only | A samplesheet table of alignment, index and recalibration table files, picked from datasets. Apply BQSR modes: a `sarek_align` dataset (`preprocessing/parabricks/<sample>/<sample>.{bam,bam.bai,table}`), or this pipeline's own `--apply_bqsr false` output (`preprocessing/markduplicates/` + `preprocessing/recal_table/`). Quantize only: any alignment |

Each directory holds `process-form.json`, `process-input.json`, `preprocess.py`,
`process-compute.config` and `process-output.json`. Both map `igenomes_base` to the public `s3://pubweb-references/igenomes/`: a project's own
references bucket does not hold the GATK bundle files (dbsnp, known indels) that the default genome needs. Both Parabricks processes run on the
on-demand GPU queue (`PW_ONDEMAND_JOB_QUEUE`) with retries on resource-related exit codes.

**FASTQ form:** genome source (iGenomes GATK.GRCh38, or a custom genome via a BWA index
dataset plus known-sites/intervals from the references library), output format, `apply_bqsr`
(hides quantization when off), quantization, trimming, single-end duplicate marking, optical
pixel distance, alt-aware postalt (off by default), alignment GPUs, low-memory mode and an fq2bam memory override.
The form has no dataset selector. The samplesheet is a table with one row per lane (patient, sample,
status, an optional lane, FASTQ R1, FASTQ R2, and an optional singleton FASTQ), and rows may point into
several datasets. It fills from a `samplesheet.csv` in a picked dataset or from the file names of one. The
table is passed to the pipeline as it is, with the columns of the FASTQ samplesheet above. A singleton FASTQ
goes in its own column on the lane's row, and a lane with only unpaired reads leaves R1 and R2 blank. Rows of one sample share a patient and a status
(0 for normal, 1 for tumor, blank counts as 0), and a blank patient is an error.

**Apply BQSR and Quantize form:** a samplesheet table with one row per sample (sample, alignment,
alignment index, recalibration table), each file chosen from Cirro datasets or entered as an S3 URI;
a mode (Apply BQSR and quantize, Apply BQSR only, or Quantize only), genome source (iGenomes
GATK.GRCh38, or a custom genome via a BWA index dataset), output format, quantization, and the
apply-BQSR GPU count for the two BQSR modes. A blank index uses the alignment's own `.bai` or
`.crai`. The recalibration table is required except in Quantize only, which ignores it. Choosing the
files replaces a separate alignment-source field: for Quantize only, pick a `recalibrated`
alignment (BQSR applied, not quantized) or a duplicate-marked alignment whose reads were already
recalibrated in the original BAM. The BQSR modes reject an alignment under a `recalibrated/`
folder, so BQSR is not applied twice. The genome must be the one the alignments were made with; a
custom genome needs only the BWA index dataset, since the recalibration table is already built.

**Registration settings:** repository `break-through-cancer/parabricks-fq2bam-bqsr`, entry
script `main.nf`, configuration directory `.cirro/align` or `.cirro/applybqsr_quantize`, Nextflow
`26.04.0` or later. The align process needs `file_mapping_rules` so its output dataset's
files are discoverable by a later apply_bqsr run — Cirro's engine uses .NET-style named
groups (`(?<sample>...)`, not Python's `(?P<sample>...)`), and `is_sample: true` is what
makes a rule's captured group populate per-file sample metadata:
- Aligned reads (`is_sample: true`): `preprocessing/(?<bamType>recalibrated|markduplicates)/(?<sample>[^/]+)/[^/]+\.(?:bam|cram)$` and the matching `.bam.bai|.cram.crai` pattern
- BQSR table (`is_sample: true`): `preprocessing/recal_table/(?<sample>[^/]+)/[^/]+\.table$`

## Known gaps

1. **`stageInMode 'copy'`** is inherited from the nf-core Parabricks modules;
   `--preserve-file-symlinks` may make the copy unnecessary.
2. **`SAMTOOLS_FINALIZE` exists because `applybqsr` writes BAM only** (NVIDIA documents
   its `--out-bam` as "Output BAM file"). With quantization on, `QUANTIZE_QUALS` writes
   CRAM directly and this step does not run.
