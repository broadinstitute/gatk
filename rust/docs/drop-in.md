# Replacing gatk and picard in a WDL, Cromwell or Terra pipeline

The port takes GATK's tool names and arguments, so most WDL tasks need only a different image. This
page covers what is the same, what differs, and what is refused. Each refusal names itself; none
gives different output instead.

The behaviour described here is that of main once IPNP-BIPN/gatk-rs#1650 and #1651 and
IPNP-BIPN/picard-rs#544 are merged. Each section says which one it depends on.

## The image

`packaging/Dockerfile` builds an image with `gatk` and picard-rs's 121 Picard tools on `PATH`, on
`debian:bookworm-slim`, with bash. It has no JVM, Python or R.

```sh
docker build -f packaging/Dockerfile -t gatk-rs .
```

Point a task's `runtime { docker: ... }` at it; in the Broad's WARP pipelines that is the
`gatk_docker` input. No image has been pushed to a registry yet, so for Terra you have to push it to
a registry your workspace can pull from.

## The command line

| what a task does | in gatk-rs |
|---|---|
| `gatk Tool --arg value ...` | the same tool names and arguments, parsed as GATK's Barclay parser parses them; an unknown argument is refused as GATK refuses it |
| `gatk --java-options "-Xmx6g ..." Tool ...` | accepted. `--java-options`, `--debug-port`, `--debug-suspend`, `--spark-runner`, `--spark-submit-command` and the `--` split are taken out as GATK's `gatk` script takes them out, with one note each on stderr. `--dry-run` prints the command and runs nothing (#1650) |
| `gatk MarkDuplicates ...`, or any of the 121 Picard tools GATK bundles | the same. 17 run inside `gatk`; the other 104 run picard-rs's binary of that name, found beside `gatk` or on `PATH` (#1651) |
| Picard arguments in GATK's style, `--INPUT x` / `-I x` | read, alongside `INPUT=x` (picard-rs#544) |
| `java -jar picard.jar Tool ...` | not this command. picard-rs's image and release carry a `picard` script: `picard Tool ...` drops `-X`/`-D` options with a note and runs the tool. A task that calls `java -jar` needs that one line changed |
| `--tmp-dir`, `--verbosity`, `--create-output-variant-index`, `--read-index` | accepted, as GATK's |

## What differs at run time

- **Memory.** There is no JVM heap and no `-Xmx`. The `memory` runtime attribute caps the
  container. A task that goes over it is killed by the backend's OOM killer, with no
  `OutOfMemoryError` in the log.
- **Threads.** Most tools have no thread argument in GATK and none in the port.
  - `gatk` runs its parallel work on one Rayon pool, which Rayon sizes itself.
  - To match a task's `cpu` attribute exactly, set `RAYON_NUM_THREADS` in its command.
  - `--native-pair-hmm-threads` is accepted.
  - picard-rs tools use half the cores.
- **Logs.** `gatk` writes its log lines when the tool exits, not as it runs. A task killed
  part-way, by preemption or the OOM killer, leaves an empty stderr.
- **Exit status.**

  | status | GATK's meaning | the port |
  |---|---|---|
  | 0 | success | the same |
  | 1 | command-line error (an unknown or missing argument) | the same |
  | 2 | `UserException` (a bad input, a missing file, an unknown tool) | the same |
  | 3 | any other exception | the same; also every `gatk_rs::PortLimitation` refusal, and the launcher's own errors, as GATK's `GATKLaunchException` |
  | 4 | a Picard tool's non-zero status | the same |

  A refusal's message ends "This message is the port's own and not GATK's."
- **Output.** The records, headers and metrics are the same. Compressed BGZF and BAM bytes may
  differ, and so may the lines that record a command line (`##GATKCommandLine`, `@PG CL:`): the
  conformance suites mask them. A picard-rs tool writes its own command line in `NAME=value`
  form.
- **x86-64 last digits.** The port's output matches arm64 GATK. On x86-64, GATK's own output
  depends on the CPU's PairHMM kernel. [x86-validation.md](x86-validation.md) measures the
  difference.

## gs:// and other remote paths

The port reads local files only. A `gs://`, `http(s)://` or `hdfs://` path is taken as a local
path, so the tool fails with a "not found" error (exit 2), and the wording depends on the tool.

On Terra and the Cromwell cloud backends this rarely matters:
- Cromwell localizes every `File` input to the VM's disk before the command runs.
- Indexes declared as `File` inputs land beside their files.

The cases that remain:
- a path passed as a WDL `String`, which some tasks do to stream from a bucket;
- `--gcs-project-for-requester-pays`, which has nothing to act on;
- a GenomicsDB workspace (`gendb://`) on a bucket. GenomicsDBImport and GenotypeGVCFs read
  local workspaces only, so write and read the workspace on the task's local disk, as the
  JointGenotyping WDL already does.

## What is refused, by tool

Each line is a `gatk_rs::PortLimitation`, exit status 3. [known-limits.md](known-limits.md) has
the full list with counts.

**Found by running WARP's arguments.** These were found on NA12878 chr20 slices, and they reach
the Broad's own WDLs:

| tool | what fails | in which WDL |
|---|---|---|
| any tool, `-L file.vcf.gz` | a bgzipped VCF given as an interval file is reported missing (`IntervalFileMissing`, exit 2). A plain `.vcf` works | Mutect2 (`GetPileupSummaries -L variants_for_contamination`) |
| BaseRecalibrator, `--known-sites x.vcf.gz` | a compressed known-sites file is reported as `Cannot read non-existent file` (exit 2). A plain `.vcf` works | BQSR (Mills is `.vcf.gz`) |
| HaplotypeCaller, `--read-filter OverclippedReadFilter` | some read filters are not carried | exomes and some WGS variants |
| GatherVcfsCloud, `--gather-type BLOCK` | block gathering, which copies the inputs' compressed blocks | JointGenotyping |

The first two are bugs, reported for fixing; they are listed here until they are fixed.

**Read and variant callers (HaplotypeCaller, HaplotypeCallerSpark, RampedHaplotypeCaller, Mutect2).**
- An argument outside the set the port carries is refused by name ("`--x` is a HaplotypeCaller
  argument this port does not carry yet").
- `--pair-hmm-implementation` takes only `LOGLESS_CACHING` and `FASTEST_AVAILABLE`, which resolve
  to the same Java kernel. `AVX_LOGLESS_CACHING` and the others are refused.
- `--dragen-pd-pair-hmm-implementation` and `--likelihood-calculation-engine` beyond `PairHMM` and
  `FlowBased` are refused.
- More than one `-I` is refused, so Mutect2 tumor-normal mode is not available. Tumor-only is not
  refused, but on small regions it currently runs far longer than HaplotypeCaller does (reported,
  not yet timed against GATK).
- Mutect2: `--genotype-germline-sites-fraction` below 1, which draws from an unseeded generator.

**Read walkers (PrintReads, ApplyBQSR, and others that share their start-up).** More than one
`--input` is refused.

**Joint calling.**
- GenomicsDBImport refuses 21 options, among them `--bypass-feature-reader`, `--consolidate`,
  `--genomicsdb-update-workspace-path` and `--merge-contigs-into-num-partitions`, as well as
  remote workspaces.
- GenotypeGVCFs refuses annotations it does not finalize yet, by name, and the deprecated `RAW_MQ`
  key in the cases where GATK refuses or reformats it.
- ReblockGVCF refuses pedigree annotations and `--population-callset`; GnarlyGenotyper refuses
  `--population-callset`.
- CalculateGenotypePosteriors refuses `--pedigree` family priors.

**Annotation and evaluation.**
- VariantAnnotator refuses pedigree and flow annotations, and more than one `--input`.
- VariantEval refuses `--pedigree` and `--list`.
- VariantEval refuses a JEXL construct (`--select`) the port does not evaluate, by name.

**Formats.**
- BCF in VcfFormatConverter, FilterVcf and SplitVcfs.
- CRAM in Picard-origin and Spark tools.
- HDF5 read counts and panels of normals.
- Block-compressed and `.bci` SV evidence (PrintSVEvidence, SiteDepthtoBAF).

**Plots, scripts and Python.**
- `--chart`, `--produce-plot` and AnalyzeCovariates `--plots-report-file` need R.
- FilterVcf's JavaScript needs Nashorn.
- The Python-backed tools (the gCNV tools, CNNScoreVariants and others) need their Python
  environment, which the image does not carry.

**Other.**
- DepthOfCoverage: the TABLE format, `--partition-type` beyond sample, gene coverage, and
  `--include-deletions`.
- DenoiseReadCounts: GC-bias correction.
- LeftAlignAndTrimVariants: the SOMATIC splitter and `--keep-original-ac`.
- `-L unmapped`.
- A Spark cluster master.
