# tools/speed

What the port costs against the reference, measured on the rows it is already proven
byte-identical on. Milestone S (#107); this directory is S.1 (#108).

```sh
python3 tools/speed/bench.py --port target/release/gatk --out speed.json
python3 tools/speed/bench.py --port target/release/gatk --tool CountReads --tool FlagStat
python3 tools/speed/bench.py --merge shard-*.json --out speed.json
python3 tools/speed/bench.py --compare first.json second.json
```

The port binary must be linux/amd64, because it runs inside the pinned container: CI builds one,
and a Mac builds one in `rust:1.98.0-bookworm` with `--target-dir target-linux`. On Apple
silicon both sides run under Rosetta, so local ratios are a smoke test; the numbers that are
published come from the `Speed` workflow on real x86-64.

| File | Role |
|---|---|
| `bench.py` | picks the rows, runs the timer per tool, summarises, merges shards, compares runs |
| `timer.py` | runs inside the container: alternates the two sides, reads CPU and peak RSS from `wait4`, samples the process group's summed RSS |
| `fmc_scale.py` | FilterMutectCalls on 67,000 real calls (`data/fmc-chr20.vcf.gz` tiled by `tile_vcf.py`), both sides native; the `Speed` workflow runs it on x86-64 and arm64 |
| `Steady.java` | the reference's steady state: one JVM, the same command line `n` times |
| `scale.json` | the scale benchmark: chr20 of a 30x WGS, pinned by sha256, and the chain run on it |
| `scale_data.py` | derives that data from its public sources in pinned images and checks every hash |

## At scale

```sh
python3 tools/speed/scale_data.py ~/scale-data
python3 tools/speed/bench.py --scale --port target-linux/release/gatk --data ~/scale-data \
  --results ~/scale-results --out scale.json [--step HaplotypeCaller ...]
```

The fixtures above are tiny, so their numbers are mostly the JVM's start. `--scale` runs the
best-practices chain in `scale.json` on chr20 of NA12878 at 30x: one run per side per step, at the
same thread count (`--threads`, default 4), in one container limited to `--memory` (default 14g,
which leaves room on a 16 GiB runner). Each step reads the reference's outputs of the steps it
needs, so a port failure upstream does not hide the steps below it. A side that runs out of
memory or reaches the step's timeout is killed and recorded that way, not retried. After each step
the two sides' files are compared one by one, under the same masks as `run_array.py` uses. A file
that differs is reported with its first differing line (text) or decompressed byte offset
(binary). The published numbers come from the `Speed at scale` workflow; see
`docs/speed/scale.md`.

## What a number means

- **Rows.** A tool is measured only if its covering array is at share 1.000 in
  `tools/coverage/measured.json`, and only on the first row that, in the same run, the reference
  accepts and the port answers identically under `run_array.py`'s comparison. A path with no
  golden gets no row; a tool with no such row is listed with the reason.
- **Cold.** One process per run, both sides, after one warm-up repetition that fills the page
  cache. This is what GATK costs invoked once per file, JVM start and JIT warm-up included.
- **Steady.** The reference's tool run repeatedly in one JVM through `Main.instanceMain`, median
  of the second half of the iterations. The port has no JIT and nothing to warm, so its steady
  state is its cold run; the steady ratio is `port cold / reference steady`. A tool that throws on
  a second in-process run has no steady number, and says so.
- **Ratios.** `port / reference` for wall clock, CPU time (user + system) and peak RSS, medians
  over the repetitions. Below 1 the port is cheaper. `rss` is `wait4`'s, the largest single
  process; `tree` is the peak of the summed resident sets of the run's process group, sampled
  every 10 ms, which is what a tool that waits on an interpreter holds (the JVM and python at
  once on the reference's side).
- **Interpreters.** A tool under `$past_the_interpreter: python` runs both sides in the Broad
  image, as its array does, its port through the pinned image's loader, under `$environment`;
  it has no steady number, `Steady.java` being built against the pinned image's classpath.
- **Noise.** Each repetition pairs one run of each side; the spread (max - min over median) of
  those paired ratios is the tool's cold noise, and the run's cold noise floor is its 90th
  percentile across tools. The steady ratio is not paired (a loop on one side, processes on the
  other), so its spread is bounded by the sum of the two sides' spreads, and its floor is stated
  separately; it is the wider of the two. `--compare` says how far each ratio moved between two
  runs, which is the check that the floors are honest.
- **Container.** Timing happens inside the container, so `docker run` itself is in neither number.
  The harness measures it on the host and prints it beside them.
