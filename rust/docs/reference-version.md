# Which version each piece of evidence is checked against

The reference is GATK 4.7.0.0, with Picard 3.5.0, htsjdk 5.0.0 and GKL 0.9.1 under it (V.10,
#810). Most of the evidence is regenerated from that reference on every CI run, so it cannot
lag behind. Some of it was measured once, under 4.6.2.0, and has to be measured again. This page
says which is which.

It was audited on main at 3eb313e4. The last green main run is 46082123492, on 69d1ebb5.

## gatk-rs

| evidence | checked against | how it is known | to do |
|---|---|---|---|
| 365 suites in the CI oracle matrix (73 jobs) | 4.7.0.0, regenerated on every run | `gatk-rs-oracle` Dockerfile `ARG GATK_VERSION=4.7.0.0`; `run_suite.py` re-runs every dump in the container, fixtures included, and compares the result with the committed golden | none |
| `r-plots` | `broadinstitute/gatk@sha256:7da5cf58…`, which is 4.7.0.0 | the digest | none; PNG bytes are never compared |
| `nvscorevariants` | the same digest | `manifest.json` (`python_image`) | none; only the printed `%.3f` score is compared |
| `gcnv-frozen`, `vets-isolation-forest` | `broadinstitute/gatk:4.7.0.0` | `ci.yml` pulls it by **tag**, not digest | pin the digest |
| covering arrays, t=2 and t=3 (`tools/coverage`, 208 tools) | 4.7.0.0, the reference runs live on every CI run | `run_array.py` with `IMAGE` | `tools/coverage/measured.json` has to be re-frozen and gated (below) |
| speed: `tools/speed/baseline.json` (10-09) and `current.json` (10-15) | **4.6.2.0** | both dated before V.10 | re-bench under 4.7.0.0; the cost column of `docs/STATUS.md` comes from these |
| `tools/fermilite-conformance` | **4.6.2.0** (fermi-lite r53 as GATK 4.6.2.0 bundles it) | its README; it runs by hand, not in CI | re-run under 4.7.0.0 |
| goldens recorded on aarch64 | none exist | `git ls-tree` | none |

**`measured.json` is not gated.**
- `run_array.py` always returns 0, and the CI step only prints `git diff --stat`.
- In run 46082123492 that diff was 81+/81−: the committed counts of 17 tools differ from what CI
  measured. Among them are GenotypeGVCFs (39 rows committed, 54 measured), HaplotypeCaller,
  Mutect2, VariantRecalibrator, SelectVariants and BaseRecalibrator.
- CollectReadCounts measured 20 of 21 rows (0.952) where 18/18 is committed.

So the coverage numbers that docs cite are older than the arrays CI runs. To fix this: freeze the
file from a green run, then make a dirty `measured.json` fail CI, as picard-rs already does.

**Where a comparison is not literal.**
- `lines` and `keyed` modes skip a dump's `#` lines.
- `hc-debug-outputs` masks identity hashes and sorts segments.
- `vets` masks HDF5 modification times.
- `r-plots` and `nvscorevariants` are as in the table.

Nothing else carries a stamp rule or a tolerance.

**Pins.** gatk-rs takes htsjdk-rs at `ba13fcc` (11-23). That revision has the move to htsjdk
5.0.0, but not htsjdk-rs's deliberate divergences toward 6.0.0 (below).

**Historical documents.** `docs/the-move-to-4.7.0.0-measured.md` records the survey that measured
the move. It says the fixtures were built by 4.6.2.0, which was true of that survey. CI now builds
them with 4.7.0.0.

## picard-rs

| evidence | checked against | to do |
|---|---|---|
| 119 oracle-backed suites | Picard 3.5.0, regenerated and compared on every run; rules strip the version stamp | none |
| 5 suites without a golden: `markduplicates-noreadgroup`, `cram-io`, `strict-validation`, `filterandmerge`, `rawrecords` | nothing is compared | freeze their goldens from a CI run |
| 121 covering arrays and `corpus/*.t2.txt` | 3.5.0, run live; a dirty result fails CI; every share is 1.0 | none |
| speed | `picard-rs-speed:3.5.0` (11-25) | none |

Pin: htsjdk-rs `2116a33` (10-22). Like gatk-rs's pin, it has the 5.0.0 move but not the 6.0.0
divergences.

## htsjdk-rs

| evidence | checked against | to do |
|---|---|---|
| 89 suites | `htsjdk-rs-oracle:5.0.0`, regenerated every run. `zlib`, `bgzf` and `bgzf-termination` compare only the cases both sides share; `fastmath-exp` canonicalises NaN | none |
| `jmath.csv.gz` (`pow-portability`) | outside the manifest, handled by its own test | none |
| the GKL probe job | **GKL 0.8.11**, which is Picard 3.5.0's; GATK 4.7.0.0 bundles 0.9.1 | decide whether a 0.9.1 probe is needed for gatk-rs's BGZF and inflater paths |

**Deliberate divergences from 5.0.0.** Commits 6fdd743, c653151 and c019971 (11-24) make htsjdk-rs
differ from htsjdk 5.0.0 on purpose, toward 6.0.0. The goldens still hold 5.0.0's output, and the
tests count the rows that differ:
- `query_conformance`: 6 rows;
- `read_feature_conformance`: 1;
- `attribute_type_conformance`: 12;
- `bcf2_conformance`: 1;
- `read_conformance`: a counter.

Neither consumer's pin contains these commits. Bumping a pin past them changes gatk-rs and
picard-rs output on those rows. Under the identity rule (htsjdk 5.0.0, bugs included), that needs
an explicit decision before it lands.

## The work, in order

1. Pin `gcnv-frozen` and `vets-isolation-forest` to the 4.7.0.0 digest the other jobs use.
2. Re-freeze `tools/coverage/measured.json` from a green main run, and gate it.
3. Freeze picard-rs's 5 golden-pending suites from CI.
4. Re-bench `tools/speed` under 4.7.0.0, with CPU and peak RSS on both sides, and refresh the cost
   column of `docs/STATUS.md`.
5. Re-run `tools/fermilite-conformance` against the fermi-lite that 4.7.0.0 bundles.
6. Decide on a GKL 0.9.1 probe in htsjdk-rs.
7. Decide whether the htsjdk-rs 6.0.0 divergences reach the consumers. Until then, leave the pins
   where they are.
8. Stale text:
   - ROADMAP still names 4.6.2.0, 3.4.0 and 4.2.0, and older suite counts.
   - About 600 files under `crates/` mention 4.6.2.0, mostly in doc comments, which record where
     the code was transcribed from.
   - `tools/nvscorevariants/make_fixture.py` says it runs in 4.6.2.0.
   - The crate docs of `gatk-annotation`, `gatk-engine`, `gatk-readfilter`, `gatk-tools` and
     `gatk-barclay` say "(GATK 4.6.2.0)".
   - `docs/STATUS.md`'s vendored SHAs are behind.
