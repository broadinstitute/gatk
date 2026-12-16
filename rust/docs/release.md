# Release checklist

What has to be true before the first tag of gatk-rs, picard-rs and htsjdk-rs, and where each item
stands. This is the page the tag is decided on: keep it current, and tag only when every row is
green. A tag, a release and a publish are each the maintainer's explicit decision.

States: **green** done and verified; **amber** done but not yet verified, or nearly done; **red**
open. Last updated 2026-11-30.

**Decided on 2026-11-30: all 11 blockers stay**, milestones X and GPU included.

## Blockers

Every PR and issue below was re-read on 2026-11-30 and is given in the state seen then: open
unless marked draft, merged or closed. An open PR is written, not validated. Check states are left
out on purpose: queued runs were being cancelled in bulk that day, which turns a PR's rollup red
without a test having failed.

| # | blocker | state | PRs and issues that carry it | not written yet |
|---|---|---|---|---|
| 1 | The chr20 30x best-practices chain passes at scale, port against GATK 4.7.0.0, x86-64 and arm64 | **red**: #1453 is open with none of its 5 boxes ticked; nothing measured end to end with the fixes applied | harness: #1465 (draft), #1493, #1562; fixes per step below | the end-to-end measurement on the merged tree; GenotypeGVCFs, ApplyVQSR, SelectVariants, VariantFiltration, DenoiseReadCounts and ModelSegments have never been measured in the chain |
| 2 | `main` green in all three repositories, on the commit that is tagged | **red**: no `main` CI run has succeeded since gatk-rs `69d1ebb5` (2026-11-27), picard-rs `9c4df255` and htsjdk-rs `06308d2b` (both 2026-11-28). Every later run was cancelled (25, 28 and 6 of them), failed (htsjdk-rs `2aa36591`) or is still queued | CI on `main` | nothing |
| 3 | `measured.json` frozen from a CI run of the final tree (`tools/coverage/`, `tools/fuzz/`) | **red** | #1478 (draft); the guard #1654; #1531 (draft); #1502, #1549, #1550 | the freeze itself, which comes last |
| 4 | SAM and CRAM in every tool that reads or writes reads | **red**: CRAM is still a port limitation in Picard-origin and Spark tools ([known-limits.md](known-limits.md)) | merged: #1481, #1485; open: #1503, #1519, #1520, #1521, #1540, and #1551 (BCF) | nothing |
| 5 | Milestone X closed | **amber**: the four boxes of `main`'s ROADMAP are ticked (Spark, ML inference, CRAM, GKL-exact deflate). Python and R have no box there and are tracked only by #806 and #807, both open | Spark: #1513, #1641, #1656; ML: #1510; R: #1504; gCNV: #1494 (draft), with #1466 and #1505 merged | closing the 7 issues (#12, #115, #545, #547, #549, #806, #807); the oracle's JDK (#115) |
| 6 | Milestone GPU closed | **red**: #1508 is merged, and on `main`'s ROADMAP the eligibility rule, PairHMM, NVScoreVariants' convolutions and two of the three GPU.3 boxes are ticked. Half-ticked: determinism on two architectures (one observed, Apple M4 Max), BGZF (deflate open), the read filters, and every suite twice in CI (the `gpu` job has not run green on GitHub). Unticked: the assembly graph, the CRAM codecs. #33, #76, #77, #78 and #1021 are open | #1523 (a CUDA backend; its own text says the CUDA path was never run on a card). #1677 (draft, stacked on #1523) writes the four device kernels once in Rust (`crates/gatk-gpu-kernels`), holds them to the CPU path on the host with no device, and compiles them with Rust-CUDA to a versioned `kernels.ptx` (reproducible on arm64, by its own account) that #1523's host loads: a second architecture prepared, not run, since no NVIDIA device has run it. #1626 (delete the PairHMM kernel) | the run on an NVIDIA device, which is what puts a second architecture in `docs/gpu/devices.md`. With no carrier at all: a measured bound for deflate, the assembly graph, the CRAM codecs, a green `gpu` job on GitHub, and the decision on #1626 |
| 7 | #1454: the held-out arguments back in the arrays | **red**: the issue is open and VALIDATION.md on `main` counts 575 held-out arguments over 118 tools (596 over 119 on 2026-11-24) | merged: #1462, #1469, #1470, #1471; open: #1468, #1516, #1517, #1518, #1627, #1628, #1645, #1663 and the lot #1648; drafts: #1506, #1594; a written reason for the rest: #1529 | nothing |
| 8 | The fuzzer on every tool | **red**: VALIDATION.md on `main` reads "not measured" for 18 gatk-rs tools and for all 104 picard-rs tools | #1476 (draft); the report reading picard-rs's measurements: #1531 (draft); picard-rs #481 is merged | nothing |
| 9 | t=3 on the critical path | **amber**: the arrays are merged (#1464, #1501) | none open | VALIDATION.md on `main` still shows t=2 for all 312 tools: carry t into `measured.json` |
| 10 | Intel and Graviton measured: faster than Java on CPU and peak RSS, with no trade-off | **red** | #1647 (x86 validation on GitHub's x86-64 runners), #1493 (`ubuntu-latest` and `ubuntu-24.04-arm`) | no run on a named Intel part or on AWS Graviton: a machine to choose and to pay for |
| 11 | The reference's own instabilities recorded as limits, not quarantines | **green**: #1477 is merged (2026-11-29); VALIDATION.md on `main` quarantines nothing, and 10 tools carry a named limit instead | none | nothing |

Blocker 1, per step. The failures are the owner's of 2026-11-24; the fixes were re-read on
2026-11-30. A merged fix is not a measured step: none has been measured again at scale.

| step | as measured on 2026-11-24 | fix, as of 2026-11-30 |
|---|---|---|
| MarkDuplicatesSpark | OOM at 14 GiB; refuses several partitions | #1473 (draft), #1490, #1641, #1656 |
| MarkDuplicates (Picard) | not carried by gatk-rs | #1524 on #1461, with picard-rs #484, a `picard-markduplicates` crate gatk-rs pins. Locally on chr20 30x: records and metrics identical, 114 s CPU and 2.55 GiB against GATK's 135 s and 4.20 GiB; one input only, barcodes/UMI/flow mode refused |
| BaseRecalibrator | refuses `.vcf.gz` known sites; does not stream | #1472 is closed, superseded by #1658, which streams the `.vcf.gz`; #1515 counts reads as they are decoded and indexes the known sites; #1547, #1646 |
| ApplyBQSR | OOM at 14 GiB: reads and inflates the whole BAM | #1514 and #1569 are closed in favour of #1526; #1649 |
| HaplotypeCaller, Mutect2 | OOM | #1467 (draft), #1474, #1567, #1644, #1652, #1661, #1664, #1666 |
| VariantRecalibrator | `##contig` divergence; 118x slower | merged: #1479, #1486; open: #1581, #1642 |
| CollectReadCounts | `@SQ` M5/UR | merged: #1480, and #1487 for speed |
| PreprocessIntervals | 70x slower; timed out at 1800 s on CI | merged: #1512 |
| FilterMutectCalls | speed; arm64 bytes (`Math.exp` on aarch64) | merged: #1475, #1484, #1499; the `Math.exp` part moves again with the math target (C below) |
| GenotypeGVCFs, ApplyVQSR, SelectVariants, VariantFiltration, DenoiseReadCounts, ModelSegments | equal bytes on the smoke slice; unmeasured at scale | still unmeasured in the chain; #1642 streams GenotypeGVCFs |

## Release engineering

All of it is written and all of it is in draft PRs: gatk-rs #1511, picard-rs #483 and htsjdk-rs
#289.

| # | item | PR | state |
|---|---|---|---|
| R1 | Release workflow: `v*` tag → draft release, Linux x86-64, Linux arm64, macOS arm64, sha256 + SHA256SUMS + install notes, pinned 1.98.0, `dist` profile, Linux against glibc 2.17 (gated with `objdump -T`, run on CentOS 7), no `target-cpu=native`, smoke-tested on `qemu64` | gatk-rs #1511; picard-rs #483 | **amber**: dry run on the PR |
| R2 | One version per workspace (`[workspace.package] version`) | gatk-rs #1511, picard-rs #483, htsjdk-rs #289 | **amber** |
| R3 | LICENSE, NOTICE and THIRD-PARTY-NOTICES cover GATK (Apache-2.0), Picard and htsjdk (MIT) and every ported third party; each archive carries the licence of every linked crate | gatk-rs #1511, picard-rs #483, htsjdk-rs #289 | **amber**: GitHub does not recognise gatk-rs's LICENSE (F below). Owed once #1677 lands: THIRD-PARTY-NOTICES lists Rust-CUDA's `cuda_std` (MIT OR Apache-2.0), whose code is inside the versioned PTX |
| R4 | README (install, usage, what is identical in content and how it is proven), CHANGELOG, [known-limits.md](known-limits.md) | gatk-rs #1511, picard-rs #483 | **amber**: three parts of known-limits.md are owed (below) |
| R5 | crates.io | none | **later**: htsjdk-rs, picard-rs, bwa-mem4 and fgkl are git dependencies pinned by revision, which binaries accept and crates.io does not |

## Since the checklist was written

Decisions of 2026-11-29 and 2026-11-30 that the rows above do not carry, and what each leaves to
do.

| | point | what is left |
|---|---|---|
| A | Identity is **content**, not bytes: the same records, headers and metrics, and the same VCF text once decompressed. Compressed BGZF and BAM bytes may differ | The README already says so; CHANGELOG, known-limits.md and R4 now do. ROADMAP.md and the header `tools/reports/generate.py` writes into VALIDATION.md still speak of bytes and are not touched here |
| B | htsjdk **5.0.0 exactly, bugs included**: it is what GATK 4.7.0.0 and Picard 3.5.0 ship | known-limits.md section 4 describes the reverse (fixes taken from 5.0.1 to 6.0.0). The rollback is htsjdk-rs #323, with #322, #324, #325 and #327, and picard-rs #533, all open; then gatk-rs moves its pin (#1665, draft), which is still `ba13fcc` |
| C | The math target | fdlibm for `Math.*` on every target is #1659, which merges #1537 and #1636. #1611 is per architecture, which the 2026-11-30 decision sets aside: close it if #1659 replaces it. "x86-64's results everywhere" is **on hold** until #1647 reports how far the port is from x86-64 GATK. The CHANGELOG's "on real x86-64", and known-limits.md's `Math.exp` row and Platforms notes, wait on this |
| D | GKL's AVX-512 PairHMM, emulated, as the default GKL variant | #1662 (open): `AVX_LOGLESS_CACHING` runs a port of GKL 0.9.1's kernel, AVX-512 by default and AVX2 with `GATK_RS_GKL_PAIRHMM=avx2`. Its AVX-512 variant has not been checked against GKL yet: that needs #1647's AVX-512 runners. known-limits.md still says "only `LOGLESS_CACHING`" |
| E | LocalAssembler keeps insertion order | Stock GATK's order there comes from JVM identity hashes; the port's is GATK's with a `LinkedHashMap`. An accepted divergence from stock GATK, now in known-limits.md section 3 |
| F | The licence GitHub shows | `NOASSERTION`. `LICENSE` (194 lines) opens with a copyright header ahead of the Apache-2.0 text, which is the likely reason GitHub does not recognise it; not confirmed |
| G | The draft release `validation-data-v1` | A data store for #1647's workflow, titled "draft, data only, never publish". It sits in the releases list next to the draft a tag creates: see step 3 of Cutting the release |

Owed in [known-limits.md](known-limits.md), deliberately not changed yet:

- section 4 (htsjdk 5.0.0 divergences) and the fourth kind in its introduction: after htsjdk-rs
  #323 merges and gatk-rs's pin moves (B);
- the PairHMM row of section 1: after #1662 merges (D);
- the `Math.exp` row of section 3 and the Platforms notes: after the math target is settled (C).

Not verified on 2026-11-30:

- the checks of any PR (see the note above the blockers);
- that #1526 and #1658 carry everything the closed #1514, #1569 and #1472 did: their closing
  comments say so, the code was not compared;
- why the CI queue does not drain (the Free plan's runner ceiling is likely, not confirmed);
- the exact cause of `NOASSERTION`.

## Open questions for the maintainer

- **One version across the three repositories?** picard-rs is at 0.2.0 and htsjdk-rs at 0.4.0,
  both already tagged and released; gatk-rs has never been tagged and is at 0.1.0. Each workspace
  now carries one version; aligning the three numbers is a decision, not a fix.
- **Licence of ported Apache-2.0 code in the MIT repositories.** picard-rs and htsjdk-rs port
  Apache Commons Math (Apache-2.0) into MIT trees. THIRD-PARTY-NOTICES now carries the Apache
  licence and Commons Math's NOTICE; whether those files should say the ported portions remain
  under Apache-2.0 is the maintainer's call.
- **glibc.** Settled: the Linux binaries are built with cargo-zigbuild against glibc 2.17 and the
  workflow fails if one needs a newer symbol. musl would reach every Linux but changes the libm
  behind the host `exp`, `ln` and `pow` sites that remain; it is back on the table once those go
  through FDLIBM (#1659).
- **The math target (C).** fdlibm everywhere, or x86-64's results everywhere: to be decided once
  #1647's report is in.
- **The oracle's JDK (#115).** Still open, and one of the seven issues blocker 5 has to close.
- **Blocker 10's machines.** Which Intel part, which Graviton, and who pays for them.
- **The runner ceiling.** The organisation is on GitHub's Free plan. The CI queue depends on it
  (at one reading on 2026-11-30: 157 open PRs and 112 queued runs in gatk-rs, 31 and 45 in
  picard-rs, 23 and 39 in htsjdk-rs), and so do GPU runners.
- **GPU: does "measured, does not pay" close a target?** Inflate and the read filters are settled
  that way and stay half-ticked; deflate, the assembly graph and the CRAM codecs have no kernel.
- **GPU: #1626.** It deletes the PairHMM kernel, a ticked ROADMAP box. If it is wanted it goes
  before #1523 and #1677, which touch the same files.
- **GPU: an NVIDIA run.** It needs GitHub's Team plan (a T4 runner) or a machine.
- **GPU: the image that builds the PTX.** #1677 compiles `kernels.ptx` in an image under the
  NVIDIA Deep Learning Container License, which pulling it accepts, and its `ptx` CI job pulls
  it: merging #1677 makes that a standing dependency.

## Cutting the release (once every blocker is green)

1. Merge the release-prep PRs; set the version in `Cargo.toml` and the date in `CHANGELOG.md`.
2. With the maintainer's OK: `git tag -s vX.Y.Z && git push origin vX.Y.Z`. The workflow builds,
   smoke-tests and attaches the archives to a **draft** release.
3. Check the three archives (sha256, `bin/gatk --version`, THIRD-PARTY-LICENSES.txt), then publish
   the `vX.Y.Z` draft by hand. Only that one: `validation-data-v1` is a draft too, and is never
   published.
