---
name: gvs-integration-runs
description: Use when rerunning or verifying a GVS quickstart integration test, when CreateDatasetForTest fails with an "already exists" error, when a VAT run involves reference disks, Nirvana or gnomAD columns, when comparing two VATs or the VCF outputs of two extract runs, or when citing a run's results in a document.
---

# GVS integration runs and VAT comparisons

## Rerunning a quickstart integration test

Each quickstart integration subworkflow starts by creating its own BigQuery
dataset with `CreateDatasetForTest` in `GvsUtils.wdl`. The dataset name is built
from the UTC date, the branch, the short HEAD hash and a per-subworkflow suffix,
for example `quickit_2026_10_02_vs_2029_clinvar_clean_258052a_vat`. The task is
`volatile`, so it is never call-cached, and its `bq mk` fails if the dataset
already exists. A rerun of the same commit on the same UTC day therefore fails
at that step, before any of the work under test runs.

So when a quickstart run fails in `CreateDatasetForTest` with an "already
exists" error, the cause is a same-day rerun of the same commit, not the change
under test. When suggesting a rerun, say it needs a new commit or a later UTC
date. The usual way to get a new commit is an empty one, pushed so the task's
clone from GitHub picks it up (e.g. `git commit --allow-empty -m "hash bump"`,
as in VS-2029's `d179c1de6`). The empty commit takes effect as soon as it is
pushed, because `CreateDatasetForTest` gets its hash from its own `git clone` of
the branch when the task starts.

A WDL change has a separate timing concern. Terra reads the WDL from GitHub, at
`raw.githubusercontent.com/<org>/<repo>/<branch>/...`, when the run is
submitted, not from Dockstore's stored copy. GitHub serves these files with
`cache-control: max-age=300`, so allow up to 5 minutes after pushing a WDL
change before submitting. To confirm afterwards what a run executed, compare
`submittedFiles.workflow` in its metadata against the commit; its `workflowUrl`
shows where it came from. Its recorded `git_hash` is from the clone, so if the
two disagree, something was pushed between submission and the clone.

Getting past that step does not mean the run did fresh work. With call caching
on, later tasks whose inputs have not changed still reuse earlier results.
Before treating a run as evidence for a change, check the tasks that change
affects for cache hits.

### The VAT's gnomAD version depends on reference disks

`AnnotateVCF` in `GvsCreateVATfromVDS.wdl` reads its Nirvana data sources
from one of two places, and they do not hold the same data. With
`use_reference_disk = true` (the default) it reads the Broad bundle
`gs://gcp-public-data--broad-references/hg38/v0/Nirvana/3.18.1_2024-03-06/`,
which has gnomAD 3.1.2. With it false, `Nirvana/Downloader.dll` fetches
whatever Illumina currently serves; in September 2026 that was gnomAD 4.0
(plus a newer bundled ClinVar). So the two paths produce different gnomAD
columns in the VAT, and the download path is not pinned to any version.

gnomAD 4.0 is not just newer numbers. It renames the `oth` subpopulation to
`remaining` and adds `ami` and `mid`, none of which
`create_vt_bqloadjson_from_annotations.py` knows about. On the download path
the `gnomad_oth_*` columns therefore come out empty, and `ami`/`mid` are
silently dropped. The integration truth data comes from the reference-disk
path, so nothing tests the other one.

Note that `use_reference_disk` is a WDL input, distinct from Terra's "Use
reference disks" submission option. Unchecking the option does not change the
input, and the option is not part of the call-cache hash. If a rerun with the
two mismatched gets past dataset creation (see "Rerunning a quickstart
integration test" above), what happens depends on call caching. With the option
unchecked and `use_reference_disk` still `true`, `AnnotateVCF` fails with "Could
not find reference file 'Homo_sapiens.GRCh38.Nirvana.dat'" (VS-2029,
`b3226270`). With call caching on, an `AnnotateVCF` whose inputs have not
changed instead silently reuses the previous run's shards, because the dataset
name is not one of its inputs (VS-2029, `ab40f7c3`). So when verifying a VAT
run that was meant to test a reference-disk change, check that the `AnnotateVCF`
shards were not cache hits. When suggesting such a run, recommend turning call
caching off for that submission.

### Comparing VATs after the BigQuery dataset has expired

Integration-test VAT datasets expire after 14 days, but the workflow's TSV
outlives them in the workspace bucket. It is the `vat_complete.bgz.tsv.gz`
output of `MergeVatTSVs`, inside `GvsCreateVATFilesFromBigQuery`; find it by
walking the run's Cromwell metadata with `expand_sub_workflows=True`. Row order
is not guaranteed, so `gunzip | LC_ALL=C sort` both TSVs before comparing. If
`cmp` finds them identical, you are done. Otherwise, diff the columns keyed on
`(vid, transcript)`, taking column names from the TSV's own header line. Do not
use `scripts/variantstore/scripts/variant_annotation_table/schema/vat_schema.json`
for this: its column order is not the TSV's, so it silently mislabels every
column. In VS-2029 it reported ClinVar differences as gnomAD `fin` and `nfe`
ones. Sorting moves the header out of line 1, so read it from the unsorted
file. A per-column diff separates ClinVar changes from gnomAD changes. In
VS-2029 it showed that the flag-on VAT matched the VS-1994 VAT in every ClinVar
column, with every remaining difference in gnomAD.

## Comparing VCF outputs of two runs: decompress first

Two extracts that write identical records can still produce `.vcf.bgz`
shards whose compressed bytes, and so sizes and checksums, differ. In VS-1826
a Parquet extract and a BigQuery extract of the same 3k callset, with the
same jar, gave 68 of 510 shards that differed by 1 to 145 bytes. All 68 were
identical once decompressed, headers included. So a size or `md5` mismatch on
the compressed files is not evidence that the output changed. Compare
decompressed content instead, streaming it so nothing large lands on disk:

    gcloud storage cat <a.vcf.bgz> | gzip -dc | md5sum
    gcloud storage cat <b.vcf.bgz> | gzip -dc | md5sum

On macOS, where `md5sum` is not installed by default, use `md5` instead.

The comparison only works one way. Identical compressed bytes prove identical
content, so check the stored checksums first (`gcloud storage ls -L` shows each
object's `crc32c`) and decompress only the shards whose checksums differ. When
they differ after decompression, `diff` the decompressed text to see
which records changed. Each shard comes from its last attempt, which may sit
under `attempt-N/`, so pick the highest attempt per shard.

## Cite a run's results by something that will still resolve

Integration-test BigQuery datasets expire 14 days after creation
(`table_ttl_seconds` in `GvsUtils.wdl`), so a doc that cites one as evidence
goes stale within weeks. In VS-2029, `validation.md` named two VAT datasets
that had expired before the doc was reviewed. The run's outputs last longer.
Every task's files stay in the workspace bucket under
`gs://<bucket>/submissions/<submission id>/` for as long as the workspace
exists, whatever the workflow.

So cite the run itself rather than a dataset it wrote to. A workspace and
submission ID may be enough. A full `gs://` path to the output file saves the
reader from walking Cromwell metadata, but it can run to several hundred
characters. Ask the user which they want.
