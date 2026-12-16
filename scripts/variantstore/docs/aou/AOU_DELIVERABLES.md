# Running the Genome Variant Store (GVS) Pipelines for AoU

## Setup
- Create a Terra workspace
  - Request a new AoU workspace as described in Section 3.D. of [AoU DRC Protocols](https://docs.google.com/document/d/1ooK0wbHLgSueiepjTTyLLI6Zz7vi1-GhKTjmCd8ZHwU/edit?usp=sharing).
  - As described in the "Getting Started" section of [Operational concerns for running Hail in Terra Cromwell/WDL](https://docs.google.com/document/d/1_OY2rKwZ-qKCDldSZrte4jRIZf4eAw2d7Jd-Asi50KE/edit?usp=sharing), this workspace will need permission in Terra to run Hail dataproc clusters within WDL. Contact Mary to request this access as part of setting up the new workspace.
  - There is a quota that needs to be upgraded for the process of Bulk Ingest.
    When we ingest data, we use the Write API, which is part of BQ’s Storage API. Since we are hitting this API with so much data all at once, we want to increase our CreateWriteStream quota. Follow the [Quota Request Template](workspace/CreateWriteStreamRequestIncreasedQuota.md).
  - Create and push a feature branch (e.g. `EchoCallset`) based off the `ah_var_store` branch to the GATK GitHub repo.
    - Update the .dockstore.yml file on that feature branch to add the feature branch for all the WDLs that will be loaded into the workspace in the next step.
- Once the requested workspace has been created and permissioned, populate with the following WDLs:
  - [GvsBulkIngestGenomes](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsBulkIngestGenomes) workflow
  - [GvsWithdrawSamples](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsWithdrawSamples) workflow
  - [GvsPopulateAltAllele](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsPopulateAltAllele) workflow
  - [GvsCreateFilterSet](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsCreateFilterSet) workflow
  - [GvsExtractAvroFilesForHail](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsExtractAvroFilesForHail) workflow
  - [GvsPrepareRangesCallset](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsPrepareRangesCallset) workflow
  - [GvsExtractCallset](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsExtractCallset) workflow
  - [GvsExtractCallsetPgenMerged](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsExtractCallsetPgenMerged) workflow
  - [GvsCallsetStatistics](https://dockstore.org/workflows/github.com/broadinstitute/gatk/GvsCallsetStatistics) workflow
  - [GvsCalculatePrecisionAndSensitivity](https://dockstore.org/workflows/github.com/broadinstitute/gatk/GvsCalculatePrecisionAndSensitivity) workflow
  - [GvsCallsetCost](https://dockstore.org/workflows/github.com/broadinstitute/gatk/GvsCallsetCost) workflow
  - [GvsCreateVDS](https://dockstore.org/workflows/github.com/broadinstitute/gatk/GvsCreateVDS) workflow
  - [GvsValidateVdsCompleteness](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsValidateVdsCompleteness) workflow
  - [GvsCreateVATfromVDS](https://dockstore.org/workflows/github.com/broadinstitute/gatk/GvsCreateVATfromVDS) workflow
  - [GvsValidateVat](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsValidateVat) workflow
  - [GvsCreateParticipantMappingFromVDS](https://dockstore.org/my-workflows/github.com/broadinstitute/gatk/GvsCreateParticipantMappingFromVDS) workflow
- Once the Foxtrot sample list becomes available, perform some checks:
  - Make sure there are columns for reblocked VCFs and reblocked VCF indexes. The column headers will likely be
    `reblocked_gvcf` and `reblocked_gvcf_index`. Do not be alarmed by the presence of "hard-filtered" in file names,
    this comes from the original unreblocked input files. Reblocked file names have historically looked something like
    `AB_A123456789_12345678901_1234567890_1.hard-filtered.gvcf.gz.reblocked.g.vcf.gz`.
  - Select out the fields of interest (`research_id`, `reblocked_gvcf`, `reblocked_gvcf_index`) from the sample list,
    adjusting the numerical values in the `awk` invocation as necessary to pick out these fields:
      ```
      sed 1d foxtrot_sample_list.tsv | awk -F "\t" '{print $2"\t"$15"\t"$16}' > foxtrot_all_samples_fofn.txt
      ```
  - Push this to a table in the Foxtrot data set:
    ```
    bq load --project_id aou-genomics-curation-prod --source_format=CSV --field_delimiter="\t" \
       foxtrot.foxtrot_all_samples_fofn \
       foxtrot_all_samples_fofn.txt research_id:STRING,reblocked_gvcf:STRING,reblocked_gvcf_index:STRING
    ```
  - Look for research ids that are in the Echo callset but not in the Foxtrot sample list:
    ```
    bq query --max_rows 10000000 --project_id aou-genomics-curation-prod --use_legacy_sql=false --format=csv '
       SELECT sample_name FROM `aou-genomics-curation-prod.foxtrot.sample_info` e
       LEFT OUTER JOIN `aou-genomics-curation-prod.foxtrot.foxtrot_all_samples_fofn` f
       ON e.sample_name = f.research_id
       WHERE e.withdrawn IS NULL AND f.research_id IS NULL AND e.is_control = FALSE
       ORDER by sample_name' > echo_research_ids_missing_from_foxtrot.txt
    ```
  - Reach out in the `#dsp-variants` channel with the findings from the preceding step. Additionally, ask if there are any
    samples that currently appear in the Foxtrot sample list that should be withdrawn (e.g. any of the samples implicated
    in the issues raised by the gnomAD team).
  - If there are Echo samples to withdraw, the `GvsWithdrawSamples` workflow will need to be run to withdraw them. Echo
    samples are already loaded into the `foxtrot.sample_info` table and could be withdrawn at this stage. Any
    new-to-Foxtrot samples would not have been loaded yet; ask for clarification in the `#dsp-variants` channel whether
    these should be ingested and then withdrawn or if they should be removed from the Foxtrot sample list before ingestion.
    See the `GvsWithdrawSamples` workflow documentation below for more details on how to run this workflow.
- Create a FOFN of new-to-Foxtrot samples to be ingested. Referencing the BigQuery table created in the preceding step:
  ```
  # Specify a GCS path for the FOFN output file of new-to-Foxtrot samples. The BQ export command requires this to be a
  # wildcarded path. If multiple output files are produced, they should be concatenated together for downstream processing.
  FOXTROT_BULK_INGEST_FOFN='gs://fc-secure-2331be54-f5fd-4e7c-b159-8d166f47c169/foxtrot_new_samples_fofn_2025_07_29/*.tsv'

  bq --apilog=false query --nouse_legacy_sql --project_id=aou-genomics-curation-prod '
      EXPORT DATA OPTIONS(
      uri="'${FOXTROT_BULK_INGEST_FOFN}'",
      format="CSV",
      overwrite=true,
      header=false,
      field_delimiter="\t") AS
      SELECT f.research_id, f.reblocked_gvcf, f.reblocked_gvcf_index FROM
          `aou-genomics-curation-prod.foxtrot.foxtrot_all_samples_fofn_2025_07_29` f LEFT OUTER JOIN
          `aou-genomics-curation-prod.foxtrot.sample_info` e ON f.research_id = e.sample_name
          WHERE e.sample_name IS NULL'
  ```
  This FOFN will be used in the invocations of `GvsBulkIngestGenomes` workflow below.
- Once the **non-control** samples have been fully ingested into BQ using the `GvsBulkIngestGenomes` workflow, the **control** samples can be manually added to the workspace and loaded in separately.

## The Main Pipeline
1. `GvsBulkIngestGenomes` workflow
   - When we're ready to ingest samples, request a quota increase for the `CreateWriteStream` API as described in [this document](workspace/CreateWriteStreamRequestIncreasedQuota.md). Per the Echo ticket linked in this doc, Google seems to only allow us to run with this quota for a limited time, so it's not something we can ask for long in advance.
   - For use with **non-control** samples only! To ingest control samples (required for running `GvsCalculatePrecisionAndSensitivity`), use the`GvsAssignIds` and `GvsImportGenomes` workflows described below.
   - For the `bulk_ingest_fofn` input, specify the FOFN of new-to-Foxtrot samples created in the preceding step.
   - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
   - This workflow now does header ingest, header validation, and variant/reference data ingest in a single run. `validate_vcf_headers` defaults to `true`, which loads the VCF headers in a headers-only pass, validates them, and halts the run before any variant/reference ingest if validation fails. Do **not** run the workflow twice over the same FOFN, and do not run `GvsValidateVcfHeaders` standalone — that would re-validate headers that have already been checked inline.
   - Set `expected_dragen_version` to `3.7.8` for AoU callsets. Set it on *this* workflow; it is passed through to the inline validation. Left unset, the check only enforces that the DRAGEN version triplet is consistent across the cohort rather than pinning it to the expected value.
   - The validation verifies that every non-control, non-withdrawn sample in this run's FOFN has header data (samples ingested by earlier runs are not re-checked), that every sample was reblocked (`ReblockGVCF`), and that the DRAGEN version triplet matches `expected_dragen_version`. With `fail_on_validation_errors` left at its default of `true`, a failure aborts the run before any variant or reference data is ingested, and the `validation_report` output describes exactly what failed for any sample. The abort message also names the recovery steps, including the header-row cleanup required before re-ingesting a corrected gVCF under the same sample name.
   - Set the scatter widths per pass. The two passes consume different numbers of CreateWriteStream tokens per sample and run at different per-sample rates, so they take different values:
      - Set `header_load_data_scatter_width` to 400. (~10000 CreateWriteStream tokens / hour) / (1 token / sample * ~20 samples / hour) = 500, drop to 400 to be safe.
      - Set `data_load_data_scatter_width` to 333. (~10000 CreateWriteStream tokens / hour) / (3 tokens / sample * ~8 samples / hour) = 417, drop to 333 to be safe.
      - `load_data_scatter_width` is still accepted and applies to both passes; each per-pass input falls back to it when unset. Setting only `load_data_scatter_width` would apply one value to both passes, which is not what AoU wants.
      - Note: this arithmetic is Write API quota math, and `use_parquet_ingest` now defaults to `true`, where the ingest tasks open no write streams. 400 and 333 are what AoU has run with and nothing indicates they are unsafe, but they may be lower than they need to be; re-deriving them for the Parquet path is tracked in [VS-2037](https://broadworkbench.atlassian.net/browse/VS-2037).
   - **NOTE** Be sure to set the input `drop_state` to `"ZERO"` (this will have the effect of dropping GQ0 reference blocks) and set `use_compressed_references` to `true` (this will further compress the reference data).
   - If `parquet_output_gcs_dir` is set, the two passes write scratch Parquet one level deeper than they used to: the header pass under `<parquet_output_gcs_dir>/headers` and the data pass under `<parquet_output_gcs_dir>/data`. Inspecting scratch Parquet by path means looking in those subdirectories.
   - As a manual fallback / for reference, the underlying DRAGEN-version query is: ```
  SELECT
  REGEXP_EXTRACT(vcf_header_lines, r'SW: [0-9\.]+') AS version,
  COUNT(*)
FROM
  `aou-genomics-curation-prod.foxtrot.vcf_header_lines` AS header_lines
WHERE
  header_lines.is_expected_unique = TRUE
  AND CONTAINS_SUBSTR(vcf_header_lines, 'DRAGENCommandLine=<ID=dragen,')
GROUP BY
  version```. The version string here appears to be a mix of hardware and software versions. What matters for us is that the last triplet is `3.7.8`. In the Echo callset this query returns two rows with `version` values of `SW: 05.021.604.3.7.8` and `SW: 07.021.604.3.7.8`, both of which reduce to the `3.7.8` triplet that `GvsValidateVcfHeaders` checks.
   - Note: In case of mistakenly ingesting a large number of bad samples, instructions for removing them can be found in [this Jira ticket](https://broadworkbench.atlassian.net/browse/VS-1206)
1. `GvsWithdrawSamples` workflow
   - Run if there are any samples to withdraw. Note that this workflow accepts only a single timestamp, so if there are
     multiple timestamps to be specified, the workflow will need to be run multiple times.
   - When you run the `GvsWithdrawSamples` workflow, you should inspect the output of the workflow.
     - The output `num_samples_withdrawn` indicates the number of samples that have been withdrawn. This number should agree with that which you expect.
     - If the workflow fails, it may have failed if the list of samples that was supplied to it includes samples that have not yet been ingested. To determine if this is the case, inspect the output (STDOUT) of the workflow and if it includes a list of samples that need to be ingested, then do so (or investigate the discrepancy). Note that there is a boolean variable `allow_uningested_samples` for this workflow that will allow it to pass if this condition occurs.
1. `GvsPopulateAltAllele` workflow
   - This step loads data into the `alt_allele` table from the `vet_*` tables (which were populated during ingest) in preparation for running the filtering step.
   - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
1. `GvsCreateFilterSet` workflow
   - This step calculates features from the `alt_allele` table, and trains the VETS filtering model along with site-level QC filters and loads them into BigQuery into a series of `filter_set_*` tables.
   - See [naming conventions doc](https://docs.google.com/document/d/1pNtuv7uDoiOFPbwe4zx5sAGH7MyxwKqXkyrpNmBxeow) for guidance on what to use for `filter_set_name`, which you will need to keep track of for the `GvsExtractAvroFilesForHail` WDL. If, for some reason, this step needs to be run multiple times, be sure to use a different `filter_set_name` (the doc has guidance for this, as well).
   - Run this workflow with the workflow option "Retry with more memory" and choose a "Memory retry factor" of 1.5
   - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
   - Set `add_additional_annotations_to_sites_only_vcf` to `true` to have the sites-only VCF that is generated as part of the model creation be loaded with additional annotations that are requested by external users.
1. `GvsExtractAvroFilesForHail` workflow
   - This workflow extracts the data in BigQuery and transforms it into Avro files in a Google bucket, incorporating the VETS filter set data.
   - The extracted Avro files will then be used as an input for `GvsCreateVDS` workflow described below.
   - This workflow needs to be run with the `filter_set_name` from `GvsCreateFilterSet` step.
   - Create a new view based on the `sample_info` table that includes only the samples new to Foxtrot:
     ```bigquery

     CREATE OR REPLACE VIEW `aou-genomics-curation-prod.foxtrot.sample_info_new_to_foxtrot` AS
        SELECT * FROM `aou-genomics-curation-prod.foxtrot.sample_info`
        WHERE sample_id > 414838
        ```
   - Specify the *unqualified* (no project or dataset) name of this view as the `sample_table_or_view_name` input to the workflow.
   - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
1. `GvsCreateVDS` workflow
   - This step creates a VDS based on the Avro files generated from the `GvsExtractAvroFilesForHail` workflow above.
   - You can find what the `avro_path` input should be by going to the `GvsExtractAvroFilesForHail` run in Job Manager; the output `avro_path` is the location of the files created by that workflow.
   - The `vds_path` path input to this workflow represents the output path for the VDS. For the Foxtrot callset this is a temporary VDS with only new-to-Foxtrot samples, so it does not need to go to a location under `gs://prod-drc-broad/`. Choose a location under the workspace bucket, naming the VDS descriptively with a run attempt number.
   - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
   - Once a VDS has been created the Variants team will also generate callset statistics using `GvsCallsetStatistics` as described below. The Variants team then forwards both the path to the VDS and the output callset statistics TSV to Lee to quality check the VDS.
   - If you are debugging a Hail-related issue, you may want to set `leave_hail_cluster_running_at_end` to `true` and refer to [the suggestions for debugging issues with Hail](HAIL_DEBUGGING.md).
   - Consider running `GvsValidateVdsCompleteness` (described below) against this partial VDS before going on to the merge, but only if the callset adds enough samples for the screen to mean anything -- see that workflow's entry for how to check, and note that a small increment cannot be screened at all. The mandatory run is the one against the merged VDS.
1. `GvsMergeAndRescoreVDSes.wdl` workflow
   - This step takes as input both the full Echo VDS from the previous AoU callset and the partial Foxtrot VDS generated in the step above, as well as Avro files from the step before that.
   - The `input_echo_vds_path` is the final VDS for Echo; see the private Variants Slack channel for this location.
   - The `input_unmerged_foxtrot_vds_path` corresponds to the `vds_path` that was given to `GvsCreateVDS` in the preceding step.
   - You can find what the `input_foxtrot_avro_path` input should be by going to the `GvsExtractAvroFilesForHail` run in Job Manager; the output `avro_path` is the location of the files created by that workflow.
   - `samples_to_remove_path` should be set to the list of samples to remove. The current list is at `gs://fc-secure-2331be54-f5fd-4e7c-b159-8d166f47c169/foxtrot_samples_to_withdraw_from_echo_v4_2025_07_29.tsv`.
     This file contains all withdrawn sample IDs per Lee's email "Release v9 array and srWGS sample list (aka Foxtrot release)" of July 30 2025 with a `v4_Jul292025_2122_21_tz0000` manifest, *plus* sample id `1624705` as specified in VS-1641.
     If remaking this file for whatever reason, it should be formatted as a single column containing the sample ids to remove from the final output VDS, with a header of `research_id`.
   - `output_merged_and_rescored_foxtrot_vds_path` represents the output path for the final Foxtrot VDS. VDSes should be written under the AoU delivery bucket `gs://prod-drc-broad/`. Ask Lee for the exact path to use for the VDS in the `#dsp-variants` slack channel.
1. `GvsValidateVdsCompleteness` workflow
   - A sanity check on the VDS. It screens for "rectangle" dropouts: a contiguous genomic window in which one GVS superpartition has little or no data while every other superpartition has the usual amount. That is the shape a lost or truncated Avro export shard produces, and it is how the two known Foxtrot dropouts were characterized. Those reached a delivered VDS without being noticed, which is the reason this step exists; run it on every AoU callset.
   - **The run against the final merged VDS from `GvsMergeAndRescoreVDSes` is required.** That VDS spans the whole cohort -- 136 superpartitions for Foxtrot -- so it is always wide enough to screen, it is what ships, and it is the only artifact the merge and rescore have actually written.
   - An earlier run against the partial VDS from `GvsCreateVDS` is optional, and is worth doing only when the callset adds enough samples for the screen to work. How many that is depends on the callset and must not be assumed: count the superpartitions the increment spans before deciding, using the same sample filter given for the `sample_info` view above.
     ```bigquery
     SELECT COUNT(DISTINCT DIV(sample_id - 1, 4000) + 1) AS superpartitions
     FROM `aou-genomics-curation-prod.foxtrot.sample_info`
     WHERE sample_id > 414838
     ```
     Six or more and the earlier run earns its keep, since it finds an Avro export dropout before the cost of the merge is paid. Below that it does not: at two superpartitions a dropout affecting both reports clean, and at one the detector refuses to run rather than return a meaningless pass. Narrow increments are the expected case, not a corner case -- a rebuild based on an existing merged VDS may add only a couple of superpartitions, and the Golf increment may be similarly small.
   - Skipping the earlier run costs no coverage. In the merged VDS the newly added samples occupy their own superpartitions and are judged against the whole cohort's peers, which is a stricter test than judging them against the handful of peers the partial VDS contains. What is lost by skipping it is only the chance to have found the problem before paying for the merge.
   - One action per invocation. Run `action = "scan"` with `mode = "variants"`, then again with `mode = "references"`. Each emits a summary, the findings, and the BigQuery SQL needed to adjudicate them, and there are two kinds of finding in two separate files. `report_<mode>.tsv` holds candidate rectangles. `scale_findings_<mode>.tsv` holds superpartitions depleted across the whole genome, which is the case a rectangle cannot express: the per-bin residual divides by that superpartition's own median, so a uniform depletion takes the baseline down with it and comes back looking normal in every bin. Read both files. `action = "full-depth"` is diagnostic and is only needed for whatever the scans flag.
   - Supply `bq_project_id` and `bq_dataset_name` and the sample map is generated for you.
   - The adjudication SQL is deliberately *not* executed by the workflow. Running it against the callset dataset is a separate, deliberate step, and it is what turns a candidate into proof: if BigQuery holds the rows and the VDS does not, the data was lost on the way out rather than never ingested. The easiest way to run it is to paste the whole file into the BigQuery console and run it once: each query comes back as its own child job, to compare with the observed and expected counts in the comment header above it.
   - **Only meaningful at AoU scale.** The screen judges each superpartition against its peers, so it needs enough of them to have peers at all. Superpartitions hold 4,000 samples, putting the useful floor above 8,000 samples and the recommended width above 20,000. A single-superpartition VDS cannot be screened this way at all -- the baseline would be that superpartition's own rate, so nothing could ever be flagged -- and the detector refuses that case rather than reporting it clean. This is why the step appears here and not in the GVS integration tests, whose VDS has one superpartition.
   - Runtimes observed on Foxtrot r2 (535,662 samples, 119,189 variant_data partitions) at full autoscaling width: budget about 5.5 hours for a genome-wide variants run and about 10.5 for a references run, end to end. Nearly all of that is the Hail aggregation, measured from cluster provisioning at 5 hours 1 minute for variants and about 10 hours for references; the shard merge adds about 8 minutes at the 10 kb default, and the quick tasks either side of it — tool versions, script staging, sample map, detect — about twenty. Plan an overnight run. `cluster_max_age_minutes` is optional and defaults to unset, and nothing needs it: the workflow deletes its own cluster on success or failure, and tells you how to delete it by hand if that fails. It is a backstop against a cluster orphaned by an aborted submission, so if you set one, set it at "nobody meant to leave this running" rather than at how long you think the run will take -- a 12 hour TTL on 2026-09-22 killed a healthy references run 92% of the way through its merge and discarded ten hours of completed aggregation.
   - A scan that flags nothing says the data is present at full width, not that it is correct. Scores and AC/AN/AF correctness belong to the VDS tieout and rescoring, which this does not replace.
1. `GvsCallsetStatistics` workflow
    - You will need to run `GvsPrepareRangesCallset` workflow for callset statistics first, if it has not been run already
       - This workflow transforms the data in the vet tables into a schema optimized for callset stats creation and for calculating sensitivity and precision.
       - The `only_output_vet_tables` input should be set to `true` (the default value is `false`).
       - The `enable_extract_table_ttl` input should be set to `true` (the default value is `false`), which will add a TTL of two weeks to the tables it creates.
       - See [naming conventions doc](https://docs.google.com/document/d/1pNtuv7uDoiOFPbwe4zx5sAGH7MyxwKqXkyrpNmBxeow) for guidance on what to use for `extract_table_prefix` or cohort prefix, which you will need to keep track of for the callset stats.
       - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
    - You will need to have the "BigQuery Data Viewer" role for your @pmi-ops proxy group on the `aou-genomics-curation-prod:gvs_public_reference_data.gnomad_v3_sites` table.
      - Note that the script to generate this table can be found at `scripts/variantstore/bq/create_gnomad_v3_sites_table.sql`
    - This workflow needs to be run with the `extract_table_prefix` input from `GvsPrepareRangesCallset` step.
    - This workflow needs to be run with the `filter_set_name` input from `GvsCreateFilterSet` step.
    - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
1. `GvsCalculatePrecisionAndSensitivity` workflow
    - Please see the detailed instructions for running the Precision and Sensitivity workflow [here](../../tieout/AoU_PRECISION_SENSITIVITY.md).
1. `GvsCallsetCost` workflow
    - This workflow calculates the total BigQuery cost of generating this callset (which is not represented in the Terra UI total workflow cost) using the above GVS workflows; it's used to calculate the cost as a whole and by sample.


## Internal sign-off protocol

The Variants team currently has the following VDS internal sign-off protocol:

1. Generate a VDS for the candidate callset into the "delivery" bucket.
1. Run `GvsValidateVdsCompleteness.wdl` over that VDS in both `variants` and `references` mode and confirm that *both* findings files are empty: no rectangles in `report_<mode>.tsv` and no depleted superpartitions in `scale_findings_<mode>.tsv`. Checking only the rectangles would sign off a VDS missing a whole superpartition, since that produces no rectangle. If either file has entries, adjudicate them against BigQuery using the SQL the workflow emits before going any further. See the workflow's entry in the main pipeline above.
1. Open up the VDS in a [beefy](vds/cluster/AoU%20VDS%20Cluster%20Configuration.md) notebook and confirm the "shape" looks right.
1. Run `GvsPrepareRangesCallset.wdl` to generate a prepare table of VET data.
1. Run `GvsCallsetStatistics.wdl` to generate callset statistics for the candidate callset using the prepare VET table created in the preceding step.
1. Copy the output of `GvsCallsetStatistics.wdl` into the "delivery" bucket.
1. Email the paths to the VDS and callset statistics to Lee/Liz for QA / approval.


## Main Deliverables (via email to stakeholders once the above steps are complete)

The Callset Stats and S&P files can be simply `gsutil cp`'ed to the AoU delivery bucket since they are so much smaller.
1. GCS location of the VDS in the AoU delivery bucket
1. Fully qualified name of the BigQuery dataset (composed of the `project_id` and `dataset_name` inputs from the workflows)
1. GCS location of the CSV output from `GvsCallsetStatistics` workflow in the AoU delivery bucket
1. GCS location of the TSV output from `GvsCalculatePrecisionAndSensitivity` in the AoU delivery bucket

## Running the VAT pipeline
To create a BigQuery table of variant annotations, you may follow the instructions here:
[process to create variant annotations table](../../variant-annotations-table/README.md)
The pipeline takes in the VDS and outputs a variant annotations table in BigQuery. The same instructions cover the VID to participant ID mapping table built from the VAT and the VDS with `GvsCreateParticipantMappingFromVDS`.

## The public VRS ID table

`GvsCreateVrsIdTable` publishes a GA4GH VRS Allele ID for every variant in the VAT that is common enough to make public (VS-2060). It runs after the VAT is built and validated, and reads only the VAT.

### What the table contains

These are the working assumptions, to be confirmed by the DRC. Until then, nothing built under them should be delivered.

1. **Which variants are public.** A vid is public when its `gvs_all_sc` is greater than the `sample_count_threshold` input. We propose 20, so a variant must be carried by at least 21 participants. `gvs_all_sc` counts carriers, whether het, hom or hemi (`AC - Hom`). It counts only genotypes that pass FT, so it can undercount carriers, never overcount them. A failing genotype can only keep a variant out of the public set, never let one in.
2. **Strict rather than inclusive.** We use `>` rather than `>=` until the DRC decides. Loosening the rule in a later release only adds rows, while tightening it would retract IDs already published.
3. **Whose data.** The VAT is built from the release's VDS, so the counts cover the participants in that release. They exclude controls and withdrawn participants, whom `GvsExtractAvroFilesForHail` leaves out of the VDS.
4. **What each row holds.** Each row holds the VRS identifiers and the source vid, and nothing else: no frequencies, counts or annotations. The VRS columns are those of the `vrs_allele` table that GVS ingest writes, so the IDs can be joined to it.
5. **How IDs are computed.** IDs follow VRS 2.0.1. They are computed by GATK's `CreateVrsAlleleIds`, the same code ingest uses, against the GVS hg38 reference. That reference is the GRCh38 analysis set, which masks some sequence with N, such as the false duplications on chr21. The `refget_accession` values still name the RefSeq sequences. So near masked sequence, an ID can differ from one computed against RefSeq, for example by vrs-python with SeqRepo. The team accepted this so that every GVS artifact carries the same IDs (VS-2059).
6. **Stability.** An ID is stable across releases only while the VRS version is unchanged, so the metadata records that version.

### Outputs

- A bgzipped TSV, `<output_file_basename>.tsv.bgz`, with one header line and the columns `vrs_allele_id`, `vrs_location_id`, `refget_accession`, `ref_genome_coord_start`, `ref_genome_coord_end`, `state_type`, `state_sequence`, `state_length`, `state_repeat_subunit_length` and `vid`. Null fields are empty. Coordinates are VRS's 0-based interbase coordinates after normalization, so for an indel in a repeat they span the repeat and differ from the vid's position.
- `<output_file_basename>.metadata.json` beside it. It records the source VAT and callset version, the public rule, the row count, the VRS version, the GATK image, the reference and its MD5, the git hash, and the TSV's path and MD5.
- A BigQuery table with the same columns, clustered on `vrs_allele_id`, whose description holds the same metadata.

Name the file following the version convention, taking the next patch number in the release's shared sequence, e.g. `aou_srwgs_short_variants_v9_r2_p6_vrs_ids`.

### Running it

- Set these inputs explicitly, even where a default would do, so the configuration records them:
  - `sample_count_threshold`, which has no default;
  - `project_id`, `dataset_name` and `vat_table_name`, naming the VAT the release delivers;
  - `output_table_name`, `output_gcs_dir` and `output_file_basename`;
  - `callset_version`, e.g. `v9_r2_p5`, the version of the source VAT.
- Set `git_branch_or_tag` to the release branch, and select that branch's version in Terra.
- Leave `gatk_override` unset, since the metadata records the `gatk_docker` image either way.
- Select Terra's "Use reference disks" option. Each per-contig shard otherwise downloads the 3.2 GB reference FASTA.
- The run refuses to overwrite an existing `output_table_name`, and checks this before computing anything. A run that fails before publishing leaves no `output_table_name`. It may leave `<output_table_name>_load`, which a rerun replaces, `<output_table_name>_public_vids`, which expires after a day, and its vid lists under `vrs_id_table/` in the workspace bucket. So rerun with the same inputs. If a run fails with "already exists", compare the table's description with `<output_file_basename>.metadata.json` in `output_gcs_dir`; if they match, the table is complete, so do not rerun. `output_gcs_dir` only ever receives the TSV and the JSON. Call caching does not save work here: each run writes its vid lists to a new directory, so every shard is recomputed.

## Additional Deliverables

### Smaller Interval Lists

1. You will need to run the `GvsPrepareRangesCallset` workflow for each "[Region](https://support.researchallofus.org/hc/en-us/articles/14929793660948-Smaller-Callsets-for-Analyzing-Short-Read-WGS-SNP-Indel-Data-with-Hail-MT-VCF-and-PLINK)" (interval list) for which a PGEN or VCF deliverable is required for the callset.
   - This workflow transforms the data in the vet, ref_ranges, and samples tables into a schema optimized for extract.
   - The `enable_extract_table_ttl` input should be set to `true` (the default value is `false`), which will add a TTL of two weeks to the tables it creates.
   - `extract_table_prefix` should be set to a name that is unique to the given Region / interval list. See the [naming conventions doc](https://docs.google.com/document/d/1pNtuv7uDoiOFPbwe4zx5sAGH7MyxwKqXkyrpNmBxeow) for guidance on what to use.
   - Specify the `interval_list` appropriate for the PGEN / VCF extraction run you are performing.
   - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
1. `GvsExtractCallset` / `GvsExtractCallsetPgenMerged` workflows ("small callset" Exome, Clinvar, and ACAF threshold extracts in VCF and PGEN formats respectively)
    - Specify the same `call_set_identifier`, `dataset_name`, `project_id`, `extract_table_prefix`, and `interval_list` that were used in the `GvsPrepareRangesCallset` run documented above.
    - Specify the `interval_weights_bed` appropriate for the PGEN / VCF extraction run you are performing. `gs://gvs_quickstart_storage/weights/gvs_full_vet_weights_1kb_padded_orig.bed` is the interval weights BED used for Quickstart.
    - For both `GvsExtractCallset` and `GvsExtractCallsetPgenMerged`, select the workflow option "Retry with more memory" and choose a "Memory retry factor" of 1.5
    - `GvsExtractCallset` currently defaults to 100 alt alleles maximum, which means that any sites having more than that number of alt alleles will be dropped. If a different value is needed, specify it via the `maximum_alternate_alleles` input.
    - `GvsExtractCallsetPgenMerged` currently defaults to 100 alt alleles maximum, which means that any sites having more than that number of alt alleles will be dropped. If a different value is needed, specify it via the `max_alt_alleles` input.
    - For both `GvsExtractCallset` and `GvsExtractCallsetPgenMerged`, be sure to set the `output_gcs_dir` to the proper path in the AoU delivery bucket so you don't need to copy them there yourself once the workflows have finished.
    - For `GvsExtractCallset`, you will probably (check the requirements to confirm) want to set the input `bgzip_output_vcfs` to `true`.
    - For `GvsExtractCallset`, make sure to set the `ploidy_table_name` to 'sample_chromosome_ploidy' (the default ploidy table name created during ingest)
    - If the overall workflow appears to fail due to angry cloud issues in `PgenExtractTask` (PGEN) or `ExtractTask` (VCF), you can re-run the workflow with the exact same inputs with call caching turned on; the successful shards will cache and only the failed ones will re-run.
    - The ACAF and Clinvar interval lists appear to be particularly challenging for the GVS extract workflows and have some special configuration requirements as described below.
      - For both PGEN and VCF extracts of ACAF and Clinvar the following considerations apply:
        - Specify a `split_intervals_disk_size_override` of 1000 (GiB).
        - For `GvsExtractCallsetPgenMerged` only, specify a `scatter_count` of 25000 (overrides the default 30000 which gets inflated by this particular interval list to result in too many shards for Cromwell).
      - For both PGEN and VCF extracts of ACAF only:
        - Specify an `extract_overhead_memory_override_gib` of 10 (GiB, up from the default of 3 GiB).
        - Specify a `y_bed_weight_scaling` of 8 (up from the default of 4).
        - When re-running the extract workflow with call caching enabled, it will be necessary to increase memory in the `ExtractTask` / `PgenExtractTask` tasks. Due to the way call caching works in Cromwell (i.e. the `memory` runtime attribute is not part of the call caching hashes), it is possible to edit the value of the `memory` runtime attribute of a task _in the WDL_ without breaking call caching. However, do *not* alter the value of the `memory_gib` input parameter as changing that absolutely will break call caching and will cause tens of thousands of shards to re-run needlessly! Both VCF and PGEN extracts can have their memory set to `"50 GiB"` for the call-caching re-run. Most extract shards should finish on the first re-run attempt, but a few stragglers will likely OOM and automatically re-run with more memory.
    - These workflows do not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.

### Smaller Sample Lists

#### VCF Outputs
You can take advantage of our existing sub-cohort WDL, `GvsExtractCohortFromSampleNames.wdl`, to create VCFs for a subset of callset samples.
- Specify the same `call_set_identifier`, `gvs_dataset` (same as `dataset_name` in other runs), `gvs_project` (same as `project_id` in other runs), and `filter_set_name` that were used in the creation of the main callset. 
- Specify a unique `cohort_table_prefix` to this subset of samples so as to not overwrite the prepare tables for the full callset.
- You will need to either fill out `cohort_sample_names` with a GCS path to a newline-delimited list of the sample names or `cohort_sample_names_array` with an Array of sample name Strings.  The `cohort_sample_names_array` input will take precedence over `cohort_sample_names` if both are set. 
- Be sure to set the `output_gcs_dir` to the proper path in the AoU delivery bucket so you don't need to copy the output files there yourself once the workflow has finished.
- This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.

#### PGEN Outputs
1. You will need to run the `GvsPrepareRangesCallset` workflow for each subset of samples for which a PGEN or VCF deliverable is required for the callset.
    - This workflow transforms the data in the vet, ref_ranges, and samples tables into a schema optimized for extract.
    - The `enable_extract_table_ttl` input should be set to `true` (the default value is `false`), which will add a TTL of two weeks to the tables it creates.
    - `extract_table_prefix` should be set to a name that is unique to the given sample list. See the [naming conventions doc](https://docs.google.com/document/d/1pNtuv7uDoiOFPbwe4zx5sAGH7MyxwKqXkyrpNmBxeow) for guidance on what to use.
    - Specify the `interval_list` appropriate for the PGEN / VCF extraction run you are performing.
    - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
1. `GvsExtractCallsetPgenMerged` workflow
    - Specify the same `call_set_identifier`, `dataset_name`, `project_id`, `extract_table_prefix`, and `interval_list` that were used in the `GvsPrepareRangesCallset` run documented above.
    - Specify the `interval_weights_bed` appropriate for the PGEN extraction run you are performing. `gs://gvs_quickstart_storage/weights/gvs_full_vet_weights_1kb_padded_orig.bed` is the interval weights BED used for Quickstart.
    - Select the workflow option "Retry with more memory" and choose a "Memory retry factor" of 1.5
    - Set the `extract_maxretries_override` input to 5, `split_intervals_disk_size_override` to 1000, `scatter_count` to 25000, and `y_bed_weight_scaling` to 8 to start; you will likely have to adjust one or more of these values in subsequent attempts.
    - `GvsExtractCallsetPgen` currently defaults to 100 alt alleles maximum, which means that any sites having more than that number of alt alleles will be dropped.
    - Be sure to set the `output_gcs_dir` to the proper path in the AoU delivery bucket so you don't need to copy the output files there yourself once the workflow has finished.
    - For `GvsExtractCallsetPgen` (which is called by `GvsExtractCallsetPgenMerged`), if one (or several) of the `PgenExtractTask` shards fail because of angry cloud, you can re-run the workflow with the exact same inputs with call caching turned on; the successful shards will cache and only the failed ones will re-run.
    - If you want to collect the monitoring logs from a large number of `Extract` shards, the `summarize_task_monitor_logs.py` script will not work if the task is scattered too wide.  Use the `summarize_task_monitor_logs_from_file.py` script, instead, which takes a FOFN of GCS paths instead of a space-separated series of localized files.
    - This workflow does not use the Terra Data Entity Model to run, so be sure to select the `Run workflow with inputs defined by file paths` workflow submission option.
