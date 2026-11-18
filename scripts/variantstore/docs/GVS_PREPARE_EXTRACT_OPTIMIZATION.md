# GVS Prepare and VCF Extract: Current Architecture and Redesign Options

## Scope

This document analyzes the VETS VCF extraction path through `GvsPrepareRangesCallset.wdl`, `GvsExtractCallset.wdl`, and `ExtractCohortToVcf`. It is based on static code analysis of the current branch, not on a new cloud benchmark. The alternatives below are hypotheses with explicit measurement gates; none should be treated as cheaper until it is compared against the current pipeline on representative cohorts and interval lists.

The main conclusion is that the current implementation has two different kinds of cost:

1. Prepare pays BigQuery query and temporary-table-storage costs to transform sample-partitioned ingest tables into a location-clustered cohort.
2. Extract uses a relatively cheap BigQuery Storage Read path, but pays substantial VM I/O and CPU costs to sort the VET and reference-range streams locally and assemble a dense VCF record at each variant site.

Prepare is not accidental overhead. It changes the physical access pattern from "all source data for selected samples, spread across many superpartition tables" to "only cohort data, in one VET table and one reference-range table, partitioned by genomic location." Any redesign must preserve that access-pattern advantage or provide another equivalent.

## Current Prepare-Extract process

### End-to-end orchestration

For a normal GVS Beta callset, [`GvsJointVariantCalling.wdl`](../wdl/GvsJointVariantCalling.wdl#L256-L305) first creates the filter set, then calls Prepare, then calls VCF Extract. The sub-cohort workflow, [`GvsExtractCohortFromSampleNames.wdl`](../wdl/GvsExtractCohortFromSampleNames.wdl#L121-L216), performs the same two-stage sequence for an explicitly named sample set.

The two entry points do not pass the same interval information to Prepare. `GvsJointVariantCalling.wdl` passes its interval list to Extract but not to the Prepare call, so that path prepares the selected samples at all locations. `GvsExtractCohortFromSampleNames.wdl` passes the effective interval list to Prepare as well as Extract. Standalone `GvsPrepareRangesCallset.wdl` callers can also supply an interval list directly.

At a high level, the data path is:

```text
Core BigQuery tables
  sample_info
  vet_NNN
  ref_ranges_NNN
  filter_set_info
  filter_set_sites
  sample_chromosome_ploidy
          |
          v
PrepareRangesCallset
  <prefix>__SAMPLES
  <prefix>__VET_DATA
  <prefix>__REF_DATA
          |
          v
SplitIntervals and scatter
          |
          v
One ExtractCohortToVcf VM per interval shard
  Storage Read API -> local external sort -> site/sample merge -> VCF shard
          |
          v
Optional target filtering, VCF merge, metrics, manifest, and GCS copy
```

### Prepare

[`GvsPrepareRangesCallset.wdl`](../wdl/GvsPrepareRangesCallset.wdl#L5-L126) is a thin workflow around `create_ranges_cohort_extract_data_table.py`. It:

1. Resolves the reference-compression mode and extract-table schema version.
2. Pads a supplied interval list by 1,000 bases by default.
3. Runs a single, volatile, 1-CPU Prepare task in the Variants Docker image.
4. Creates a temporary sample-name table if the caller supplied a file, with a 72-hour default TTL.
5. Joins the sample names to `sample_info` and creates `<prefix>__SAMPLES`.
6. Copies selected VET and reference-range rows into `<prefix>__VET_DATA` and `<prefix>__REF_DATA`.
7. Gives the VET and reference tables a 14-day TTL by default.

The exact query construction is in [`create_ranges_cohort_extract_data_table.py`](../scripts/create_ranges_cohort_extract_data_table.py#L77-L427). The script maps sample IDs to the source `vet_NNN` and `ref_ranges_NNN` tables in groups of 4,000. For each affected table, it builds `sample_id IN (...)` subqueries in chunks of 1,000 samples, unions them, applies the optional location predicate, and inserts into the prepared table.

The source tables are optimized for ingestion and sample access: each `vet_NNN` or `ref_ranges_NNN` table is range-partitioned by `sample_id` and clustered by `location` (or `packed_ref_data` for compressed references). See [`GvsCreateTables.wdl`](../wdl/GvsCreateTables.wdl#L34-L64) and its table-creation task at [`GvsCreateTables.wdl`](../wdl/GvsCreateTables.wdl#L71-L135).

The prepared VET and reference tables are optimized for extraction: they use integer range partitions over `location` and `CLUSTER BY location` in [`create_ranges_cohort_extract_data_table.py`](../scripts/create_ranges_cohort_extract_data_table.py#L191-L248). This consolidates all selected samples into two tables, so an extract shard does not need one BigQuery read session for every populated source superpartition.

Prepare has one especially important interval limitation. The Python script supports at most 5,000 intervals in an inline location predicate. For a larger interval list, it deliberately returns an empty predicate and scans and copies all locations for the selected samples. See [`create_ranges_cohort_extract_data_table.py`](../scripts/create_ranges_cohort_extract_data_table.py#L57-L59) and [`create_ranges_cohort_extract_data_table.py`](../scripts/create_ranges_cohort_extract_data_table.py#L163-L188). This is materially different from "the Prepare table is limited to the requested intervals."

The sample semantics also differ by entry point:

- A supplied sample-name file creates a cohort regardless of the sample's `withdrawn` value in `sample_info`.
- A supplied cohort sample table honors `withdrawn IS NULL`.
- `<prefix>__SAMPLES` carries the sampled cohort snapshot forward; later changes to `sample_info` are not reflected in that prepared table.

Those rules are implemented in [`create_ranges_cohort_extract_data_table.py`](../scripts/create_ranges_cohort_extract_data_table.py#L117-L138) and documented in [`SampleList.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/common/SampleList.java#L37-L75).

### Extract workflow and VM scatter

[`GvsExtractCallset.wdl`](../wdl/GvsExtractCallset.wdl#L5-L365) receives the prepared-table prefix and:

1. Determines whether the filter set uses VETS or VQSR.
2. Splits the requested interval list using a VET-weights BED to balance predicted work, rather than uniformly dividing bases.
3. Selects scatter and memory heuristically from the number of samples.
4. Starts one `ExtractTask` per interval shard.
5. Optionally runs target-interval masking and variant metrics on the resulting VCFs.
6. Optionally merges the VCF shards.
7. Writes a manifest and a sample-name list and optionally copies outputs to GCS.

The sub-cohort workflow supplies explicit, history-based scatter heuristics, from one shard at small scale up to 20,000 WGS shards at larger scale. The source comment states that these settings are based on past successful runs and are not optimized. See [`GvsExtractCohortFromSampleNames.wdl`](../wdl/GvsExtractCohortFromSampleNames.wdl#L131-L143).

Each VCF extract task uses two vCPUs, 150 GB of local disk by default, preemptible capacity with three retries, and 12, 20, or 40 GB of VM memory depending on scatter count. It reserves several GB for non-GATK overhead. See [`GvsExtractCallset.wdl`](../wdl/GvsExtractCallset.wdl#L139-L157) and [`GvsExtractCallset.wdl`](../wdl/GvsExtractCallset.wdl#L366-L547).

### Storage Read API inputs

[`ExtractCohort.onStartup`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohort.java#L288-L522) builds the VCF header, resolves the sample ID-to-name map, applies VETS thresholds, and creates `ExtractCohortVETSEngine`.

Inside `ExtractCohortEngine`, the workflow reads:

- The sample map through a regular BigQuery query, not the Storage Read API.
- Ploidy rows through the Storage Read API.
- VET rows through one Storage Read session over `<prefix>__VET_DATA`.
- Reference-range rows through one Storage Read session over `<prefix>__REF_DATA`.
- VETS filter rows through one Storage Read session over `filter_set_info`.
- Site filters through one Storage Read session over `filter_set_sites`.

`StorageAPIAvroReader` projects only the requested fields, applies a row restriction, requests AVRO data, and requests only one read stream. The iterator is then consumed serially. See [`StorageAPIAvroReader.java`](../../../src/main/java/org/broadinstitute/hellbender/utils/gvs/bigquery/StorageAPIAvroReader.java#L47-L110).

The VET and reference reads include an upstream location pad so a deletion or reference block that starts before the first requested interval but overlaps it is available. The VET reader further checks each row against the exact interval set. See [`ExtractCohortEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortEngine.java#L1162-L1220) and [`ExtractCohortEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortEngine.java#L407-L469).

### Local sorting and spill behavior

Neither BigQuery clustering nor the row order returned by the Storage Read API is treated as a guaranteed `(location, sample_id)` ordering. Extract therefore places every qualifying VET row and reference-range row into a separate `SortingCollection`.

The sort key is `location` and then `sample_id`; see [`ExtractCohortEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortEngine.java#L389-L405). The WDL passes a 10-million-record in-memory threshold into GATK. Once a collection exceeds that threshold, the implementation:

1. Parallel-sorts the in-memory records.
2. Writes a sorted Snappy-compressed Avro run to local disk.
3. Repeats until input is exhausted.
4. Opens all sorted runs and performs a priority-queue merge during traversal.

The external-sort implementation is in [`SortingCollection.java`](../../../src/main/java/org/broadinstitute/hellbender/utils/gvs/localsort/SortingCollection.java#L22-L36), [`SortingCollection.java`](../../../src/main/java/org/broadinstitute/hellbender/utils/gvs/localsort/SortingCollection.java#L136-L229), and [`SortingCollection.java`](../../../src/main/java/org/broadinstitute/hellbender/utils/gvs/localsort/SortingCollection.java#L450-L594). Large spills therefore consume local disk, serialization CPU, compression/decompression CPU, file descriptors, and merge heap.

The VET sort also builds a `VariantBitSet` containing emitted variant locations. Reference-range rows are retained only when they overlap one of those locations. This is why the reference sort is not needed to emit every reference site: only variant sites are written.

### Site assembly and VETS filtering

After sorting, the engine advances the VET and reference streams together. At each location with one or more variant records, it:

1. Groups records by location and sample.
2. Supplies reference-block or inferred-reference genotypes for samples without a VET call.
3. Honors spanning deletions and per-sample ploidy.
4. Merges sample-specific alleles into a single unsplit multi-allelic site representation.
5. Remaps filter-model alleles to the site's merged REF/ALT representation.
6. Applies VETS site or genotype filters.
7. Applies site-level filters from `filter_set_sites`.
8. Computes GATK annotations and removes selected unwanted annotations.
9. Writes the site to the VCF.

The streaming merge is in [`ExtractCohortEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortEngine.java#L1259-L1460). Per-site genotype creation and reference synthesis are in [`ExtractCohortEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortEngine.java#L497-L717).

The default filtering mode is genotype filtering. VETS calibration sensitivity is lower-is-better. A genotype fails when the worst non-reference allele has sensitivity above the cutoff. The VETS overrides are in [`ExtractCohortVETSEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortVETSEngine.java#L118-L141).

### Outputs

`ExtractCohortToVcf` writes one indexed VCF shard from the sorted site stream; see [`ExtractCohortToVcf.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortToVcf.java#L31-L57). The WDL may then:

- mark, rather than remove, variants outside an optional target interval list;
- merge shards for a small callset;
- collect VCF metrics;
- copy outputs and a manifest to a destination GCS directory.

The current wrapper defaults BGZF and merge behavior based on callset size, while `GvsExtractCohortFromSampleNames.wdl` explicitly requests unmerged gzip VCFs by default.

## Where the present design spends money and time

### BigQuery

Prepare is a BigQuery query workload. It scans the selected columns from each affected source superpartition, creates cohort tables, and records the query bytes in `cost_observability`. The existing cost-report utility explicitly bills `GvsPrepareRanges` as query-scan work and `GvsExtractCallset` as Storage Read API work; see [`workflow_gcp_pricing/README.md`](../utils/workflow_gcp_pricing/README.md#L3-L16).

The repository's example 20,000-sample report is illustrative, not a benchmark for this proposal: it shows roughly 32.38 TiB for Prepare and 37.43 TiB for extract Storage Read. It is useful evidence that raw bytes moved can be tens of TiB and that both stages matter, but current billing rates and the representative cohort must be measured for any decision.

Three avoidable or potentially avoidable BigQuery patterns stand out:

1. Large interval lists over the 5,000-interval cap cause Prepare to query all locations.
2. Every extract shard independently reads the filter-model rows for its interval and the ploidy rows for its chromosome.
3. Every extract shard independently executes the small sample-table query to construct the sample-name map.

### VM compute and local disk

Every extract shard pays for:

- network receive and Avro decoding from several Storage Read sessions;
- construction of Java objects and hash maps for VET, filter, and site data;
- two full sorts of all qualifying VET and reference rows, with possible Snappy spill files;
- opening and merging all spill files;
- interval-by-sample reference synthesis;
- allele remapping, genotype filtering, annotations, and VCF encoding;
- VCF indexing and optional second-pass target masking.

The code does not currently collect a first-class wall-clock breakdown of "read versus sort versus site assembly versus VCF write." Existing monitoring logs and sort messages are useful, but the redesign decision should start with a repeatable phase-timing benchmark.

### Costs that are inherent

Some costs cannot be eliminated:

- The final VCF is genotype-dense at emitted variant sites, so output grows with selected samples multiplied by emitted sites.
- Multi-allelic merge and per-sample VETS decisions require work at each site.
- A deletion or reference block before an interval boundary may need to be read to reconstruct the first records in the interval.
- VCF output from many large shards needs indexing and, if a single final VCF is required, a later merge.

A better architecture should reduce rescans, data movement, repeated sorting, or per-shard overhead. It should not make a tiny intermediate by discarding a semantic requirement.

## Recommendation 1: Make Prepare adaptive, not mandatory

The lowest-risk redesign is to make the current direct-core-table path a selectable production path and to keep materialized Prepare for the cases where it still wins.

The Java engine already has two BigQuery modes:

- prepared VET/reference tables;
- direct reads from a dataset containing `vet_NNN` and `ref_ranges_NNN`.

The direct path reads affected superpartitions, restricts `sample_id` and `location`, and feeds the same sorter and site-assembly engine. See [`ExtractCohortEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortEngine.java#L1021-L1114). The tool also already accepts a localized `sample_id,sample_name` CSV instead of querying a sample table; see [`ExtractTool.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/common/ExtractTool.java#L30-L44).

An adaptive WDL could:

1. Resolve the requested sample names to a local ID/name file.
2. Estimate the number of affected superpartitions and the target interval size.
3. For a small, sparse cohort or a one-off extraction, skip `<prefix>__VET_DATA` and `<prefix>__REF_DATA` and read the original `vet_NNN` and `ref_ranges_NNN` tables directly.
4. For a large cohort, broad interval set, or prepared cohort that will be extracted more than once, retain the current materialized Prepare path.

This can remove the Prepare query scan and 14-day BQ table copy entirely for the direct path. It has the highest chance of improving small sub-cohort VCFs because those cohorts touch a limited number of sample partitions but still pay a Prepare query today.

The cost can reverse for large cohorts:

- each extract shard may open one VET and one reference Storage Read session per affected 4,000-sample superpartition;
- core-table location predicates must be evaluated in addition to sample restrictions;
- repeated interval shards revisit the same source table partitions;
- each direct source read still requires the same local sort.

Therefore, the planner must choose between direct and prepared modes using measured bytes, not a sample-count guess alone. Dry-run Storage Read estimates and prior `cost_observability` data can initially drive the threshold.

When Prepare is retained, the >5,000-interval fallback should be removed as part of this work. A normalized interval table loaded to BigQuery can be joined to the source data using an exact range predicate; interval ranges should be merged first to prevent overlapping multiplication. If BigQuery range joins prove expensive, a bucketed interval table with a coarse location key can be used for the candidate join, followed by exact interval overlap filtering. This preserves interval pruning without putting millions of `OR` clauses into a query string.

### Why this is a good first experiment

- It reuses the existing engine and avoids reimplementing VETS or VCF assembly.
- It can be introduced behind an explicit source-mode input and compared on identical cohorts.
- It directly targets Prepare, which is billed as BigQuery query scanning, while preserving the cheaper Storage Read path for extraction.
- It permits a fallback to the current tables if direct access becomes slower or more expensive at scale.

## Recommendation 2: Pay for sorting once, then stream sorted range shards

The next experiment is to replace the repeated per-extract local sort with a prepared, range-sharded, ordered file dataset.

A plausible path is:

1. Prepare writes VET and reference records for a cohort into disjoint genomic range shards.
2. Within every shard, records are ordered by `(location, sample_id)`.
3. Extract opens only the shard or shards needed for its interval, including the upstream deletion pad.
4. A Java reader k-way merges heads from the VET files and from the reference files.
5. The existing site-assembly, VETS, annotation, and VCF-writing code remains unchanged.

There is already a repository precedent for an ordered Avro intermediate. [`GvsExtractAvroFilesForHail.wdl`](../wdl/GvsExtractAvroFilesForHail.wdl#L256-L275) exports filter data to Snappy Avro with `ORDER BY location`, and its superpartition exports similarly order VET and reference rows at [`GvsExtractAvroFilesForHail.wdl`](../wdl/GvsExtractAvroFilesForHail.wdl#L405-L459). The Java tool also already supports AVRO file input and a `presorted-avro-files` flag in [`ExtractCohort.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohort.java#L85-L107) and [`ExtractCohortEngine.java`](../../../src/main/java/org/broadinstitute/hellbender/tools/gvs/extract/ExtractCohortEngine.java#L1216-L1248).

Avro should be the first prototype because:

- the current sort spills are already Avro;
- the Java reader and schema code already exist;
- Snappy compression is already used for local spill and Hail export;
- it isolates sorting and file-range behavior from a new columnar format.

Parquet should be evaluated only if range pruning, column projection, compression, or vectorized decoding materially beat Avro. Exporting to Parquet by itself is not a redesign: an unsorted Parquet export still requires sorting, and a scatter-wide extraction that scans the same whole export in every task can cost more than the current BQ reads.

The hard design requirement is a provable ordering and range contract for every file. BigQuery clustering and a single query's `ORDER BY` do not, by themselves, establish that independently generated export files form a globally ordered stream. The prototype should either:

- export one explicitly bounded, globally sorted file per range shard, or
- write range-partitioned files through a distributed sort implementation such as Spark/Hail, and record the partition bounds in a manifest.

The Java reader can then validate the first and last keys of every file and fail loudly if a file violates its declared range or key order.

### Cost tradeoff

This option does not make sorting disappear. It moves sorting from every extract shard to Prepare or a one-time materialization step and adds GCS storage and object reads. It is most attractive when a prepared cohort is extracted repeatedly or when the current sort-and-spill phase dominates shard wall clock.

It is less attractive for a one-off extraction because Prepare already paid to scan and materialize the cohort, and the prototype could add another full pass to sort and export it. A benchmark must compare:

- current Prepare plus current Extract;
- Prepare plus ordered-export materialization plus sorted-file Extract;
- direct core-table mode plus sorted-file Extract, if the file-generation stage can replace BQ Prepare entirely.

## Recommendation 3: Add a distributed site-assembly backend for the large-callset tier

The third option is a separate backend for calls that exceed the efficient range of single-node extract shards.

A Dataproc/Hail or Spark job can:

1. read range-partitioned VET, reference-range, ploidy, and filter data;
2. repartition by genomic range;
3. sort and group within each range;
4. join VETS scores and site filters;
5. assemble genotypes and site annotations in distributed partitions;
6. write one VCF part per interval partition and index it.

This removes the repeated single-node external sort and the local disk spill bottleneck. It also fits the existing GVS Hail path, which already exports Avro and builds a Hail Variant Dataset from the same sparse data. The existing VDS pipeline is strong evidence that a distributed representation can handle the reference-range and sample-scale problem.

It is not a drop-in replacement. A prototype must prove:

- equivalence of unsplit multi-allelic allele remapping;
- exact VETS genotype versus site filtering semantics;
- ploidy and spanning-deletion behavior;
- GQ, AD, PL, PGT, PID, and PS preservation;
- VCF header and INFO/FORMAT compatibility;
- soft-filtered behavior and optional target masking;
- output sharding that avoids a serial merge on the master.

Hail's `export_vcf` is not automatically a complete AoU-scale solution: a wide, tiny result can spend substantial time writing many partitions and merging them serially on the master. The distributed backend should align output intervals with Hail partitions and emit the desired VCF shards directly rather than relying on one final all-genome export.

This backend is most plausible when:

- a large cohort will be extracted or filtered repeatedly;
- a VDS already exists and can be reused;
- single-node extract tasks have high spill volume, long tails, or persistent memory retries;
- avoiding many thousands of Cromwell tasks is worth Dataproc startup and cluster cost.

For a single small Beta extraction, the cluster startup, development risk, and distributed densification cost are likely to outweigh the simplification. Keep this as a large-callset tier, not the only new implementation.

## Evaluation plan

Use the same sample set, interval list, filter set, ploidy table, and drop-state policy for every backend. At minimum, test:

- a small cohort where all samples occupy one or a few source superpartitions;
- a medium cohort that spans several superpartitions;
- a production-scale cohort with a representative interval list;
- an interval list below 5,000 intervals and one above 5,000 intervals.

For each run record:

- Prepare query bytes, slot milliseconds, job count, duration, and physical output bytes;
- Storage Read bytes per source table and in total;
- exported Avro or Parquet bytes and file count, if used;
- extract VM vCPU-hours, wall clock, retry count, and tail-shard duration;
- local-sort run count, spill bytes, and peak local disk usage;
- total VCF and index bytes;
- output correctness from canonicalized VCF comparison, not only byte identity.

The first prototype should add phase timers for:

1. sample and ploidy loading;
2. VET read and sort;
3. reference read and sort;
4. filter-model read;
5. site assembly and annotation;
6. VCF write and indexing.

That instrumentation is necessary to distinguish the main failure modes:

- If Prepare dominates BQ cost, Recommendation 1 is the first lever.
- If sort and spill dominate VM time, Recommendation 2 is the first lever.
- If thousands of shards and tail latency dominate even after sorting is externalized, Recommendation 3 is the next candidate.

## Semantics that all alternatives must preserve

An alternative is not acceptable merely because it can write a VCF. It must preserve:

- the cohort's withdrawal and sample-selection semantics;
- upstream reads for spanning deletions and overlapping reference blocks;
- unsplit multi-allelic representation at each site;
- remapping of minimized/non-normalized filter alleles to the merged site representation;
- VETS lower-is-better filtering at allele, genotype, and site levels;
- site filters from `filter_set_sites`;
- ploidy, reference GQ inference, no-call behavior, and phasing fields;
- maximum-alternate-allele handling;
- soft-filtered output by default;
- coordinate order, VCF indexing, headers, and optional target masking.

## Bottom line

The most defensible first move is not to replace BigQuery with Parquet unconditionally. It is to make the existing two access modes selectable, eliminate the >5,000-interval full-table fallback, and benchmark the direct-core versus prepared-table crossover.

If local external sort is the measured bottleneck after that, build a range-sharded ordered AVRO intermediate and use the existing Java site assembler. If the remaining problem is fleet-scale scatter and spill rather than per-shard logic, evaluate a distributed Hail/Spark backend while preserving VCF shards so there is no serial all-genome merge.
