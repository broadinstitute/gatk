# Overview of the Genomic Variant Store (GVS)

The Genomic Variant Store (GVS) is a scalable cloud-based platform designed to
efficiently store, manage, and process large-scale genomic variant data. GVS
enables joint calling across hundreds of thousands of samples and provides fast
cohort extraction capabilities for population genomics studies. For a high level
overview see `gvs-product-sheet.pdf`.

GVS was created as a branch of the Genome Analysis Toolkit (GATK). The principal
GVS branch in git is called `ah_var_store`. While this GVS branch has been
updated from GATK `master` periodically, it is not clear if GVS will ever be
merged back into the main GATK branch. While GVS does build upon some of the
GATK codebase, the majority of the code in the GATK repository (even on the
`ah_var_store` branch) is not related to GVS.

## Key Features

- **Scalable Storage**: Leverages Google BigQuery for petabyte-scale genomic
  data storage with high availability
- **Joint Calling**: Performs population-scale joint genotyping across large
  cohorts
- **Cohort Extraction**: Rapid extraction of variant subsets for specific sample
  cohorts
- **Cloud-Native**: Designed for Terra platform with WDL-based workflows

## Usage Scenarios

GVS supports two primary usage scenarios as described below:

### GVS Beta Callsets

GVS Beta is intended for end users to be able to run their own joint calling
using the `GvsJointVariantCalling.wdl` as a top-level workflow. See the
documentation in the `beta_docs` directory for more information on GVS Beta
usage.

### AoU Callsets

GVS is used to produce joint callsets for the All of Us Research Program at the
scale of 400,000+ samples. AoU callsets push the scale limits of GVS and are not
suited for the `GvsJointVariantCalling.wdl` workflow. For AoU, more narrowly
scoped GVS workflows are run by the engineers of the Variants team following an
AoU-specific protocol as described in `AOU_DELIVERABLES.md`. Rather than the
collection of VCF files produced from GVS Beta, the core deliverable of an AoU
callset is a Hail VDS (Variant Dataset). More AoU-specific documentation can be
found under `scripts/variantstore/docs/aou`.

Conceptually an AoU callset is similar to a GVS Beta callset up to the point of
extraction. While a Beta callset would run `GvsPrepareCallset.wdl` and then
`GvsExtractCallset.wdl` to extract a set of VCF files, an AoU callset will run
`GvsExtractAvroFilesForHail.wdl` and then `GvsCreateVDS.wdl` to generate a Hail
VDS. The data within the VDS is used to generate an ancestry file for creating
the VAT (Variant Annotations Table) and interval lists for the "small callsets"
described in `AOU_DELIVERABLES.md`.

### AoU artifact version numbers

AoU artifact names carry a three-level version, as in
`aou_srwgs_short_variants_v9_r2_p1.vds`: `v9` is the major version, which is
AoU's call; `r2` is the release, which advances when the participant set
changes; and `p1` is the patch. Within a release the patch counter is **one
sequence shared across every artifact type**, not a separate counter per
artifact. In v9 r2, p1 is the VDS, p2 the VAT, and p3 and p4 the participant
mapping tables (VS-2023).

So artifacts of one release routinely carry different patch numbers, and that
is not evidence that they are mismatched: the v9 r2 p4 mapping table was built
from the v9 r2 p1 VDS, and pairing the two is correct. Before reporting a
version mismatch between artifacts, check the release level first, then
confirm lineage from the ticket that produced the artifact, or from the inputs
recorded in the Cromwell metadata of the workflow that built it. A differing
patch number alone should not be flagged.

The same reasoning runs the other way: an unchanged release level means an
unchanged participant set, whatever the steps in between did. Rebuilding a VDS
within a release can remove samples and later add them back. In VS-2023,
`GvsRemoveSamplesFromVDS` took two superpartitions' samples out of the r2 p1
VDS, and `GvsMergeAndRescoreVDSes` merged them back in from a rebuilt VDS, so
the r2 p5 VDS holds the same samples as r2 p1. So do not infer a changed sample
set from one step's name. Check the release level, or the net effect of the
whole procedure.

### Set provenance-bearing inputs explicitly on AoU runs

For an AoU deliverable, set explicitly in the Terra configuration any input
whose default decides what the artifact contains, even when the default is the
value you want. The configuration and the Cromwell metadata then record what
was used. Left to a default, the answer depends on which WDL version happened
to run, and a later change to the default silently changes what a rerun
produces. For example, `GvsCreateVATfromVDS`'s `manual_clinvar_path_prefix`
decides which ClinVar build annotates the VAT (VS-2052).

`git_branch_or_tag` belongs in the same category, but it does not do what its
name suggests. It does not choose the code that runs. Terra runs whichever
Dockstore version is selected in the configuration. The input is passed to
`GetToolVersions`, which clones that branch and records its HEAD as the run's
`git_hash`. So set it to the release branch *and* select that branch's version
in Terra. Set it to one while running the other, and the metadata names a commit
that is not the code that ran. Selecting the version requires the workflow to be
registered for the branch in `.dockstore.yml`. Release branches are
usually registered only for the workflows they were cut to run, so check before
the run is due.

## Key Concepts

### Hard filtered versus soft filtered variants

During the GVS joint calling process variants are evaluated for quality at both
the site and allele level. By default GVS evaluates variant quality scores using
a machine learning model called VETS (Variant Extract-Train-Score). GVS formerly
used a machine learning model called VQSR (Variant Quality Score Recalibration)
for this purpose. While still supported in GVS, VQSR is rarely used in making
GVS callsets today. See
`scripts/variantstore/docs/release_notes/VETS_Release.pdf` for more information
on VETS and the transition away from VQSR.

GVS stores all variants and their associated quality scores in its BigQuery
schema, regardless of whether these variants pass or fail quality filters. GVS
artifacts (VCF, PGEN, VDS, etc), are classified as being either "hard filtered"
or "soft filtered" depending on how they treat variants with failing quality
scores. "Hard filtered" artifacts completely exclude variants with failing
quality scores, while "soft filtered" artifacts include all variants along with
their quality scores, leaving it to the user's discretion how to handle these
variants in downstream analysis.

### Split versus unsplit multi-allelics

A multi-allelic site is a genomic location where more than one alternate allele
is observed. For example, at a given position the reference allele might be "A",
and there could be two alternate alleles "C" and "G". In an unsplit
multi-allelic representation, this would be represented as a single conceptual
row with the alternate alleles listed together (e.g., A -> C,G). In a split
multi-allelic representation, this would be represented as two separate rows
(e.g., A -> C and A -> G).

GVS contains examples of both split and unsplit multi-allelic representations.
Knowing which representation is used where is critical for a correct
understanding of the data and for writing code that interacts with GVS. For
example, the `alt_allele` table uses a split multi-allelic representation to
support efficient querying and filtering, while the `vet_%` tables use an
unsplit multi-allelic representation like the input gVCFs from which they are
derived. While Hail VDSes in general can use either split or unsplit
multi-allelic representations, the VDSes created, read, and modified by GVS are
exclusively unsplit.

Some of the GVS code in this repo does interact with split multi-allelic non-VDS
Hail artifacts; see `AOU_MARKETING_STATISTICS.md` for an example that takes a
split Exome MatrixTable as input.

### Allele representations across GVS artifacts

The same variant is written differently in different GVS artifacts. The
differences are systematic rather than incidental, and comparing alleles across
artifacts without accounting for them is a recurring source of bugs.

- **`vet_%` and `alt_allele`** hold minimized (trimmed) alleles that are *not*
  left-aligned. An indel stays wherever the caller placed it.
- **The VDS** holds unsplit multi-allelic rows in a common per-site reference
  context. `alleles[0]` must be long enough to span the longest deletion at the
  site, and every ALT is expressed relative to it. A VDS allele string is
  therefore a property of the site's allele set, not of the variant: the same
  variant is written differently at a site with different neighbours.
- **The VAT, and therefore vids,** hold alleles that are minimized *and*
  left-aligned, via `bcftools norm -f` in `GvsCreateVATFromVDS.wdl:781`.

Six consequences worth knowing before writing anything that joins across these:

1. Minimize before comparing. `hl.min_rep`, or trimming by hand, reduces a VDS
   allele to the intrinsic form that `alt_allele` stores.
2. Compare the REF/ALT **pair**, never the ALT alone. One string can be the raw
   ALT of one variant and the minimized ALT of an unrelated one. At
   chr13:32368001 in Foxtrot, `CTT` is both: the raw ALT of a 24bp deletion
   against a 27bp REF, and the minimized ALT of a 2bp insertion.
3. Minimizing is not left-aligning. `hl.min_rep` trims shared prefixes and
   suffixes but will not walk an indel through a repeat, so it cannot unify a
   left-aligned vid with a non-left-aligned `alt_allele` row. That needs real
   normalization against the reference. `GvsCreateParticipantMappingFromVDS`
   does it by running `bcftools norm` over the VDS keys that are not
   left-aligned (the `NormalizeKeys` task).
4. Indel length is invariant under normalization, so it is a safe filter when
   hunting for equivalent representations; position and allele strings are not.
   The retired synonym search keyed on it as bcftools `ILEN` over a 200bp
   window rightward from the vid's position, left-aligned being the leftmost
   equivalent form.
5. An indel can also be stored without its anchor base: a deletion whose ALT
   is REF's *last* base, not its first. Minimizing leaves such a key alone,
   and its position is not the variant's, because `bcftools norm` re-anchors
   it to the left. The AnVIL 3K VDS has 279 of them, all deletions of more
   than 200 bases, which moved between 1 and 442 bases (VS-2054). `key_class`
   in `hail_create_participant_mapping_inputs.py` calls the class
   `unanchored`, and that script fails on it by design, so
   `GvsCreateParticipantMappingFromVDS` would fail on AnVIL 3K. It ran
   genome-wide on Foxtrot, which therefore has none. Anything that maps VDS
   keys to vids has to normalize this class along with the shiftable ones.
   Treating them as ordinary keys put 179 vids at the wrong locus in the
   VS-2054 prototype, and only a comparison against the VAT's AN showed it.

6. `vet.alt` keeps the spanning-deletion `*`. `VetFieldEnum.alt` drops only
   `<NON_REF>` (and `<*>`), and ingest skips a row only when `*` is its sole
   real ALT (the `SPAN_DEL` check in `CreateVariantIngestFiles.apply`), so `*` reaches `vet`
   beside a real ALT, as in `T,*`. Any per-ALT array stored next to
   `vet.alt`, such as `vrs_allele_ids`, must keep a slot for `*`, or every
   later entry shifts onto the wrong allele. BigQuery arrays cannot hold
   NULL, so the slot needs a placeholder (`VetCreator.NO_VRS_ALLELE_ID`,
   the empty string), and any check over the array must skip it. Ingest
   also writes the placeholder for every ALT on a contig with no refget
   accession (alt, decoy, HLA), so such a row is all placeholders. Note that
   `vet.alt` itself is a comma-separated STRING, not an array: only
   `vrs_allele_ids` is REPEATED. `alt_allele_positions.sql` reads
   `SPLIT(alt, ',')[OFFSET(allele_pos - 1)]`, so anything copied from such an
   array into `alt_allele` must use the same offset (VS-2058, VS-2061).

### A gap in `ref_ranges` is not a no-call

AoU datasets drop GQ0 reference blocks at ingest (`drop_state` ZERO), so it is
tempting to read "no reference block at this location" as "no-call". A sample
lacks a reference block at a location for three reasons, and only the first
fits that reading:

1. a GQ0 block was dropped there;
2. the sample has a `vet` row there, which is a call unless it has GQ 0 or
   fails the filter;
3. the sample's own upstream deletion spans the location. No reference block
   is written under the deletion, so the sample is a no-call there in the VDS
   and in the VCF extract.

AN in the VAT is `hl.agg.call_stats` over the densified VDS
(`hail_create_vat_inputs.py`), after sites are hard filtered and FT-failing
genotypes are set to no-call. Per sample at a site, the first match applies:

| Sample at the site                           | Contribution to AN                  |
|----------------------------------------------|-------------------------------------|
| Variant call with GQ 0 (`import_gvs.py:262`) | 0                                   |
| Variant call failing FT                      | 0                                   |
| Any other variant call                       | ploidy of the stored genotype       |
| No variant call, a reference block covers it | ploidy from the ploidy table (2, 1) |
| Neither                                      | 0                                   |

So SQL over `ref_ranges_%` alone cannot reproduce the VAT's AN, and SQL over
`ref_ranges_%` and `vet_%` would also need the per-genotype FT rule. The
tables and a given VDS can differ as well: a VDS with dropouts has no-calls
that the tables do not. Derive per-sample call status from the VDS the VAT was
built from (VS-2054).

A row in `alt_allele` at a locus does not mean the VAT's dense MatrixTable
has one there. `alt_allele` holds variants regardless of site filters, while
the VAT's Hail pass, and `GvsCreateNoCallSetsFromVDS` with it, drops rows
that have a site filter or more than 100 alleles before densifying. In
VS-2054, `alt_allele` had rows at the left-aligned locus of every Foxtrot vid
from several non-left-aligned keys, which was read as "the VDS has a row
there". A chr21 run found 8 of 36 such vids with no lookup location. All
eight loci were hard filtered: six `ExcessHet`, one `EXCESS_ALLELES` and one
`LowQual,NO_HQ_GENOTYPES`. So before inferring from the tables that a locus
has AN, check `filter_set_sites` for the filter set the VDS was built with.
The exact count is `no_lookup_location` in the workflow's override summary.

### Ploidy on chrX and chrY is per sample, and AnVIL 3K cannot test it

In the VDS, a reference block outside the autosomes and PARs takes its
ploidy from the sample's row in `sample_chromosome_ploidy`
(`update_reference_data_ploidy` in `import_gvs_ploidy.py`). That holds on
non-PAR chrY as on non-PAR chrX. A variant call keeps the ploidy of its
stored genotype. On Foxtrot every sample's chrY ploidy equals its chrX
ploidy: 329,079 samples at 2 and 206,583 at 1. So a haploid-X sample adds 1
to AN at a non-PAR chrY locus, and anything that counts each called sample
as 2 there overstates AN about twofold. The first `cohort_an` function did
this, and the run summary showed it: `all_default_ploidy` equaled `loci` on
every autosome and on chrX, but on only 176 of 2.9 million chrY loci
(VS-2054).

Hail's `in_x_nonpar()` and `in_y_nonpar()` treat positions below 10,001 as
non-PAR. PAR1 is 10,001 to 2,781,479 on both. PAR2 is 155,701,383 to
156,030,895 on chrX and 56,887,903 to 57,217,415 on chrY. SQL that
reimplements the test has to use the same bounds.

AnVIL 3K cannot test ploidy handling. Every one of its 3,202 samples has
ploidy 2 on chrX and on chrY in `sample_chromosome_ploidy`, so code that is
right and code that assumes diploid give the same output there. Run the
ploidy cross-tabulation on a dataset before proposing it as a test of a
ploidy change. Foxtrot is the only callset so far with haploid samples.

### Removing samples from a VDS does not shorten `alleles[0]`

`hl.vds.filter_samples(..., remove_dead_alleles=True)`, which
`filter_samples_and_remove_monomorphic_rows` in `hail_gvs_util.py` calls, drops
the ALTs that no remaining sample carries but keeps `alleles[0]` as it was. It
does not re-minimize it (Hail 0.2.134, `hail/vds/methods.py`, where the new
`alleles` are the kept indices of the old ones). So a sample removed from a VDS
still determines how long `alleles[0]` is at every site it touched. Only a
sample that never entered the VDS, such as a control, or a sample withdrawn
before its own extract, can leave a deletion in `filter_set_info` that is longer
than `alleles[0]`.

That is the VS-1945 mechanism. Before the fix (a101c896b), the `as_vets`
construction in `import_gvs.py` and `merge_and_rescore_vdses.py` turned such a
record into the key `record.alt`, the first base of `alleles[0]`. That collides
with the site's longest deletion, and `hl.dict` keeps whichever colliding entry
comes first, in no controlled order. So when estimating which sites such a bug
reaches, work out which samples were never in the VDS, not which were
withdrawn. Withdrawn samples removed after the merge cannot cause it. In the
Foxtrot prevalence scan for VS-1945, every exposed site came from
control-only deletions.

### The GVS reference is not the RefSeq sequence

GVS's hg38 FASTA is the GRCh38 analysis set, which replaces some sequence with
N: false duplications on chr21, among others. GA4GH sequence digests
(`SQ.*`), and so VRS IDs, name the RefSeq sequences (NC_000021.9 for GRCh38
chr21), as vrs-python and SeqRepo do. So a digest computed from our FASTA
matches RefSeq on chr20 but not on chr21: `SQ.UfFHm4y…` from our FASTA,
`SQ.5ZUqx…` from NCBI's sequence. The chr21 file is intact, and its MD5
matches the `.dict`.

So check an accession against NCBI's sequence, never against our FASTA.
Download it with
`efetch.fcgi?db=nuccore&id=<accession>&rettype=fasta`, uppercase it, and
base64url-encode the first 24 bytes of its SHA-512. Where the analysis set
masks sequence, VRS normalization reads N where the sequence the ID names has
real bases, so an ID there may differ from vrs-python's (VS-2058, VS-2059).

To compute IDs with vrs-python without SeqRepo, serve those NCBI sequences from
a small in-memory `_DataProxy`, as `VrsPythonConcordance/generate_expected.py`
does. Its `AlleleTranslator` needs `ga4gh.vrs[extras]`; the base package fails
on `import hgvs`.

# High-Level Architecture (WDLs, BigQuery, Terra)

## Java Artifacts

GVS is written in a mixture of Java, Python, WDL (Workflow Description
Language), and shell scripts. The Java code can be built from the repository
root using the `./gradlew clean shadowJar` command. This compilation requires
JDK 17 exactly. A newer JDK fails: Java 18 emits `[serial]` warnings that Java
17 does not, and the build compiles with `-Werror`, so `compileJava` stops with
"warnings found and -Werror specified" in files nobody touched. So check
`java -version` before reading a compile failure as your own. For local
compilation, if [SDKMAN!](https://sdkman.io/) is available, one of the Java 17
versions can be used (most GATK builds seem to use Temurin); point `JAVA_HOME`
at it and put its `bin` first on `PATH` for the Gradle command.

## Docker Versioning

The `GvsUtils.wdl` workflow's `GetToolVersions` task is used to retrieve the
version of various Docker images used by GVS. This task is usually run at the
start of a GVS workflow to ensure that the correct versions of tools are being
used.

## Reference Versioning

The `GvsUtils.wdl` workflow's `GetReference` task is used to retrieve the
canonical paths to references used by GVS. This task is usually run at the start
of a GVS workflow to ensure that the correct references are being used.

## Docker artifacts

GVS uses multiple Docker images to run its workflows. Some of these are specific
to GVS as documented below.

### GATK Docker Image

This builds a GATK Docker image based on the GVS branch of the GATK codebase.
Instructions for building this image can be found in the
`scripts/variantstore/docs/Build Docker from VM/building_gatk_docker_on_a_vm.md`
file. An x86 cloud-based VM is used to build this x86 Docker image, which is
then pushed to the Broad's GAR (Google Artifact Registry) repository.

### Variants Docker Image

This is a Google Cloud SDK Alpine-based Docker image to which many useful tools,
Python packages, and scripts have been added. This can be built on a developer's
local machine using the `scripts/variantstore/scripts/build_docker.sh` script.

The Python scripts under `scripts/variantstore/scripts/` are baked into this image at `/app/`, and
WDL tasks that set `docker: variants_docker` invoke them as `python3 /app/<script>.py`. **Editing or
adding such a script has no effect on a running workflow until the image is rebuilt and the new tag
is wired in** — a common trap (the WDL keeps using the old image). So whenever you change anything
baked into the image (a script, an added tool, or a Python package):

1. Run `scripts/variantstore/scripts/build_docker.sh`. It builds the alpine-based image, runs the
   unit tests, and pushes it to GAR with a tag of the form `<ISO-8601 date>-alpine-<12-char image
   id>`, e.g. `us-central1-docker.pkg.dev/broad-dsde-methods/gvs/variants:2026-06-30-alpine-766e78c05289`.
2. Update the `variants_docker` value in the `GetToolVersions` task of `GvsUtils.wdl` to that new
   tag. Workflows resolve the image through `GetToolVersions`, so this step is what makes the rebuilt
   image actually take effect.

Only what the Dockerfile copies counts as baked in: the top-level `*.py` and `*.sql` files in that
directory, plus the few files it names (`requirements*.txt`, a patch, the VAT schema JSON). WDLs and
`test/` are not copied. So a change
to only those needs no rebuild, and a rebuild after one produces the same image ID as the current tag,
differing only in the date. Leave `variants_docker` alone in that case: a new tag for an identical
image is a diff that changes nothing. Compare the 12-character ID in the new tag with the current one
before bumping.

To run these scripts' unit tests locally before building, use a virtualenv
built from `requirements.txt`, which holds everything the tests import and is
what CI installs. Then run the CI script from the scripts directory:

    cd scripts/variantstore/scripts
    python3 -m venv venv
    venv/bin/pip install -r requirements.txt
    source venv/bin/activate
    ./run_python_unit_tests.sh

The script needs Docker. It starts a BigQuery emulator for
`TestHeaderLoadIntegration`, which any run without one skips. It also runs each
test file in its own interpreter. A whole-directory `discover -s test` runs
every file in one process instead, and there four `test_verify_all_loaded`
tests fail on `assertLogs`, because an earlier file leaves logging in a state
that breaks them. Those failures say nothing about the change under test.

To iterate on one file, run it alone with unittest discovery:

    python3 -m unittest discover -s test -p test_run_in_hail_cluster.py

The dotted-module form, `python3 -m unittest test.test_run_in_hail_cluster`,
fails with `ModuleNotFoundError`, because `test/` is not a package and the
tests import their script as a top-level module.

### Nirvana Docker Image

This is an Illumina Nirvana-based Docker image build from
`scripts/variantstore/variant-annotations-table/build_docker.sh`. Since Nirvana
is no longer being updated this image hopefully will also not need to be updated
in the future.

## "location" versus "position"

GVS leverages BigQuery partitioning and clustering to optimize query performance
and cost. The core tables are either partitioned by sample ID or location,
depending on the access pattern for which they are optimized. GVS uses the term
"location" in a very specific way: the chromosome number is multiplied by
1,000,000,000,000 and then the position on the chromosome is added. For example,
chromosome 1 position 1000 becomes `1000000000000 + 1000 = 1000000001000`. GVS
locations use a chromosome number of 23 for the X chromosome and 24 for the Y
chromosome. This location encoding allows for efficient storage and querying in
BigQuery using a single partitionable value. GVS references to "position"
usually refer to position on a given chromosome and do not mean the same thing
as "location".

The canonical GVS location encoding and decoding logic lives in
`SchemaUtils.java`. Of particular interest are the following methods:

- `encodeLocation` encodes a chromosome and position into a single location
  value.
- `decodeContig`, `decodeChromosomeIndex` and `decodePosition` decode a location
  value to obtain contig, chromosome index or position respectively.

## Core BigQuery Tables

- **`sample_info`**: Holds sample name, control / non-control status, and a
  withdrawal date if applicable.
- **`sample_load_status`**: (deprecated, used for Storage Write API-based ingest
  only). This table tracks which data has been loaded for each sample. As
  described in the LoadStatusValue enum in LoadStatus.java, the values currently
  used include REFERENCES_LOADED, VARIANTS_LOADED, HEADERS_LOADED. For
  historical reasons some legacy values are also recognized.
- **`sample_chromosome_ploidy`**: This table contains a per-sample,
  per-chromosome of the ploidy observed in its input GVCF file.
- **`vet_%`**: Primary variant information (sample id, location, alleles,
  annotations). These tables are partitioned by sample id. Due to BigQuery's
  4000 partition limit there can be many `vet_%` tables in a GVS dataset, named
  `vet_001`, `vet_002`, etc. Schema information for vet tables can be found in
  the `GvsCreateTables.wdl` workflow in the variable `vet_schema_json`.
- **`ref_ranges_%`**: Reference genome locations, lengths, and qualities.
  Similar to vet, this table is partitioned by sample id and can hold at most
  4000 samples, so there will be multiple `ref_ranges_%` for larger datasets.

  Note that `ref_ranges_%` tables have two alternate schemas, compressed and
  uncompressed, to accommodate different data storage needs. Both schemas are
  described in the `GvsCreateTables.wdl` workflow. The canonical implementation
  of reference compression can be found in
  `SchemaUtils#encodeCompressedRefBlock`. Implementations of reference
  decompression can be found in `create_ranges_cohort_extract_data_table.py` and
  `GvsExtractAvroFilesForHail.wdl`, both relying on a BigQuery temporary
  function called `UnpackRefRangeInfo`.

- **`vcf_header_lines`**: Contains all unique VCF header seen while ingesting
  all samples.
- **`sample_vcf_header`**: Contains header information on a per-sample basis,
  referencing entries in the `vcf_header_lines` table.
- **`vcf_header_lines_scratch`**: Scratch table for temporary storage of VCF
  header lines during ingestion. This table is used to avoid duplicate entries
  in the `vcf_header_lines` table.
- **`alt_allele`**: This table contains allele information similar to that in
  the `vet_%` tables, but is partitioned by location to support creation of a
  filter model in joint calling. The `alt_allele` table also splits
  multi-allelic (aka "hetvar" or "1/2") genotypes into separate rows for each
  allele.
- **`filter_set_sites`**: Contains filtering information at a site level only,
  no alleles.
- **`filter_set_info`**: Contains filtering information at a position and allele
  level, including the VQSR model and other metadata.
- **`cost_observability`**: Operation cost tracking, written to by the various
  tools that comprise the GVS pipeline.

### Filter table gotchas

**`yng_status` is only ever `G` or `Y`.** `N` is recognized by the extract code
but is never written by the filter model; on Foxtrot the distribution across
`filter_set_info` was `G` 1,724,533,270 and `Y` 29,333,911. Any check keyed on
`yng_status = 'N'` is therefore vacuous, returning zero rows whether or not the
condition it tests for occurs. `Y` comes from `POSITIVE_TRAIN_SITE`
(`CreateFilteringFiles.java`), assigned by matching against left-aligned truth
resources, so input data that is not left aligned cannot be rescued by a `Y` and
is judged on calibration sensitivity alone.

**`filter_set_sites` records only sites that have filters, and does not cover
the filter model.** There is no PASS or null row; absence from the table means
the site was not filtered. On Foxtrot it held 71,032,776 rows across
`EXCESS_ALLELES`, `ExcessHet`, `LowQual`, `NO_HQ_GENOTYPES` and combinations.
Calibration sensitivity failures are *not* among them: VETS and VQSR site
failures are computed at extract time from `filter_set_info` scores, never
stored here. So this table records which sites carry site-level filter values.
Whether carrying one actually excludes the variant depends on the artifact: per
"Hard filtered versus soft filtered variants" above, the VAT is hard filtered and
drops them, while the VCF, VDS and PGEN artifacts are soft filtered and emit
every variant with its filter information attached.
`filter_set_info` answers a different question again: keyed by
`(location, ref, alt)`, it gives the calibration sensitivity score and
`yng_status` of an individual *allele*. Whether a *site* passes the filter model
is derived from its alleles by the max-over-class rule below and is not recorded
in either table.

**The filter model is applied per site and per genotype, with opposite senses.**
A site is judged by its *best* allele of a class, so a poor allele at a site
whose best allele passes is not excluded; a genotype is judged by its *worst*
non-ref allele, so a `1/2` call is filtered if either allele fails. Note that
which arithmetic expresses "best" depends on the model, and the two are
inverted. For VQSR, `vqslod` is higher-is-better, so `ExtractCohortEngine`
fails a site when `max(score) < threshold` and a genotype when
`min(score) < threshold`. For VETS — the default — `calibration_sensitivity` is
lower-is-better, so `ExtractCohortVETSEngine` overrides both and fails a site
when `min(score) > threshold` and a genotype when `max(score) > threshold`.

### `bq --apilog=false` writes a file named `false`

`--apilog` takes a file path, not a boolean, so `--apilog=false` writes the
API debug log to a file literally named `false` in the current directory.
The idiom appears throughout the WDLs, where it is harmless because the file
lands in the task's working directory and is discarded. Do not copy it into
commands run locally: there it leaves a log of several hundred KB in the
repo. Omit the flag instead.

### `CREATE OR REPLACE TABLE ... AS SELECT` drops `REQUIRED`

A table created from a query gets every column `NULLABLE`, whatever the
source declared, and loses its clustering unless the statement restates it.
So rewriting a table in place with `CREATE OR REPLACE TABLE t AS SELECT ...
FROM t`, for example to deduplicate it, silently changes its schema. A later
load or `INSERT` that relies on the original schema may then behave
differently. To rewrite rows and keep the schema, stage them in a temporary
table, then `TRUNCATE` and `INSERT`:

```sql
CREATE TEMP TABLE deduped AS SELECT DISTINCT * FROM `<project>.<dataset>.t`;
TRUNCATE TABLE `<project>.<dataset>.t`;
INSERT INTO `<project>.<dataset>.t` SELECT * FROM deduped;
```

Run all three as one multi-statement query, since the temporary table lasts
only for that script. In VS-2058 this is the documented recovery for duplicate
`vrs_allele` rows.

### Scanning every `vet_%` table, and what it costs

Three approaches fail or mislead before one works.

1. **A `vet_*` wildcard fails.** AoU datasets hold non-partitioned tables
   beside the `vet_NNN` tables, such as `vet_001_weight_10k`, and BigQuery
   rejects a wildcard that covers both: "Wildcard table over non partitioning
   tables and field based partitioning tables is not yet supported".
2. **A `UNION ALL` of every table runs out of memory.** On Foxtrot's 134
   tables it failed with "Resources exceeded ... table/storage metadata: 99%",
   before reading any data, from holding every table's partition metadata at
   once.
3. **A loop works.** Select the tables from `INFORMATION_SCHEMA.TABLES` with
   `REGEXP_CONTAINS(table_name, r'^vet_[0-9]{3}$')`, `FOR` over them, and run one
   `EXECUTE IMMEDIATE FORMAT(...)` per table that `INSERT`s into a temporary
   table. The rest of the script then works from that table.

The console's dry run cannot see inside `EXECUTE IMMEDIATE`, so it does not
estimate such a script. Scaling a one-table dry run is no better. In VS-1945, a
chr20 dry run on `vet_001` was 22 GB, which predicted about 3 TB over 134
tables. The real scan billed 8.03 TiB, about 66 GB per table. Nor does cost
track the location range. chr21, 63% of chr20's length, billed 84% as much
(6.74 TiB), so the location clustering prunes these tables much less finely
than the range would suggest. So budget a full-chromosome scan of Foxtrot
`vet` at about 7 to 8 TiB, and to confirm a run actually read and found what it
should, sum its child jobs afterwards:

```sql
SELECT parent_job_id, COUNTIF(statement_type = 'INSERT') AS n_inserts,
       SUM(total_bytes_billed) / POW(2, 40) AS tib_billed,
       SUM(dml_statistics.inserted_row_count) AS rows_inserted
FROM `region-us`.INFORMATION_SCHEMA.JOBS_BY_USER
WHERE creation_time > TIMESTAMP '<date>' AND parent_job_id IS NOT NULL
GROUP BY parent_job_id;
```

Sampling `vet` tables to save cost is unsound whenever the answer depends on
every sample at a site, such as the longest deletion that sets `alleles[0]`. A
skipped sample's alleles go missing and bias the result, and the bias cannot be
scaled out. Sample genome windows instead, which keep every sample.

## Key Workflows

### GvsJointVariantCalling.wdl

This is the top-level workflow for GVS Beta joint calling. It orchestrates the
joint calling process, including sample ingestion, variant calling, and
filtering. The workflow is designed to be run on the Terra platform and can be
customized for specific datasets. This workflow is _not_ used for AoU callsets,
which use a different set of workflows as described in `AOU_DELIVERABLES.md`.

### GvsBulkIngest.wdl

This workflow is used to ingest large sets of samples into GVS and is
extensively documented in `gvs-bulk-ingest-details.md`. This workflow is called
by `GvsJointVariantCalling.wdl` for Beta callsets and is called directly for AoU
callsets. One significant change for the Foxtrot callset is that this workflow
will now be directly supplied with a "FOFN" (File of File Names) TSV rather than
reading from Terra data tables. This change was motivated by hitting the scale
limits of Terra data tables and being unable to read AoU-sized sample sets, but
providing this workflow with a FOFN TSV directly is also much simpler than the
previous TSV to Terra data table to TSV approach.

### GvsPopulateAltAllele.wdl

This workflow populates the `alt_allele` table with allele information from the
`vet_%` tables. This table will enable the creation of a filter model in joint
calling in subsequent steps. The `alt_allele` table is partitioned by location
with split multi-allelics to support efficient querying and filtering.

### GvsCreateFilterSet.wdl

This workflow reads the `alt_allele` tables, scattering widely over locations to
generate a filter model and populate the `filter_set_sites` and
`filter_set_info` tables.

### GvsPrepareCallset.wdl

This workflow prepares a GVS callset for VCF or PGEN extraction. Sample,
reference, and variant data is copied to a set of "prepare tables" that are read
by GVS extract tools.

### GvsExtractCallset.wdl / GvsExtractCallsetPgenMerged.wdl

These workflows extract a GVS callset into VCF or PGEN files. They read the
prepare tables created by `GvsPrepareCallset.wdl` and generate the requested
output files. Output files are partitioned at a minimum by chromosome, but for
"wide" extracts (callsets with many large numbers of samples), there may be
hundreds of output files per chromosome.

## Nested inputs, and why a WDL 1.1 upgrade would change them

The GVS WDLs are `version 1.0`. Under 1.0, a call input that the caller leaves
unset becomes an input of the enclosing workflow, addressed by its
fully-qualified name. This is true whether the call is to a task or a
subworkflow. Terra lists these nested inputs in the workflow configuration, so
you can set them there with no plumbing. For example, `GvsQuickstartIntegration`
does not pass `use_manual_clinvar_update` to its `GvsQuickstartVATIntegration`
call, but in VS-2029 the flag could still be set from Terra when running the
top-level workflow. Terra only exposes one level of this, though: the inputs of
calls made directly by the workflow being run, not those of calls nested inside
a subworkflow. In VS-2029, setting `GvsCreateVATfromVDS`'s `use_reference_disk`
from `GvsQuickstartIntegration` (two levels down) required temporarily adding a
pass-through input to `GvsQuickstartVATIntegration`. So before adding
pass-through inputs, check whether the input belongs to a direct child call and
is therefore already exposed.

WDL 1.1 reverses the default. By default, only the top-level workflow's own
`input` section is settable. A workflow opts back in to nested inputs with
`allowNestedInputs: true` in its `meta` section. WDL 1.2 moves that key to the
workflow `hints` section, and restricts it to inputs that are optional or have
a default. The only WDL in this repo that sets it today is
`scripts/mitochondria_m2_wdl/MitochondriaPipeline.wdl`, which is not a GVS
workflow.

An upgrade to 1.1 therefore has to either add `allowNestedInputs` to every
workflow whose nested inputs are set in Terra, or plumb each of those inputs
through explicitly. Otherwise, any existing Terra method configuration that sets
a nested input should be rejected for supplying an unexpected input. This has
not been tried here. The quickstart integration workflows and the AoU workflows'
method configurations are the places to audit.

## Integration runs and VAT comparisons: load the `gvs-integration-runs` skill

Load the `gvs-integration-runs` skill before rerunning or verifying a
quickstart integration test, comparing VATs or two runs' VCF outputs, or citing
a run in a document. It covers:

- `CreateDatasetForTest` failing with "already exists", which means a same-day
  rerun of the same commit rather than a fault in the change, and the 5-minute
  GitHub cache on WDL changes;
- call-cache hits that make a run look fresh when it is not;
- the VAT's gnomAD version depending on `use_reference_disk`, which is not
  Terra's "Use reference disks" option;
- comparing VATs after their datasets expire, using the TSV;
- VCF shards from identical runs whose compressed bytes differ, so compare them
  decompressed;
- citing a run by something that outlives its 14-day datasets.

## Variant Annotation Table (VAT)

### Overview

The Variant Annotation Table (VAT) is an artifact that is currently only
delivered as part of AoU callsets. See the documentation in
`scripts/variantstore/variant-annotations-table/README.md` for more information
on the VAT. The core workflow for generating the VAT is
`GvsCreateVATFromVDS.wdl`, which is run after the AoU callset has been created.

### VIDs

VIDs, or “Variant IDs” are the primary key of the VAT table. Here are three
example VIDs:

1. 1-668638-G-GA
2. 16-88461103-AGGCCCTGGTGAGGACCCAGGGATGGGGCGGGAGACCTGGTGAGGACCGAGG-A
3. Y-56694638-G-A

A VID consists of four components separated by dashes. From left to right these
are chromosome, position, reference allele, and variant allele.

In the first example above, the variant described by the VID is on chromosome 1
(chr1 in hg38 terms), position 668638, with a reference allele of G and a
variant allele of GA. Because the variant allele is longer than the reference
allele, this variant represents an insertion.

In the second example the variant is on chromosome 16 (chr16) at position
88461103 with a reference allele of
AGGCCCTGGTGAGGACCCAGGGATGGGGCGGGAGACCTGGTGAGGACCGAGG and a variant allele of A.
Because the variant allele is shorter than the reference allele, this represents
a deletion.

In the third example, the variant is on chromosome Y (chrY) at position 56694638
with a reference allele of G and a variant allele of A. This VID represents a
SNP (single nucleotide polymorphism).

### VID to Participant ID Mapping Table.

See the documentation in `AOU_DELIVERABLES.md` for information on how to
generate the VID to Participant ID Mapping Table.

### The VAT's AC and AN count only FT-passing genotypes

`hail_create_vat_inputs.py` sets every genotype whose FT fails to no-call before
it computes `gvs_all_ac`, `gvs_all_an` and the subpopulation counts
(`failing_gts_to_no_call`). Anything computed from the same VDS without that
step counts every genotype, so its AC and AN can be higher: Hail's `variant_qc`
on a densified VDS, for example, or warp's AoU phasing filter. Treat the VAT's
counts as lower bounds when comparing against such numbers. In particular, a
VAT AC of 1 does not prove a singleton, because a second carrier may have failed
FT.

The gap is bounded, though. Only samples with a variant call at a site can fail
FT there; hom-ref entries come from reference blocks, which carry no FT. So AN
differs from the raw count by at most the site's carriers. For a rare variant
that is negligible against an AN of a million or so, and a call rate computed
from the VAT's AN is then effectively exact.

### A Jasix JSON error in `AnnotateVCF` is a quoted ClinVar trait name

Nirvana writes ClinVar phenotype strings into its JSON without escaping
double quotes. A trait name that contains them, such as `"See Cases"` on
VCV001344805 at chr2:20447683, comes out as `""See Cases""`. Nirvana itself
finishes, and so does Jasix `--section genes`. Jasix `--section positions`
then fails:

    ERROR: After parsing a value an unexpected character was encountered: S.
    Path 'variants[0].clinvar[0].phenotypes[0]', line 1, position 601.

The character it names is the first letter of the trait. The failure is
deterministic, so only the shards holding such a position fail, identically
on every attempt, and `maxRetries` does not help. It does not depend on
`use_manual_clinvar_update`: the same position failed in June 2025 with the
bundled ClinVar and in VS-2054 with the 2025-07 build.

The workaround is the `sites_to_exclude` input (VS-1676), a file with one
bcftools-style region per line. It drops every allele at each listed
position before annotation, so the VAT has no row there. AnVIL 3K needs
`chr2:20447683` excluded on every VAT run. The underlying bug is unfixed, so
a callset with a variant at any other ClinVar position with a quoted trait
name fails the same way.

To find the position, download the failed shard's partial positions JSON and
take its last `"position"`. The culprit is the next row of the shard's input
VCF. Before treating the failure as new, grep the WDL for that position:
the `sites_to_exclude` help text names the one already known.

### A VAT run's AC and AN outlive an `AnnotateVCF` failure

`StripCustomAnnotationsFromSitesOnlyVCF` runs before `AnnotateVCF` and
writes one `*.custom_annotations.tsv` per shard, after normalization and
deduplication. Its `AC`, `AN` and `AF` columns are what the VAT would report
as `gvs_all_ac`, `gvs_all_an` and `gvs_all_af`, followed by the same for each
subpopulation. So a run that fails in annotation still supports any
comparison that needs only those values, with no rerun. In VS-2054, 523
shards gave 125 million vids this way.

One `bq load` takes all the shards, with a wildcard over
`call-StripCustomAnnotationsFromSitesOnlyVCF/shard-*/*.custom_annotations.tsv`,
`--skip_leading_rows=7` for the header block and `--quote=''`. Load the
subpopulation columns as STRING and `SAFE_CAST` them: a subpopulation's AF
is `.` where its AN is 0, which fails a typed load with "Unable to parse".
The files can also hold a few exact duplicate rows (20 in VS-2054), so use
`SELECT DISTINCT` before joining on the vid.

### A vid from several VDS rows reports one row's AC and AN

`vet_%` alleles are not left-aligned, so the same indel can sit at different
positions in different samples and occupy several VDS rows. `bcftools norm`
brings those rows to one vid. `RemoveDuplicatesFromSitesOnlyVCF` in
`GvsCreateVATfromVDS.wdl` then keeps the row with the highest AC and drops the
others, so that the vid is reported at all. For such a vid, `gvs_all_ac`,
`gvs_all_an` and `gvs_all_af` describe one representation, not the variant.
The participant mapping takes carriers from every row, so its carrier count
can exceed what the VAT's AC implies. Do not treat the VAT's value as ground
truth when validating anything computed across all of a vid's rows; restrict
such comparisons to vids that come from a single VDS row.

A VDS key can also have no carriers at all, when every genotype carrying it
has GQ 0 or fails FT. On the AnVIL 3K VDS that was 38 of the 113 vids that
non-left-aligned keys normalize to (VS-2054). An inner join from keys to
carriers drops such a key, and with it a vid whose only keys have none. So
when building anything per key or per vid, start from the keys and LEFT JOIN
the carriers. The participant mapping's `_realigned_inputs` table lists only
keys with carriers, so it undercounts keys for the same reason.

Only the VAT's Hail pass densifies the VDS (`hl.vds.to_dense_mt` in
`hail_create_vat_inputs.py`). The participant mapping pass reads variant data
only, so anything that needs reference calls has to go in the VAT's pass or
densify again.

# Data Handling

## Redact participant IDs from anything committed to this repo

The GATK repository is public, and AoU is highly sensitive about participant
data appearing in public places. Any AoU participant ID must be redacted before
a file containing it is committed, replaced with a placeholder such as
`<PERSON_A>`. This applies everywhere, not just to data files: SQL scripts with
real IDs in an `IN` list, Python fixtures, pasted query output in a Markdown
write-up, an example invocation in a docstring, and a commit message all count.

Attach the unredacted data to the JIRA ticket for the work instead, and refer to
it from the repo by ticket number.

Redact before committing rather than afterwards. A commit is not undone by a
later one — the ID stays reachable in the history, so a slip has to be fixed by
rewriting history, which is disruptive and easy to do incompletely. Prefer
placeholders in the working file from the outset, so there is no version of it
that can be committed by accident.

Note that a redacted file and its working counterpart tend to drift apart. Where
both are needed, keep the redacted one as the file that is edited, and treat any
real-ID version as a throwaway.

# WDL Conventions

## Forwarding an optional input must preserve its undefinedness

When a wrapper workflow forwards an optional input to a sub-workflow, write the
fallback so that "nobody set this" survives the hop:

    Int? effective_width = if defined(specific_width) then specific_width
                           else general_width

Do not reach for `select_first([specific_width, general_width, <sentinel>])`. A
sentinel tail turns an undefined input into a concrete value, and callees in
this repo branch on `defined()` to mean something. `GvsImportGenomes` chooses
its own scatter width when `load_data_scatter_width` is not supplied
(`GvsImportGenomes.wdl:144-167`), so a `-1` tail would have silently taken
automatic selection away from every caller that sets neither input — while
type-checking, validating and reading perfectly well.

Two cheap checks. `womtool inputs <wrapper>.wdl` must still report the
forwarded input as `Int? (optional)` rather than `Int`. And the result is
observable at runtime: with the widths left unset, both `GvsImportGenomes`
passes scatter `GenerateParquetFilesFromInputGVCFs` to the sample count,
because automatic selection clamps to `num_samples`.

Note that a small cohort hides an explicitly set width — on three samples every
width of 3 or more yields the same three shards — so to demonstrate that an
explicit value is honoured rather than ignored, set it *below* the sample
count.
## Heredocs in command blocks

Cromwell dedents a `command <<< >>>` block by the leading whitespace common to every
non-blank line in it. So a single line at column zero -- a wrapped string, a
pasted comment -- drops that common prefix to nothing, nothing is stripped, and
the indentation the block was written with reaches bash intact.

Two things have to survive that dedent:

1. the terminator must land at column zero, or bash reads to end of file. This
   holds for every heredoc, whatever it feeds;
2. where the heredoc feeds an interpreter that rejects leading whitespace on its
   input -- in this repo that means inline Python -- the body must land at
   column zero too, or that interpreter is handed input indented by whatever the
   dedent failed to strip. A heredoc feeding `cat`, SQL, R or `yq` gets its body
   as data and does not care what column it arrives at, so only the first rule
   applies to those.

The first case fails loudly at task execution: `unexpected end of file`
reported at the generated script's last line, nowhere near the cause, and only
once the task runs in the cloud. `womtool validate` passes throughout, because a
command block is just a string to it.

The second case is quieter, and it is what the obvious repair for the first produces
-- outdent the terminator so bash is satisfied, leave the body alone. `bash -n`
then passes, since the terminator really is where bash wants it, so the script
runs and the inline Python fails on its own input instead: `IndentationError:
unexpected indent` at `"<stdin>", line 1`. The interpreter is reading the
heredoc on stdin and counts from the first line of it, so that report names
neither the WDL, nor the task, nor the real line.

Two conventions reach column zero and both are fine: indent the terminator with
the rest of the block and let the dedent strip it, or write it at column zero and
accept that the block is then never dedented at all. What fails is mixing them.
The choice is not free for a whitespace-sensitive body, though, because that body
has to agree with its own terminator -- which is why the second convention forces
inline Python against the left margin wherever this repo uses it.

Check before handing over a WDL:

```shell
scripts/variantstore/scripts/check-wdl-heredocs              # the variantstore tree
scripts/variantstore/scripts/check-wdl-heredocs FILE...      # just these
scripts/variantstore/scripts/check-wdl-heredocs --strict     # fail on FRAGILE too
```

The script does two things, and the second is not implied by its name. It flags
heredocs that will not survive the dedent, and it compiles the body of any
heredoc feeding a Python interpreter. Nothing else in the toolchain parses that
code: CI runs the Python unit tests and no linter, and a linter would not reach
this body in any case, since it is a string inside a `.wdl`. `womtool validate`
treats the command block as exactly that. So a missing colon in an embedded
script is otherwise found by running it on a cluster. WDL interpolations are stubbed out before
compiling, which makes the check structural -- it will not catch a `~{...}` that
interpolates to something Python cannot parse. It exits non-zero on a broken
block. `test/test_check_wdl_heredocs.py` runs it over every WDL under
`scripts/variantstore` as part of the Python unit tests, so CI enforces this.

"FRAGILE" means only that a block is never dedented, so it works today but breaks
the moment a heredoc whose terminator is indented with the block is added next to
it. Two blocks in the tree are in that state deliberately and need no action.

A clean report does not cover interpolated values. Cromwell dedents after
interpolating, and the script reads the source, where `~{message}` sits on one
indented line. If the value spans several lines, the lines after the first land
at column zero, the block is never dedented, and an indented heredoc terminator
is never recognized -- a failure the checker cannot see, because whether a value
spans lines is a runtime fact. So never interpolate free text (an error message,
a user-supplied string) into a command block, in a heredoc or otherwise. Write it
to a file with `write_lines` and use the path: `cat ~{write_lines([message])}`.

Like `reflow-md` and `check-us-spelling`, this script is deliberately
extensionless so that the Dockerfile's `COPY *.py /app/` leaves it out of the
Variants image and out of the rebuild-and-bump obligation. Do not rename it to
`check_wdl_heredocs.py`.

## `bq query` traps that pass every local check

Two failures in the `bq` CLI are invisible to `womtool validate` and
`check-wdl-heredocs`, because to both the query is only a string. Each surfaces
only when the task runs, and neither error message names its cause.

1. **A query string that begins with `-` is parsed as a flag.** That includes a
   leading `--` SQL comment. absl then tries to suggest a flag name close to the
   whole query, and its recursive edit-distance function exhausts the stack: a
   `RecursionError` traceback from `_damerau_levenshtein`, with no mention of
   the query. Start every query with a statement and put comments after it, or
   pass the query on stdin rather than as an argument.
2. **BigQuery will not create a view in a script that declares a temporary
   function**, whether or not the view uses it: `Creating views with temporary
   user-defined functions is not supported`. Because the failure comes at the
   `CREATE VIEW`, every table the script built before it already exists. A
   script using `CREATE TABLE` rather than `CREATE OR REPLACE` then fails on
   rerun until they are dropped. Create the view in a separate `bq query` call.

## `ARRAY_LENGTH` bills the whole array

BigQuery bills an array column in full for any expression that touches it,
`ARRAY_LENGTH` included. So counting carriers in the participant mapping's
`_base` table (`het_ids`, `hom_ids`, `hemi_ids`) reads nearly all of that
table's bytes, however few rows the rest of the query keeps. In VS-2054 a
query that looked like a scan of two vid columns was estimated at 18.75 TB
on Foxtrot for this reason.

A filter only reduces the bill if it lets BigQuery skip blocks. `_base` is
clustered by `vid`, so that means a filter on `vid` itself against
constants:

- `WHERE vid IN (SELECT ...)`, `IN UNNEST(ARRAY(SELECT ...))`, a range
  between two scalar subqueries and a join on `vid` are not pruned. Collect
  the vids first and pass them as a script variable:
  `SET vids = (SELECT ARRAY_AGG(vid) FROM ...)`, then
  `WHERE vid IN UNNEST(vids)`.
- `IN UNNEST(<variable>)` prunes only for a short list. On a table
  clustered by an INT64 `location`, 2,000 values pruned and 5,000 did not.
  A range taken from the ends of a sorted array still prunes at 60,000
  values: `location BETWEEN locs[OFFSET(0)] AND
  locs[ORDINAL(ARRAY_LENGTH(locs))]`. The same range written over
  `UNNEST(locs)` in scalar subqueries does not.
- A script variable holds at most 1,048,576 bytes: 65,536 INT64 values, and
  fewer than 20,000 vids. Past that the script fails with `Script variable
  X exceeded the size limit`, so split the work by region.
- A filter on an expression over the column, such as
  `SPLIT(vid, '-')[OFFSET(0)] = '21'`, prunes nothing. The chr21 run of the
  VS-2054 query scanned the VAT's whole `vid` column.

Pruning is by block, not by row. Ten locations scattered through a 56
million row table billed 6% of it, 100 billed 56%, and 1,000 billed all of
it, while 1,000 locations within a 56,000 row span billed under 1%. So
batch lookups by region.

So do the cheap narrowing first, on columns that are small, and go to the
array columns only for the rows that survive. Rewritten that way, the
VS-2054 query billed 283 GB genome-wide. The same pattern probed
`alt_allele`, which is clustered by `location`, at 1,053 locations for about
57 GB.

A dry run cannot see clustering pruning: for a clustered table, and for a
script over one, the console's estimate is an upper bound. When suggesting
such a query, have the user run it with `bq query
--maximum_bytes_billed=<bytes>`, so a query that fails to prune stops
without charge. On a script the flag is a budget for the whole script:
each statement gets what the earlier ones left. Do not rely on the
console's settings for this. In VS-2054 neither the per-query "Maximum
bytes billed" nor the user setting "Limit the number of query bytes
processed" reached the job: one run billed 407.57 GB under a 50 GiB cap,
and another 1.45 GB under a 100 MB cap. `bq show -j --format=json <job>`
shows `maximumBytesBilled` in the configuration of a job that had a cap.
Then ask for the bytes billed afterward, since that is the only evidence
the pruning worked.

## A table function cannot prune on a join, so pass it the locations

A table function that joins its argument to a clustered table reads the
whole table on every call, because a join on the clustering column does
not prune. The first `<prefix>_cohort_an` of
`GvsCreateNoCallSetsFromVDS.wdl` did this. A check of 77,021 chrX loci
billed 407.57 GB, the whole chr21 and chrX table, after a prediction of
2 to 3 GB (VS-2054).

The filter has to be on the clustering column against an argument, and the
caller has to pass that argument as a literal or a script variable. A
subquery in its place, including an inline call to a helper function,
reads everything. So the function takes a `lookup_locations` array, and
`<prefix>_lookup_locations(vids)` computes it for the caller to put in a
variable first. Inside the function the filter is the range from the
array's ends, plus `IN UNNEST` when the array has at most 2,000 entries.
With that, the same check billed 1.45 GB.

Before sending such a query to a dataset you cannot reach, such as an AoU
one, measure it on a synthetic copy:

1. Build the copy with the real clustering, and wide enough that pruning
   shows: BigQuery prunes by block, so a table of one block always reads
   in full.
2. Read the job's `totalBytesBilled`, not a dry run's estimate.
3. Measure with a query that reads the wide columns. `SELECT COUNT(*)`
   over the function touches no array or bitmap column, so it bills
   little whether or not the scan was pruned. Use `SUM(an)`, or write the
   result to a table.

Two things make the function slow, not costly, for a large cohort.
`sample_name IN UNNEST(<array>)` scans the array once per row, so join to
`(SELECT DISTINCT name FROM UNNEST(sample_names) AS name)` instead. And a
cross join of large BYTES values followed by a `GROUP BY` took minutes at
535,000 samples, where one row holding an array of structs, read in a
correlated subquery, took seconds.

## Passing a large array to a BigQuery script: three limits

A caller that hands a cohort of several hundred thousand IDs to a query meets
three limits, and each rules out one way of passing it (VS-2054):

1. **A script variable holds at most 1,048,576 bytes, and a procedure argument
   is a script variable.** A procedure taking `sample_names ARRAY<STRING>`
   passed with 10,000 seven-character names and failed with 20,000: `Script
   variable sample_names exceeded the size limit of 1048576 bytes`. A subquery
   or a variable as the `CALL` argument fails the same way, with `Script
   expression exceeded evaluation limit`. So a procedure cannot take a large
   cohort as an array. It can take the text of a query that returns the cohort
   and run it with `EXECUTE IMMEDIATE`.
2. **Query parameters are not subject to that limit, but the request is.** An
   `ARRAY<INT64>` parameter of 267,831 IDs worked. One of 535,662 made a request
   of about 11.8 MB, and the connection was dropped while it was being sent,
   with a broken pipe and no error message. That is consistent with BigQuery's
   10 MB request limit, which was not confirmed. Each array element costs
   about 20 bytes of JSON.
3. **One STRING parameter holding the IDs joined with commas is the form that
   scales.** 600,000 seven-digit IDs made a 4.8 MB request, and
   `UNNEST(SPLIT(@ids_csv))` in the query turns it back into rows. An empty
   string or a value that is not an integer then fails at the cast, with `Bad
   int64 value`.

A named query parameter prunes a clustered table as a script variable does,
both directly (`WHERE vid IN UNNEST(@vids)`) and inside `EXECUTE IMMEDIATE ...
USING`. On synthetic tables, 50 neighboring vids billed 1.04 GB where 50
scattered over four contigs billed 5.48 GB. So a client can send one
parameterized script and needs no wrapper procedure:
`scripts/variantstore/docs/aou/COHORT_AN.md` has the worked example. A `CALL`
through the REST API returns the rows of the procedure's last `SELECT`.

## A `bq load` wildcard over Spark output also reads `_temporary/`

A `*` in a BigQuery source URI matches across `/`, so `gs://.../out.parquet/*.parquet`
matches every Parquet file anywhere under the directory, not just its top level.
For Spark output that includes `_temporary/`. Spark normally deletes that
directory when the job commits, but an executor lost to preemption can leave
partial files there afterward, even when the write itself succeeded. The load
then fails with `Input file is not in Parquet format`, naming a file under
`_temporary/0/_temporary/attempt_.../`. That file is from an attempt that never
committed, so the committed output is not at fault. In VS-2041 this broke the
chrY load after a run that had otherwise succeeded, though the same glob had
loaded chr21 without trouble.

So never glob a Spark output directory from its root. Name the directories that
hold committed output, such as each `partitionBy` directory, as a
comma-separated list of URIs, and leave out any that do not exist, since a URI
matching nothing fails the load. `LoadMappingInputs` in
`GvsCreateParticipantMappingFromVDS.wdl` does this. Local readers are exposed in
the same way: DuckDB pointed at `out.parquet/**/*.parquet` reads the partial file
too.

Output that is not partitioned has its part files directly in the directory,
so there are no subdirectories to name. List the files with gcloud instead,
whose `*` does not cross `/`:

    gcloud storage objects list "<dir>/part-*.parquet" --format='value(name)'

This skips `_temporary/`, and it exits 0 with empty output when nothing
matches, so an empty result can be told from an error. The names come back
without `gs://<bucket>/`, so prepend it. Do not use `value(storage_url)`,
which appends `#<generation>`. A wide table has too many parts to pass one
URI each, so collapse them to one wildcard per part-number prefix
(`part-00*.parquet`, `part-01*.parquet`, and so on). `LoadNoCallSets` in
`GvsCreateNoCallSetsFromVDS.wdl` does this.

## Hail and Dataproc: load the `gvs-hail-dataproc` skill

Load the `gvs-hail-dataproc` skill before writing or changing a Hail script or
the WDL that runs it, a Dataproc machine type or SSD count, or the Hail
version, and before comparing cluster runs. It covers:

- a small export from a wide table that spends hours merging on the master,
  and how to tell driver-bound from worker-bound phases and count Spot
  preemptions;
- why Hail is pinned at 0.2.134, and why `0.2.N` numbers do not signal
  breaking changes;
- machine types and local SSD counts that pass `womtool validate` and fail
  only at cluster creation, and newer families as Spot secondaries;
- comparing cluster configurations over repeated runs, and pricing Spot local
  SSD;
- a GVS module imported by a Hail script but missing from
  `--secondary-script-path-list`, which fails on the cluster with
  `ModuleNotFoundError` after every local check passes. Moving code into a
  shared module is the usual way this happens;
- running a one-off Hail script through `GvsRunHailScript.wdl`, with no new
  WDL and no image rebuild;
- a dense MatrixTable's missing entries, which entry aggregations skip, so a
  no-call count comes out far too low while AN still ties out;
- a row filter after `hl.vds.to_dense_mt`, which does not limit what Hail
  reads, so a pass that looks cheap with `contigs` set densifies the whole
  VDS without it;
- a cluster stuck in `CREATING` with every VM running, which is a datanode
  that started before the master and needs an abort, a manual delete and a
  relaunch;
- diskless C4D secondaries, worker-hours that the autoscaler log overstates
  under a quota, and `dataproc-cluster-report`, which gathers a cluster's
  figures after it is gone;
- testing a Hail aggregation locally on a synthetic MatrixTable, and the
  implicit `hl.init` that makes an explicit one fail.

## Interpolated multi-line text defeats both heredoc conventions

The dedent described above is computed on the command *after* interpolation. A
`~{...}` whose value spans several lines puts its continuation lines at column
zero, so nothing is stripped. A terminator indented with the block then stays
indented, even though the block was written to the first convention. The result
is the loud failure above, `unexpected end of file`, which here also means the
task never prints what it was meant to print. `check-wdl-heredocs` cannot see
this. It stubs interpolations out with a single-line literal, so it passes such a
block, and it did pass `TerminateWorkflow` while every multi-line abort message
was being lost this way.

So do not pass interpolated text through a heredoc at all. To get a WDL string
into a file or onto stderr, let Cromwell write it:

    cat ~{write_lines([message])} >&2

bash never parses that file. A heredoc would also need its delimiter quoted
(`<<'FIN'`), or bash runs backticks and `$` in the text as substitutions, and GVS
messages routinely backtick hyphenated table names.

When a task fails with an empty `stderr` in the execution bucket, the shell's own
errors, including `unexpected end of file`, are in the task's GCP Batch log:

    gcloud logging read 'logName="projects/<terra-project>/logs/batch_task_logs"
      AND resource.labels.job_id:"job-<first 8 of the sub-workflow id>"' \
      --project <terra-project> --freshness=2d --format='value(textPayload)'

The Terra project and full job id are in the call's `jobId` in the workflow
metadata.

## Transient infrastructure failures: use `maxRetries`, not `preemptible`

`preemptible` only covers VM preemption. A task that exits non-zero for any
other reason, such as a GCS `503 Service Unavailable` surfacing from a GATK tool
after the client library has used up its own retries, fails on the first attempt
unless its `runtime` block sets `maxRetries`. The repo's convention is
`maxRetries: 3` (see `GvsExtractCallset.wdl` and `GvsUtils.wdl`).

`maxRetries` is not specific to 503s: Cromwell reruns the task on any non-zero
exit, so a genuine failure is also attempted four times before it fails. Retries
run on fresh VMs, so each one costs the full task.

A task that deletes GCS objects should judge success by what remains, not by
`gcloud storage rm`'s exit status, which can be non-zero after a successful
delete or on a retry (VS-2053). List what remains with `gcloud storage objects
list --format='value(name)'`: it exits 0 with empty output when nothing matches,
while `gcloud storage ls` exits 1, the same as for a real error.

## Out of memory in a scattered task: raise the literal, keep the call cache

Terra's "Retry with more memory" submission option did not retry a task that
the kernel killed for running out of memory. In `GvsOppositeHaplotypePLP`, one
`ScanShard` shard of several hundred ran a Python step past its 16 GiB. The
failure message said stderr "contained one of the `memory-retry-error-keys`",
which reads as though a retry is coming, but the run showed a single attempt
and stopped. Terra documents the option as covering Java tools that exit with
`java.lang.OutOfMemoryError`, so do not count on it for Python, bcftools or
other native tools.

What worked was editing the `memory:` literal in the task's `runtime` block
(16 to 32 GiB) and resubmitting with call caching on. Cromwell leaves memory out
of the call-cache hash, so every shard that had already succeeded was a cache
hit and only the failed one ran again. Set the literal back afterwards.

That is a reason to keep a widely scattered task's memory a literal rather than
a task input. An input's value is part of the cache hash, so changing it to get
one shard through reruns every shard.

## The `Reference` struct holds Strings, so pass its paths as `File` inputs

Every field of `Reference` (`structs/Reference.wdl`, filled in by
`GetReference` in `GvsUtils.wdl`) is a `String`. A task that takes the struct
and interpolates `~{reference.reference_fasta}` into a command therefore gets a
`gs://` path, and Cromwell localizes nothing. GATK may cope, but htslib tools
read the path remotely, one HTTP range request per fetch, and a single transient
error fails the task. `bcftools norm -f` fetches reference sequence for every
record it realigns, so on a large region that is thousands of requests. In
`GvsOppositeHaplotypePLP` it failed four attempts in a row with `Libcurl
reported error 92 (Stream error in the HTTP/2 framing layer)` and
`faidx_fetch_seq failed`, at 3 GiB of memory and 0% disk, while a one-gene test
had passed because it fetched almost nothing.

So declare the task input as `File reference_fasta` plus `File
reference_fasta_index`, and pass `GetReference.reference.reference_fasta` from
the workflow. Cromwell then localizes both into the same directory, where htslib
looks for the index. Each task in a scatter downloads the 3.2 GB FASTA, so
recommend Terra's "Use reference disks" option when submitting such a workflow.

## A failed pipe stage is reported by the stage before it

In a pipeline such as `bcftools view | bcftools annotate | bcftools norm`, when
a later stage dies, the stage writing into it fails on the broken pipe and is
the one that complains: `[main_vcfview] Error: cannot write to (null)` means
that `view` could not write to stdout, not that `view` went wrong. The real
error is in the stderr of whichever stage died, and if that stage was killed for
running out of memory it printed nothing at all.

So do not redirect a stage's stderr to a file that is printed only after the
pipeline succeeds. Under `errexit` the script stops first and the message is
lost. Where the log is needed as a file, print it on failure as well:

    view ... | norm ... 2> norm.log \
        || { rc=$?; cat norm.log >&2; df -h . >&2; exit ${rc}; }

Printing disk usage and the container's peak memory
(`/sys/fs/cgroup/memory.peak` under cgroup v2) in the same handler tells a full
disk and an out-of-memory kill apart from a real tool error.

## A task that leaves no `stderr` may have failed to localize an input

When a task fails on every attempt with no `stderr` or `stdout` in its
execution directory, and its GCP Batch job exits with code 1 about 35 seconds
after starting with nothing in `batch_task_logs`, the command never ran.
Cromwell's localization step failed, most often because an input file does not
exist. `maxRetries` repeats the same failure on each attempt. The task's
`gcs_localization.sh`, which is in the execution directory, lists every file it
downloads; check each with `gcloud storage ls -l`, starting with
`gatk_override`, the input most often set by hand. In VS-2058 the jar had been
copied with `gsutil cp <jar> gvs-internal-scratch/...`, without `gs://`.
`gsutil` treated that as a local path, wrote a 408 MB file into the working
tree, and reported success.

# Documentation Conventions

## Markdown tables must be rectangular

IntelliJ wants Markdown tables to be rectangular (cell padded to its column's
widest content). A table left ragged therefore reappears as a spurious
whitespace-only diff the next time anyone opens the file in IntelliJ, and the IDE
flags it. A single cell one character wider than its column is enough to cause
this, which is nearly invisible in review — and editing one cell of an
already-aligned table is the usual way it happens.

After adding or editing a table, run:

```shell
python3 scripts/variantstore/utils/format_markdown_tables.py <file.md>
```

Add `--check` to report without rewriting (exit status 1 if anything would
change), and pass a directory to search it recursively. The script is idempotent
and never touches content inside fenced code blocks.

"Editing a table" includes edits that were not aimed at the table. A
find-and-replace that changes a word's length — a spelling pass turning
`behaviour` into `behavior`, a rename — breaks the padding of every table cell
it touches. In VS-2029 a US-spelling pass over `validation.md` left two
previously aligned tables ragged. After any bulk text edit, run the formatter
with `--check` on the files you touched.

Some existing docs predate this and are still ragged. Only format files you are
already modifying; reformatting untouched docs adds diff noise that obscures the
actual change.

## US English spelling

This codebase is US English. British forms slip in easily and are invisible in
review, since nothing is functionally wrong. Check before handing over prose:

```shell
scripts/variantstore/scripts/check-us-spelling <file-or-dir>...   # report; exit 1 if found
scripts/variantstore/scripts/check-us-spelling --fix <file>...    # rewrite in place
```

It uses an explicit word list rather than an `-ise` suffix rule, because "analysis",
"optimistic", "premise" and "exercise" are all correct US English and a checker that flags
them gets ignored. Only the verb shifts: `analyse` becomes `analyze` while `analysis` stays
put. Adding a word is a one-line edit to the tables in the script.

Files that legitimately contain British spellings — the word list itself, its test
fixtures, a document quoting them — opt out with `check-us-spelling: disable` anywhere in
the file, or `check-us-spelling: ok` on a single line. Both are honored by `--fix`, so an
exempt file is never rewritten.

Identifiers are deliberately out of scope: word boundaries treat underscore as a word
character, so `n_behaviour_flags` is not reported. Renaming an identifier here but not at
its definition elsewhere would turn a spelling nit into broken code.

Like `reflow-md`, this script is deliberately extensionless so that the Dockerfile's
`COPY *.py /app/` leaves it out of the Variants image and out of the rebuild-and-bump
obligation. Do not rename it to `check_us_spelling.py`.

## JIRA: load the `gvs-jira` skill

Load the `gvs-jira` skill before writing a VS ticket or editing a JIRA
description or comment. It holds the team's ticket template, and the
procedure for editing a description through the Atlassian MCP without
corrupting it: markdown write-back breaks smartlinks, and ADF round-trips
with the `jira-adf` helper. Do not go looking for JIRA API credentials in
environment variables or `~/.netrc` to get around the MCP.

# Code Review Conventions

When asked to review a branch, PR or diff, load the `gvs-code-review` skill
first and write the review inline, following it. Do not invoke the built-in
`code-review` skill, and do not fork the review into a subagent. The skill
covers the write-up's structure (action items first), what is not a finding,
and how a re-review starts from the earlier rounds.

## One line per paragraph — do not hard-wrap

Code review write-ups get pasted into GitHub PR comments and descriptions, and
GitHub renders a newline inside a paragraph as a hard line break regardless of
how much horizontal space is available. A source document wrapped at 100 columns
therefore renders as a ragged column on GitHub rather than as flowing text.

So in a generated code review document, write each paragraph and each list item
as a single unwrapped line, however long it ends up. Headings, table rows, and
fenced code blocks are unaffected — those are already one line each by
construction, and their line breaks are significant.

Author these documents unwrapped from the start where you can. To convert a
draft that is already wrapped, use the `reflow-md` helper checked into this
repo:

```
scripts/variantstore/scripts/reflow-md FILE...            # rewrite in place
scripts/variantstore/scripts/reflow-md --dry-run FILE...  # report only
```

It folds paragraphs and list-item continuations onto single lines while leaving
headings, table rows, blank lines, and fenced-block contents alone. It compares
the whitespace-delimited token stream before and after and refuses to write if
anything other than wrapping changed, and it is idempotent — a second run
reports `already unwrapped`. Prefer it to joining lines by hand, which is easy
to get wrong around list indentation and fences, where a mistake corrupts
content rather than merely rewrapping it.

The script is deliberately named without a `.py` extension: the Dockerfile in
that directory does `COPY *.py /app/`, so an extensionless name keeps this
dev-only helper out of the Variants image and out of the rebuild-and-bump
obligation described in the Variants Docker Image section above. It is a
dependency-free Python 3 script; do not rename it to `reflow_md.py`.

JIRA hard-breaks intra-paragraph newlines the same way, so the same rule applies
to anything destined for a JIRA description or comment.

# Session Retrospectives

## Offer to capture what a session taught you, every time

When a piece of work reaches a natural end — the review is delivered, the tests
pass, the image is built and pushed — say plainly that it is done, then tell the
user you would like to record what the session taught you and ask whether to go
ahead. Ask every time. Do not skip it because the session felt routine, and do
not write to the repo or to memory without the user agreeing first.

The standing preference is that this conversation happens, so the question put
to the user is *what* to write and *where*, not whether retrospection is
wanted. Keep the ask to a couple of sentences naming the specific lessons you
have in mind; a vague "shall I record some learnings?" wastes a turn because
the user cannot answer it without asking you what you mean.

If nothing from the session is worth keeping, say that instead of inventing
something. A thin retrospective is worse than none, because it dilutes the
files that later sessions actually read.

## What is worth keeping

Keep a lesson when knowing it at the start would have saved real time, and when
it will still be true next session. The strongest candidates:

- **Environment facts not derivable from the code.** A required VM shape, a
  network or IAM constraint, an auth path that works where the documented one
  does not.
- **Mistakes with a generalisable root cause.** Not "I mistyped a flag", but
  "a VM with no external IP looks healthy until the first non-Google download,
  because Private Google Access keeps gcloud working and masks the problem".
- **A procedure that took several attempts to get right**, where the working
  sequence is worth replaying rather than rediscovering.
- **Corrections the user made to how you work**, together with the reason, so
  the next session applies the principle rather than just the instance.
- **Verification techniques that caught something**, such as mutation-testing a
  new test to prove it fails without the fix.

Skip anything the code, the git history, or this file already records; anything
that mattered only inside the conversation; and narrative retellings. A lesson
is a fact plus what to do about it, not a diary entry.

## Where each kind of lesson goes

| Kind of lesson                                                             | Home                                                |
|----------------------------------------------------------------------------|-----------------------------------------------------|
| Convention any agent working in this repo should follow, whatever the task | this file                                           |
| Convention that matters only during one kind of task                       | that task's skill (see "Keep this file lean" below) |
| Fact about the user, their preferences, or ongoing project state           | the agent's memory directory                        |
| Repeatable multi-step procedure worth replaying verbatim                   | a skill                                             |
| Detail relevant only to one open ticket                                    | the JIRA ticket, not the repo                       |

Propose the actual edit — a diff, or the exact text and the file it lands in —
rather than describing it in the abstract. The user is approving specific
wording in a specific place, and a description is not reviewable.

Remember that anything written to this repo is public: the redaction rules in
the Data Handling section apply to retrospectives exactly as they do to code.

## Keep this file lean by moving task-specific material into skills

Every session loads this whole file, and retrospectives only ever add to it. A
section that matters only during one kind of task, such as reviewing a branch,
rebuilding an image, sizing a Dataproc cluster or editing a JIRA description,
costs context in every session that is doing something else. A skill costs
almost nothing until its description matches the task at hand, and then it
loads in full.

Route each lesson when proposing it. Name its home, which is this file, an
existing skill, or a new skill, and say why. The deciding question is what
would trigger it: a lesson that matters only during one kind of task belongs
in that task's skill. If that skill exists, add the lesson there. If not,
propose a new skill only when at least three lessons share the trigger; until
then, keep the lesson here. The user confirms the home along with the wording.

Sweep the whole file for clusters only when it passes 1,500 lines, or when the
user asks. Clusters of related lessons only show up in aggregate, because each
lesson alone looks like it belongs here. Propose before moving anything: name
each candidate skill, the sections it would absorb, and their size in lines.

What stays here:

- Facts any task can trip over without knowing it is relevant: the overview,
  key concepts, core tables, location encoding and the redaction rules.
- Rules whose trigger is easy to miss. A skill loads only when its description
  matches what the agent thinks it is doing. An agent editing a WDL command
  block does not know it is about to hit a heredoc trap, so it never asks for
  the skill that would warn it.
- For each moved section, a one-line pointer naming the trap and the skill. The
  pointer is what makes the skill load at the right moment.

When moving a section, search the whole repository for its heading, not just
this file and the skills. Scripts and docs cite sections of this file by name,
and a citation left behind sends the reader to a one-line pointer. In VS-1826,
`jira-adf`'s docstring still sent readers to "Editing a JIRA description
through the Atlassian MCP" in this file after the section had moved to
`gvs-jira`. Carry such updates with the move: when the move was split into its
own branch, that docstring was left behind and review caught it.

Skills follow the open Agent Skills format, so one copy serves both Claude and
GPT-based agents. Each one is `.agents/skills/<name>/SKILL.md`, with only
`name` and `description` in its frontmatter, and the description says when to
use the skill, starting "Use when". Codex reads `.agents/skills` directly.
Claude Code reads `.claude/skills`, which is a committed symlink to
`../.agents/skills`, much as `CLAUDE.md` links to this file. Neither needs an
install step: a teammate gets new skills with `git pull`, and they appear in
the next session. `.gitignore` ignores the rest of `.claude` through
`.claude/*` and re-includes the symlink with `!.claude/skills`, with no
trailing slash, because git sees a symlink as a file. Keep each skill as
reviewable as this file, under the same redaction and spelling rules.

After creating or renaming a skill, check that a fresh session can find it and
picks it for the right task. Headless runs are cheap, one per task, plus a
task that should pick none:

    claude -p "Without using any tools: if you were about to do the task below
    in this repo, which available skill would you load first, if any? Reply
    with only the skill name, or NONE. Task: <a realistic task>"

The current session cannot run this check itself, because its skill list was
fixed when it started. Codex reads the same directory, and listing its skills
in a Codex session confirms that side.

The skills split out so far:

| Skill                  | Load it when                                                             |
|------------------------|--------------------------------------------------------------------------|
| `gvs-code-review`      | reviewing or re-reviewing a branch, PR or diff                           |
| `gvs-docker-images`    | building, verifying or bumping an image, or merging a tag conflict       |
| `gvs-hail-dataproc`    | changing a Hail script, cluster shape or Hail version, or comparing runs |
| `gvs-integration-runs` | rerunning a quickstart, comparing VATs or run outputs, or citing a run   |
| `gvs-jira`             | writing a VS ticket or editing a JIRA description                        |

# Verification Practices

## A new test is not evidence until you have seen it fail

A test that passes against fixed code tells you almost nothing on its own: it
passes whether it exercises the fix, exercises nothing, or asserts something
vacuously true. Before reporting that new coverage protects a change, break the
change and confirm the test fails — and confirm it fails for the stated reason,
not incidentally.

Temporarily invert or disable the specific line the test is meant to guard,
re-run, check the failure message names the behaviour in question, then restore
the source and re-run to confirm you are back to green. Keep the mutation in
one place at a time; mutating two guards at once cannot tell you whether both
are covered.

This is worth the extra minutes because it routinely finds hollow tests. A
typical one has an assertion that cannot distinguish the two code paths it is
named for — both paths produce the same output for the chosen input, so the
assertion holds either way. The fix is to choose an input where the paths
genuinely diverge. Nothing but a mutation run surfaces that, and such a test
reads perfectly well.

Tests guarding a *negative* ("X should not take path Y") deserve particular
suspicion, since the cheapest way to write one is also the vacuous way.

Where two call sites must agree on a predicate, a single mutation should break
tests covering both. If it breaks only one, either the coverage is incomplete
or the predicate is still duplicated.

## Run a task's `bq` commands locally before its first Terra run

`womtool validate` and `check-wdl-heredocs` treat a command block as a
string, so a wrong query in a task that only runs `bq` and `gcloud` is found
on its first run in Terra. Such a task needs no cluster, so its command can
be run from a laptop first. Extract the block, dedent it, substitute each
`~{...}` with a real value, and run it with bash against a scratch table
prefix in a dataset that expires. A dozen lines of Python do the extraction:
slice from `task <name> {` to `command <<<` and `>>>`, apply
`textwrap.dedent`, then `re.sub` over a dictionary of values, and assert
that no `~{` is left.

Strip `--apilog=false` from the rendered script, for the reason given in
"`bq --apilog=false` writes a file named `false`". Then compare the tables
it builds with ones built another way, since a query that runs is not
thereby correct. In VS-2054 this found a table function that fell back to a
vid's own location where it should have returned NULL, before the workflow
had run anywhere.

This exercises the command only. Input localization, call wiring,
conditionals and the runtime block are still untested until Cromwell runs
the workflow, so say that when reporting.

## `bcftools norm` can read the reference over https

A task that normalizes against the reference, such as `NormalizeKeys` in
`GvsCreateParticipantMappingFromVDS.wdl`, can be reproduced on a laptop
without downloading the 3 GB fasta. bcftools reads it and its `.fai` by
range request from the public bucket:

    REF=https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta
    bcftools norm -m- --check-ref w -f "${REF}" keys.vcf.bgz -O v -o normalized.vcf

Use the `https://storage.googleapis.com/` form, not `gs://`, which needs
credentials and an htslib built with GCS support. In VS-2054 this normalized
395 keys from the AnVIL 3K VDS in seconds (bcftools 1.23.1 from Homebrew).
Check the `Lines total/split/joined/realigned` summary on stderr: the total
should equal the input's row count, with nothing removed or skipped.

## `./gradlew test -Dfoo=bar` does not reach the test

The test JVM is a separate process from Gradle's, and it sees only the system
properties that `testsettings.gradle` names. Of those, only
`gatk.spark.debug` is copied from a `-D` given to Gradle. So a test that reads
`System.getProperty("x", <default>)` always gets its default when run with
`./gradlew test -Dx=...`. If the default is a missing file and the test then
skips, the test can never run, here or in CI. In VS-2058,
`testCreateVrsAlleleParquetFiles` defaulted to one developer's local path and
skipped everywhere else, and reported `SKIPPED` even with the property set.

So do not make a test depend on a system property. Point it at a file under
`src/test/resources` (`GATKBaseTest.largeFileTestDir` holds the chr20/21 subset
of hg38). Treat a `SKIPPED` result as a test that did not run, not as one that
passed.

## Checking an extract change against the old jar without the full hg38

`ExtractCohortToVcfTest` compares an extract's output with an expected VCF,
but it reads `GATKBaseTest.hg38Reference`, which in a fresh clone is a Git LFS
pointer of about 130 bytes, not the 900 MB FASTA. Rather than fetch it, run
the test's extract by hand, once with a jar built before the change and once
with one built after, against the chr20/21 subset
`src/test/resources/large/Homo_sapiens_assembly38.20.21.fasta`, and compare
the two VCFs.

The subset is in Git LFS too, so in a clone without LFS content it is also a
pointer. Fetch just the three files the extract reads, 114 MB against about
900 MB for the full reference:

    git lfs pull --include 'src/test/resources/large/Homo_sapiens_assembly38.20.21.fasta,src/test/resources/large/Homo_sapiens_assembly38.20.21.fasta.fai,src/test/resources/large/Homo_sapiens_assembly38.20.21.dict'

The test's own inputs, the `quickstart_10mb_*.avro` files and the expected
VCFs, are not in LFS. A file's size on disk shows only whether this clone has
its LFS content, not whether a fresh one will; `git check-attr filter -- <file>`
reports `lfs` for a file stored in LFS.

The test's inputs are all chr20 (`-L chr20:10000000-20000000`),
so the subset serves. Take the arguments from the test's `ArgumentsBuilder`,
with `--ref-version 38` and `-R` pointing at the subset. Identical output from
the two jars shows the change left extract behavior alone. The output also
matches the test's expected VCF once the `##reference`, `##contig`,
`##source` and `##GATKCommandLine` header lines are removed. In VS-1826,
moving the reference cache out of `ExtractCohortEngine` was checked this way:
35,167 records, byte-identical. Any jar built from a commit with the same
`src/main/java` serves as the "before" jar
(`git diff --stat <jar-commit> HEAD -- src/main/java` should be empty).

## Do not trust a completion signal without checking it is fresh

When polling for a marker that means "the long job finished" — a sentinel file,
a status field, a log line — confirm the marker belongs to the run you are
watching before believing it. A leftover marker from a previous attempt is
indistinguishable from success if you only test for existence.

Check a timestamp, or delete the marker before starting and verify the deletion
actually took effect. A stale exit-code file from a failed first attempt is
easily read as a completed second attempt within seconds of launching it; the
giveaway is a file mtime that predates the run. The same
applies to `pgrep -f <script>`, which happily matches the SSH command string
that contains the script name and reports a process that does not exist.

More generally: when a check returns the answer you were hoping for
suspiciously early, spend one command confirming it means what you think.

The same holds for a report that a Terra run has finished. Check the
submission's status, and the timestamps of its tasks' `rc` files, before
verifying its outputs. In VS-2054 a run reported as finished was still
creating its Dataproc cluster; the finished one was a different submission.

A BigQuery table's creation time does not show that a rerun rebuilt it.
`bq load --replace` keeps the creation time of the table it replaces, while
`CREATE OR REPLACE TABLE` sets a new one, so after one rerun some of a
workflow's tables look new and others old. Check the last-modified time. The
console also lists functions and table functions under Routines, not with
the tables, so a function missing from the table list may well exist. In
VS-2054, a rerun of `GvsCreateNoCallSetsFromVDS` with
`use_existing_hail_outputs` left `_samples` showing the first run's creation
date beside a `_sets` created that day, and both of its functions were under
Routines. That input also needs `nocall_sets_path` set, even to the default
path, or the workflow stops at `ExistingOutputsNeedAPath`.

## Test a resume by damaging a finished run

A job that resumes from its own outputs decides what to redo from the
files it finds. So its resume can be tested without catching a run
partway: let a small run finish, make its output look interrupted, and
resubmit. Nobody has to watch the first run, and no fail-on-purpose code
goes into the script.

`hail_create_nocall_sets.py` skips a contig only when its table under
`nocall_sets_by_contig/` has a `_SUCCESS` file. In VS-2054 the test was a
two-contig run on AnVIL 3K:

1. Run to completion, then copy the final BigQuery tables under another
   name, since the second run replaces them.
2. Delete one contig table's `_SUCCESS` and some of its part files, so it
   looks like a table that died while being written.
3. Resubmit with identical inputs and call caching off. The first run
   succeeded, so with caching on the Hail task is a cache hit and no
   cluster starts.
4. Check the object timestamps: the untouched contig's files and
   `samples.tsv` keep the first run's times, and every file of the damaged
   table is from the second. Then compare the rebuilt tables with the
   copies row for row, for example by joining on
   `FARM_FINGERPRINT(TO_JSON_STRING(t))` in both directions, which covers
   array and BYTES columns.

That run reused chr21, rewrote chrX and rebuilt identical tables. It does
not cover a real cluster death, whose leftover files may differ from ones
deleted by hand, or Cromwell's handling of a failed task. Say so when
reporting the result.

When suggesting the test, have the user send the inputs JSON first, and
check that the table prefix has no tables and no resume state already.
What an earlier run with the same prefix left at the default path depends
on its parameters. If its VDS, contigs and test cohorts match, its outputs
are reused as if they belonged to this run, so the first run does no
work and tests nothing. If they differ, the script fails with `holds
outputs of a run with other parameters`.

## Check repository state before reporting it

Before telling the user that work is uncommitted, unpushed, or on some branch,
run `git status -sb` and `git log` and report what they show. Do not carry the
claim forward from earlier in the session. The user commits and pushes on their
own, between turns, and a conversation summary records state as of when it was
written, so a statement that was true an hour ago reads just as confidently as
one that is true now.

In the VS-2041 work, "nothing is committed yet" was repeated across several
hand-offs after the user had committed and pushed every change. One command
would have caught it.

## Quote the revision in `git show <rev>:<path>`

In zsh, `$c:scripts/foo.wdl` is parsed as a parameter expansion with a history
modifier, not as a revision followed by a path. `git show $c:path/to/file` in a
loop therefore fails with `(eval):4: bad substitution` for every iteration and
produces no output at all. Write `git show "${c}":path/to/file`.

This is worth its own note because of how the failure reads: the error names
`eval` and a line number, not git, and a loop that greps the output prints a
plausible-looking nothing for each commit. Absence of matches is easy to accept
as a real answer. When a loop over revisions reports that none of them contain
something you expect to be there, check the command ran before believing the
result.

## A space-separated file list in a zsh variable is one word

zsh does not split an unquoted `$VAR` on whitespace, unlike bash. So after
`F="a.wdl b.wdl"`, both `for f in $F` and `tool $F` see a single argument,
`a.wdl b.wdl`. The loop runs once, and a tool that takes files fails with a
"No such file or directory" error naming the whole string. Use an array:
`F=(a.wdl b.wdl)`, then `for f in $F` or `tool $F`.

Worse than the failure, a loop body that pipes through `tail` or `grep` can
print almost nothing, which looks like a clean pass. In VS-2055 a `womtool
validate` loop over seven WDLs printed the joined path once and no verdicts.
Check that the output names every file before reading it as a pass.

## Verifying a rebuilt image: load the `gvs-docker-images` skill

Load the `gvs-docker-images` skill after running `build_docker.sh`, when
bumping or reviewing a `variants_docker` or `gatk_docker` tag, and when a merge
conflicts on one. It covers:

- proving that a rebuilt image carries the branch's code by diffing scripts
  out of it, rather than inferring it from dates or the CI check;
- a merge in which both sides bumped `variants_docker`, which needs a new
  image built on the merged tree, because picking either tag ships a stale
  script, and whose conflict must be resolved by editing the markers, because
  `git checkout --ours` silently discards the other side's whole file;
- the Docker refresh check, which always exits 0 and has to be read, and
  running it on an uncommitted tag bump;
- checking a GATK lite/heavy image pair's shape without pulling it.

## Read what a merge adds to this file before resolving it

A merge can itself bring changes to this file and to the skills, so before
resolving any conflict, read what it adds:
`git diff HEAD...MERGE_HEAD -- AGENTS.md .agents/skills`. That is the version
of these instructions the merged branch will follow, and your loaded copy
predates it. In VS-1826 the guidance on merges where both sides bumped
`variants_docker` arrived in the very merge whose `variants_docker` conflict
it covers. The conflict was resolved by picking a side and committed before
the guidance was read, so the merge had to be rebuilt and amended afterward.

When one side has moved sections of this file into skills and the other has
not, the other side's copies of those sections can turn up inside a conflict
hunk next to text it genuinely added, as though they were new. Before dropping
such a copy, check whether that side edited the section since the split:
`git diff $(git merge-base HEAD MERGE_HEAD) MERGE_HEAD -- AGENTS.md`. If it did
not, drop the copy and leave the skill as the only one. If it did, carry the
edit into the skill. Then confirm that every line the other side added is
still present, either in this file or in a skill. In VS-1826, a hunk from
`ah_var_store` carried its new section on the VAT's AC and AN alongside two
sections that VS-1826 had moved into `gvs-integration-runs`, neither edited
since the split.
