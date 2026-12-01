version 1.0

import "../structs/Reference.wdl" as Reference

task GetReference {
  input {
    # Someday this task may support other reference genomes, but for now it is hard-coded to hg38.
    #@ except: UnusedInput
    String reference_name
    String basic_docker
  }

  Reference hg38_reference = {
    "reference_fasta": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta",
    "reference_fasta_index": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.fai",
    "reference_dict": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dict",
    "wgs_calling_interval_list": "gs://gcp-public-data--broad-references/hg38/v0/wgs_calling_regions.hg38.noCentromeres.noTelomeres.interval_list",
    "exome_calling_interval_list": "gs://gcp-public-data--broad-references/hg38/v0/bge_exome_calling_regions.v1.1.interval_list",
    "dbsnp_vcf": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf",
    "dbsnp_vcf_index": "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.idx",
    "axiomPoly_resource_vcf": "gs://gcp-public-data--broad-references/hg38/v0/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz",
    "axiomPoly_resource_vcf_index": "gs://gcp-public-data--broad-references/hg38/v0/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz.tbi",
    "hapmap_resource_vcf": "gs://gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz",
    "hapmap_resource_vcf_index": "gs://gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz.tbi",
    "mills_resource_vcf": "gs://gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz",
    "mills_resource_vcf_index": "gs://gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi",
    "omni_resource_vcf": "gs://gcp-public-data--broad-references/hg38/v0/1000G_omni2.5.hg38.vcf.gz",
    "omni_resource_vcf_index": "gs://gcp-public-data--broad-references/hg38/v0/1000G_omni2.5.hg38.vcf.gz.tbi",
    "one_thousand_genomes_resource_vcf": "gs://gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz",
    "one_thousand_genomes_resource_vcf_index": "gs://gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi",
    # Split from NCBI's GCF_000001405.40_GRCh38.p14_genomic.fna.gz after checking its published MD5 (VS-2060).
    "refseq_chromosomes_dir": "gs://gvs_quickstart_storage/refseq/GCF_000001405.40_GRCh38.p14"
  }

  command <<<
    echo "Done."
  >>>

  runtime {
    docker: basic_docker
    memory: "1 GiB"
    disks: "local-disk 100 HDD"
    preemptible: 0
    cpu: 1
  }

  output {
    Reference reference = hg38_reference
  }
}

task GetToolVersions {
  input {
    String? git_branch_or_tag
  }

  meta {
    # Don't even think about caching this.
    volatile: true
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"
  # 565.0.0 is a ceiling, not just the last version anyone tested. Google removes Cloud SDK images about a
  # year after publication, so this tag will need to move again around 2027-04-14 -- but it cannot simply be
  # bumped to the newest release, for two independent reasons:
  #   * The `-alpine` images stopped using Alpine's system Python and began bundling Python 3.14 at 568.0.0.
  #     hail (see `hail_version` below) pins numpy<2, and numpy 1.26.4 publishes musl wheels only through
  #     cp312, so `pip install hail` in GvsCreateVATfromVDS's `GenerateSitesOnlyVcf` falls back to a source
  #     build and fails -- the image ships no compiler. Adding one would not help: numpy 1.26.4 does not
  #     support Python 3.13+ at all.
  #   * The `-slim` images moved from Debian 12 to Debian 13 at 566.0.0, which drops Python 3.11. The hail
  #     tasks in GvsCreateVDS, GvsValidateVDS, GvsCountVdsNovelLoci and GvsTieOutVDS all run
  #     `apt install python3.11-venv`, which fails outright on Debian 13.
  # Escaping this ceiling means moving those tasks to hail >= 0.2.135 (the release that repins numpy to >=2),
  # which is a pipeline-wide change requiring VDS revalidation -- not something to fold into an image bump.
  String cloud_sdk_docker_decl = "gcr.io/google.com/cloudsdktool/cloud-sdk:565.0.0-alpine"

  # For GVS releases, set `version` to match the release branch name, e.g. gvs_<major>.<minor>.<patch>.
  # For non-release, leave the value at "unspecified".
  String version = "unspecified"

  String effective_version = select_first([git_branch_or_tag, version])

  String workspace_id_output = "workspace_id.txt"
  String workspace_bucket_output = "workspace_bucket.txt"
  String submission_id_output = "submission_id.txt"
  String workflow_id_output = "workflow_id.txt"
  String google_project_output = "google_project.txt"
  String date_as_secs_since_unix_epoch_output = "date_as_secs_since_unix_epoch.txt"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    # Scrape out various workflow / workspace info from the localization and delocalization scripts.
    if [[ -e /mnt/disks/cromwell_root/gcs_delocalization.sh ]]
    then
      CROMWELL_ROOT=/mnt/disks/cromwell_root
    elif [[ -e /cromwell_root/gcs_delocalization.sh ]]
    then
      CROMWELL_ROOT=/cromwell_root
    else
      echo "Could not find Cromwell root under /cromwell_root (PAPI v2) or /mnt/disks/cromwell_root (GCP Batch), exiting."
      exit 1
    fi
    echo ${CROMWELL_ROOT} > cromwell_root.txt
    sed -n -E 's!.*gs://fc-(secure-)?([^\/]+).*!\2!p' ${CROMWELL_ROOT}/gcs_delocalization.sh | sort -u > ~{workspace_id_output}
    sed -n -E 's!.*(gs://(fc-(secure-)?[^\/]+)).*!\1!p' ${CROMWELL_ROOT}/gcs_delocalization.sh | sort -u > ~{workspace_bucket_output}
    sed -n -E 's!.*gs://fc-(secure-)?([^\/]+)/submissions/([^\/]+).*!\3!p' ${CROMWELL_ROOT}/gcs_delocalization.sh | sort -u > ~{submission_id_output}
    sed -n -E 's!.*gs://fc-(secure-)?([^\/]+)/submissions/([^\/]+)/([^\/]+)/([^\/]+).*!\5!p' ${CROMWELL_ROOT}/gcs_delocalization.sh | sort -u > ~{workflow_id_output}
    sed -n -E 's!.*(terra-[0-9a-f]+).*# project to use if requester pays$!\1!p' ${CROMWELL_ROOT}/gcs_localization.sh | sort -u > ~{google_project_output}
    date +%s > ~{date_as_secs_since_unix_epoch_output}

    echo "~{effective_version}" > version.txt

    # Only get the git hash if a branch or tag was specified.
    if [[ "~{effective_version}" == "unspecified" ]]
    then
      echo "unspecified" > git_hash.txt
    else
      bash ~{monitoring_script} > monitoring.log &

      # install git
      apk update && apk upgrade
      apk add git

      # The `--branch` parameter to `git clone` actually does work for tags, though for historical reasons GVS
      # versioning is based on branches for now.
      # https://git-scm.com/docs/git-clone#Documentation/git-clone.txt--bltnamegt
      GIT_LFS_SKIP_SMUDGE=1  git clone https://github.com/broadinstitute/gatk.git --depth 1 --branch ~{effective_version} --single-branch
      cd gatk
      git rev-parse HEAD > ../git_hash.txt
    fi
  >>>
  runtime {
    docker: cloud_sdk_docker_decl
  }
  output {
    String gvs_version = read_string("version.txt")
    String git_hash = read_string("git_hash.txt")
    String cromwell_root = read_string("cromwell_root.txt")
    String hail_version = "0.2.134"
    String basic_docker = "ubuntu:22.04"
    String cloud_sdk_docker = cloud_sdk_docker_decl #   Defined above as a declaration.
    # GVS generally uses the smallest `alpine` version of the Google Cloud SDK as it suffices for most tasks, but
    # there are a handful of tasks that require the larger GNU libc-based `slim`.
    # Must stay in lockstep with `cloud_sdk_docker_decl` above -- 565.0.0 is the last tag whose `-slim`
    # sibling is Debian 12 / Python 3.11. See the note there before bumping.
    String cloud_sdk_slim_docker = "gcr.io/google.com/cloudsdktool/cloud-sdk:565.0.0-slim"
    String variants_docker = "us-central1-docker.pkg.dev/broad-dsde-methods/gvs/variants:2026-12-01-alpine-e677920f90a8"
    String variants_nirvana_docker = "us.gcr.io/broad-dsde-methods/variantstore:nirvana_2022_10_19"
    # The hex suffix on a GATK tag is the Docker image ID that `build_docker_tag.py` was handed, but *which* digest
    # that ID refers to depends on the Docker version of the machine that built it, so do not compare suffixes across
    # tags or assume one is derivable from the other:
    #   - Classic Docker (graph driver), which the Azure VM in
    #     `scripts/variantstore/docs/Build Docker from VM/building_gatk_docker_on_a_vm.md` has historically used:
    #     the image ID is the *config* digest, and the image pushes as a single Docker v2 manifest.
    #   - Docker 29+ with the containerd image store, which a current Ubuntu 22.04 GCP VM gets by default: the image
    #     ID is the *manifest* digest, and the image pushes as an OCI image index carrying an extra BuildKit
    #     attestation manifest (it shows up as an `unknown/unknown` platform entry).
    # Both forms pull correctly under modern Docker and Cromwell. Neither the suffix nor the manifest media type says
    # anything about image contents -- verify a tag by layer count and size, not by the shape of its name.
    String gatk_docker = "us-central1-docker.pkg.dev/broad-dsde-methods/gvs/gatk:2026-11-23-gatkbase-lite-29fb5593cf52"
    String gatk_heavy_docker = "us-central1-docker.pkg.dev/broad-dsde-methods/gvs/gatk:2026-11-23-gatkbase-debdaaa16b56"
    String real_time_genomics_docker = "docker.io/realtimegenomics/rtg-tools:latest"
    String gotc_imputation_docker = "us.gcr.io/broad-gotc-prod/imputation-bcf-vcf:1.0.5-1.10.2-0.1.16-1649948623"
    String plink_docker = "us-central1-docker.pkg.dev/broad-dsde-methods/gvs/plink2:2024-04-23-slim-a0a65f52cc0e"
    String vep_loftee_docker = "us-central1-docker.pkg.dev/broad-dsde-methods/gvs/loftee:2026-01-22-39c3aee32e96"

    String workspace_bucket = read_string(workspace_bucket_output)
    String workspace_id = read_string(workspace_id_output)
    String submission_id = read_string(submission_id_output)
    String workflow_id = read_string(workflow_id_output)
    String google_project = read_string(google_project_output)
    String date_as_secs_since_unix_epoch = read_string(date_as_secs_since_unix_epoch_output)
  }
}

task MergeVCFs {
  input {
    Array[File] input_vcfs
    String gather_type = "BLOCK"
    String output_vcf_name
    String? output_directory
    Int? merge_disk_override
    Int? preemptible_tries
    String gatk_docker
  }

  Int disk_size = select_first([merge_disk_override, 500])
  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  parameter_meta {
    input_vcfs: {
      localization_optional: true
    }
  }

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    gatk --java-options -Xmx3g GatherVcfsCloud \
      --ignore-safety-checks \
      --gather-type ~{gather_type} \
      --create-output-variant-index false \
      -I ~{sep=' -I ' input_vcfs} \
      --progress-logger-frequency 100000 \
      --output ~{output_vcf_name}

    tabix ~{output_vcf_name}

    # Drop trailing slash if one exists
    OUTPUT_GCS_DIR=$(echo ~{output_directory} | sed 's/\/$//')

    if [ -n "$OUTPUT_GCS_DIR" ]; then
      gcloud storage cp ~{output_vcf_name} $OUTPUT_GCS_DIR/
      gcloud storage cp ~{output_vcf_name}.tbi $OUTPUT_GCS_DIR/
    fi
  >>>

  runtime {
    docker: gatk_docker
    preemptible: select_first([preemptible_tries, 3])
    maxRetries: 3
    memory: "3 GiB"
    disks: "local-disk ~{disk_size} HDD"
  }

  output {
    File output_vcf = "~{output_vcf_name}"
    File output_vcf_index = "~{output_vcf_name}.tbi"
    File monitoring_log = "monitoring.log"
  }
}

task SplitIntervals {
  input {
    String intervals
    String ref_fasta
    Int scatter_count
    File? interval_weights_bed
    String? intervals_file_extension
    String? split_intervals_extra_args
    Int? split_intervals_disk_size_override
    Int? split_intervals_mem_override
    String? output_gcs_dir
    String gatk_docker
    File? gatk_override
  }
  meta {
    # Not `volatile: true` since there shouldn't be a need to re-run this if there has already been a successful execution.
  }

  Int disk_size = select_first([split_intervals_disk_size_override, 500]) # Note: disk size is cheap and lack of it can increase probability of preemption
  Int memory_size = select_first([split_intervals_mem_override, 16])
  Int java_memory = memory_size - 4

  String gatk_tool = if (defined(interval_weights_bed)) then 'WeightedSplitIntervals' else 'SplitIntervals'
  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  parameter_meta {
    intervals: {
      localization_optional: true
    }
    ref_fasta: {
      localization_optional: true
    }
  }

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    export GATK_LOCAL_JAR=~{default="/root/gatk.jar" gatk_override}

    mkdir interval-files
    gatk --java-options "-Xmx~{java_memory}g" ~{gatk_tool} \
      --dont-mix-contigs \
      -R ~{ref_fasta} \
      ~{"-L " + intervals} \
      ~{"--weight-bed-file " + interval_weights_bed} \
      -scatter ~{scatter_count} \
      -O interval-files \
      ~{"--extension " + intervals_file_extension} \
      --interval-file-num-digits 10 \
      ~{split_intervals_extra_args}
    cp interval-files/*.interval_list .

    # Drop trailing slash if one exists
    OUTPUT_GCS_DIR=$(echo ~{output_gcs_dir} | sed 's/\/$//')

    if [ -n "$OUTPUT_GCS_DIR" ]; then
      gsutil -m cp *.interval_list $OUTPUT_GCS_DIR/
    fi
  >>>

  runtime {
    docker: gatk_docker
    bootDiskSizeGb: 15
    memory: "~{memory_size} GB"
    disks: "local-disk ~{disk_size} HDD"
    preemptible: 3
    cpu: 1
  }

  output {
    Array[File] interval_files = glob("*.interval_list")
    File monitoring_log = "monitoring.log"
  }
}

task SplitIntervalsTarred {
  input {
    File intervals
    File ref_fasta
    Int scatter_count
    File? interval_weights_bed
    String? intervals_file_extension
    String? split_intervals_extra_args
    Int? split_intervals_disk_size_override
    Int? split_intervals_mem_override
    String? output_gcs_dir
    String gatk_docker
    File? gatk_override
  }
  meta {
    # Not `volatile: true` since there shouldn't be a need to re-run this if there has already been a successful execution.
  }

  Int disk_size = select_first([split_intervals_disk_size_override, 500])
  Int memory_size = select_first([split_intervals_mem_override, 16])
  Int java_memory = memory_size - 4

  String gatk_tool = if (defined(interval_weights_bed)) then 'WeightedSplitIntervals' else 'SplitIntervals'
  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  parameter_meta {
    intervals: {
                 localization_optional: true
               }
    ref_fasta: {
                 localization_optional: true
               }
  }

  command <<<
    # Updating to use standard shell boilerplate
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace
    set -e

    bash ~{monitoring_script} > monitoring.log &

    export GATK_LOCAL_JAR=~{default="/root/gatk.jar" gatk_override}

    mkdir orig-interval-files
    gatk --java-options "-Xmx~{java_memory}g" ~{gatk_tool} \
    --dont-mix-contigs \
    -R ~{ref_fasta} \
    ~{"-L " + intervals} \
    ~{"--weight-bed-file " + interval_weights_bed} \
    -scatter ~{scatter_count} \
    -O orig-interval-files \
    ~{"--extension " + intervals_file_extension} \
    --interval-file-num-digits 10 \
    ~{split_intervals_extra_args}

    mkdir interval-files

    # Take the original interval_list files and remove from their headers all of the unused hg38 contigs
    for filename in orig-interval-files/*.interval_list; do
      f1=$(basename "$filename")
      cat $filename | grep -E -v 'SN\:(chr.*_alt|chr.*_random|chrUn_|HLA-|chrEBV)' > "interval-files/$f1.interval_list"
    done

    # Print all the interval filenames with their relative paths to a file
    find interval-files -mindepth 1 -maxdepth 1 | sort > interval_list_list.txt

    # Drop trailing slash if one exists
    OUTPUT_GCS_DIR=$(echo ~{output_gcs_dir} | sed 's/\/$//')

    if [ -n "$OUTPUT_GCS_DIR" ]; then
      gsutil -m cp -r "interval-files" $OUTPUT_GCS_DIR/
    fi

    # Tar up the interval file directory
    tar -czf interval-files.tar.gz interval-files
  >>>

  runtime {
    docker: gatk_docker
    bootDiskSizeGb: 15
    memory: "~{memory_size} GB"
    disks: "local-disk ~{disk_size} HDD"
    preemptible: 3
    cpu: 1
  }

  output {
    File interval_files_tar = "interval-files.tar.gz"
    Array[String] interval_filenames = read_lines("interval_list_list.txt")
    File monitoring_log = "monitoring.log"
  }
}


task GetBQTableLastModifiedDatetime {
  input {
    # Intentionally unused: this input exists solely to enforce task ordering - the upstream task's `done` output
    # is passed here to prevent this task from running until the upstream task has completed.
    #@ except: UnusedInput
    Boolean go = true
    String project_id
    String fq_table
    String cloud_sdk_docker
  }
  meta {
    # because this is being used to determine if the data has changed, never use call cache
    volatile: true
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  # ------------------------------------------------
  # try to get the last modified date for the table in question; fail if something comes back from BigQuery
  # that isn't in the right format (e.g. an error)
  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    echo "project_id = ~{project_id}" > ~/.bigqueryrc

    # bq needs the project name to be separate by a colon
    DATASET_TABLE_COLON=$(echo ~{fq_table} | sed 's/\./:/')

    LASTMODIFIED=$(bq --apilog=false --project_id=~{project_id} --format=json show ${DATASET_TABLE_COLON} | python3 -c "import sys, json; print(json.load(sys.stdin)['lastModifiedTime']);")
    if [[ $LASTMODIFIED =~ ^[0-9]+$ ]]; then
      echo $LASTMODIFIED
    else
      exit 1
    fi
  >>>

  output {
    # Intentionally unused: passed solely to bust WDL call-caching when the referenced BigQuery table has been modified.
    #@ except: UnusedInput
    String last_modified_timestamp = read_string(stdout())
    File monitoring_log = "monitoring.log"
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 10 HDD"
    preemptible: 3
    cpu: 1
  }
}

task GetBQTablesMaxLastModifiedTimestamp {
  input {
    String query_project
    String data_project
    String dataset_name
    Array[String] table_prefixes
    String cloud_sdk_docker
  }
  meta {
    # because this is being used to determine if the data has changed, never use call cache
    volatile: true
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  # ------------------------------------------------
  # try to get the latest last modified timestamp, in epoch microseconds, for all of the tables that match the provided prefixes
  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    echo "project_id = ~{query_project}" > ~/.bigqueryrc

    # bq query --max_rows check: ok one row
    bq --apilog=false --project_id=~{query_project} query --format=csv --use_legacy_sql=false \
    'SELECT UNIX_MICROS(MAX(last_modified_time)) last_modified_time FROM `~{data_project}.~{dataset_name}.INFORMATION_SCHEMA.PARTITIONS` WHERE STARTS_WITH(table_name, "~{sep=") OR STARTS_WITH(table_name, " table_prefixes}")' > results.txt

    tail -1 results.txt | cut -d, -f1 > max_last_modified_timestamp.txt
  >>>

  output {
    # Intentionally unused: passed solely to bust WDL call-caching when the referenced BigQuery table has been modified.
    #@ except: UnusedInput
    String max_last_modified_timestamp = read_string("max_last_modified_timestamp.txt")
    File monitoring_log = "monitoring.log"
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 10 HDD"
    preemptible: 3
    cpu: 1
  }
}

task BuildGATKJar {
  input {
    String? git_branch_or_tag
    String cloud_sdk_slim_docker
  }
  meta {
    # Branch may be updated so do not call cache!
    volatile: true
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    # git and git-lfs
    apt-get -qq update
    apt-get -qq install --assume-yes git git-lfs

    # Temurin Java 17
    # https://adoptium.net/installation/linux/
    apt install -y wget apt-transport-https
    mkdir -p /etc/apt/keyrings
    wget -O - https://packages.adoptium.net/artifactory/api/gpg/key/public | tee /etc/apt/keyrings/adoptium.asc
    echo "deb [signed-by=/etc/apt/keyrings/adoptium.asc] https://packages.adoptium.net/artifactory/deb $(awk -F= '/^VERSION_CODENAME/{print$2}' /etc/os-release) main" | tee /etc/apt/sources.list.d/adoptium.list
    apt-get -qq update
    apt-get -qq install --assume-yes temurin-17-jdk

    # GATK
    GIT_LFS_SKIP_SMUDGE=1  git clone https://github.com/broadinstitute/gatk.git --depth 1 --branch ~{git_branch_or_tag} --single-branch
    cd gatk
    ./gradlew shadowJar

    branch=$(git symbolic-ref HEAD 2>/dev/null)
    branch=${branch#refs/heads/}

    short_hash=$(git rev-parse --short HEAD)

    # Rename the GATK jar to embed the branch and hash of the most recent commit on the branch.
    mv build/libs/gatk.jar "build/libs/gatk-${branch}-${short_hash}-SNAPSHOT-local.jar"

    git rev-parse HEAD > ../git_hash.txt
  >>>

  output {
    Boolean done = true
    File jar = glob("gatk/build/libs/*-SNAPSHOT-local.jar")[0]
    File monitoring_log = "monitoring.log"
    String git_hash = read_string("git_hash.txt")
  }

  runtime {
    docker: cloud_sdk_slim_docker
    disks: "local-disk 500 HDD"
  }
}

task CreateDatasetForTest {
  input {
    String? git_branch_or_tag
    String dataset_prefix
    String dataset_suffix
    String cloud_sdk_docker
    # By default auto-expire tables 2 weeks after their creation. Unfortunately there doesn't seem to be an automated way
    # of auto-expiring the dataset, but the date is in the dataset name so old datasets should be easy to identify.
    Int? table_ttl_seconds = 2 * 7 * 24 * 60 * 60
  }
  meta {
    description: "Create a dataset for testing purposes whose tables are all set to auto-expire. Do not call this task for production code as the tables created within it will auto-delete!"
    # Branch may be updated so do not call cache!
    volatile: true
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    # git
    apk update && apk upgrade
    apk add git

    # GATK
    GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/broadinstitute/gatk.git --depth 1 --branch ~{git_branch_or_tag} --single-branch
    cd gatk

    branch=$(git symbolic-ref HEAD 2>/dev/null)
    branch=${branch#refs/heads/}

    hash=$(git rev-parse --short HEAD)

    # Build a dataset name based on the branch name and the git hash of the most recent commit on this branch.
    # Dataset names must be alphanumeric and underscores only. Convert any dashes to underscores, then delete
    # any remaining characters that are not alphanumeric or underscores.
    today="$(date -Idate | sed 's/-/_/g')"
    dataset="$(echo ~{dataset_prefix}_${today}_${branch}_${hash}_~{dataset_suffix} | tr '-' '_' | tr -c -d '[:alnum:]_')"

    bq --apilog=false mk --project_id="gvs-internal" --default_table_expiration="~{table_ttl_seconds}" "$dataset"

    # add labels for DSP Cloud Cost Control Labeling and Reporting
    bq --apilog=false update --set_label service:gvs gvs-internal:$dataset
    bq --apilog=false update --set_label team:variants gvs-internal:$dataset
    bq --apilog=false update --set_label environment:dev gvs-internal:$dataset
    bq --apilog=false update --set_label managedby:build_gatk_jar_and_create_dataset gvs-internal:$dataset

    echo -n "$dataset" > dataset.txt
  >>>

  output {
    Boolean done = true
    String dataset_name = read_string("gatk/dataset.txt")
    File monitoring_log = "monitoring.log"
  }

  runtime {
    docker: cloud_sdk_docker
    disks: "local-disk 500 HDD"
  }
}

task BuildGATKJarAndCreateDataset {
  input {
    String? git_branch_or_tag
    String dataset_prefix
    String dataset_suffix
    String cloud_sdk_slim_docker
  }
  meta {
    # Branch may be updated so do not call cache!
    volatile: true
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    # git and git-lfs
    apt-get -qq update
    apt-get -qq install --assume-yes git git-lfs

    # Temurin Java 17
    # https://adoptium.net/installation/linux/
    apt install -y wget apt-transport-https
    mkdir -p /etc/apt/keyrings
    wget -O - https://packages.adoptium.net/artifactory/api/gpg/key/public | tee /etc/apt/keyrings/adoptium.asc
    echo "deb [signed-by=/etc/apt/keyrings/adoptium.asc] https://packages.adoptium.net/artifactory/deb $(awk -F= '/^VERSION_CODENAME/{print$2}' /etc/os-release) main" | tee /etc/apt/sources.list.d/adoptium.list
    apt-get -qq update
    apt-get -qq install --assume-yes temurin-17-jdk

    # GATK
    GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/broadinstitute/gatk.git --depth 1 --branch ~{git_branch_or_tag} --single-branch
    cd gatk
    ./gradlew shadowJar

    branch=$(git symbolic-ref HEAD 2>/dev/null)
    branch=${branch#refs/heads/}

    hash=$(git rev-parse --short HEAD)

    # Rename the GATK jar to embed the branch and hash of the most recent commit on the branch.
    mv build/libs/gatk.jar "build/libs/gatk-${branch}-${hash}-SNAPSHOT-local.jar"

    # Build a dataset name based on the branch name and the git hash of the most recent commit on this branch.
    # Dataset names must be alphanumeric and underscores only. Convert any dashes to underscores, then delete
    # any remaining characters that are not alphanumeric or underscores.
    dataset="$(echo ~{dataset_prefix}_${branch}_${hash}_~{dataset_suffix} | tr '-' '_' | tr -c -d '[:alnum:]_')"

    bq --apilog=false mk --project_id="gvs-internal" "$dataset"

    # add labels for DSP Cloud Cost Control Labeling and Reporting
    bq --apilog=false update --set_label service:gvs gvs-internal:$dataset
    bq --apilog=false update --set_label team:variants gvs-internal:$dataset
    bq --apilog=false update --set_label environment:dev gvs-internal:$dataset
    bq --apilog=false update --set_label managedby:build_gatk_jar_and_create_dataset gvs-internal:$dataset

    echo -n "$dataset" > dataset.txt
  >>>

  output {
    Boolean done = true
    File jar = glob("gatk/build/libs/*-SNAPSHOT-local.jar")[0]
    String dataset_name = read_string("gatk/dataset.txt")
    File monitoring_log = "monitoring.log"
  }

  runtime {
    docker: cloud_sdk_slim_docker
    disks: "local-disk 500 HDD"
  }
}

task TerminateWorkflow {
  input {
    # Intentionally unused: this input exists solely to enforce task ordering - the upstream task's `done` output
    # is passed here to prevent this task from running until the upstream task has completed.
    #@ except: UnusedInput
    Boolean go = true
    String message
    String basic_docker
  }
  meta {
    # Definitely do not call cache this!
    volatile: true
  }

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    # Cromwell writes the message to a file verbatim, so bash never parses it. A heredoc does not survive here: a
    # multi-line message stops Cromwell from stripping the command's indentation, leaving the closing delimiter
    # indented and unrecognized, and the script then dies with a syntax error before printing anything.
    # cat the file to stderr as this task is going to fail due to the exit 1.
    cat ~{write_lines([message])} >&2
    exit 1
  >>>

  runtime {
    docker: basic_docker
    memory: "1 GB"
    disks: "local-disk 10 HDD"
    preemptible: 3
    cpu: 1
  }

  output {
    Boolean done = true
  }
}

task ScaleXYBedValues {
    input {
        # Intentionally unused: this input exists solely to enforce task ordering - the upstream task's `done` output
        # is passed here to prevent this task from running until the upstream task has completed.
        #@ except: UnusedInput
        Boolean go = true
        File interval_weights_bed
        Float x_bed_weight_scaling
        Float y_bed_weight_scaling
        String variants_docker
    }
    meta {
        # Not `volatile: true` since there shouldn't be a need to re-run this if there has already been a successful execution.
    }
    File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        bash ~{monitoring_script} > monitoring.log &

        python3 /app/scale_xy_bed_values.py \
            --input ~{interval_weights_bed} \
            --output "interval_weights_xy_scaled.bed" \
            --xscale ~{x_bed_weight_scaling} \
            --yscale ~{y_bed_weight_scaling} \
    >>>

    output {
        File xy_scaled_bed = "interval_weights_xy_scaled.bed"
        Boolean done = true
        File monitoring_log = "monitoring.log"
    }

    runtime {
        docker: variants_docker
        maxRetries: 3
        memory: "7 GB"
        preemptible: 3
        cpu: 2
        disks: "local-disk 500 HDD"
    }
}

task GetNumSamplesLoaded {
  input {
    String fq_sample_table
    String project_id
    # Intentionally unused: passed solely to bust WDL call-caching when the referenced BigQuery table has been modified.
    #@ except: UnusedInput
    String sample_table_timestamp
    Boolean control_samples = false
    String cloud_sdk_docker
  }
  meta {
    # Not `volatile: true` since there shouldn't be a need to re-run this if there has already been a successful execution.
  }
  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    echo "project_id = ~{project_id}" > ~/.bigqueryrc
    # bq query --max_rows check: ok one row
    bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false '

      SELECT COUNT(*) FROM `~{fq_sample_table}` WHERE
        is_loaded = true AND
        withdrawn IS NULL AND
        is_control = ~{control_samples}

    ' | sed 1d
  >>>

  output {
    Int num_samples = read_int(stdout())
    File monitoring_log = "monitoring.log"
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 10 HDD"
    preemptible: 3
    cpu: 1
  }
}

task ValidateSampleNamesInSampleInfoTable {
  input {
    File sample_names_file
    String fq_sample_table
    String project_id
    String dataset_name
    String cloud_sdk_docker
  }
  meta {
    # because this is being used to determine if the data has changed, never use call cache
    volatile: true
    description: "Validates that all sample names in the input file exist in the fq_sample_table and are not withdrawn."
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    echo "project_id = ~{project_id}" > ~/.bigqueryrc

    # Name a temporary table with the input sample names
    TEMP_TABLE="temp_sample_validation_${RANDOM}"

    # Upload sample names to a temporary BQ table
    bq --apilog=false load --project_id=~{project_id} \
      --autodetect \
      --source_format=CSV \
      --replace \
      ~{dataset_name}.${TEMP_TABLE} \
      ~{sample_names_file} \
      sample_name:STRING

    # Set expiration on temp table to 1 hour
    bq --apilog=false update --expiration 3600 ~{project_id}:~{dataset_name}.${TEMP_TABLE}

    # Find sample names that are NOT in the fq_sample_table
    # bq query --max_rows check: enlarged max rows in case we get a lot of missing samples
    bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false --max_rows=1000000 "
      SELECT DISTINCT input.sample_name
      FROM ~{project_id}.~{dataset_name}.${TEMP_TABLE} AS input
      LEFT JOIN \`~{fq_sample_table}\` AS samples
      ON input.sample_name = samples.sample_name
      WHERE samples.sample_name IS NULL
      " | sed 1d > missing_samples.txt

    # Now check if any of the input sample names are listed as withdrawn in the sample table

    # bq query --max_rows check: enlarged max rows in case we get a lot of missing samples
    bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false --max_rows=1000000 "
      SELECT DISTINCT input.sample_name
      FROM ~{project_id}.~{dataset_name}.${TEMP_TABLE} AS input
      JOIN \`~{fq_sample_table}\` AS samples
      ON input.sample_name = samples.sample_name
      WHERE samples.withdrawn IS NOT NULL
      " | sed 1d > withdrawn_samples.txt

    # Check if any samples are missing or are withdrawn
    if [ -s missing_samples.txt ] || [ -s withdrawn_samples.txt ]; then
      if [ -s missing_samples.txt ]; then
        echo "ERROR: The following sample names were not found in ~{fq_sample_table}:"
        cat missing_samples.txt
      fi
      if [ -s withdrawn_samples.txt ]; then
        echo "ERROR: The following sample names are listed as withdrawn in ~{fq_sample_table}:"
        cat withdrawn_samples.txt
      fi

      echo "ERROR: Sample name validation failed."
      exit 1
    fi

    echo "All sample names validated successfully"
  >>>

  output {
    Boolean done = true
    File monitoring_log = "monitoring.log"
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 500 SSD"
    preemptible: 3
    cpu: 1
  }
}

task CountSuperpartitions {
    meta {
        description: "Return the number of superpartitions based on the number of vet_% tables in `INFORMATION_SCHEMA.PARTITIONS`."
        # Definitely don't cache this, the values can change while the inputs to this task will not!
        volatile: true
    }
    input {
        String project_id
        String dataset_name
        String cloud_sdk_docker
    }
    File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        bash ~{monitoring_script} > monitoring.log &

        # bq query --max_rows check: ok one row
        bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false '

            SELECT COUNT(*) FROM `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.TABLES`
                WHERE REGEXP_CONTAINS(table_name, "^vet_[0-9]+$")

        ' | sed 1d > num_superpartitions.txt
    >>>
    runtime {
        docker: cloud_sdk_docker
        disks: "local-disk 500 HDD"
    }
    output {
        Int num_superpartitions = read_int('num_superpartitions.txt')
        File monitoring_log = "monitoring.log"
    }
}

task ValidateFilterSetName {
    input {
        # Intentionally unused: this input exists solely to enforce task ordering - the upstream task's `done` output
        # is passed here to prevent this task from running until the upstream task has completed.
        #@ except: UnusedInput
        Boolean go = true
        String project_id
        String fq_filter_set_info_table
        String filter_set_name
        String cloud_sdk_docker
    }
    meta {
        # Not `volatile: true` since there shouldn't be a need to re-run this if there has already been a successful execution.
    }

    # add labels for DSP Cloud Cost Control Labeling and Reporting
    String bq_labels = "--label service:gvs --label team:variants --label managedby:gvs_utils"
    File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        bash ~{monitoring_script} > monitoring.log &

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # bq query --max_rows check: enlarged max rows in case we get a lot of filter names
        OUTPUT=$(bq --apilog=false --project_id=~{project_id} --format=csv query --max_rows 1000000 --use_legacy_sql=false ~{bq_labels} 'SELECT filter_set_name as available_filter_set_names FROM `~{fq_filter_set_info_table}` GROUP BY filter_set_name')
        FILTERSETS=${OUTPUT#"available_filter_set_names"}

        if [[ $FILTERSETS =~ "~{filter_set_name}" ]]; then
            echo "Filter set name '~{filter_set_name}' found."
        else
            echo "ERROR: '~{filter_set_name}' is not an existing filter_set_name. Available in ~{fq_filter_set_info_table} are"
            echo $FILTERSETS
            exit 1
        fi
    >>>
    output {
        Boolean done = true
        File monitoring_log = "monitoring.log"
    }

    runtime {
        docker: cloud_sdk_docker
        memory: "3 GB"
        disks: "local-disk 500 HDD"
        preemptible: 3
        cpu: 1
    }
}

task IsVETS {
  input {
    String project_id
    String fq_filter_set_info_table
    String filter_set_name
    String cloud_sdk_docker
  }
  meta {
    # Not `volatile: true` since there shouldn't be a need to re-run this if there has already been a successful execution.
  }

  # add labels for DSP Cloud Cost Control Labeling and Reporting
  String bq_labels = "--label service:gvs --label team:variants --label managedby:gvs_utils"

  String is_vets_file = "is_vets_file.txt"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    echo "project_id = ~{project_id}" > ~/.bigqueryrc

    # bq query --max_rows check: ok one row
    bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false ~{bq_labels} \
    'BEGIN
      SELECT COUNT(1) AS counted FROM `~{fq_filter_set_info_table}` WHERE filter_set_name = "~{filter_set_name}"
          AND calibration_sensitivity IS NOT NULL;
    EXCEPTION WHEN ERROR THEN
       SELECT "0" AS counted ;
    END' | tail -1 > vets_count_file.txt
    VETS_COUNT=`cat vets_count_file.txt`


    # bq query --max_rows check: ok one row
    bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false ~{bq_labels} \
      'SELECT COUNT(1) FROM `~{fq_filter_set_info_table}` WHERE filter_set_name = "~{filter_set_name}"
      AND vqslod IS NOT NULL' | tail -1 > vqsr_count_file.txt
    VQSR_COUNT=`cat vqsr_count_file.txt`

    if [[ $VETS_COUNT != "0" ]]; then
      echo "Found $VETS_COUNT rows with calibration_sensitivity defined"
      if [[ $VQSR_COUNT != "0" ]]; then
        echo "Found $VQSR_COUNT rows with vqslod defined"
        echo "ERROR - can't have both defined for a filter_set"
        exit 1
      fi
      echo "true" > ~{is_vets_file}
    elif [[ $VQSR_COUNT != "0" ]]; then
      echo "Found $VQSR_COUNT rows with vqslod defined"
      echo "false" > ~{is_vets_file}
    else
      echo "Found NO rows with either calibration_sensitivity or vqslod defined"
      exit 1
    fi

  >>>
  output {
    Boolean is_vets = read_boolean(is_vets_file)
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 500 HDD"
    preemptible: 3
    cpu: 1
  }
}

task IsUsingCompressedReferences {
  input {
    String query_project_id
    String dest_project_id
    String dataset_name
    # Intentionally unused: passed solely to bust WDL call-caching when the referenced BigQuery table has been modified.
    #@ except: UnusedInput
    String ref_table_timestamp
    String cloud_sdk_docker
  }
  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    # bq query --max_rows check: ok one row
    bq --apilog=false query --project_id=~{query_project_id} --format=csv --use_legacy_sql=false '
      SELECT
        column_name
      FROM
        `~{dest_project_id}.~{dataset_name}.INFORMATION_SCHEMA.COLUMNS`
      WHERE
        table_name = "ref_ranges_001"
      AND (column_name = "location" OR column_name = "packed_ref_data") ' | sed 1d > column_name.txt

    # grep will return non-zero if the "query" term is not found and we don't want to fail the task for that.
    set +o errexit

    grep packed_ref_data column_name.txt
    rc=$?
    if [[ $rc -eq 0 ]]
    then
      ret=true
    else
      grep location column_name.txt
      rc=$?
      if [[ $rc -eq 0 ]]
      then
        ret=false
      else
        echo "Did not find either expected column name 'location' or 'packed_ref_data' in ref_ranges_001 table." 1>&2
        exit 1
      fi
    fi
    set -o errexit

    echo $ret > ret.txt
  >>>

  output {
    Boolean is_using_compressed_references = read_boolean("ret.txt")
    File column_name = "column_name.txt"
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 500 HDD"
    preemptible: 3
    cpu: 1
  }
}

# Decides whether this ingest computes VRS allele IDs, from the dataset as well as the flag.
#
# A dataset either carries VRS IDs for every sample or for none, and the vrs_allele_ids column on its vet
# tables records which: a VRS-on ingest creates vet tables with the column, a VRS-off ingest without it. So:
#   - no vet tables yet (a new dataset): the flag decides, and unset means off;
#   - vet tables with the column: VRS is on. An unset flag follows the dataset; false fails;
#   - vet tables without the column: VRS is off. An unset flag follows the dataset; true fails,
#     since the Parquet load cannot add the column (adding IDs to an existing dataset is VS-2064);
#   - vet tables that disagree with each other: fails.
# Failing on a contradiction, rather than overriding it, keeps an operator from getting the opposite of
# what they asked for without noticing: VRS-off rows loaded into a VRS dataset would load silently, with
# empty vrs_allele_ids. GvsAssignIds runs this before assigning sample IDs, and GvsImportGenomes runs it
# again before loading, so calling GvsImportGenomes directly is checked too.
task ResolveEnableVrsIds {
  input {
    String project_id
    String dataset_name
    Boolean? enable_vrs_ids
    # Intentionally unused: this input exists solely to enforce task ordering - the upstream task's `done` output
    # is passed here to prevent this task from running until the upstream task has completed.
    #@ except: UnusedInput
    Boolean go = true
    String cloud_sdk_docker
  }

  String requested = if defined(enable_vrs_ids) then (if select_first([enable_vrs_ids]) then "true" else "false") else "unset"

  meta {
    description: "Resolves enable_vrs_ids against the dataset's vet tables, failing if the flag contradicts the dataset."
    volatile: true
  }

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    echo "project_id = ~{project_id}" > ~/.bigqueryrc

    # One row per vet table: its name, and whether it has the vrs_allele_ids column.
    bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false --max_rows=10000 '
      SELECT
        t.table_name,
        c.column_name IS NOT NULL AS has_vrs_allele_ids
      FROM
        `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.TABLES` t
      LEFT JOIN (
        SELECT table_name, column_name
        FROM `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.COLUMNS`
        WHERE column_name = "vrs_allele_ids") c
      USING (table_name)
      WHERE
        REGEXP_CONTAINS(t.table_name, r"^vet_[0-9]{3}$")
      ORDER BY t.table_name ' | sed 1d > vet_tables.csv

    awk -F, '$2 == "true"  {print $1}' vet_tables.csv > with_column.txt
    awk -F, '$2 == "false" {print $1}' vet_tables.csv > without_column.txt
    with=$(wc -l < with_column.txt | tr -d ' ')
    without=$(wc -l < without_column.txt | tr -d ' ')
    requested="~{requested}"
    where="'~{project_id}:~{dataset_name}'"

    # Turn off xtrace so the messages below are easy to read in the task log.
    set +o xtrace
    if [ "${with}" -gt 0 ] && [ "${without}" -gt 0 ]; then
      echo "ERROR: the vet tables in ${where} disagree on whether the dataset carries VRS IDs." >&2
      echo "With the vrs_allele_ids column:" >&2
      sed 's/^/    /' with_column.txt >&2
      echo "Without it:" >&2
      sed 's/^/    /' without_column.txt >&2
      echo "A dataset carries VRS IDs for every sample or for none, so this one needs repair before any ingest." >&2
      exit 1
    elif [ "${with}" -gt 0 ]; then
      if [ "${requested}" = "false" ]; then
        echo "ERROR: enable_vrs_ids is false, but the vet tables in ${where} have the vrs_allele_ids column," >&2
        echo "so this dataset carries VRS IDs. Ingesting without them would load these samples with empty" >&2
        echo "vrs_allele_ids. Leave enable_vrs_ids unset to follow the dataset, or ingest into a new dataset." >&2
        exit 1
      fi
      resolved=true
      reason="its vet tables have the vrs_allele_ids column"
    elif [ "${without}" -gt 0 ]; then
      if [ "${requested}" = "true" ]; then
        echo "ERROR: enable_vrs_ids is true, but the vet tables in ${where} have no vrs_allele_ids column," >&2
        echo "so this dataset was ingested without VRS IDs:" >&2
        sed 's/^/    /' without_column.txt >&2
        echo "Adding VRS IDs to an existing dataset is not supported yet (VS-2064). Ingest into a new dataset," >&2
        echo "or leave enable_vrs_ids unset to follow this one." >&2
        exit 1
      fi
      resolved=false
      reason="its vet tables have no vrs_allele_ids column"
    else
      if [ "${requested}" = "true" ]; then resolved=true; else resolved=false; fi
      reason="it has no vet tables yet, so enable_vrs_ids (${requested}) decides"
    fi

    echo "VRS IDs: ${resolved} for ${where}, because ${reason}."
    echo "${resolved}" > resolved_enable_vrs_ids.txt
  >>>

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    cpu: 1
    preemptible: 1
    # Retries a transient BigQuery error. A contradiction fails the same way each time, in seconds.
    maxRetries: 3
    disks: "local-disk 100 HDD"
  }

  output {
    Boolean resolved_enable_vrs_ids = read_boolean("resolved_enable_vrs_ids.txt")
    Boolean done = true
  }
}

task GetExtractVetTableVersion {
  input {
    String query_project
    String data_project
    String dataset_name
    String table_name
    String cloud_sdk_docker
  }
  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    # bq query --max_rows check: ok one row
    bq --apilog=false query --project_id=~{query_project} --format=csv --use_legacy_sql=false '
      SELECT
        count(1)
      FROM
        `~{data_project}.~{dataset_name}.INFORMATION_SCHEMA.COLUMNS`
      WHERE
        table_name = "~{table_name}" AND column_name = "call_PS" ' | sed 1d > count.txt

    count=$(cat count.txt)
    echo COUNT ${count}
    if [[ $count -eq 1 ]]
    then
      echo "Found a column named 'call_PS' in ~{table_name} - thus this is version V2"
      echo "V2" > version_file.txt
    elif [[ $count -eq 0 ]]
    then
      echo "Did NOT Find a column named 'call_PS' in ~{table_name} - thus this is version V1"
      echo "V1" > version_file.txt
    else
      echo "Unexpected count ($count) for column name 'call_PS' in ~{table_name}"
      exit 1;
    fi
  >>>

  output {
    String version = read_string("version_file.txt")
    File count_file = "count.txt"
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 100 HDD"
    preemptible: 3
    cpu: 1
  }
}

task DoesTableExist {
  input {
    String project_id
    String dataset_name
    String table_name
    String cloud_sdk_docker
  }
  meta {
    # It's likely that this doesn't need to be volatile, but being conservative.
    volatile: true
  }

  # add labels for DSP Cloud Cost Control Labeling and Reporting
  String bq_labels = "--label service:gvs --label team:variants --label managedby:gvs_utils"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    # Check if table exists using INFORMATION_SCHEMA
    set +o errexit
    bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false ~{bq_labels} \
      'SELECT COUNT(*) as table_exists FROM `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.TABLES` WHERE table_name = "~{table_name}"' > table_check.txt 2>error_log.txt
    query_exit_code=$?
    set -o errexit

    if [[ $query_exit_code -eq 0 ]]; then
      # Query succeeded, check the result
      table_count=$(tail -1 table_check.txt)
      if [[ "$table_count" == "1" ]]; then
        echo "true" > table_exists.txt
        echo "Table ~{dataset_name}.~{table_name} exists"
      else
        echo "false" > table_exists.txt
        echo "Table ~{dataset_name}.~{table_name} does not exist"
      fi
    else
      # Query failed (likely dataset doesn't exist)
      echo "false" > table_exists.txt
      echo "Table ~{dataset_name}.~{table_name} does not exist (dataset may not exist)"
    fi
  >>>
  output {
    Boolean table_exists = read_boolean("table_exists.txt")
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 500 HDD"
    preemptible: 3
    cpu: 1
  }
}

task IndexVcf {
    input {
        File input_vcf

        Int memory_mb = 7500
        Int disk_size_gb = ceil(2 * size(input_vcf, "GiB")) + 200
        String gatk_docker
    }
    parameter_meta {
      input_vcf: {
        localization_optional: true
      }
  }

    File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

    Int command_mem = memory_mb - 1000
    Int max_heap = memory_mb - 500

    String local_file = basename(input_vcf)
    Boolean is_compressed = (sub(local_file, ".*\\.", "") == "gz") || (sub(local_file, ".*\\.", "") == "bgz")
    String index_extension = if is_compressed then ".tbi" else ".idx"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        bash ~{monitoring_script} > monitoring.log &

        gatk --java-options "-Xms~{command_mem}m -Xmx~{max_heap}m" \
            IndexFeatureFile \
            -I ~{input_vcf} \
            -O "~{local_file}~{index_extension}"
    >>>

    runtime {
        docker: gatk_docker
        cpu: 1
        memory: "${memory_mb} MiB"
        disks: "local-disk ${disk_size_gb} HDD"
        bootDiskSizeGb: 15
        preemptible: 3
    }

    output {
        File output_vcf_index = "~{local_file}~{index_extension}"
        File monitoring_log = "monitoring.log"
    }
}

task SelectVariants {
    input {
        File input_vcf
        File input_vcf_index
        File? interval_list
        String? type_to_include
        Boolean exclude_filtered = false
        String output_basename

        Int memory_gib = 15
        Int overhead_memory_gib = 3
        Int disk_size_gb = ceil(3 * (size(input_vcf, "GiB") + size(input_vcf_index, "GiB"))) + 500
        String gatk_docker
    }

    parameter_meta {
        input_vcf: {
            localization_optional: true
        }
        input_vcf_index: {
            localization_optional: true
        }
    }
    File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

    String vcf_name = basename(input_vcf)
    Boolean is_compressed = basename(vcf_name, "gz") != vcf_name
    String output_vcf_name = output_basename + if is_compressed then ".vcf.gz" else ".vcf"
    String output_vcf_index_name = output_basename + if is_compressed then ".vcf.gz.tbi" else ".vcf.idx"

    command <<<
      # Prepend date, time and pwd to xtrace log entries.
      PS4='\D{+%F %T} \w $ '
      set -o errexit -o nounset -o pipefail -o xtrace

      bash ~{monitoring_script} > monitoring.log &

      # This tool may get invoked with "Retry with more memory" with a different amount of memory than specified in
      # the input `memory_gib`. If so, use the memory-related environment variables rather than the `memory_gib` input.
      # But also be prepared if those memory-related variables are not set and fall back to using `memory_gib`.
      # https://support.terra.bio/hc/en-us/articles/4403215299355-Out-of-Memory-Retry
      if [[ -z "${MEM_UNIT:-}" ]]
      then
        memory_mb=$(python3 -c "from math import floor; print(floor((~{memory_gib} - ~{overhead_memory_gib}) * 1000))")
      elif [[ ${MEM_UNIT} == "GB" ]]
      then
        memory_mb=$(python3 -c "from math import floor; print(floor((${MEM_SIZE} - ~{overhead_memory_gib}) * 1000))")
      else
        echo "Unexpected memory unit: ${MEM_UNIT}" 1>&2
      exit 1
      fi

      gatk --java-options "-Xmx${memory_mb}m" \
        SelectVariants \
          -V ~{input_vcf} \
          ~{"-L " + interval_list} \
          ~{"--select-type-to-include " + type_to_include} \
          ~{true="--exclude-filtered true" false="" exclude_filtered} \
          -O ~{output_vcf_name}
    >>>

    runtime {
        docker: gatk_docker
        cpu: 1
        memory: "${memory_gib} GiB"
        disks: "local-disk ${disk_size_gb} HDD"
        bootDiskSizeGb: 15
        preemptible: 3
        maxRetries: 3
        noAddress: true
    }

    output {
        File output_vcf = output_vcf_name
        File output_vcf_index = output_vcf_index_name
        File monitoring_log = "monitoring.log"
    }
}

task PadIntervalList {
  input {
    File interval_list_file
    Int padding_size
    String output_basename

    Int memory_mb = 3000
    Int disk_size_gb = ceil(2 * size(interval_list_file, "GiB")) + 200
    String gatk_docker
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  Int command_mem = memory_mb - 1000
  Int max_heap = memory_mb - 500

  String padded_interval_list_filename = output_basename + ".interval_list"

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    gatk --java-options "-Xms~{command_mem}m -Xmx~{max_heap}m" \
      IntervalListTools \
        --INPUT ~{interval_list_file} \
        --PADDING ~{padding_size} \
        --OUTPUT ~{padded_interval_list_filename} \
        --UNIQUE true
  >>>

  runtime {
    docker: gatk_docker
    cpu: 1
    memory: "${memory_mb} MiB"
    disks: "local-disk ${disk_size_gb} HDD"
    bootDiskSizeGb: 15
    preemptible: 3
    noAddress: true
  }

  output {
    File padded_interval_list_file = padded_interval_list_filename
    File monitoring_log = "monitoring.log"
  }
}

task MergeJSONs {
    input {
        Array[File] input_files
        String variants_docker
    }

    File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

    command <<<
      # Prepend date, time and pwd to xtrace log entries.
      PS4='\D{+%F %T} \w $ '
      set -o errexit -o nounset -o pipefail -o xtrace

      bash ~{monitoring_script} > monitoring.log &

      # Join all JSON array files into a single JSON array file.
      jq --slurp 'add' ~{sep=' ' input_files} > output.json

      # Also output TSV. The code below is adjusted for JSON vs JSONL input format:
      # https://gist.github.com/sloanlance/6b648e51c3c2a69ae200c93c6a310cb6#first-row-keys-only
      jq --raw-output '(.[0] | keys_unsorted) as $keys | $keys, map([.[ $keys[] ]|tostring])[] | @tsv' output.json > output.tsv
    >>>

    runtime {
      docker: variants_docker
    }

    output {
      File merged_json = "output.json"
      File merged_tsv = "output.tsv"
      File monitoring_log = "monitoring.log"
    }
}

task MergeTsvs {
    input {
        Array[File] input_files
        String output_file_name
        String basic_docker
    }

    File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

    command <<<
      # Prepend date, time and pwd to xtrace log entries.
      PS4='\D{+%F %T} \w $ '
      set -o errexit -o nounset -o pipefail -o xtrace

      bash ~{monitoring_script} > monitoring.log &

      echo -n > ~{output_file_name}
      for f in ~{sep=' ' input_files}
      do
        cat $f >> ~{output_file_name}
      done
    >>>

    runtime {
      docker: basic_docker
    }

    output {
      File output_file = output_file_name
      File monitoring_log = "monitoring.log"
    }

}

task SummarizeTaskMonitorLogs {
    input {
        Array[File] inputs
        String variants_docker
        File log_fofn = write_lines(inputs)
    }
    parameter_meta {
        inputs: {
            localization_optional: true
        }
    }

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        python3 /app/summarize_task_monitor_logs.py --fofn_input ~{log_fofn} \
            --output monitoring_summary.txt
    >>>

    runtime {
        docker: variants_docker
        memory: "1 GB"
        preemptible: 3
        cpu: 1
        disks: "local-disk 100 HDD"
    }
    output {
        File monitoring_summary = "monitoring_summary.txt"
    }
}

# Note - this task should probably live in GvsCreateFilterSet, but I moved it here when I was refactoring VQSR out of
# GvsCreateFilterSet (in order to avoid a circular dependency)
# When VQSR is removed entirely, consider putting this task back in GvsCreateFilterSet
task PopulateFilterSetInfo {
  input {
    String filter_set_name
    String filter_schema
    String fq_filter_set_info_destination_table
    Boolean useVQSR = false

    File snp_recal_file
    File snp_recal_file_index
    File indel_recal_file
    File indel_recal_file_index

    String project_id

    Int memory_mb = 7500
    Int disk_size_gb = ceil(3 * (size(snp_recal_file, "GiB") +
                                 size(snp_recal_file_index, "GiB") +
                                 size(indel_recal_file, "GiB") +
                                 size(indel_recal_file_index, "GiB"))) + 500
    String gatk_docker
    File? gatk_override
  }
  meta {
    # Not `volatile: true` since there shouldn't be a need to re-run this if there has already been a successful execution.
  }

  File monitoring_script = "gs://gvs_quickstart_storage/cromwell_monitoring_script.sh"

  Int command_mem = memory_mb - 1000
  Int max_heap = memory_mb - 500

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    bash ~{monitoring_script} > monitoring.log &

    export GATK_LOCAL_JAR=~{default="/root/gatk.jar" gatk_override}

    echo "Creating SNPs recalibration file"
    gatk --java-options "-Xms~{command_mem}m -Xmx~{max_heap}m" \
      CreateFilteringFiles \
        --ref-version 38 \
        --filter-set-name ~{filter_set_name} \
        -mode SNP \
        --use-vqsr ~{useVQSR} \
        -V ~{snp_recal_file} \
        -O ~{filter_set_name}.snps.recal.tsv

    echo "Creating INDELs recalibration file"
    gatk --java-options "-Xms~{command_mem}m -Xmx~{max_heap}m" \
      CreateFilteringFiles \
        --ref-version 38 \
        --filter-set-name ~{filter_set_name} \
        -mode INDEL \
        --use-vqsr ~{useVQSR} \
        -V ~{indel_recal_file} \
        -O ~{filter_set_name}.indels.recal.tsv

    # merge into a single file
    echo "Merging SNP + INDELs"
    cat ~{filter_set_name}.snps.recal.tsv ~{filter_set_name}.indels.recal.tsv | grep -v filter_set_name | grep -v "#"  > ~{filter_set_name}.filter_set_load.tsv

    # BQ load likes a : instead of a . after the project
    bq_table=$(echo ~{fq_filter_set_info_destination_table} | sed s/\\./:/)

    echo "Loading combined TSV into ~{fq_filter_set_info_destination_table}"
    bq --apilog=false load --project_id=~{project_id} --skip_leading_rows 0 -F "tab" \
      --range_partitioning=location,0,26000000000000,6500000000 \
      --clustering_fields=location \
      --schema "~{filter_schema}" \
      ${bq_table} \
      ~{filter_set_name}.filter_set_load.tsv
  >>>

  runtime {
    docker: gatk_docker
    memory: "${memory_mb} MiB"
    disks: "local-disk ~{disk_size_gb} HDD"
    bootDiskSizeGb: 15
    preemptible: 0
    cpu: 1
  }

  output {
    File monitoring_log = "monitoring.log"
  }
}

task CopyFile {
  input {
    File input_file
    String output_gcs_dir
    Boolean allow_overwrite = false
    String cloud_sdk_docker
  }
  parameter_meta {
    input_file: {
      localization_optional: true
    }
  }

  String base_filename = basename(input_file)

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    # Drop trailing slash if one exists
    OUTPUT_GCS_DIR=$(echo ~{output_gcs_dir} | sed 's/\/$//')

    OUTPUT_PATH=${OUTPUT_GCS_DIR}/~{base_filename}
    if [[ ~{allow_overwrite} = 'false' ]]; then
    # gsutil ls will return non-zero if the file does not exist - we don't want to fail the task for that
      set +o errexit

      # Test if file exists
      gsutil ls $OUTPUT_PATH > the_output.txt
      rc=$?
      if [[ $rc -eq 0 ]]; then
        echo "Output file $OUTPUT_PATH already exists and 'allow_overwrite' flag is set to false"
        exit 1
      fi
      set -o errexit
    fi

    gsutil cp ~{input_file} ${OUTPUT_GCS_DIR}/
    echo $OUTPUT_PATH > output_file_path.txt
  >>>
  output {
    String output_file_path = read_string("output_file_path.txt")
  }

  runtime {
    docker: cloud_sdk_docker
    memory: "3 GB"
    disks: "local-disk 100 HDD"
    preemptible: 3
    cpu: 1
  }
}

task GetHailScripts {
    input {
        String variants_docker
    }
    meta {
        # OK to cache this as the scripts are drawn from the stringified Docker image and as long as that stays the same
        # the script content should also stay the same.
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        # Not sure why this is required but without it:
        # Absolute path /app/run_in_hail_cluster.py doesn't appear to be under any mount points: local-disk 10 SSD

        mkdir app
        cp /app/*.py app
    >>>
    output {
        File run_in_hail_cluster_script = "app/run_in_hail_cluster.py"
        File run_in_existing_hail_cluster_script = "app/run_in_existing_hail_cluster.py"
        File hail_gvs_import_script = "app/hail_gvs_import.py"
        File hail_gvs_util_script = "app/hail_gvs_util.py"
        File merge_and_rescore_script = "app/merge_and_rescore_vdses.py"
        File gvs_import_script = "app/import_gvs.py"
        File gvs_import_ploidy_script = "app/import_gvs_ploidy.py"
        File create_vat_inputs_script = "app/create_vat_inputs.py"
        File hail_create_vat_inputs_script = "app/hail_create_vat_inputs.py"
        File hail_create_participant_mapping_inputs_script = "app/hail_create_participant_mapping_inputs.py"
        File vds_validation_script = "app/vds_validation.py"
        File remove_samples_from_vds_script = "app/remove_samples_from_vds.py"
        File vds_dropout_scan_script = "app/vds_dropout_scan.py"
        File vds_dropout_detect_script = "app/vds_dropout_detect.py"
    }
    runtime {
        docker: variants_docker
    }
}
