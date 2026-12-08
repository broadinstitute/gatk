version 1.0

import "GvsUtils.wdl" as Utils

workflow GvsPrepareCallset {
  input {
    # Intentionally unused: this input exists solely to enforce task ordering - the upstream task's `done` output
    # is passed here to prevent this task from running until the upstream task has completed.
    #@ except: UnusedInput
    Boolean go = true
    String project_id
    String dataset_name

    # true for control samples only, false for participant samples only
    Boolean control_samples = false

    String call_set_identifier

    String extract_table_prefix = call_set_identifier
    Boolean enable_extract_table_ttl = true
    String query_project = project_id
    String destination_project = project_id
    String destination_dataset = dataset_name
    String fq_temp_table_dataset = "~{destination_project}.~{destination_dataset}" # This only gets used if we have a file of sample names

    Array[String]? query_labels
    File? sample_names_to_extract
    Boolean only_output_vet_tables = false
    Boolean write_cost_to_db = true
    String? basic_docker
    String? gatk_docker
    String? cloud_sdk_docker
    String? variants_docker
    String? git_branch_or_tag
    String? git_hash
    File? interval_list
    Int interval_list_padding = 1000

    # When true, export the cohort's ref_ranges and vet rows to Parquet under `parquet_extract_directory`, instead of
    # populating the __REF_DATA and __VET_DATA tables. Each stream is one export across every table the cohort
    # touches, sorted by (location, sample_id), written to ref_ranges/ref_ranges_000/ and vet/vet_000/. The
    # __SAMPLES table is still created. `parquet_extract_directory` is required in that case and must be empty or not
    # yet exist. After the export, CreateParquetExtractManifest records every file's location range in
    # <parquet_extract_directory>/parquet_extract_manifest.tsv, which GvsExtractCallset reads.
    Boolean parquet_extract = false
    String? parquet_extract_directory
    # A GATK jar to use in place of the one in gatk_docker. Only CreateParquetExtractManifest runs GATK.
    File? gatk_override
  }

  String full_extract_prefix = if (control_samples) then "~{extract_table_prefix}_controls" else extract_table_prefix
  String fq_refvet_dataset = "~{project_id}.~{dataset_name}"
  String fq_sample_mapping_table = "~{project_id}.~{dataset_name}.sample_info"
  String fq_destination_dataset = "~{destination_project}.~{destination_dataset}"

  if (!defined(git_hash) || !defined(variants_docker) || !defined(basic_docker) || !defined(gatk_docker) || !defined(cloud_sdk_docker)) {
    call Utils.GetToolVersions {
      input:
        git_branch_or_tag = git_branch_or_tag,
    }
  }

  String effective_basic_docker = select_first([basic_docker, GetToolVersions.basic_docker])
  String effective_gatk_docker = select_first([gatk_docker, GetToolVersions.gatk_docker])
  String effective_variants_docker = select_first([variants_docker, GetToolVersions.variants_docker])
  String effective_cloud_sdk_docker = select_first([cloud_sdk_docker, GetToolVersions.cloud_sdk_docker])
  String effective_git_hash = select_first([git_hash, GetToolVersions.git_hash])

  if (interval_list_padding < 0) {
    call Utils.TerminateWorkflow as NoNegativeIntervalListPaddingAllowed {
      input:
        message = "`interval_list_padding` must be >= 0, exiting!",
        basic_docker = effective_basic_docker,
    }
  }

  call Utils.GetBQTableLastModifiedDatetime as RefTableDatetimeCheck {
    input:
      project_id = project_id,
      fq_table = "~{project_id}.~{dataset_name}.ref_ranges_001",
      cloud_sdk_docker = effective_cloud_sdk_docker,
  }

  call Utils.IsUsingCompressedReferences {
    input:
      query_project_id = query_project,
      dest_project_id =  destination_project,
      dataset_name = dataset_name,
      ref_table_timestamp = RefTableDatetimeCheck.last_modified_timestamp,
      cloud_sdk_docker = effective_cloud_sdk_docker,
  }

  call Utils.GetExtractVetTableVersion {
    input:
      query_project = query_project,
      data_project = project_id,
      dataset_name = dataset_name,
      table_name = "vet_001",
      cloud_sdk_docker = effective_cloud_sdk_docker,
  }

  if (defined(interval_list) && interval_list_padding > 0) {
    call Utils.PadIntervalList {
      input:
        interval_list_file = select_first([interval_list]),
        padding_size = interval_list_padding,
        output_basename = "padded_intervals",
        gatk_docker = effective_gatk_docker,
    }
  }

  File? effective_interval_list = if (defined(interval_list) && interval_list_padding > 0) then PadIntervalList.padded_interval_list_file else interval_list

  call PrepareRangesCallsetTask {
    input:
      call_set_identifier             = call_set_identifier,
      destination_cohort_table_prefix = full_extract_prefix,
      sample_names_to_extract         = sample_names_to_extract,
      query_project                   = query_project,
      query_labels                    = query_labels,
      fq_refvet_dataset               = fq_refvet_dataset,
      fq_sample_mapping_table         = fq_sample_mapping_table,
      fq_temp_table_dataset           = fq_temp_table_dataset,
      fq_destination_dataset          = fq_destination_dataset,
      temp_table_ttl_in_hours         = 72,
      control_samples                 = control_samples,
      only_output_vet_tables          = only_output_vet_tables,
      write_cost_to_db                = write_cost_to_db,
      variants_docker                 = effective_variants_docker,
      use_compressed_references       = IsUsingCompressedReferences.is_using_compressed_references,
      vet_extract_table_version       = GetExtractVetTableVersion.version,
      enable_extract_table_ttl        = enable_extract_table_ttl,
      interval_list                   = effective_interval_list,
      parquet_extract                 = parquet_extract,
      parquet_extract_directory       = parquet_extract_directory,
  }

  if (parquet_extract) {
    call CreateParquetExtractManifest {
      input:
        go                        = PrepareRangesCallsetTask.done,
        parquet_extract_directory = parquet_extract_directory,
        gatk_docker               = effective_gatk_docker,
        gatk_override             = gatk_override,
    }
  }

  output {
    String fq_cohort_extract_table_prefix = PrepareRangesCallsetTask.fq_cohort_extract_table_prefix
    File? parquet_extract_manifest = CreateParquetExtractManifest.manifest
    String recorded_git_hash = effective_git_hash
    Boolean done = true
  }
}

task PrepareRangesCallsetTask {
  input {
    String call_set_identifier
    String destination_cohort_table_prefix
    File? sample_names_to_extract
    String query_project

    Boolean control_samples
    String fq_refvet_dataset
    String fq_sample_mapping_table
    String fq_temp_table_dataset
    String fq_destination_dataset
    Array[String]? query_labels
    Int temp_table_ttl_in_hours = 24
    Boolean only_output_vet_tables
    Boolean write_cost_to_db
    Boolean use_compressed_references
    String? vet_extract_table_version
    String variants_docker
    Boolean enable_extract_table_ttl
    File? interval_list
    Boolean parquet_extract = false
    String? parquet_extract_directory
  }
  meta {
    # All kinds of BQ reading happening in the referenced Python script.
    volatile: true
  }
  # Note the coercion of optional query_labels using select_first([expr, default])
  Array[String] query_label_args = if defined(query_labels) then prefix("--query_labels ", select_first([query_labels])) else []

  String use_sample_names_file = if (defined(sample_names_to_extract)) then 'true' else 'false'
  String sample_list_param = if (defined(sample_names_to_extract)) then '--sample_names_to_extract sample_names_file' else '--fq_cohort_sample_names ' + fq_sample_mapping_table
  String parquet_dir = select_first([parquet_extract_directory, ""])

  parameter_meta {
    sample_names_to_extract: {
      localization_optional: true
    }
  }

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

      echo ~{sample_list_param}

      PARQUET_ARGS=""
      if [ ~{parquet_extract} = 'true' ]; then
          if [ -z "~{parquet_dir}" ]; then
              echo "parquet_extract is true but parquet_extract_directory was not set" >&2
              exit 1
          fi
          # EXPORT DATA's overwrite only replaces files of the same name, so a leftover file from an earlier
          # export would sit in the middle of the sorted stream. Require an empty directory. Names ending in '/'
          # are folder placeholders (e.g. a directory created in the Cloud Console) and match '**' too; ignore them.
          LISTING=$(gcloud storage objects list "~{parquet_dir}/**" --limit=100 --format='value(name)')
          EXISTING=$(echo "${LISTING}" | grep -v '/$' | head -n 1 || true)
          if [ -n "${EXISTING}" ]; then
              echo "parquet_extract_directory ~{parquet_dir} is not empty (found ${EXISTING}); use a fresh directory" >&2
              exit 1
          fi
          PARQUET_ARGS="--parquet_extract_gcs_prefix ~{parquet_dir}"
      fi

      if [ ~{use_sample_names_file} = 'true' ]; then
          gsutil cp  ~{sample_names_to_extract} sample_names_file
      fi

      python3 /app/create_ranges_cohort_extract_data_table.py \
          --call_set_identifier ~{call_set_identifier} \
          --control_samples ~{control_samples} \
          --fq_ranges_dataset ~{fq_refvet_dataset} \
          --fq_temp_table_dataset ~{fq_temp_table_dataset} \
          --fq_destination_dataset ~{fq_destination_dataset} \
          --destination_cohort_table_prefix ~{destination_cohort_table_prefix} \
          ~{sample_list_param} \
          --query_project ~{query_project} \
          ~{sep=" " query_label_args} \
          --fq_sample_mapping_table ~{fq_sample_mapping_table} \
          --ttl ~{temp_table_ttl_in_hours} \
          ~{true="--only_output_vet_tables True" false='' only_output_vet_tables} \
          ~{true="--write_cost_to_db True" false="--write_cost_to_db ''" write_cost_to_db} \
          ~{true="--use_compressed_references True" false='' use_compressed_references} \
          ~{"--vet-ranges-extract-table-version " + vet_extract_table_version} \
          ~{true="--enable_extract_table_ttl True" false='' enable_extract_table_ttl} \
          ~{"--interval_list " + interval_list} \
          ${PARQUET_ARGS}

  >>>
  output {
    String fq_cohort_extract_table_prefix = "~{fq_destination_dataset}.~{destination_cohort_table_prefix}" # implementation detail of create_ranges_cohort_extract_data_table.py
    Boolean done = true
  }

  runtime {
    docker: variants_docker
    memory: "3 GB"
    disks: "local-disk 100 HDD"
    bootDiskSizeGb: 15
    preemptible: 0
    cpu: 1
  }
}

task CreateParquetExtractManifest {
  input {
    # Intentionally unused: this input exists solely to enforce task ordering - the export must finish first.
    #@ except: UnusedInput
    Boolean go = true
    String? parquet_extract_directory
    String gatk_docker
    File? gatk_override
    Int threads = 16
  }
  meta {
    # Reads whatever the export just wrote under the directory; never reuse an earlier result.
    volatile: true
  }

  String directory = select_first([parquet_extract_directory, ""])

  command <<<
    # Prepend date, time and pwd to xtrace log entries.
    PS4='\D{+%F %T} \w $ '
    set -o errexit -o nounset -o pipefail -o xtrace

    if [[ -z "~{directory}" ]]; then
      echo "parquet_extract is true but parquet_extract_directory was not set" >&2
      exit 1
    fi

    export GATK_LOCAL_JAR="~{default="/root/gatk.jar" gatk_override}"

    gatk --java-options "-Xmx6g" \
      CreateParquetExtractManifest \
        --parquet-directory ~{directory} \
        --threads ~{threads} \
        -O parquet_extract_manifest.tsv

    # Store the manifest with the export, where GvsExtractCallset looks for it.
    gcloud storage cp parquet_extract_manifest.tsv "~{sub(directory, "/+$", "")}/parquet_extract_manifest.tsv"
  >>>
  runtime {
    docker: gatk_docker
    memory: "8 GB"
    disks: "local-disk 10 HDD"
    bootDiskSizeGb: 15
    preemptible: 2
    maxRetries: 3
    cpu: 4
    noAddress: true
  }
  output {
    File manifest = "parquet_extract_manifest.tsv"
  }
}
