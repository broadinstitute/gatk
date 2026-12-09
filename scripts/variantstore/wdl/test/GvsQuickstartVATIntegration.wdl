version 1.0

import "../GvsUtils.wdl" as Utils
import "../../variant-annotations-table/GvsCreateVATfromVDS.wdl" as CreateVATFromVDS
import "../../variant-annotations-table/GvsValidateVAT.wdl" as ValidateVAT
import "../../variant-annotations-table/GvsCreateVrsIdTable.wdl" as CreateVrsIdTable

workflow GvsQuickstartVATIntegration {
    input {
        String git_branch_or_tag
        String? git_hash
        String reference_name = "hg38"
        Boolean use_default_dockers = false
        String truth_data_prefix
        String expected_output_prefix
        String dataset_suffix
        Boolean use_vds_as_input = true      # If true, use a VDS, otherwise use a sites only VCF.
        # Mirrors GvsQuickstartIntegration.chr20_X_Y_only: when true the callset is restricted to a few
        # contigs, so the genome-wide-only MANE catalog-utilization floor must not be enforced.
        Boolean chr20_X_Y_only = false
        String output_path
        Int split_intervals_scatter_count = 10
        String? basic_docker
        String? cloud_sdk_docker
        String? cloud_sdk_slim_docker
        String? variants_docker
        String? variants_nirvana_docker
        String? gatk_docker
        Boolean use_manual_clinvar_update = false
        # Dataproc machine types and master local SSDs for the sites-only VCF cluster (VS-2055). Left unset,
        # GvsCreateVATfromVDS's defaults apply: n2d-highmem-8 workers, an n2d-highmem-32 master, and 2 master SSDs.
        String? worker_machine_type
        String? master_machine_type
        Int? num_master_local_ssds
    }
    String project_id = "gvs-internal"

    File ancestry_path =  truth_data_prefix + "quickstart_ancestry.tsv"
    File? vds_path = if (use_vds_as_input) then truth_data_prefix + "gvs_export.vds" else none
    File? sites_only_vcf = if (!use_vds_as_input) then truth_data_prefix + "quickstart_sites_only.vcf.bgz" else none

    # WDL 1.0 trick to set a variable ('none') to be undefined.
    if (false) {
      File? none = ""
    }

    call Utils.GetToolVersions {
        input:
            git_branch_or_tag = git_branch_or_tag,
    }

    String effective_basic_docker = select_first([basic_docker, GetToolVersions.basic_docker])
    String effective_cloud_sdk_docker = select_first([cloud_sdk_docker, GetToolVersions.cloud_sdk_docker])
    String effective_cloud_sdk_slim_docker = select_first([cloud_sdk_slim_docker, GetToolVersions.cloud_sdk_slim_docker])
    String effective_variants_docker = select_first([variants_docker, GetToolVersions.variants_docker])
    String effective_variants_nirvana_docker = select_first([variants_nirvana_docker, GetToolVersions.variants_nirvana_docker])
    String effective_gatk_docker = select_first([gatk_docker, GetToolVersions.gatk_docker])
    String effective_git_hash = select_first([git_hash, GetToolVersions.git_hash])

    if (!use_default_dockers) {
      call Utils.BuildGATKJar {
        input:
          git_branch_or_tag = git_branch_or_tag,
          cloud_sdk_slim_docker = effective_cloud_sdk_slim_docker,
      }
    }

    call Utils.CreateDatasetForTest {
        input:
            git_branch_or_tag = git_branch_or_tag,
            dataset_prefix = "quickit",
            dataset_suffix = dataset_suffix,
            cloud_sdk_docker = effective_cloud_sdk_docker,
    }

    call CreateVATFromVDS.GvsCreateVATfromVDS as CreateVATFromVDS {
        input:
            project_id = project_id,
            use_tiny_dataproc_cluster = true,
            use_tiny_vep_annotation_load_runtime = true,
            dataset_name = CreateDatasetForTest.dataset_name,
            reference_name = reference_name,
            ancestry_file = ancestry_path,
            filter_set_name = "quickit",
            vds_path = vds_path,
            sites_only_vcf = sites_only_vcf,
            output_path = output_path,
            split_intervals_scatter_count = split_intervals_scatter_count,
            git_branch_or_tag = git_branch_or_tag,
            basic_docker = effective_basic_docker,
            cloud_sdk_docker = effective_cloud_sdk_docker,
            gatk_docker = effective_gatk_docker,
            variants_docker = effective_variants_docker,
            variants_nirvana_docker = effective_variants_nirvana_docker,
            use_manual_clinvar_update = use_manual_clinvar_update,
            worker_machine_type = worker_machine_type,
            master_machine_type = master_machine_type,
            num_master_local_ssds = num_master_local_ssds,
    }

    # Intentionally unused: runs for its side effect of validating the VAT; its output is not consumed downstream.
    #@ except: UnusedCall
    call ValidateVAT.GvsValidateVat {
        input:
            project_id = project_id,
            dataset_name = CreateDatasetForTest.dataset_name,
            vat_table_name = CreateVATFromVDS.vat_table_name,
            is_small_callset = true,
            is_genome_wide = !chr20_X_Y_only,
            cloud_sdk_docker = effective_cloud_sdk_docker,
            variants_docker = effective_variants_docker,
    }

    # The manually rebuilt ClinVar changes the VAT's ClinVar columns, so it has its own expected outputs alongside the
    # default ones. Kept out of `dataset_suffix`, which also names the BigQuery dataset.
    String expected_subdir_suffix = if (use_manual_clinvar_update) then "_manual_clinvar" else ""
    String expected_prefix = expected_output_prefix + dataset_suffix + expected_subdir_suffix + "/"
    # Intentionally unused: runs for its side effect of asserting test outputs match; its output is not consumed downstream.
    #@ except: UnusedCall
    call AssertIdenticalOutputs {
        input:
            actual_file = select_first([CreateVATFromVDS.final_tsv_file]),
            expected_file = expected_prefix + "vat_complete.bgz.tsv.gz",
            gatk_docker = effective_gatk_docker
    }


    # Intentionally unused: runs for its side effect of asserting BQ table size; its output is not consumed downstream.
    #@ except: UnusedCall
    call AssertTableSizeIsAsExpected {
        input:
            dataset_name = CreateDatasetForTest.dataset_name,
            project_id = project_id,
            vat_table_name = CreateVATFromVDS.vat_table_name,
            expected_output_csv = expected_prefix + "table_sizes.csv",
            cloud_sdk_docker = effective_cloud_sdk_docker,
    }

    # The public VRS ID table (VS-2060). The quickstart callset has three samples, so gvs_all_sc is 1 to 3, and a
    # threshold of 2 keeps the vids seen in all three. The IDs come from GATK's CreateVrsAlleleIds, whose agreement
    # with vrs-python is tested in CreateVrsAlleleIdsIntegrationTest, so the expected file is a regression check of
    # the workflow: vid selection, location encoding, pairing each ID with its vid, and the public file's layout.
    String output_path_with_slash = sub(output_path, "/+$", "") + "/"
    call CreateVrsIdTable.GvsCreateVrsIdTable {
        input:
            project_id = project_id,
            dataset_name = CreateDatasetForTest.dataset_name,
            vat_table_name = CreateVATFromVDS.vat_table_name,
            sample_count_threshold = 2,
            output_table_name = CreateVATFromVDS.vat_table_name + "_vrs_ids",
            output_gcs_dir = output_path_with_slash + "vrs_ids",
            output_file_basename = "quickit_vrs_ids",
            reference_name = reference_name,
            git_branch_or_tag = git_branch_or_tag,
            git_hash = effective_git_hash,
            basic_docker = effective_basic_docker,
            variants_docker = effective_variants_docker,
            gatk_docker = effective_gatk_docker,
    }

    # Intentionally unused: runs for its side effect of asserting test outputs match; its output is not consumed downstream.
    #@ except: UnusedCall
    call AssertIdenticalOutputs as AssertIdenticalVrsIds {
        input:
            actual_file = GvsCreateVrsIdTable.vrs_ids_tsv,
            expected_file = expected_prefix + "vrs_ids.tsv.gz",
            gatk_docker = effective_gatk_docker
    }

    output {
        String dataset_name = CreateDatasetForTest.dataset_name
        String recorded_git_hash = effective_git_hash
    }
}

task AssertIdenticalOutputs {
    input {
        File actual_file
        File expected_file
        String gatk_docker
    }

    Int disk_size_gb = ceil(10 * size(actual_file, "GiB") + 10 * size(expected_file, "GiB")) + 200

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        cat ~{actual_file} | gunzip | sort > actual_file.txt
        cat ~{expected_file} | gunzip | sort > expected_file.txt
        set +o errexit
        cmp actual_file.txt expected_file.txt
        rc=$?
        set -o errexit
        if [[ $rc -ne 0 ]]; then
            echo "The observed file ~{actual_file} differs from the expected ~{expected_file}!"
            exit 1;
        fi
    >>>

    runtime {
        docker: gatk_docker
        disks: "local-disk ${disk_size_gb} HDD"
    }

    output {
        Boolean done = true
    }
}

task AssertTableSizeIsAsExpected {
    meta {
        # we want to check the database each time this runs
        volatile: true
    }

    input {
        String dataset_name
        String project_id
        String vat_table_name
        File expected_output_csv
        String cloud_sdk_docker
    }

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        mkdir output

        echo "project_id = ~{project_id}" > ~/.bigqueryrc
        bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false \
            "SELECT 'vat_total' AS total_name, sum(total_billable_bytes) AS total_bytes \
            FROM \`~{dataset_name}.INFORMATION_SCHEMA.PARTITIONS\` \
            WHERE table_name = '~{vat_table_name}'" > output/table_sizes.csv

        set +o errexit
        diff -w output/table_sizes.csv ~{expected_output_csv} > differences.txt
        set -o errexit

        if [[ -s differences.txt ]]; then
            echo "Differences found:"
            cat differences.txt
            exit 1
        fi
    >>>

    runtime {
        docker: cloud_sdk_docker
        disks: "local-disk 10 HDD"
    }

    output {
        File table_sizes_output_csv = "output/table_sizes.csv"
        File differences = "differences.txt"
    }
}

