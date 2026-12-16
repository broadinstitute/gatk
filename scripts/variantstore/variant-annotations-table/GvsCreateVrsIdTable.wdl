version 1.0

# The public VRS ID table (VS-2060): one GA4GH VRS Allele ID per public variant in a VAT, computed by GATK's
# CreateVrsAlleleIds against the GVS reference, the same code and reference GVS ingest uses for vet's vrs_allele_ids
# (VS-2064), so the IDs join exactly to those. The GVS reference is the GRCh38 analysis set, which N-masks some
# sequence that RefSeq has (chr21 false duplications among others), so near masked sequence an ID can differ from one
# computed against RefSeq, for example by vrs-python with SeqRepo; the team accepted this for consistency across GVS
# (VS-2059). A variant is public when its gvs_all_sc exceeds `sample_count_threshold`. The workflow writes, in the
# given dataset, the BigQuery table `output_table_name`, and under `output_gcs_dir` the bgzipped TSV
# `<output_file_basename>.tsv.bgz` with a `<output_file_basename>.metadata.json` sidecar recording the source VAT, the
# threshold, the VRS version, the reference and its MD5, the GATK image, the git hash and the TSV's MD5. The table's
# description carries the same metadata.
import "../wdl/GvsUtils.wdl" as Utils

workflow GvsCreateVrsIdTable {
    input {
        String project_id
        String dataset_name
        String vat_table_name
        Int sample_count_threshold
        String output_table_name
        String output_gcs_dir
        String output_file_basename
        String? callset_version
        String reference_name = "hg38"
        Array[String] contigs = ["chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
                                 "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
                                 "chr20", "chr21", "chr22", "chrX", "chrY"]

        String? git_branch_or_tag
        String? git_hash
        String? basic_docker
        String? variants_docker
        String? gatk_docker
        File? gatk_override
        String? workspace_bucket
    }

    parameter_meta {
        vat_table_name: {
            help: "The VAT in `project_id`.`dataset_name` to take vids and gvs_all_sc from."
        }
        sample_count_threshold: {
            help: "A vid is public, and gets a row, when its gvs_all_sc is greater than this. Set it explicitly on AoU runs: it decides what the public artifact contains, and the DRC sets it (VS-2060)."
        }
        output_table_name: {
            help: "The BigQuery table to create in `project_id`.`dataset_name`. It must not already exist; the run checks this before computing anything. Two working tables are created beside it: `<output_table_name>_public_vids`, which expires after a day, and `<output_table_name>_load`, which the IDs are loaded and checked in and which is copied to `output_table_name` only after every check and upload has passed. A run that fails before the copy therefore leaves no `output_table_name` to block a rerun; if a run fails with \"already exists\", compare the table's description with `<output_file_basename>.metadata.json`; if they match, the table is complete. A failed run may leave `<output_table_name>_load`, which a rerun replaces."
        }
        output_gcs_dir: {
            help: "GCS directory for the public TSV and its metadata sidecar. The run writes nothing else here; its working files go to `workspace_bucket`."
        }
        output_file_basename: {
            help: "Name of the public file without extension, e.g. aou_srwgs_short_variants_v9_r2_p6_vrs_ids."
        }
        callset_version: {
            help: "Optional AoU version of the source VAT, e.g. v9_r2_p5, recorded in the metadata."
        }
        contigs: {
            help: "The contigs to compute IDs for, as GVS names them (chr1 to chr22, chrX, chrY). The run fails if the VAT has a public vid on any other contig."
        }
        workspace_bucket: {
            help: "Optional bucket for the per-contig vid lists, which each run writes under `<workspace_bucket>/vrs_id_table/<dataset_name>/<output_table_name>/public_vids/<run id>/` and removes after publishing the table. A failed run can leave its directory behind. Defaults to the Terra workspace bucket; set it when running outside Terra."
        }
        gatk_override: {
            help: "Optional GATK jar to run CreateVrsAlleleIds from instead of the one in gatk_docker. The metadata records gatk_docker either way, so leave this unset on AoU runs."
        }
    }

    call Utils.GetToolVersions {
        input:
            git_branch_or_tag = git_branch_or_tag,
    }

    String effective_basic_docker = select_first([basic_docker, GetToolVersions.basic_docker])
    String effective_variants_docker = select_first([variants_docker, GetToolVersions.variants_docker])
    String effective_gatk_docker = select_first([gatk_docker, GetToolVersions.gatk_docker])
    String effective_git_hash = select_first([git_hash, GetToolVersions.git_hash])
    String gcs_dir = sub(output_gcs_dir, "/+$", "")
    # Scratch goes to the workspace bucket, so that output_gcs_dir holds only the public TSV and its JSON.
    String effective_workspace_bucket = sub(select_first([workspace_bucket, GetToolVersions.workspace_bucket]), "/+$", "")

    call Utils.GetReference {
        input:
            reference_name = reference_name,
            basic_docker = effective_basic_docker,
    }

    call ExtractPublicVids {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            vat_table_name = vat_table_name,
            sample_count_threshold = sample_count_threshold,
            staging_table_name = output_table_name + "_public_vids",
            output_table_name = output_table_name,
            contigs = contigs,
            vids_gcs_dir = effective_workspace_bucket + "/vrs_id_table/" + dataset_name + "/" + output_table_name + "/public_vids",
            variants_docker = effective_variants_docker,
    }

    # ComputeVrsIds reads its vids from GCS by path, and Cromwell hashes a String path, not the files under it. The
    # path names this run's own directory, so a call-cache hit can never return IDs computed from another run's vids.
    scatter (contig in ExtractPublicVids.contigs_with_vids) {
        call ComputeVrsIds {
            input:
                contig = contig,
                vids_gcs_dir = ExtractPublicVids.vids_run_dir,
                reference_fasta = GetReference.reference.reference_fasta,
                reference_fasta_index = GetReference.reference.reference_fasta_index,
                reference_dict = GetReference.reference.reference_dict,
                gatk_docker = effective_gatk_docker,
                gatk_override = gatk_override,
        }
    }

    call LoadAndExport {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            vat_table_name = vat_table_name,
            output_table_name = output_table_name,
            shard_paths = ComputeVrsIds.vrs_ids_tsv_bgz,
            vids_run_dir = ExtractPublicVids.vids_run_dir,
            expected_row_count = ExtractPublicVids.public_vid_count,
            sample_count_threshold = sample_count_threshold,
            callset_version = callset_version,
            reference_fasta = GetReference.reference.reference_fasta,
            gatk_docker = effective_gatk_docker,
            output_gcs_dir = gcs_dir,
            output_file_basename = output_file_basename,
            git_hash = effective_git_hash,
            variants_docker = effective_variants_docker,
    }

    output {
        String vrs_id_table = LoadAndExport.vrs_id_table
        String vrs_ids_tsv = LoadAndExport.vrs_ids_tsv
        String vrs_ids_metadata_json = LoadAndExport.vrs_ids_metadata_json
        Int public_vid_count = ExtractPublicVids.public_vid_count
        String recorded_git_hash = effective_git_hash
    }
}

task ExtractPublicVids {
    input {
        String project_id
        String dataset_name
        String vat_table_name
        Int sample_count_threshold
        String staging_table_name
        String output_table_name
        Array[String] contigs
        String vids_gcs_dir
        String variants_docker
    }
    meta {
        # Reads BigQuery state and writes the vid lists the scatter reads, so it must never be call-cached.
        volatile: true
    }

    String bq_labels = "--label service:gvs --label team:variants --label managedby:create_vrs_id_table"
    String staging = "`~{project_id}.~{dataset_name}.~{staging_table_name}`"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # Fail before any compute if the output table exists: LoadAndExport would refuse to replace it, but only after
        # the whole scatter has run.
        if bq --apilog=false show --project_id=~{project_id} '~{project_id}:~{dataset_name}.~{output_table_name}' > /dev/null 2>&1; then
            echo "~{project_id}:~{dataset_name}.~{output_table_name} already exists; a release table is never overwritten." >&2
            exit 1
        fi

        # This run's own directory for the vid lists. EXPORT DATA names its files alleles-000000000000.tsv.gz upward, and
        # ComputeVrsIds reads them with a wildcard, so a shared directory could mix in files from an earlier run that
        # wrote more of them. The path is also ComputeVrsIds's call-cache key.
        run_dir="~{vids_gcs_dir}/$(cat /proc/sys/kernel/random/uuid)"
        echo "${run_dir}" > vids_run_dir.txt

        # One row per public vid. ANY_VALUE is safe for contig because every row of a vid has the same one, and MAX
        # for gvs_all_sc because the VAT repeats one count per vid across its transcript rows (VS-2060 sizing).
        # CreateVrsAlleleIds reads alleles as GVS location, ref and alt: location is the chromosome index (X is 23, Y
        # 24) times 10^12 plus the position, as in SchemaUtils.encodeLocation. SAFE_CAST leaves location null on any
        # other contig, which the check below then refuses, rather than failing here with a less helpful message.
        # CREATE OR REPLACE so that a retry after preemption rebuilds the staging table rather than failing on it.
        cat > staging.sql <<'SQL'
        CREATE OR REPLACE TABLE ~{staging}
        CLUSTER BY contig
        OPTIONS (expiration_timestamp = TIMESTAMP_ADD(CURRENT_TIMESTAMP(), INTERVAL 1 DAY))
        AS
        SELECT
          vid,
          contig,
          (CASE SPLIT(vid, '-')[OFFSET(0)] WHEN 'X' THEN 23 WHEN 'Y' THEN 24
             ELSE SAFE_CAST(SPLIT(vid, '-')[OFFSET(0)] AS INT64) END) * 1000000000000 +
            CAST(SPLIT(vid, '-')[OFFSET(1)] AS INT64) AS location,
          SPLIT(vid, '-')[OFFSET(2)] AS ref,
          SPLIT(vid, '-')[OFFSET(3)] AS alt
        FROM (
          SELECT vid, ANY_VALUE(contig) AS contig
          FROM `~{project_id}.~{dataset_name}.~{vat_table_name}`
          GROUP BY vid
          HAVING MAX(gvs_all_sc) > ~{sample_count_threshold}
        )
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < staging.sql

        # Every public vid must be on a contig this run computes IDs for, or it would silently get no row.
        cat > check.sql <<'SQL'
        SELECT
          COUNT(*) AS public_vids,
          COUNTIF(contig NOT IN UNNEST(SPLIT('~{sep="," contigs}')) OR location IS NULL) AS on_other_contigs
        FROM ~{staging}
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} \
            < check.sql | tail -n 1 > check.csv
        public_vids=$(cut -d, -f1 check.csv)
        on_other_contigs=$(cut -d, -f2 check.csv)
        if [[ "${on_other_contigs}" -ne 0 ]]; then
            echo "${on_other_contigs} public vids are on contigs outside the contigs input; refusing to drop them." >&2
            exit 1
        fi
        if [[ "${public_vids}" -eq 0 ]]; then
            echo "No vid in ~{vat_table_name} has gvs_all_sc > ~{sample_count_threshold}." >&2
            exit 1
        fi
        echo "${public_vids}" > public_vid_count.txt

        # One EXPORT DATA per contig with any public vids, all in one script so the staging table is scanned per
        # contig rather than the VAT. Files land under <run_dir>/<contig>/, headerless, since a contig may span several
        # files; ComputeVrsIds sorts them and adds the header CreateVrsAlleleIds needs.
        cat > counts.sql <<'SQL'
        SELECT contig, COUNT(*) AS n FROM ~{staging} GROUP BY contig
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} \
            < counts.sql | tail -n +2 > counts.csv
        : > contigs_with_vids.txt
        : > export.sql
        for contig in ~{sep=" " contigs}; do
            if grep -q "^${contig}," counts.csv; then
                echo "${contig}" >> contigs_with_vids.txt
                # printf with single-quoted arguments: the table name is in backticks, which bash would run as a
                # command substitution inside double quotes.
                printf 'EXPORT DATA OPTIONS (uri = %s, format = %s, field_delimiter = %s, compression = %s, header = false, overwrite = true) AS SELECT location, ref, alt, vid FROM %s WHERE contig = %s;\n' \
                    "'${run_dir}/${contig}/alleles-*.tsv.gz'" "'CSV'" "'\\t'" "'GZIP'" '~{staging}' "'${contig}'" >> export.sql
            fi
        done
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < export.sql
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 10 HDD"
        preemptible: 3
        # Safe to retry: the staging table is replaced, and a retry exports into a new run directory.
        maxRetries: 3
        cpu: 1
    }

    output {
        String vids_run_dir = read_string("vids_run_dir.txt")
        Array[String] contigs_with_vids = read_lines("contigs_with_vids.txt")
        Int public_vid_count = read_int("public_vid_count.txt")
        File public_vid_counts_by_contig = "counts.csv"
    }
}

task ComputeVrsIds {
    input {
        String contig
        String vids_gcs_dir
        File reference_fasta
        # Not named in the command: localized beside the FASTA, where GATK looks for them.
        #@ except: UnusedInput
        File reference_fasta_index
        #@ except: UnusedInput
        File reference_dict
        String gatk_docker
        File? gatk_override
    }

    # The VRS columns CreateVrsAlleleIds writes after location, ref, alt and alt_offset, which this task checks it got.
    String tool_header = "location\tref\talt\talt_offset\tvrs_allele_id\tvrs_location_id\trefget_accession\tref_genome_coord_start\tref_genome_coord_end\tstate_type\tstate_sequence\tstate_length\tstate_repeat_subunit_length"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        export GATK_LOCAL_JAR="~{default="/root/gatk.jar" gatk_override}"

        # The export writes one or more headerless gzip files per contig; gunzip reads them concatenated. Sort by
        # location, then REF and ALT, so the reference is read sequentially and the shard, and therefore the public
        # file, comes out in the same order on every run.
        printf 'location\tref\talt\tvid\n' > alleles.tsv
        gcloud storage cat '~{vids_gcs_dir}/~{contig}/alleles-*.tsv.gz' | gunzip |
            LC_ALL=C sort -t "$(printf '\t')" -k1,1n -k2,2 -k3,3 >> alleles.tsv
        vid_count=$(($(wc -l < alleles.tsv) - 1))
        echo "${vid_count}" > vid_count.txt

        # No --allow-ref-mismatches: vids were normalized against this reference (bcftools norm -f in
        # GvsCreateVATfromVDS), so a REF that differs from it means the wrong reference, and the run should fail.
        gatk --java-options "-Xmx3g" CreateVrsAlleleIds \
            -R ~{reference_fasta} \
            --alleles alleles.tsv \
            -O vrs.tsv

        if [[ "$(head -n 1 vrs.tsv)" != "$(printf '~{tool_header}')" ]]; then
            echo "Unexpected CreateVrsAlleleIds header: $(head -n 1 vrs.tsv)" >&2
            exit 1
        fi

        # Every vid has one ALT, so the tool writes one row per input row, in input order. Pair them up, check that
        # each output row is its input row's allele and has an ID, and write the public table's columns: the nine
        # vrs_allele columns, then vid. An empty ID would mean a contig with no refget accession. Headerless, so the
        # shards can be loaded into BigQuery as they are and concatenated after a header member.
        paste <(tail -n +2 alleles.tsv) <(tail -n +2 vrs.tsv) |
            awk -F '\t' -v OFS='\t' '
                NF != 17 || $1 != $5 || $2 != $6 || $3 != $7 || $8 != "0" || $9 == "" {
                    print "Row " NR " does not pair a vid with its own VRS ID: " $0 > "/dev/stderr"; bad = 1; exit 1
                }
                { print $9, $10, $11, $12, $13, $14, $15, $16, $17, $4 }
                END { if (bad) exit 1 }' |
            bgzip -c > ~{contig}.vrs_ids.tsv.bgz

        rows=$(bgzip -dc ~{contig}.vrs_ids.tsv.bgz | wc -l)
        if [[ "${rows}" -ne "${vid_count}" ]]; then
            echo "Wrote ${rows} rows for ${vid_count} vids." >&2
            exit 1
        fi
    >>>

    runtime {
        docker: gatk_docker
        memory: "4 GB"
        # The reference FASTA alone is 3.2 GB.
        disks: "local-disk 50 HDD"
        preemptible: 3
        maxRetries: 3
        cpu: 2
    }

    output {
        File vrs_ids_tsv_bgz = "~{contig}.vrs_ids.tsv.bgz"
        Int vid_count = read_int("vid_count.txt")
    }
}

task LoadAndExport {
    input {
        String project_id
        String dataset_name
        String vat_table_name
        String output_table_name
        Array[String] shard_paths
        # This run's vid lists, in the workspace bucket. Removed once the table is published.
        String vids_run_dir
        Int expected_row_count
        Int sample_count_threshold
        String? callset_version
        String reference_fasta
        String gatk_docker
        String output_gcs_dir
        String output_file_basename
        String git_hash
        String variants_docker
    }
    meta {
        # Creates a BigQuery table and writes the public file, so it must never be call-cached.
        volatile: true
    }

    String bq_labels = "--label service:gvs --label team:variants --label managedby:create_vrs_id_table"
    String fq_table = "~{project_id}.~{dataset_name}.~{output_table_name}"
    # The bq CLI names tables project:dataset.table; SQL names them project.dataset.table.
    String bq_table = "~{project_id}:~{dataset_name}.~{output_table_name}"
    # The IDs are loaded and checked here, and copied to bq_table only once everything else has succeeded.
    String load_table_name = output_table_name + "_load"
    String fq_load_table = "~{project_id}.~{dataset_name}.~{load_table_name}"
    String bq_load_table = "~{project_id}:~{dataset_name}.~{load_table_name}"
    String tsv_path = "~{output_gcs_dir}/~{output_file_basename}.tsv.bgz"
    String metadata_path = "~{output_gcs_dir}/~{output_file_basename}.metadata.json"
    # The VRS version GATK's VrsIdComputer implements (see its Javadoc). Update the two together.
    String vrs_spec_version = "2.0.1"
    # The VRS columns match the vrs_allele table GVS ingest writes (VS-2058, GvsAssignIds.wdl), plus the source vid.
    String schema_json = '[{"name": "vrs_allele_id", "type": "STRING", "mode": "REQUIRED"},{"name": "vrs_location_id", "type": "STRING", "mode": "REQUIRED"},{"name": "refget_accession", "type": "STRING", "mode": "REQUIRED"},{"name": "ref_genome_coord_start", "type": "INTEGER", "mode": "REQUIRED"},{"name": "ref_genome_coord_end", "type": "INTEGER", "mode": "REQUIRED"},{"name": "state_type", "type": "STRING", "mode": "REQUIRED"},{"name": "state_sequence", "type": "STRING", "mode": "NULLABLE"},{"name": "state_length", "type": "INTEGER", "mode": "NULLABLE"},{"name": "state_repeat_subunit_length", "type": "INTEGER", "mode": "NULLABLE"},{"name": "vid", "type": "STRING", "mode": "REQUIRED"}]'

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # The reference's MD5 as GCS records it, so the metadata names the exact sequence the IDs were computed from.
        reference_md5=$(gcloud storage objects describe '~{reference_fasta}' --format='value(md5_hash)')
        if [[ -z "${reference_md5}" ]]; then
            echo "GCS has no MD5 for ~{reference_fasta}." >&2
            exit 1
        fi

        # A release table is never overwritten. ExtractPublicVids checked this before the scatter; check again in case
        # the table appeared since.
        if bq --apilog=false show --project_id=~{project_id} ~{bq_table} > /dev/null 2>&1; then
            echo "~{bq_table} already exists; a release table is never overwritten." >&2
            exit 1
        fi

        # Load into a working table, replaced on every attempt, so that a failure in any step below leaves nothing
        # that blocks a rerun. No expiration, since a copy could carry it to the release table; it is removed at the
        # end. The copy keeps the schema's REQUIRED modes and the clustering, which a CREATE TABLE AS SELECT would not.
        bq --apilog=false rm -f -t --project_id=~{project_id} ~{bq_load_table}
        echo '~{schema_json}' > schema.json
        bq --apilog=false mk --project_id=~{project_id} --table --clustering_fields=vrs_allele_id ~{bq_load_table} schema.json

        # Empty fields load as NULL for both STRING and INTEGER columns, which is what the nullable state columns need.
        # No labels: bq load rejects --label.
        bq --apilog=false load --project_id=~{project_id} --source_format=CSV --field_delimiter=tab \
            ~{bq_load_table} '~{sep="," shard_paths}'

        # One row per public vid, and one vid per VRS ID. Two vids with one ID would make the table ambiguous on its
        # primary key, so fail rather than pick one.
        cat > check.sql <<'SQL'
        SELECT
          COUNT(*) AS n_rows,
          COUNT(DISTINCT vrs_allele_id) AS n_ids,
          COUNT(DISTINCT vid) AS n_vids
        FROM `~{fq_load_table}`
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} \
            < check.sql | tail -n 1 > check.csv
        IFS=, read -r n_rows n_ids n_vids < check.csv
        if [[ "${n_rows}" -ne ~{expected_row_count} || "${n_ids}" -ne "${n_rows}" || "${n_vids}" -ne "${n_rows}" ]]; then
            echo "Expected ~{expected_row_count} rows with distinct IDs and vids; got ${n_rows} rows, ${n_ids} IDs, ${n_vids} vids." >&2
            exit 1
        fi

        # The public file: a bgzipped header followed by the shards, which are themselves bgzip, in contig order.
        printf 'vrs_allele_id\tvrs_location_id\trefget_accession\tref_genome_coord_start\tref_genome_coord_end\tstate_type\tstate_sequence\tstate_length\tstate_repeat_subunit_length\tvid\n' |
            /htslib/bin/bgzip -c > ~{output_file_basename}.tsv.bgz
        gcloud storage cat ~{sep=" " shard_paths} >> ~{output_file_basename}.tsv.bgz
        md5=$(md5sum ~{output_file_basename}.tsv.bgz | cut -d' ' -f1)

        jq -n \
            --arg source_vat_table '~{project_id}.~{dataset_name}.~{vat_table_name}' \
            --arg callset_version '~{default="" callset_version}' \
            --arg public_variant_rule 'gvs_all_sc > ~{sample_count_threshold}' \
            --argjson row_count ~{expected_row_count} \
            --arg vrs_spec_version '~{vrs_spec_version}' \
            --arg vrs_implementation 'GATK CreateVrsAlleleIds' \
            --arg gatk_docker '~{gatk_docker}' \
            --arg reference_fasta '~{reference_fasta}' \
            --arg reference_fasta_md5 "${reference_md5}" \
            --arg git_hash '~{git_hash}' \
            --arg created "$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
            --arg tsv '~{tsv_path}' \
            --arg tsv_md5 "${md5}" \
            '{source_vat_table: $source_vat_table, callset_version: $callset_version,
              public_variant_rule: $public_variant_rule, row_count: $row_count,
              vrs_spec_version: $vrs_spec_version, vrs_implementation: $vrs_implementation, gatk_docker: $gatk_docker,
              reference_fasta: $reference_fasta, reference_fasta_md5: $reference_fasta_md5,
              git_hash: $git_hash, created: $created, tsv: $tsv, tsv_md5: $tsv_md5}' > ~{output_file_basename}.metadata.json

        gcloud storage cp ~{output_file_basename}.tsv.bgz '~{tsv_path}'
        gcloud storage cp ~{output_file_basename}.metadata.json '~{metadata_path}'

        # Publish the table last, with its description already set, so it appears complete or not at all. bq cp -n
        # exits 0 and prints "already exists, skipping" when the destination exists and has rows, so check that the
        # table now carries this run's metadata, whose creation time and TSV MD5 no other run shares, rather than
        # trusting the exit status.
        bq --apilog=false update --project_id=~{project_id} --description "$(cat ~{output_file_basename}.metadata.json)" ~{bq_load_table}
        if bq --apilog=false show --project_id=~{project_id} ~{bq_table} > /dev/null 2>&1; then
            echo "~{bq_table} already exists; a release table is never overwritten." >&2
            exit 1
        fi
        bq --apilog=false cp -n --project_id=~{project_id} ~{bq_load_table} ~{bq_table}
        bq --apilog=false show --project_id=~{project_id} --format=json ~{bq_table} > table.json
        jq -S . ~{output_file_basename}.metadata.json > expected_description.json
        jq -r '.description // "{}"' table.json | jq -S . > actual_description.json
        if ! cmp -s expected_description.json actual_description.json || [[ "$(jq -r '.numRows' table.json)" -ne ~{expected_row_count} ]]; then
            echo "~{bq_table} is not the table this run loaded: its description or row count differs." >&2
            exit 1
        fi
        # The table is published, so a leftover working table is only clutter. Do not fail the task over it.
        bq --apilog=false rm -f -t --project_id=~{project_id} ~{bq_load_table} \
            || echo "Warning: could not remove ~{bq_load_table}; drop it manually." >&2
        # Likewise this run's vid lists in the workspace bucket.
        # Judge by what remains, not by the exit status of rm, which can be non-zero after a successful delete.
        gcloud storage rm -r '~{vids_run_dir}' || true
        if [[ -n "$(gcloud storage objects list --format='value(name)' '~{vids_run_dir}/**' 2>/dev/null || echo unknown)" ]]; then
            echo "Warning: could not remove ~{vids_run_dir}; delete it manually." >&2
        fi
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 100 HDD"
        preemptible: 0
        maxRetries: 3
        cpu: 1
    }

    output {
        String vrs_id_table = fq_table
        String vrs_ids_tsv = tsv_path
        String vrs_ids_metadata_json = metadata_path
        File metadata_json = "~{output_file_basename}.metadata.json"
    }
}
