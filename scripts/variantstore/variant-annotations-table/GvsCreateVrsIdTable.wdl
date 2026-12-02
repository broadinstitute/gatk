version 1.0

# The public VRS ID table (VS-2060): one GA4GH VRS Allele ID per public variant in a VAT, computed with vrs-python
# against RefSeq GRCh38. A variant is public when its gvs_all_sc exceeds `sample_count_threshold`. The workflow
# writes, in the given dataset, the BigQuery table `output_table_name`, and under `output_gcs_dir` the bgzipped TSV
# `<output_file_basename>.tsv.bgz` with a `<output_file_basename>.metadata.json` sidecar recording the source VAT,
# the threshold, the VRS and vrs-python versions, the reference accessions, the git hash and the TSV's MD5. The
# table's description carries the same metadata.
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
        String? refseq_chromosomes_dir
        Array[String] contigs = ["chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
                                 "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
                                 "chr20", "chr21", "chr22", "chrX", "chrY"]

        String? git_branch_or_tag
        String? git_hash
        String? basic_docker
        String? variants_docker
    }

    parameter_meta {
        vat_table_name: {
            help: "The VAT in `project_id`.`dataset_name` to take vids and gvs_all_sc from."
        }
        sample_count_threshold: {
            help: "A vid is public, and gets a row, when its gvs_all_sc is greater than this. Set it explicitly on AoU runs: it decides what the public artifact contains, and the DRC sets it (VS-2060)."
        }
        output_table_name: {
            help: "The BigQuery table to create in `project_id`.`dataset_name`. It must not already exist; the run checks this before computing anything. Two working tables are created beside it: `<output_table_name>_public_vids`, which expires after a day, and `<output_table_name>_load`, which the IDs are loaded and checked in and which is copied to `output_table_name` only after every check and upload has passed. A failed run therefore leaves no `output_table_name` to block a rerun; it may leave `<output_table_name>_load`, which a rerun replaces."
        }
        output_gcs_dir: {
            help: "GCS directory for the public TSV and its metadata sidecar. Each run writes its per-contig vid lists under a new `public_vids/<run id>/` subdirectory, so reruns into the same directory never read another run's lists."
        }
        output_file_basename: {
            help: "Name of the public file without extension, e.g. aou_srwgs_short_variants_v9_r2_p6_vrs_ids."
        }
        callset_version: {
            help: "Optional AoU version of the source VAT, e.g. v9_r2_p5, recorded in the metadata."
        }
        refseq_chromosomes_dir: {
            help: "Optional GCS directory of RefSeq chromosomes (manifest.tsv and <contig>.seq files) to use instead of the reference's refseq_chromosomes_dir, for example a copy in the workspace bucket so that an AoU run reads nothing outside it. Each sequence is checked against the manifest's length and refget digest, so the copy must be exact. The assembly named on the manifest's first line is what the metadata records as the reference assembly."
        }
        contigs: {
            help: "The contigs to compute IDs for; each must be in the reference's RefSeq manifest. The run fails if the VAT has a public vid on any other contig."
        }
    }

    call Utils.GetToolVersions {
        input:
            git_branch_or_tag = git_branch_or_tag,
    }

    String effective_basic_docker = select_first([basic_docker, GetToolVersions.basic_docker])
    String effective_variants_docker = select_first([variants_docker, GetToolVersions.variants_docker])
    String effective_git_hash = select_first([git_hash, GetToolVersions.git_hash])
    String gcs_dir = sub(output_gcs_dir, "/+$", "")

    call Utils.GetReference {
        input:
            reference_name = reference_name,
            basic_docker = effective_basic_docker,
    }

    String refseq_dir = sub(select_first([refseq_chromosomes_dir, GetReference.reference.refseq_chromosomes_dir]), "/+$", "")

    call ExtractPublicVids {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            vat_table_name = vat_table_name,
            sample_count_threshold = sample_count_threshold,
            staging_table_name = output_table_name + "_public_vids",
            output_table_name = output_table_name,
            contigs = contigs,
            refseq_manifest = refseq_dir + "/manifest.tsv",
            vids_gcs_dir = gcs_dir + "/public_vids",
            variants_docker = effective_variants_docker,
    }

    # ComputeVrsIds reads its vids from GCS by path, and Cromwell hashes a String path, not the files under it. The
    # path names this run's own directory, so a call-cache hit can never return IDs computed from another run's vids.
    scatter (contig in ExtractPublicVids.contigs_with_vids) {
        call ComputeVrsIds {
            input:
                contig = contig,
                vids_gcs_dir = ExtractPublicVids.vids_run_dir,
                refseq_manifest = refseq_dir + "/manifest.tsv",
                refseq_chromosome = refseq_dir + "/" + contig + ".seq",
                variants_docker = effective_variants_docker,
        }
    }

    call LoadAndExport {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            vat_table_name = vat_table_name,
            output_table_name = output_table_name,
            shard_paths = ComputeVrsIds.vrs_ids_tsv_bgz,
            expected_row_count = ExtractPublicVids.public_vid_count,
            sample_count_threshold = sample_count_threshold,
            callset_version = callset_version,
            refseq_manifest = refseq_dir + "/manifest.tsv",
            refseq_dir = refseq_dir,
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
        File refseq_manifest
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

        # Every contig needs a sequence in the manifest. Without one, ComputeVrsIds would fail while localizing its
        # .seq file, which leaves no stderr to say why.
        for contig in ~{sep=" " contigs}; do
            if ! cut -f1 ~{refseq_manifest} | grep -qx "${contig}"; then
                echo "Contig ${contig} is not in ~{refseq_manifest}." >&2
                exit 1
            fi
        done

        # This run's own directory for the vid lists. EXPORT DATA names its files vids-000000000000.txt.gz upward, and
        # ComputeVrsIds reads them with a wildcard, so a shared directory could mix in files from an earlier run that
        # wrote more of them. The path is also ComputeVrsIds's call-cache key.
        run_dir="~{vids_gcs_dir}/$(cat /proc/sys/kernel/random/uuid)"
        echo "${run_dir}" > vids_run_dir.txt

        # One row per public vid. ANY_VALUE is safe for contig because every row of a vid has the same one, and MAX
        # for gvs_all_sc because the VAT repeats one count per vid across its transcript rows (VS-2060 sizing).
        # CREATE OR REPLACE so that a retry after preemption rebuilds the staging table rather than failing on it.
        cat > staging.sql <<'SQL'
        CREATE OR REPLACE TABLE ~{staging}
        CLUSTER BY contig
        OPTIONS (expiration_timestamp = TIMESTAMP_ADD(CURRENT_TIMESTAMP(), INTERVAL 1 DAY))
        AS
        SELECT vid, ANY_VALUE(contig) AS contig
        FROM `~{project_id}.~{dataset_name}.~{vat_table_name}`
        GROUP BY vid
        HAVING MAX(gvs_all_sc) > ~{sample_count_threshold}
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < staging.sql

        # Every public vid must be on a contig this run computes IDs for, or it would silently get no row.
        cat > check.sql <<'SQL'
        SELECT
          COUNT(*) AS public_vids,
          COUNTIF(contig NOT IN UNNEST(SPLIT('~{sep="," contigs}'))) AS on_other_contigs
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
        # contig rather than the VAT. Files land under <run_dir>/<contig>/.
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
                printf 'EXPORT DATA OPTIONS (uri = %s, format = %s, compression = %s, header = false, overwrite = true) AS SELECT vid FROM %s WHERE contig = %s;\n' \
                    "'${run_dir}/${contig}/vids-*.txt.gz'" "'CSV'" "'GZIP'" '~{staging}' "'${contig}'" >> export.sql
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
        File refseq_manifest
        File refseq_chromosome
        String variants_docker
    }

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        # The export writes one or more gzip files per contig; gunzip reads them concatenated. Sort by position, then
        # REF and ALT, so the shard, and therefore the public file, comes out in the same order on every run.
        gcloud storage cat '~{vids_gcs_dir}/~{contig}/vids-*.txt.gz' | gunzip | LC_ALL=C sort -t- -k2,2n -k3,3 -k4,4 > vids.txt
        wc -l < vids.txt > vid_count.txt

        mkdir refseq
        cp ~{refseq_manifest} refseq/manifest.tsv
        ln -s ~{refseq_chromosome} refseq/~{contig}.seq

        # Headerless, so the shards can be loaded into BigQuery as they are and concatenated after a header member.
        python3 /app/compute_vrs_ids.py --vids vids.txt --refseq-dir refseq --output /dev/stdout |
            tail -n +2 | /htslib/bin/bgzip -c > ~{contig}.vrs_ids.tsv.bgz

        rows=$(/htslib/bin/bgzip -dc ~{contig}.vrs_ids.tsv.bgz | wc -l)
        if [[ "${rows}" -ne "$(cat vid_count.txt)" ]]; then
            echo "Wrote ${rows} rows for $(cat vid_count.txt) vids." >&2
            exit 1
        fi
    >>>

    runtime {
        docker: variants_docker
        memory: "4 GB"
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
        Int expected_row_count
        Int sample_count_threshold
        String? callset_version
        File refseq_manifest
        String refseq_dir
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
    # The VRS columns match the vrs_allele table GVS ingest writes (VS-2058, GvsAssignIds.wdl), plus the source vid.
    String schema_json = '[{"name": "vrs_allele_id", "type": "STRING", "mode": "REQUIRED"},{"name": "vrs_location_id", "type": "STRING", "mode": "REQUIRED"},{"name": "refget_accession", "type": "STRING", "mode": "REQUIRED"},{"name": "ref_genome_coord_start", "type": "INTEGER", "mode": "REQUIRED"},{"name": "ref_genome_coord_end", "type": "INTEGER", "mode": "REQUIRED"},{"name": "state_type", "type": "STRING", "mode": "REQUIRED"},{"name": "state_sequence", "type": "STRING", "mode": "NULLABLE"},{"name": "state_length", "type": "INTEGER", "mode": "NULLABLE"},{"name": "state_repeat_subunit_length", "type": "INTEGER", "mode": "NULLABLE"},{"name": "vid", "type": "STRING", "mode": "REQUIRED"}]'

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # The assembly and accessions recorded in the metadata come from the manifest, which is written with the
        # sequences, so they cannot drift from them the way a constant here could. compute_vrs_ids.py is the one parser
        # of the manifest's format.
        PYTHONPATH=/app python3 -c 'import json, sys, compute_vrs_ids; json.dump(compute_vrs_ids.reference_metadata(sys.argv[1]), sys.stdout)' \
            ~{refseq_manifest} > reference.json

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

        vrs_python_version=$(python3 -c 'import importlib.metadata as m; print(m.version("ga4gh.vrs"))')
        vrs_spec_version=$(python3 -c 'import ga4gh.vrs; print(ga4gh.vrs.VRS_VERSION)')
        jq -n \
            --arg source_vat_table '~{project_id}.~{dataset_name}.~{vat_table_name}' \
            --arg callset_version '~{default="" callset_version}' \
            --arg public_variant_rule 'gvs_all_sc > ~{sample_count_threshold}' \
            --argjson row_count ~{expected_row_count} \
            --arg vrs_spec_version "${vrs_spec_version}" \
            --arg vrs_python_version "${vrs_python_version}" \
            --slurpfile reference reference.json \
            --arg reference_sequences_dir '~{refseq_dir}' \
            --arg git_hash '~{git_hash}' \
            --arg created "$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
            --arg tsv '~{tsv_path}' \
            --arg tsv_md5 "${md5}" \
            '{source_vat_table: $source_vat_table, callset_version: $callset_version,
              public_variant_rule: $public_variant_rule, row_count: $row_count,
              vrs_spec_version: $vrs_spec_version, vrs_python_version: $vrs_python_version,
              reference_assembly: $reference[0].reference_assembly, reference_sequences_dir: $reference_sequences_dir,
              reference_sequences: $reference[0].reference_sequences,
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
        bq --apilog=false rm -f -t --project_id=~{project_id} ~{bq_load_table}
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 100 HDD"
        preemptible: 0
        cpu: 1
    }

    output {
        String vrs_id_table = fq_table
        String vrs_ids_tsv = tsv_path
        String vrs_ids_metadata_json = metadata_path
        File metadata_json = "~{output_file_basename}.metadata.json"
    }
}
