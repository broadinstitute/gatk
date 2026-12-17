version 1.0

# Adds GA4GH VRS allele IDs to a GVS dataset that was ingested without them (VS-2064), so that it ends up as an ingest
# with enable_vrs_ids = true would have left it: every vet table has a vrs_allele_ids column with one ID per ALT, and
# vrs_allele and vrs_allele_scratch exist, with vrs_allele holding every allele the vet tables reference. Later ingests
# into the dataset then compute VRS IDs too, since ResolveEnableVrsIds follows the vet tables.
#
# The IDs come from GATK's CreateVrsAlleleIds against the GVS reference. It runs the same code ingest uses
# (VrsAlleleRecorder), so an ID added here is the ID ingest would have written.
#
# Steps:
#   1. CheckDataset refuses a dataset that already carries VRS IDs. It also refuses one with an alt_allele table, which
#      has no vrs_allele_id column and which this workflow does not fill, unless fail_on_alt_allele is false; then
#      Finish drops alt_allele, and GvsPopulateAltAllele rebuilds it with the column.
#   2. CollectAlleles writes the distinct (location, ref, alt) rows of every vet table to a working table, and exports
#      them to GCS in location ranges of about `rows_per_shard` rows.
#   3. ComputeVrsIds runs CreateVrsAlleleIds on each range.
#   4. LoadVrsIds loads the IDs, checks that every row got one per ALT, and merges the new alleles into vrs_allele.
#   5. UpdateVetTable, one per vet table, adds the vrs_allele_ids column and fills it in place, then checks the table.
#   6. Finish confirms the dataset now reads as carrying VRS IDs, drops the working tables, and, with
#      fail_on_alt_allele false, drops alt_allele last, so a run that fails earlier leaves it in place.
#
# A rerun resumes. The exported ranges are reused, so the ComputeVrsIds scatter is a call-cache hit, and the vet UPDATE
# only touches rows whose vrs_allele_ids is still empty. Do not ingest into the dataset while this runs: once every vet
# table has the column, ingest treats the dataset as carrying VRS IDs, even if the last UPDATE has not finished.
#
# Cost: the UPDATE rewrites every vet row, and BigQuery bills an UPDATE for the full size of every partition it changes,
# so step 5 costs about one scan of all the vet tables. Step 2 reads their location, ref and alt columns. Dry-run an
# UPDATE on one vet table to estimate before running this on a large dataset.
import "GvsUtils.wdl" as Utils
import "GvsCreateTables.wdl" as GvsCreateTables

workflow GvsAddVrsIdsToDataset {
    input {
        String project_id
        String dataset_name
        String working_gcs_dir
        Int rows_per_shard = 5000000
        Boolean fail_on_alt_allele = true
        String reference_name = "hg38"

        String? git_branch_or_tag
        String? git_hash
        String? basic_docker
        String? cloud_sdk_docker
        String? variants_docker
        String? gatk_docker
        File? gatk_override
    }

    parameter_meta {
        working_gcs_dir: {
            help: "GCS directory for the exported alleles and the computed IDs. Each run writes under a new subdirectory, and a rerun that resumes reuses the one recorded on the vrs_backfill_alleles working table. Nothing there is needed once the workflow succeeds."
        }
        rows_per_shard: {
            help: "About how many distinct (location, ref, alt) rows each CreateVrsAlleleIds shard computes IDs for. Changing it on a rerun has no effect once the alleles have been exported."
        }
        fail_on_alt_allele: {
            help: "Fail before changing anything if the dataset has an alt_allele table. Set false to proceed and drop alt_allele once every vet table has its IDs; rerun GvsPopulateAltAllele afterwards if the dataset still needs it. alt_allele has no vrs_allele_id column, and the dataset fails GvsPopulateAltAllele's check until it is rebuilt."
        }
        gatk_override: {
            help: "Optional GATK jar to run CreateVrsAlleleIds from instead of the one in gatk_docker."
        }
    }

    call Utils.GetToolVersions {
        input:
            git_branch_or_tag = git_branch_or_tag,
    }

    String effective_basic_docker = select_first([basic_docker, GetToolVersions.basic_docker])
    String effective_cloud_sdk_docker = select_first([cloud_sdk_docker, GetToolVersions.cloud_sdk_docker])
    String effective_variants_docker = select_first([variants_docker, GetToolVersions.variants_docker])
    String effective_gatk_docker = select_first([gatk_docker, GetToolVersions.gatk_docker])
    String effective_git_hash = select_first([git_hash, GetToolVersions.git_hash])

    # The same schemas GvsAssignIds creates these tables with when an ingest turns VRS IDs on. Keep them in step.
    String vrs_allele_schema_json = '[{"name": "vrs_allele_id", "type": "STRING", "mode": "REQUIRED"},{"name": "vrs_location_id", "type": "STRING", "mode": "REQUIRED"},{"name": "refget_accession", "type": "STRING", "mode": "REQUIRED"},{"name": "ref_genome_coord_start", "type": "INTEGER", "mode": "REQUIRED"},{"name": "ref_genome_coord_end", "type": "INTEGER", "mode": "REQUIRED"},{"name": "state_type", "type": "STRING", "mode": "REQUIRED"},{"name": "state_sequence", "type": "STRING", "mode": "NULLABLE"},{"name": "state_length", "type": "INTEGER", "mode": "NULLABLE"},{"name": "state_repeat_subunit_length", "type": "INTEGER", "mode": "NULLABLE"}]'
    String vrs_allele_scratch_schema_json = '[{"name": "sample_id", "type": "INTEGER", "mode": "REQUIRED"},{"name": "vrs_allele_id", "type": "STRING", "mode": "REQUIRED"},{"name": "vrs_location_id", "type": "STRING", "mode": "REQUIRED"},{"name": "refget_accession", "type": "STRING", "mode": "REQUIRED"},{"name": "ref_genome_coord_start", "type": "INTEGER", "mode": "REQUIRED"},{"name": "ref_genome_coord_end", "type": "INTEGER", "mode": "REQUIRED"},{"name": "state_type", "type": "STRING", "mode": "REQUIRED"},{"name": "state_sequence", "type": "STRING", "mode": "NULLABLE"},{"name": "state_length", "type": "INTEGER", "mode": "NULLABLE"},{"name": "state_repeat_subunit_length", "type": "INTEGER", "mode": "NULLABLE"}]'

    call CheckDataset {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            fail_on_alt_allele = fail_on_alt_allele,
            variants_docker = effective_variants_docker,
    }

    call Utils.GetReference {
        input:
            reference_name = reference_name,
            basic_docker = effective_basic_docker,
    }

    call GvsCreateTables.CreateSingleTable as CreateVrsAlleleTable {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            go = CheckDataset.done,
            table_name = "vrs_allele",
            schema_json = vrs_allele_schema_json,
            clustering_fields = "vrs_allele_id",
            cloud_sdk_docker = effective_cloud_sdk_docker,
    }

    # Not used here, but an ingest into a VRS dataset writes to it. GvsAssignIds would create it too; creating it here
    # leaves the dataset complete without waiting for the next ingest.
    #@ except: UnusedCall
    call GvsCreateTables.CreateSingleTable as CreateVrsAlleleScratchTable {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            go = CheckDataset.done,
            table_name = "vrs_allele_scratch",
            schema_json = vrs_allele_scratch_schema_json,
            clustering_fields = "sample_id",
            cloud_sdk_docker = effective_cloud_sdk_docker,
    }

    call CollectAlleles {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            go = CheckDataset.done,
            working_gcs_dir = sub(working_gcs_dir, "/+$", ""),
            rows_per_shard = rows_per_shard,
            variants_docker = effective_variants_docker,
    }

    # ComputeVrsIds reads its alleles from GCS by path, and Cromwell hashes a String path, not the files under it. The
    # path names a directory CollectAlleles never writes to again once it is recorded, so a call-cache hit returns IDs
    # computed from the same alleles.
    scatter (shard in range(CollectAlleles.shard_count)) {
        call ComputeVrsIds {
            input:
                shard = shard,
                run_dir = CollectAlleles.run_dir,
                reference_fasta = GetReference.reference.reference_fasta,
                reference_fasta_index = GetReference.reference.reference_fasta_index,
                reference_dict = GetReference.reference.reference_dict,
                gatk_docker = effective_gatk_docker,
                gatk_override = gatk_override,
        }
    }

    call LoadVrsIds {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            go = CreateVrsAlleleTable.done,
            shard_paths = ComputeVrsIds.vrs_ids_tsv_gz,
            variants_docker = effective_variants_docker,
    }

    scatter (vet_table in CheckDataset.vet_tables) {
        call UpdateVetTable {
            input:
                project_id = project_id,
                dataset_name = dataset_name,
                vet_table = vet_table,
                go = LoadVrsIds.done,
                variants_docker = effective_variants_docker,
        }
    }

    call Finish {
        input:
            project_id = project_id,
            dataset_name = dataset_name,
            vet_tables = CheckDataset.vet_tables,
            updated_vet_tables = UpdateVetTable.vet_table_done,
            drop_alt_allele = !fail_on_alt_allele,
            variants_docker = effective_variants_docker,
    }

    output {
        Int distinct_allele_rows = CollectAlleles.allele_row_count
        Int vrs_alleles_added = LoadVrsIds.vrs_alleles_added
        Array[String] updated_vet_tables = UpdateVetTable.vet_table_done
        Boolean finished = Finish.done
        String recorded_git_hash = effective_git_hash
    }
}

# Decides whether the backfill can run, and lists the vet tables it will update.
task CheckDataset {
    input {
        String project_id
        String dataset_name
        Boolean fail_on_alt_allele
        String variants_docker
    }
    meta {
        # Reads BigQuery state, so it must never be call-cached.
        volatile: true
    }

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # One row per vet table, and whether it has the vrs_allele_ids column; as in ResolveEnableVrsIds.
        cat > vet_tables.sql <<'SQL'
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
        ORDER BY t.table_name
        SQL
        bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false --max_rows=10000 \
            < vet_tables.sql | sed 1d > vet_tables.csv

        cat > other_tables.sql <<'SQL'
        SELECT table_name
        FROM `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.TABLES`
        WHERE table_name IN ("alt_allele", "vrs_backfill_alleles")
        SQL
        bq --apilog=false query --project_id=~{project_id} --format=csv --use_legacy_sql=false \
            < other_tables.sql | sed 1d > other_tables.txt

        cut -d, -f1 vet_tables.csv > vet_tables.txt
        total=$(wc -l < vet_tables.txt | tr -d ' ')
        with=$(awk -F, '$2 == "true"' vet_tables.csv | wc -l | tr -d ' ')
        where="'~{project_id}:~{dataset_name}'"

        set +o xtrace
        if [ "${total}" -eq 0 ]; then
            echo "ERROR: ${where} has no vet tables, so there is nothing to add VRS IDs to." >&2
            exit 1
        fi
        if grep -qx alt_allele other_tables.txt; then
            if [ "~{fail_on_alt_allele}" = "true" ]; then
                echo "ERROR: ${where} has an alt_allele table. It has no vrs_allele_id column, and this workflow" >&2
                echo "does not fill one. alt_allele is built entirely from the vet tables: set fail_on_alt_allele to" >&2
                echo "false to have this workflow drop it at the end, then rerun GvsPopulateAltAllele, which adds the" >&2
                echo "column once the vet tables carry VRS IDs." >&2
                exit 1
            fi
            echo "alt_allele exists and fail_on_alt_allele is false, so it will be dropped once every vet table has IDs."
        fi
        if ! grep -qx vrs_backfill_alleles other_tables.txt; then
            # Not resuming an earlier run, so no vet table should have the column yet.
            if [ "${with}" -eq "${total}" ]; then
                echo "ERROR: every vet table in ${where} already has the vrs_allele_ids column, so the dataset" >&2
                echo "already carries VRS IDs." >&2
                exit 1
            fi
            if [ "${with}" -gt 0 ]; then
                echo "ERROR: some vet tables in ${where} have the vrs_allele_ids column and some do not, and there" >&2
                echo "is no vrs_backfill_alleles table from an earlier run of this workflow to resume. With the column:" >&2
                awk -F, '$2 == "true" {print "    " $1}' vet_tables.csv >&2
                exit 1
            fi
        else
            echo "Resuming: vrs_backfill_alleles exists, and ${with} of ${total} vet tables already have the column."
        fi
        echo "Adding VRS IDs to ${total} vet tables in ${where}."
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 10 HDD"
        preemptible: 3
        maxRetries: 3
        cpu: 1
    }

    output {
        Array[String] vet_tables = read_lines("vet_tables.txt")
        Boolean done = true
    }
}

# Writes the distinct (location, ref, alt) rows of every vet table to vrs_backfill_alleles, and exports them to GCS in
# contiguous location ranges, so that each ComputeVrsIds shard reads the reference sequentially. The table's description
# records where the ranges went once the export has finished; a rerun that finds it reuses them rather than scanning the
# vet tables again.
task CollectAlleles {
    input {
        String project_id
        String dataset_name
        # Intentionally unused: orders this task after CheckDataset.
        #@ except: UnusedInput
        Boolean go
        String working_gcs_dir
        Int rows_per_shard
        String variants_docker
    }
    meta {
        # Reads and writes BigQuery state, so it must never be call-cached.
        volatile: true
    }

    String bq_labels = "--label service:gvs --label team:variants --label managedby:add_vrs_ids_to_dataset"
    String alleles = "`~{project_id}.~{dataset_name}.vrs_backfill_alleles`"
    String shards = "`~{project_id}.~{dataset_name}.vrs_backfill_shards`"
    String bq_alleles = "~{project_id}:~{dataset_name}.vrs_backfill_alleles"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        if bq --apilog=false show --project_id=~{project_id} --format=json ~{bq_alleles} > alleles.json 2> /dev/null &&
                jq -e '.description // "" | fromjson? | .run_dir' alleles.json > /dev/null; then
            echo "Reusing the alleles an earlier run exported."
            jq -r '.description | fromjson | .run_dir' alleles.json > run_dir.txt
            jq -r '.description | fromjson | .shard_count' alleles.json > shard_count.txt
            jq -r '.description | fromjson | .allele_row_count' alleles.json > allele_row_count.txt
            exit 0
        fi

        # A new directory for this run, so that no file from an earlier, unfinished export can be read as part of it.
        run_dir="~{working_gcs_dir}/$(cat /proc/sys/kernel/random/uuid)"

        # One statement per vet table, into a temporary table. A vet_* wildcard fails where other tables share the
        # prefix, and a UNION ALL of many vet tables runs out of memory on partition metadata (AGENTS.md).
        cat > collect.sql <<'SQL'
        CREATE TEMP TABLE collected (location INT64, ref STRING, alt STRING);
        FOR vet IN (
          SELECT table_name
          FROM `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.TABLES`
          WHERE REGEXP_CONTAINS(table_name, r"^vet_[0-9]{3}$")
          ORDER BY table_name)
        DO
          EXECUTE IMMEDIATE FORMAT(
            "INSERT INTO collected SELECT DISTINCT location, ref, alt FROM `~{project_id}.~{dataset_name}.%s`",
            vet.table_name);
        END FOR;
        CREATE OR REPLACE TABLE ~{alleles}
        CLUSTER BY location
        AS SELECT DISTINCT location, ref, alt FROM collected;
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < collect.sql

        cat > count.sql <<'SQL'
        SELECT COUNT(*) FROM ~{alleles}
        SQL
        allele_row_count=$(bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv \
            ~{bq_labels} < count.sql | tail -n 1)
        quantiles=$(( (allele_row_count + ~{rows_per_shard} - 1) / ~{rows_per_shard} ))
        if [[ "${quantiles}" -lt 1 ]]; then quantiles=1; fi

        # Contiguous location ranges of about rows_per_shard rows each. Every boundary is a location in the table, so
        # no range is empty; the first range starts at 0 and the last runs to the largest INT64, so every row is in
        # exactly one.
        cat > shards.sql <<'SQL'
        CREATE OR REPLACE TABLE ~{shards} AS
        WITH boundaries AS (
          SELECT DISTINCT boundary
          FROM (SELECT APPROX_QUANTILES(location, __QUANTILES__) AS q FROM ~{alleles}), UNNEST(q) AS boundary
        ), ranges AS (
          SELECT boundary AS lo, LEAD(boundary) OVER (ORDER BY boundary) AS hi FROM boundaries
        )
        SELECT
          ROW_NUMBER() OVER (ORDER BY lo) - 1 AS shard,
          IF(lo = MIN(lo) OVER (), 0, lo) AS lo,
          IFNULL(hi, 9223372036854775807) AS hi
        FROM ranges
        SQL
        sed -i "s/__QUANTILES__/${quantiles}/" shards.sql
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < shards.sql

        # One headerless gzip export per range, under shard_NNNNN/. A range may land in several files.
        cat > export.sql <<'SQL'
        FOR s IN (SELECT shard, lo, hi FROM ~{shards} ORDER BY shard)
        DO
          EXECUTE IMMEDIATE FORMAT(
            "EXPORT DATA OPTIONS (uri = '%s/shard_%05d/alleles-*.tsv.gz', format = 'CSV', field_delimiter = '\\t', compression = 'GZIP', header = false, overwrite = true) AS SELECT location, ref, alt FROM ~{alleles} WHERE location >= %d AND location < %d",
            "__RUN_DIR__", s.shard, s.lo, s.hi);
        END FOR;
        SQL
        sed -i "s|__RUN_DIR__|${run_dir}|" export.sql
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < export.sql

        cat > shard_count.sql <<'SQL'
        SELECT COUNT(*) FROM ~{shards}
        SQL
        shard_count=$(bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv \
            ~{bq_labels} < shard_count.sql | tail -n 1)

        # Recorded last: a description with run_dir means the export finished.
        jq -cn --arg run_dir "${run_dir}" --argjson shard_count "${shard_count}" \
            --argjson allele_row_count "${allele_row_count}" \
            '{run_dir: $run_dir, shard_count: $shard_count, allele_row_count: $allele_row_count}' > description.json
        bq --apilog=false update --project_id=~{project_id} --description "$(cat description.json)" ~{bq_alleles}

        echo "${run_dir}" > run_dir.txt
        echo "${shard_count}" > shard_count.txt
        echo "${allele_row_count}" > allele_row_count.txt
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 10 HDD"
        preemptible: 0
        # Safe to retry: a retry rebuilds the tables and exports into a new directory.
        maxRetries: 3
        cpu: 1
    }

    output {
        String run_dir = read_string("run_dir.txt")
        Int shard_count = read_int("shard_count.txt")
        Int allele_row_count = read_int("allele_row_count.txt")
    }
}

task ComputeVrsIds {
    input {
        Int shard
        String run_dir
        File reference_fasta
        # Not named in the command: localized beside the FASTA, where GATK looks for them.
        #@ except: UnusedInput
        File reference_fasta_index
        #@ except: UnusedInput
        File reference_dict
        String gatk_docker
        File? gatk_override
    }

    # The columns CreateVrsAlleleIds writes, which this task checks it got.
    String tool_header = "location\tref\talt\talt_offset\tvrs_allele_id\tvrs_location_id\trefget_accession\tref_genome_coord_start\tref_genome_coord_end\tstate_type\tstate_sequence\tstate_length\tstate_repeat_subunit_length"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        export GATK_LOCAL_JAR="~{default="/root/gatk.jar" gatk_override}"
        shard_dir="~{run_dir}/$(printf 'shard_%05d' ~{shard})"

        # Sort by location so the reference is read sequentially; the export does not keep order across files.
        printf 'location\tref\talt\n' > alleles.tsv
        gcloud storage cat "${shard_dir}/alleles-*.tsv.gz" | gunzip |
            LC_ALL=C sort -t "$(printf '\t')" -k1,1n -k2,2 -k3,3 >> alleles.tsv
        input_rows=$(($(wc -l < alleles.tsv) - 1))
        # One output row per ALT, and vet's alt holds every ALT of the row, comma-separated.
        expected_rows=$(tail -n +2 alleles.tsv | awk -F '\t' '{ n += split($3, a, ",") } END { print n + 0 }')

        # No --allow-ref-mismatches: these REFs came from gVCFs called against this reference, so a mismatch means the
        # wrong reference.
        gatk --java-options "-Xmx3g" CreateVrsAlleleIds \
            -R ~{reference_fasta} \
            --alleles alleles.tsv \
            -O vrs.tsv

        if [[ "$(head -n 1 vrs.tsv)" != "$(printf '~{tool_header}')" ]]; then
            echo "Unexpected CreateVrsAlleleIds header: $(head -n 1 vrs.tsv)" >&2
            exit 1
        fi
        rows=$(($(wc -l < vrs.tsv) - 1))
        if [[ "${rows}" -ne "${expected_rows}" ]]; then
            echo "CreateVrsAlleleIds wrote ${rows} rows for ${input_rows} input rows with ${expected_rows} ALTs." >&2
            exit 1
        fi

        # Headerless, for bq load.
        tail -n +2 vrs.tsv | gzip -c > vrs_ids.tsv.gz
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
        File vrs_ids_tsv_gz = "vrs_ids.tsv.gz"
    }
}

# Loads the computed IDs, checks them against the collected alleles, builds the per-row arrays UpdateVetTable writes,
# and merges the new alleles into vrs_allele with the checks ProcessVrsAlleles makes at ingest.
task LoadVrsIds {
    input {
        String project_id
        String dataset_name
        # Intentionally unused: orders this task after vrs_allele exists.
        #@ except: UnusedInput
        Boolean go
        Array[String] shard_paths
        String variants_docker
    }
    meta {
        # Reads and writes BigQuery state, so it must never be call-cached.
        volatile: true
    }

    String bq_labels = "--label service:gvs --label team:variants --label managedby:add_vrs_ids_to_dataset"
    String dataset = "~{project_id}.~{dataset_name}"
    String bq_ids = "~{project_id}:~{dataset_name}.vrs_backfill_ids"
    String vrs_columns = "vrs_allele_id, vrs_location_id, refget_accession, ref_genome_coord_start, ref_genome_coord_end, state_type, state_sequence, state_length, state_repeat_subunit_length"
    # CreateVrsAlleleIds's columns. The VRS columns are empty for an ALT with no ID, and an empty field loads as NULL.
    String ids_schema_json = '[{"name": "location", "type": "INTEGER", "mode": "REQUIRED"},{"name": "ref", "type": "STRING", "mode": "REQUIRED"},{"name": "alt", "type": "STRING", "mode": "REQUIRED"},{"name": "alt_offset", "type": "INTEGER", "mode": "REQUIRED"},{"name": "vrs_allele_id", "type": "STRING", "mode": "NULLABLE"},{"name": "vrs_location_id", "type": "STRING", "mode": "NULLABLE"},{"name": "refget_accession", "type": "STRING", "mode": "NULLABLE"},{"name": "ref_genome_coord_start", "type": "INTEGER", "mode": "NULLABLE"},{"name": "ref_genome_coord_end", "type": "INTEGER", "mode": "NULLABLE"},{"name": "state_type", "type": "STRING", "mode": "NULLABLE"},{"name": "state_sequence", "type": "STRING", "mode": "NULLABLE"},{"name": "state_length", "type": "INTEGER", "mode": "NULLABLE"},{"name": "state_repeat_subunit_length", "type": "INTEGER", "mode": "NULLABLE"}]'

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # Replaced on every attempt, so a retry or a rerun loads the shards once.
        bq --apilog=false rm --project_id=~{project_id} -f -t ~{bq_ids}
        echo '~{ids_schema_json}' > schema.json
        bq --apilog=false mk --project_id=~{project_id} --table --clustering_fields=location ~{bq_ids} schema.json
        # No labels: bq load rejects --label.
        bq --apilog=false load --project_id=~{project_id} --source_format=CSV --field_delimiter=tab ~{bq_ids} '~{sep="," shard_paths}'

        # Every collected row has exactly one ID row per ALT: as many rows as ALTs, no row twice, and no row for an
        # allele that was not collected or for an offset past its ALTs.
        cat > check.sql <<'SQL'
        SELECT
          (SELECT SUM(ARRAY_LENGTH(SPLIT(alt, ','))) FROM `~{dataset}.vrs_backfill_alleles`) AS expected_rows,
          (SELECT COUNT(*) FROM `~{dataset}.vrs_backfill_ids`) AS id_rows,
          (SELECT COUNT(*) FROM (SELECT DISTINCT location, ref, alt, alt_offset FROM `~{dataset}.vrs_backfill_ids`))
            AS distinct_id_rows,
          (SELECT COUNT(*)
           FROM `~{dataset}.vrs_backfill_ids` i
           LEFT JOIN `~{dataset}.vrs_backfill_alleles` a USING (location, ref, alt)
           WHERE a.location IS NULL OR i.alt_offset < 0 OR i.alt_offset >= ARRAY_LENGTH(SPLIT(a.alt, ',')))
            AS unmatched_rows
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} < check.sql | tail -n 1 > check.csv
        IFS=, read -r expected_rows id_rows distinct_id_rows unmatched_rows < check.csv
        if [[ "${id_rows}" -ne "${expected_rows}" || "${distinct_id_rows}" -ne "${id_rows}" || "${unmatched_rows}" -ne 0 ]]; then
            echo "Expected ${expected_rows} ID rows, one per collected ALT; got ${id_rows}, ${distinct_id_rows} of them distinct, ${unmatched_rows} not matching a collected ALT." >&2
            exit 1
        fi

        # The array each vet row gets: one entry per ALT, in ALT order, with the empty-string placeholder
        # (VetCreator.NO_VRS_ALLELE_ID) for an ALT with no ID, as ingest writes it.
        cat > vet_ids.sql <<'SQL'
        CREATE OR REPLACE TABLE `~{dataset}.vrs_backfill_vet_ids`
        CLUSTER BY location
        AS
        SELECT location, ref, alt, ARRAY_AGG(IFNULL(vrs_allele_id, '') ORDER BY alt_offset) AS vrs_allele_ids
        FROM `~{dataset}.vrs_backfill_ids`
        GROUP BY location, ref, alt
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < vet_ids.sql

        # As ProcessVrsAlleles: an ID whose rows disagree means two alleles hashed to one ID, a bug in the computation.
        # Check before merging anything.
        cat > conflicts.sql <<'SQL'
        WITH candidate AS (
          SELECT ~{vrs_columns} FROM `~{dataset}.vrs_backfill_ids` WHERE IFNULL(vrs_allele_id, '') != ''
          UNION ALL
          SELECT ~{vrs_columns} FROM `~{dataset}.vrs_allele`
        )
        SELECT vrs_allele_id
        FROM candidate
        GROUP BY vrs_allele_id
        HAVING COUNT(DISTINCT TO_JSON_STRING(STRUCT(~{vrs_columns}))) > 1
        ORDER BY vrs_allele_id
        LIMIT 10
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} < conflicts.sql | sed 1d > conflicts.txt
        if [[ -s conflicts.txt ]]; then
            echo "These vrs_allele_ids have rows that disagree on location or state (up to 10); nothing was merged:" >&2
            cat conflicts.txt >&2
            exit 1
        fi

        # Idempotent: a rerun inserts nothing already there. All rows of one ID are identical after the check above.
        cat > before.sql <<'SQL'
        SELECT COUNT(*) FROM `~{dataset}.vrs_allele`
        SQL
        before=$(bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} < before.sql | tail -n 1)
        cat > insert.sql <<'SQL'
        INSERT INTO `~{dataset}.vrs_allele` (~{vrs_columns})
        SELECT
          i.vrs_allele_id,
          ANY_VALUE(i.vrs_location_id),
          ANY_VALUE(i.refget_accession),
          ANY_VALUE(i.ref_genome_coord_start),
          ANY_VALUE(i.ref_genome_coord_end),
          ANY_VALUE(i.state_type),
          ANY_VALUE(i.state_sequence),
          ANY_VALUE(i.state_length),
          ANY_VALUE(i.state_repeat_subunit_length)
        FROM `~{dataset}.vrs_backfill_ids` i
        LEFT JOIN `~{dataset}.vrs_allele` t USING (vrs_allele_id)
        WHERE IFNULL(i.vrs_allele_id, '') != '' AND t.vrs_allele_id IS NULL
        GROUP BY i.vrs_allele_id
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < insert.sql
        after=$(bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} < before.sql | tail -n 1)
        echo $(( after - before )) > vrs_alleles_added.txt

        cat > duplicates.sql <<'SQL'
        SELECT vrs_allele_id
        FROM `~{dataset}.vrs_allele`
        GROUP BY vrs_allele_id
        HAVING COUNT(*) > 1
        ORDER BY vrs_allele_id
        LIMIT 10
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} < duplicates.sql | sed 1d > duplicates.txt
        if [[ -s duplicates.txt ]]; then
            echo "vrs_allele holds more than one row for these vrs_allele_ids (up to 10). Was an ingest merging into" >&2
            echo "this dataset at the same time? Deduplicate vrs_allele (see VRS_IMPLEMENTATION.md) and rerun:" >&2
            cat duplicates.txt >&2
            exit 1
        fi
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 10 HDD"
        preemptible: 0
        maxRetries: 3
        cpu: 1
    }

    output {
        Int vrs_alleles_added = read_int("vrs_alleles_added.txt")
        Boolean done = true
    }
}

# Adds vrs_allele_ids to one vet table and fills it in place, then checks every row of the table.
task UpdateVetTable {
    input {
        String project_id
        String dataset_name
        String vet_table
        # Intentionally unused: orders this task after the IDs are loaded and merged into vrs_allele.
        #@ except: UnusedInput
        Boolean go
        String variants_docker
    }
    meta {
        # Writes BigQuery state, so it must never be call-cached.
        volatile: true
    }

    String bq_labels = "--label service:gvs --label team:variants --label managedby:add_vrs_ids_to_dataset"
    String dataset = "~{project_id}.~{dataset_name}"

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # The column goes last, where GvsCreateTables puts it in a VRS dataset; existing rows read it as an empty
        # array. Only rows still empty are updated, so a retry or a rerun skips the work already done. Every vet row's
        # (location, ref, alt) has exactly one row in vrs_backfill_vet_ids, which an UPDATE with a join requires.
        cat > update.sql <<'SQL'
        ALTER TABLE `~{dataset}.~{vet_table}` ADD COLUMN IF NOT EXISTS vrs_allele_ids ARRAY<STRING>;
        UPDATE `~{dataset}.~{vet_table}` v
        SET vrs_allele_ids = m.vrs_allele_ids
        FROM `~{dataset}.vrs_backfill_vet_ids` m
        WHERE v.location = m.location AND v.ref = m.ref AND v.alt = m.alt AND ARRAY_LENGTH(v.vrs_allele_ids) = 0;
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false ~{bq_labels} < update.sql

        # Every row has one ID or placeholder per ALT, and every ID has a vrs_allele row.
        cat > check.sql <<'SQL'
        SELECT
          (SELECT COUNT(*) FROM `~{dataset}.~{vet_table}`) AS vet_rows,
          (SELECT COUNTIF(ARRAY_LENGTH(vrs_allele_ids) != ARRAY_LENGTH(SPLIT(alt, ',')))
           FROM `~{dataset}.~{vet_table}`) AS misaligned_rows,
          (SELECT COUNT(*)
           FROM `~{dataset}.~{vet_table}` v
           CROSS JOIN UNNEST(v.vrs_allele_ids) AS id
           LEFT JOIN `~{dataset}.vrs_allele` a ON a.vrs_allele_id = id
           WHERE id != '' AND a.vrs_allele_id IS NULL) AS dangling_ids
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv ~{bq_labels} < check.sql | tail -n 1 > check.csv
        IFS=, read -r vet_rows misaligned_rows dangling_ids < check.csv
        if [[ "${misaligned_rows}" -ne 0 || "${dangling_ids}" -ne 0 ]]; then
            echo "~{vet_table}: ${misaligned_rows} of ${vet_rows} rows do not have one VRS ID per ALT, and ${dangling_ids} IDs have no vrs_allele row." >&2
            exit 1
        fi
        echo "~{vet_table}: all ${vet_rows} rows have VRS IDs."
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 10 HDD"
        preemptible: 0
        maxRetries: 3
        cpu: 1
    }

    output {
        String vet_table_done = vet_table
    }
}

# Confirms the dataset now reads as carrying VRS IDs, as ResolveEnableVrsIds will see it, then drops the working tables.
task Finish {
    input {
        String project_id
        String dataset_name
        Array[String] vet_tables
        Array[String] updated_vet_tables
        Boolean drop_alt_allele
        String variants_docker
    }
    meta {
        # Reads and writes BigQuery state, so it must never be call-cached.
        volatile: true
    }

    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        echo "project_id = ~{project_id}" > ~/.bigqueryrc

        # Every vet table now has the column, including any created since CheckDataset listed them.
        cat > missing.sql <<'SQL'
        SELECT t.table_name
        FROM `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.TABLES` t
        LEFT JOIN (
          SELECT table_name
          FROM `~{project_id}.~{dataset_name}.INFORMATION_SCHEMA.COLUMNS`
          WHERE column_name = "vrs_allele_ids") c
        USING (table_name)
        WHERE REGEXP_CONTAINS(t.table_name, r"^vet_[0-9]{3}$") AND c.table_name IS NULL
        ORDER BY t.table_name
        SQL
        bq --apilog=false query --project_id=~{project_id} --use_legacy_sql=false --format=csv < missing.sql | sed 1d > missing.txt
        if [[ -s missing.txt ]]; then
            echo "These vet tables still have no vrs_allele_ids column; was a sample ingested during the run?" >&2
            cat missing.txt >&2
            exit 1
        fi
        if ! diff <(sort ~{write_lines(vet_tables)}) <(sort ~{write_lines(updated_vet_tables)}); then
            echo "The vet tables updated are not the vet tables listed." >&2
            exit 1
        fi

        for table in vrs_backfill_vet_ids vrs_backfill_ids vrs_backfill_shards vrs_backfill_alleles; do
            bq --apilog=false rm --project_id=~{project_id} -f -t "~{project_id}:~{dataset_name}.${table}"
        done

        # Last, so that a run that fails before this point leaves alt_allele in place.
        if [ "~{drop_alt_allele}" = "true" ]; then
            bq --apilog=false rm --project_id=~{project_id} -f -t "~{project_id}:~{dataset_name}.alt_allele"
        fi
    >>>

    runtime {
        docker: variants_docker
        memory: "3 GB"
        disks: "local-disk 10 HDD"
        preemptible: 3
        maxRetries: 3
        cpu: 1
    }

    output {
        Boolean done = true
    }
}
