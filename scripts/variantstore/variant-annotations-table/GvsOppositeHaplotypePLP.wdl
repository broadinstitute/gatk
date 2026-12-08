version 1.0

import "../wdl/GvsUtils.wdl" as Utils

# For every starting variant in a P/LP-carrying protein-coding gene, find the samples that carry a pathogenic or
# likely pathogenic variant on the *other* haplotype of the same gene (compound heterozygotes, plus the hom-alt cases
# that are trivially on both haplotypes).
#
# Scoping (CreateScopingTables, skipped if create_scoping_tables is false) builds three tables from the VAT:
#   - the P/LP table: every VAT row whose ClinVar classification is one of plp_classifications,
#   - the coding genes table: genes with any variant that changes an amino acid, a proxy for protein-coding since the
#     VAT has no biotype column, and
#   - the partner table: every VAT vid in a gene that is in both.
# Note that "same gene" means the VAT's gene_id annotation, so a vid annotated to two genes is a partner in each.
#
# Stage A (PrepareShards) reads the scoping tables and turns them into
#   - a global list of P/LP vids for the genes in scope, with the VCF regions that hold them, and
#   - shards of starting vids, each with the merged VCF regions that hold them.
# PhasePLPSites streams the P/LP regions out of the phased VCF once, over all samples, and records which haplotype
# each carrier has each P/LP variant on. That fixes the carriers, so each ScanShard task then streams only its own
# regions, subset to those carriers, and emits (starting vid, gene, sample) triples.
#
# Only the regions named in the region files are read from the VCF: bcftools -R uses the tabix/CSI index to seek, and
# htslib reads gs:// directly, so the VCF is never localized. Note that sample subsetting does not reduce read cost --
# every record still carries every sample's genotype and is decompressed and tokenized in full.
#
# Phase: a P/LP call and a starting call are "opposite" when their alt alleles are in different GT slots, so the phasing
# must be chromosome-wide, as Beagle's statistical phasing (which produced the AoU phased VCFs) is. Phase sets (PS) are
# not read: with block-wise phasing, calls in different blocks would be wrongly reported as phased pairs.
#
# Keys: VAT vids are minimized and left-aligned, so every VCF record is split (`norm -m-any`, which preserves phase:
# `1|2` becomes `1|0` and `0|1`) and left-aligned (`norm -f`) before it is compared. Indel regions are padded by
# `indel_padding_bp` on both sides because a non-normalized record can sit some distance from its left-aligned
# position. The per-shard stats report how many starting vids matched a VCF record, SNVs and indels separately, which
# is the Q17 join rate in the design doc.
#
# Each contig runs independently and in parallel, from PrepareShards through GatherResults, against its own phased VCF.
# MergeContigs then combines the per-contig results, so each output covers every contig, and LoadPairs appends the
# pairs to a BigQuery table if pairs_table_name is set.
#
# The tasks' Python is in scripts/variantstore/scripts/opposite_haplotype_plp.py, one subcommand per task, with unit
# tests in test/test_opposite_haplotype_plp.py. It runs from the Variants image, so a change to it takes effect only
# once the image is rebuilt and variants_docker in GvsUtils.wdl is bumped.
workflow GvsOppositeHaplotypePLP {
    input {
        # Contigs to process, named as in the VCFs, with the phased VCF for each at the same position in phased_vcfs
        # (and its index in phased_vcf_indexes, if given). The VCFs are never localized; they are read remotely by
        # region.
        Array[String] contigs = ["chr20"]
        Array[File] phased_vcfs
        Array[File]? phased_vcf_indexes

        String project_id
        String dataset

        # Build the scoping tables from the VAT before anything else. Set false to reuse tables from an earlier run.
        Boolean create_scoping_tables = true
        # Required when create_scoping_tables is true.
        String? vat_table_name
        # ClinVar classifications that count as P/LP. Matched exactly against the elements of clinvar_classification.
        Array[String] plp_classifications = ["pathogenic", "likely pathogenic"]
        # Without this, a scoping table that already exists fails the run instead of being replaced.
        Boolean overwrite_scoping_tables = false

        String partner_vids_table_name = "via_new_clinvar_p_lp_gene_partner_vids"
        String plp_vids_table_name = "via_new_clinvar_p_lp_vat_entries"
        String coding_genes_table_name = "via_new_clinvar_coding_genes"

        # Table in project_id.dataset to append the pairs to, created if it does not exist. Never replaced, so runs over
        # different contigs can share one table; a run fails rather than load a contig that already has rows there.
        String? pairs_table_name

        # Optional BED (0-based half-open) or Picard .interval_list (1-based inclusive) narrowing the *starting*
        # variants. The P/LP variants of every gene touched are always included, wherever they lie in the gene, so
        # the answer for each starting variant inside the intervals is complete. Every contig processed needs at least
        # one interval, or its PrepareShards fails.
        File? intervals

        Int vids_per_shard = 50000
        Int indel_padding_bp = 1000
        Int region_merge_gap_bp = 1000

        # Set if the bucket holding the phased VCF is requester pays.
        String? requester_pays_project

        Int plp_disk_gb = 200
        # PhasePLPSites holds full-width records (every sample) in norm's re-sort window.
        Int plp_memory_gb = 8
        Int shard_disk_gb = 100
        Int shard_cpu = 4
        Int shard_preemptible = 1

        String reference_name = "hg38"
    }

    call Utils.GetToolVersions

    call Utils.GetReference {
        input:
            reference_name = reference_name,
            basic_docker = GetToolVersions.basic_docker,
    }

    if (create_scoping_tables) {
        call CreateScopingTables {
            input:
                project_id = project_id,
                dataset = dataset,
                vat_table_name = vat_table_name,
                plp_classifications = plp_classifications,
                overwrite = overwrite_scoping_tables,
                plp_vids_table_name = plp_vids_table_name,
                coding_genes_table_name = coding_genes_table_name,
                partner_vids_table_name = partner_vids_table_name,
                variants_docker = GetToolVersions.variants_docker,
        }
    }

    # zip fails unless its arrays are the same length, which makes these the checks that the inputs line up.
    Array[Pair[String, File]] contig_vcfs = zip(contigs, phased_vcfs)
    Array[Pair[String, File]] contig_vcf_indexes = if defined(phased_vcf_indexes)
        then zip(contigs, select_first([phased_vcf_indexes])) else []

    # Everything the ScanShard scatter below reads from outside it must be a defined value. Cromwell runs an inner
    # scatter as a sub-workflow and does not pass it an unset optional, so a File? or String? left unset fails with
    # "Failed to lookup input value for required input". The tasks treat an empty string as "not set", via `-n`.
    String requester_pays = select_first([requester_pays_project, ""])

    scatter (i in range(length(contig_vcfs))) {
        String contig = contig_vcfs[i].left
        File phased_vcf = contig_vcfs[i].right
        String phased_vcf_index = if i < length(contig_vcf_indexes) then "~{contig_vcf_indexes[i].right}" else ""

        call PrepareShards {
            input:
                project_id = project_id,
                dataset = dataset,
                # The same names either way; taking them from CreateScopingTables when it ran makes PrepareShards wait
                # for the tables to exist.
                partner_vids_table_name = select_first([CreateScopingTables.partner_table, partner_vids_table_name]),
                plp_vids_table_name = select_first([CreateScopingTables.plp_table, plp_vids_table_name]),
                contig = contig,
                intervals = intervals,
                vids_per_shard = vids_per_shard,
                indel_padding_bp = indel_padding_bp,
                region_merge_gap_bp = region_merge_gap_bp,
                variants_docker = GetToolVersions.variants_docker,
        }

        call PhasePLPSites {
            input:
                phased_vcf = phased_vcf,
                phased_vcf_index = phased_vcf_index,
                plp_vids = PrepareShards.plp_vids,
                plp_regions = PrepareShards.plp_regions,
                reference_fasta = GetReference.reference.reference_fasta,
                reference_fasta_index = GetReference.reference.reference_fasta_index,
                requester_pays_project = requester_pays,
                disk_gb = plp_disk_gb,
                memory_gb = plp_memory_gb,
                variants_docker = GetToolVersions.variants_docker,
        }

        scatter (shard in PrepareShards.shards) {
            call ScanShard {
                input:
                    shard = shard,
                    phased_vcf = phased_vcf,
                    phased_vcf_index = phased_vcf_index,
                    plp_vids = PrepareShards.plp_vids,
                    plp_haps = PhasePLPSites.plp_haps,
                    reference_fasta = GetReference.reference.reference_fasta,
                    reference_fasta_index = GetReference.reference.reference_fasta_index,
                    requester_pays_project = requester_pays,
                    indel_padding_bp = indel_padding_bp,
                    cpu = shard_cpu,
                    disk_gb = shard_disk_gb,
                    preemptible = shard_preemptible,
                    variants_docker = GetToolVersions.variants_docker,
            }
        }

        call GatherResults {
            input:
                pairs = ScanShard.pairs,
                undetermined = ScanShard.undetermined,
                unmatched_start_vids = ScanShard.unmatched_start_vids,
                classified_unmatched = ScanShard.classified_unmatched,
                shard_stats = ScanShard.stats,
                prepare_stats = PrepareShards.stats,
                plp_stats = PhasePLPSites.stats,
                variants_docker = GetToolVersions.variants_docker,
        }
    }

    call MergeContigs {
        input:
            contigs = contig,
            pairs = GatherResults.all_pairs,
            undetermined = GatherResults.all_undetermined,
            unmatched_start_vids = GatherResults.all_unmatched_start_vids,
            classified_unmatched = GatherResults.all_classified_unmatched,
            summaries = GatherResults.summary,
            variants_docker = GetToolVersions.variants_docker,
    }

    if (defined(pairs_table_name)) {
        call LoadPairs {
            input:
                pairs = MergeContigs.pairs,
                project_id = project_id,
                dataset = dataset,
                pairs_table_name = select_first([pairs_table_name]),
                variants_docker = GetToolVersions.variants_docker,
        }
    }

    output {
        File pairs = MergeContigs.pairs
        File undetermined = MergeContigs.undetermined
        File unmatched_start_vids = MergeContigs.unmatched_start_vids
        File classified_unmatched = MergeContigs.classified_unmatched
        # Keyed by contig.
        File summary = MergeContigs.summary
        # Per contig, in the order of contigs.
        Array[File] classified_unmatched_by_contig = GatherResults.all_classified_unmatched
        Array[File] unmatched_plp_vids = PhasePLPSites.unmatched_plp_vids
        Array[File] plp_haps = PhasePLPSites.plp_haps
        File? scoping_stats = CreateScopingTables.stats
        File? load_stats = LoadPairs.stats
    }
}

task CreateScopingTables {
    input {
        String project_id
        String dataset
        String? vat_table_name
        Array[String] plp_classifications
        Boolean overwrite
        String plp_vids_table_name
        String coding_genes_table_name
        String partner_vids_table_name
        String variants_docker
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        python3 /app/opposite_haplotype_plp.py create-scoping-tables \
            --project-id "~{project_id}" \
            --dataset "~{dataset}" \
            --vat-table "~{default='' vat_table_name}" \
            --plp-table "~{plp_vids_table_name}" \
            --coding-table "~{coding_genes_table_name}" \
            --partner-table "~{partner_vids_table_name}" \
            --plp-classifications-file ~{write_lines(plp_classifications)} \
            ~{true='--overwrite' false='' overwrite}

        cat scoping_stats.json
    >>>
    runtime {
        docker: variants_docker
        memory: "4 GiB"
        disks: "local-disk 10 HDD"
        cpu: 1
    }
    output {
        String plp_table = plp_vids_table_name
        String partner_table = partner_vids_table_name
        File stats = "scoping_stats.json"
    }
}

task PrepareShards {
    input {
        String project_id
        String dataset
        String partner_vids_table_name
        String plp_vids_table_name
        String contig
        File? intervals
        Int vids_per_shard
        Int indel_padding_bp
        Int region_merge_gap_bp
        String variants_docker
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        python3 /app/opposite_haplotype_plp.py prepare-shards \
            --project-id "~{project_id}" \
            --dataset "~{dataset}" \
            --partner-table "~{partner_vids_table_name}" \
            --plp-table "~{plp_vids_table_name}" \
            --contig "~{contig}" \
            --intervals "~{default='' intervals}" \
            --vids-per-shard ~{vids_per_shard} \
            --indel-padding ~{indel_padding_bp} \
            --merge-gap ~{region_merge_gap_bp}

        cat prepare_stats.json
    >>>
    runtime {
        docker: variants_docker
        memory: "8 GiB"
        disks: "local-disk 50 HDD"
        cpu: 2
        maxRetries: 3
    }
    output {
        Array[File] shards = glob("shards/*.tar")
        File plp_vids = "plp_vids.tsv"
        File plp_regions = "plp_regions.tsv"
        File stats = "prepare_stats.json"
    }
}

task PhasePLPSites {
    input {
        File phased_vcf
        String? phased_vcf_index
        File plp_vids
        File plp_regions
        # Files, not the Reference struct's Strings: given a gs:// path, norm -f fetches sequence over HTTP for
        # every realigned record, and one transient error fails the task. Cromwell localizes the index next
        # to the FASTA, where htslib looks for it.
        File reference_fasta
        File reference_fasta_index
        String? requester_pays_project
        Int disk_gb
        Int memory_gb
        String variants_docker
    }
    parameter_meta {
        phased_vcf: {
            localization_optional: true
        }
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        # htslib reads GCS_OAUTH_TOKEN once, when the file is opened, so a stream that outlives the token fails on its
        # next reconnect. HTS_AUTH_LOCATION is instead re-read whenever the token it last read is within 60 s of its
        # stated expiry. gcloud hands out tokens with at least a few minutes left, so refresh the file every minute
        # and claim a 2 minute lifetime: no token is then used for longer than about 2 minutes after it was minted.
        unset GCS_OAUTH_TOKEN
        export HTS_AUTH_LOCATION="$(mktemp -d)/token.json"
        write_token() {
            set +o xtrace
            printf '{"access_token": "%s", "token_type": "Bearer", "expires_in": 120}\n' \
                "$(gcloud auth application-default print-access-token)" > "${HTS_AUTH_LOCATION}.tmp"
            mv "${HTS_AUTH_LOCATION}.tmp" "${HTS_AUTH_LOCATION}"
            set -o xtrace
        }
        write_token
        ( while true; do sleep 60; write_token; done ) &
        trap "kill $! 2> /dev/null || true" EXIT
        if [[ -n "~{default='' requester_pays_project}" ]]
        then
            export GCS_REQUESTER_PAYS_PROJECT="~{default='' requester_pays_project}"
        fi

        vcf="~{phased_vcf}"
        if [[ -n "~{default='' phased_vcf_index}" ]]
        then
            vcf="${vcf}##idx##~{default='' phased_vcf_index}"
        fi

        bcftools head "${vcf}" > header.txt
        grep '^#CHROM' header.txt | cut -f 10- | tr '\t' '\n' | wc -l > vcf_sample_count.txt

        # All samples: this is the pass that discovers who the carriers are.
        # GT is the only FORMAT field, but INFO carries Number=A fields (AC, AF) that norm would otherwise split on
        # every record, so drop it first.
        # The norm logs are parsed below, so they go to files; on failure, show them, since they may hold the error.
        # An out-of-memory kill prints nothing, so report peak memory as well as disk. Best effort: the file depends on
        # the cgroup version.
        report_resources() {
            df -h .
            cat /sys/fs/cgroup/memory.peak /sys/fs/cgroup/memory/memory.max_usage_in_bytes 2> /dev/null \
                | awk '{ printf "peak memory: %.2f GiB\n", $1 / 2^30 }' || true
        }
        bcftools view --threads 4 --regions-file ~{plp_regions} --output-type u "${vcf}" \
            | bcftools annotate --remove INFO --output-type u \
            | bcftools norm --multiallelics -any --output-type u 2> split.log \
            | bcftools norm --fasta-ref ~{reference_fasta} --check-ref w \
                --output-type b --output plp.bcf 2> realign.log \
            || { rc=$?; cat split.log realign.log >&2; report_resources >&2; exit ${rc}; }
        cat split.log realign.log
        ls -l plp.bcf
        report_resources

        python3 /app/opposite_haplotype_plp.py phase-plp-sites \
            --plp-vids ~{plp_vids} \
            --bcf plp.bcf \
            --vcf-sample-count vcf_sample_count.txt \
            --split-log split.log \
            --realign-log realign.log

        cat plp_stats.json
    >>>
    runtime {
        docker: variants_docker
        memory: "~{memory_gb} GiB"
        disks: "local-disk ~{disk_gb} SSD"
        cpu: 4
        maxRetries: 3
    }
    output {
        File plp_haps = "plp_haps.tsv.gz"
        File unmatched_plp_vids = "unmatched_plp_vids.tsv"
        File stats = "plp_stats.json"
    }
}

task ScanShard {
    input {
        File shard
        File phased_vcf
        String? phased_vcf_index
        File plp_vids
        File plp_haps
        # Files, not the Reference struct's Strings: given a gs:// path, norm -f fetches sequence over HTTP for
        # every realigned record, and one transient error fails the task. Cromwell localizes the index next
        # to the FASTA, where htslib looks for it.
        File reference_fasta
        File reference_fasta_index
        String? requester_pays_project
        Int indel_padding_bp
        Int cpu
        Int disk_gb
        Int preemptible
        String variants_docker
    }
    parameter_meta {
        phased_vcf: {
            localization_optional: true
        }
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        # See PhasePLPSites for why the token goes through HTS_AUTH_LOCATION rather than GCS_OAUTH_TOKEN.
        unset GCS_OAUTH_TOKEN
        export HTS_AUTH_LOCATION="$(mktemp -d)/token.json"
        write_token() {
            set +o xtrace
            printf '{"access_token": "%s", "token_type": "Bearer", "expires_in": 120}\n' \
                "$(gcloud auth application-default print-access-token)" > "${HTS_AUTH_LOCATION}.tmp"
            mv "${HTS_AUTH_LOCATION}.tmp" "${HTS_AUTH_LOCATION}"
            set -o xtrace
        }
        write_token
        ( while true; do sleep 60; write_token; done ) &
        trap "kill $! 2> /dev/null || true" EXIT
        if [[ -n "~{default='' requester_pays_project}" ]]
        then
            export GCS_REQUESTER_PAYS_PROJECT="~{default='' requester_pays_project}"
        fi

        vcf="~{phased_vcf}"
        if [[ -n "~{default='' phased_vcf_index}" ]]
        then
            vcf="${vcf}##idx##~{default='' phased_vcf_index}"
        fi

        tar xf ~{shard}

        # As in PhasePLPSites: an out-of-memory kill prints nothing, so on failure report peak memory as well as disk.
        # The scan-shard step below is the one that ran out of memory on Foxtrot.
        report_resources() {
            df -h .
            cat /sys/fs/cgroup/memory.peak /sys/fs/cgroup/memory/memory.max_usage_in_bytes 2> /dev/null \
                | awk '{ printf "peak memory: %.2f GiB\n", $1 / 2^30 }' || true
        }

        # Carriers: samples with a P/LP call in any gene this shard touches. Only they can produce an answer here.
        cut -f 2 start_vids.tsv | sort -u > shard_genes.txt
        awk -F '\t' 'NR == FNR { genes[$1]; next } ($2 in genes) { print $1 }' shard_genes.txt ~{plp_vids} \
            | sort -u > shard_plp_vids.txt
        gzip -dc ~{plp_haps} \
            | awk -F '\t' 'NR == FNR { vids[$1]; next } ($1 in vids) { print $2 }' shard_plp_vids.txt - \
            | sort -u > carriers.txt
        wc -l shard_genes.txt shard_plp_vids.txt carriers.txt

        if [[ -s carriers.txt ]]
        then
            bcftools view --threads ~{cpu} --regions-file start_regions.tsv --samples-file carriers.txt --no-update \
                --output-type u "${vcf}" \
                | bcftools annotate --remove INFO --output-type u \
                | bcftools norm --multiallelics -any --output-type u 2> split.log \
                | bcftools norm --fasta-ref ~{reference_fasta} --check-ref w \
                    --output-type b --output start.bcf 2> realign.log \
                || { rc=$?; cat split.log realign.log >&2; report_resources >&2; exit ${rc}; }
            cat split.log realign.log
        else
            # Nothing to pair against, so skip the VCF entirely. GatherResults leaves this shard out of the match rates.
            touch split.log realign.log
        fi

        python3 /app/opposite_haplotype_plp.py scan-shard \
            --start-vids start_vids.tsv \
            --plp-vids ~{plp_vids} \
            --plp-haps ~{plp_haps} \
            --bcf start.bcf \
            --split-log split.log \
            --realign-log realign.log \
            --indel-padding ~{indel_padding_bp} \
            || { rc=$?; report_resources >&2; exit ${rc}; }

        cat shard_stats.json
    >>>
    runtime {
        docker: variants_docker
        # One Foxtrot shard failed at 16 GiB and passed at 32 (see the note on `seen` in scan_shard). Terra's "Retry
        # with more memory" option did not retry it. To get such a shard through, raise this literal and resubmit
        # with call caching on: Cromwell leaves memory out of the call-cache hash, so every shard that already
        # succeeded is a cache hit and only the failed one runs again. Then set it back. It stays a literal rather
        # than an input for that reason, since a changed input value changes every shard's cache key and reruns them
        # all.
        memory: "16 GiB"
        disks: "local-disk ~{disk_gb} SSD"
        cpu: cpu
        preemptible: preemptible
        maxRetries: 3
    }
    output {
        File pairs = "pairs.tsv.gz"
        File undetermined = "undetermined.tsv.gz"
        File unmatched_start_vids = "unmatched_start_vids.tsv"
        File classified_unmatched = "classified_unmatched.tsv"
        File stats = "shard_stats.json"
    }
}

task GatherResults {
    input {
        Array[File] pairs
        Array[File] undetermined
        Array[File] unmatched_start_vids
        Array[File] classified_unmatched
        Array[File] shard_stats
        File prepare_stats
        File plp_stats
        String variants_docker
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        # Concatenated gzip members are themselves a valid gzip file.
        printf 'vid\tgene_id\tsample\tbasis\tplp_vids\n' | gzip > pairs.tsv.gz
        cat ~{sep=' ' pairs} >> pairs.tsv.gz
        printf 'vid\tgene_id\tsample\tplp_vids\n' | gzip > undetermined.tsv.gz
        cat ~{sep=' ' undetermined} >> undetermined.tsv.gz
        cat ~{sep=' ' unmatched_start_vids} | gzip > unmatched_start_vids.tsv.gz
        { printf 'vid\ttype\tcategory\tnormalized_records_at_position_or_nearby_indel_positions\n'
          cat ~{sep=' ' classified_unmatched}; } | gzip > classified_unmatched.tsv.gz

        # Fails, after writing summary.json, if any shard counted duplicate calls after normalization: ScanShard's
        # answer for those would depend on VCF record order. It never happened on Foxtrot.
        python3 /app/opposite_haplotype_plp.py gather-summary \
            --prepare-stats ~{prepare_stats} \
            --plp-stats ~{plp_stats} \
            ~{sep=' ' shard_stats}

        cat summary.json
    >>>
    runtime {
        docker: variants_docker
        memory: "4 GiB"
        disks: "local-disk 100 HDD"
        cpu: 1
        maxRetries: 3
    }
    output {
        File all_pairs = "pairs.tsv.gz"
        File all_undetermined = "undetermined.tsv.gz"
        File all_unmatched_start_vids = "unmatched_start_vids.tsv.gz"
        File all_classified_unmatched = "classified_unmatched.tsv.gz"
        File summary = "summary.json"
    }
}

task MergeContigs {
    input {
        Array[String] contigs
        Array[File] pairs
        Array[File] undetermined
        Array[File] unmatched_start_vids
        Array[File] classified_unmatched
        Array[File] summaries
        String variants_docker
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        # Every per-contig file but unmatched_start_vids starts with a header line; keep only the first file's.
        merge() {
            local out=$1 first=$2
            shift 2
            { gunzip -c "${first}"; for f in "$@"; do gunzip -c "${f}" | tail -n +2; done; } | gzip > "${out}"
        }
        merge pairs.tsv.gz ~{sep=' ' pairs}
        merge undetermined.tsv.gz ~{sep=' ' undetermined}
        merge classified_unmatched.tsv.gz ~{sep=' ' classified_unmatched}
        # Concatenated gzip members are themselves a valid gzip file.
        cat ~{sep=' ' unmatched_start_vids} > unmatched_start_vids.tsv.gz

        python3 /app/opposite_haplotype_plp.py merge-summaries \
            --contigs-file ~{write_lines(contigs)} \
            ~{sep=' ' summaries}

        for f in pairs undetermined classified_unmatched unmatched_start_vids
        do
            echo "${f}: $(gunzip -c ${f}.tsv.gz | wc -l) lines"
        done
    >>>
    runtime {
        docker: variants_docker
        memory: "4 GiB"
        disks: "local-disk 100 HDD"
        cpu: 1
        maxRetries: 3
    }
    output {
        File pairs = "pairs.tsv.gz"
        File undetermined = "undetermined.tsv.gz"
        File unmatched_start_vids = "unmatched_start_vids.tsv.gz"
        File classified_unmatched = "classified_unmatched.tsv.gz"
        File summary = "summary.json"
    }
}

task LoadPairs {
    input {
        File pairs
        String project_id
        String dataset
        String pairs_table_name
        String variants_docker
    }
    command <<<
        # Prepend date, time and pwd to xtrace log entries.
        PS4='\D{+%F %T} \w $ '
        set -o errexit -o nounset -o pipefail -o xtrace

        gunzip -c ~{pairs} > pairs.tsv

        python3 /app/opposite_haplotype_plp.py load-pairs \
            --pairs pairs.tsv \
            --project-id "~{project_id}" \
            --dataset "~{dataset}" \
            --table "~{pairs_table_name}"

        cat load_stats.json
    >>>
    runtime {
        docker: variants_docker
        memory: "4 GiB"
        disks: "local-disk 100 HDD"
        cpu: 1
    }
    output {
        File stats = "load_stats.json"
    }
}
