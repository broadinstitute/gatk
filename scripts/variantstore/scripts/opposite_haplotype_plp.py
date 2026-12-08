#!/usr/bin/env python3
"""The Python behind GvsOppositeHaplotypePLP.wdl, one subcommand per task.

For every starting variant in a P/LP-carrying protein-coding gene, the workflow finds the samples that carry a ClinVar
pathogenic or likely pathogenic variant on the *other* haplotype of the same gene. The starting variant can have any
ClinVar status; only its partner has to be P/LP. The WDL header describes the stages. This module holds the logic,
so that it can be unit-tested; the WDL keeps the bcftools pipelines and the shell around them.

Subcommands, in workflow order:

    create-scoping-tables   CreateScopingTables: build the P/LP, coding-gene and partner-vid tables from a VAT
    prepare-shards          PrepareShards: shard one contig's starting vids and write the VCF regions to read
    phase-plp-sites         PhasePLPSites: record which haplotype each carrier has each P/LP variant on
    scan-shard              ScanShard: pair each starting call with P/LP calls on the other haplotype
    gather-summary          GatherResults: combine one contig's stats into summary.json
    merge-summaries         MergeContigs: key the per-contig summaries by contig
    load-pairs              LoadPairs: append the pairs to a BigQuery table, refusing contigs already loaded

The pure functions (hap_of, relation, vid_span, merge_regions, assign_shards, classify_unmatched and so on) carry the
rules. PhasePLPSites and ScanShard share them, which matters: relation() compares a haplotype from one pass with a
haplotype from the other, and the two passes must produce the same vid from the same record.
"""

import argparse
import bisect
import datetime
import gzip
import json
import os
import subprocess
import sys
import tarfile
import uuid
from collections import Counter, defaultdict

# The BigQuery client is imported where it is used, so that the pure functions can be tested without it.


# ---------------------------------------------------------------------------------------------------------------------
# Variant keys, genotypes and haplotypes
# ---------------------------------------------------------------------------------------------------------------------

def key(chrom, pos, ref, alt):
    """The VAT vid for a VCF record: chromosome without its 'chr' prefix, position, REF and ALT, joined by '-'."""
    return f"{chrom.removeprefix('chr')}-{pos}-{ref}-{alt}"


def is_indel(vid):
    _, _, ref, alt = vid.split("-")
    return len(ref) != len(alt)


def hap_of(gt):
    """'1', '2', '12' (both), 'U' (unphased het), 'H' (haploid alt) or None (no alt allele)."""
    alleles = gt.replace("|", "/").split("/")
    alt = [a not in ("0", ".") for a in alleles]
    if not any(alt):
        return None
    if len(alleles) == 1:
        return "H"
    if all(alt):
        return "12"
    if "|" not in gt:
        return "U"
    return "1" if alt[0] else "2"


def relation(p_hap, v_hap):
    """How a P/LP call and a starting-variant call in one sample relate.

    'phased' when they are on opposite haplotypes, 'homalt' when either is on both (so the other is necessarily
    opposite it, phase or no phase), 'undetermined' when an unphased het leaves it open, else None (same haplotype).

    A haploid ('H') P/LP call is not handled: against a diploid starting call it falls through to the last line and
    counts as 'phased' whichever haplotype the starting call is on. Haploid starting calls are skipped before this is
    reached, so it takes a sample with mixed ploidy within one gene, which only a gene crossing a PAR boundary allows.
    Every Foxtrot contig had no haploid P/LP calls (carrier_calls_by_haplotype H = 0 in plp_stats.json), and this is
    kept as it was when those results were produced. Check that count before trusting a new run's pairs."""
    if p_hap == "12" or v_hap == "12":
        return "homalt"
    if p_hap == "U" or v_hap == "U":
        return "undetermined"
    return "phased" if p_hap != v_hap else None


# ---------------------------------------------------------------------------------------------------------------------
# bcftools
# ---------------------------------------------------------------------------------------------------------------------

def norm_counts(path):
    """The 'Lines total/split/joined/realigned/...' summary bcftools norm writes to stderr, as a dict."""
    with open(path) as f:
        for line in f:
            if line.startswith("Lines"):
                _, names, values = line.split()
                return dict(zip(names.rstrip(":").split("/"), map(int, values.split("/"))))
    return {}


def count_ref_mismatches(path):
    """The REF_MISMATCH warnings `bcftools norm --check-ref w` writes, one per line."""
    with open(path) as f:
        return sum(1 for line in f if line.startswith("REF_MISMATCH"))


SITE_FORMAT = "%CHROM\\t%POS\\t%REF\\t%ALT\\n"
CALL_FORMAT = "[%CHROM\\t%POS\\t%REF\\t%ALT\\t%SAMPLE\\t%GT\\n]"
ALT_CALLS_ONLY = ("-i", 'GT="alt"')


def query(bcf, fmt, *args):
    """Rows of `bcftools query -f fmt` over bcf, split on tabs."""
    proc = subprocess.Popen(["bcftools", "query", *args, "-f", fmt, bcf], stdout=subprocess.PIPE, text=True)
    with proc.stdout:
        for line in proc.stdout:
            yield line.rstrip("\n").split("\t")
    if proc.wait() != 0:
        sys.exit(f"bcftools query failed with exit code {proc.returncode}")


def site_records(bcf):
    """(chrom, pos, ref, alt) for every record."""
    return query(bcf, SITE_FORMAT)


def alt_call_records(bcf):
    """(chrom, pos, ref, alt, sample, gt) for every call with an alt allele."""
    return query(bcf, CALL_FORMAT, *ALT_CALLS_ONLY)


# ---------------------------------------------------------------------------------------------------------------------
# Regions and shards
# ---------------------------------------------------------------------------------------------------------------------

def read_intervals(path, contig):
    """0-based half-open (start, end) pairs on `contig`, from a BED or a Picard interval list, and the number of
    intervals on other contigs. No path means the whole contig."""
    if not path:
        return [(0, 1 << 40)], 0
    is_interval_list = path.endswith(".interval_list")
    kept, other_contigs = [], 0
    with open(path) as f:
        for line in f:
            if line.startswith("@"):
                is_interval_list = True
                continue
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split()
            start, end = int(fields[1]), int(fields[2])
            if is_interval_list:
                start -= 1
            if fields[0] != contig:
                other_contigs += 1
                continue
            kept.append((start, end))
    return kept, other_contigs


def vid_span(vid, indel_padding):
    """1-based inclusive span of the VCF records that could normalize to this vid.

    SNVs and MNPs are not moved by left-alignment, and an unminimized record that contains one still overlaps it,
    which `bcftools view -R` catches by default. Indels can move, so pad them."""
    _, pos, ref, alt = vid.split("-")
    pos = int(pos)
    if len(ref) == len(alt):
        return pos, pos + len(ref) - 1
    return max(1, pos - indel_padding), pos + max(len(ref), len(alt)) + indel_padding


def merge_regions(vids, indel_padding, merge_gap):
    """The vids' spans, merged wherever two are at most merge_gap bp apart, as sorted [start, end] pairs."""
    merged = []
    for start, end in sorted(vid_span(v, indel_padding) for v in vids):
        if merged and start <= merged[-1][1] + merge_gap + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def write_regions(path, contig, vids, indel_padding, merge_gap):
    """Write the merged regions as a bcftools regions file and return (number of regions, bp covered)."""
    merged = merge_regions(vids, indel_padding, merge_gap)
    # 1-based inclusive CHROM/BEG/END; bcftools only treats a regions file as 0-based if it is named .bed.
    with open(path, "w") as f:
        for start, end in merged:
            f.write(f"{contig}\t{start}\t{end}\n")
    return len(merged), sum(end - start + 1 for start, end in merged)


def assign_shards(rows, vids_per_shard):
    """Group (vid, gene_id, position) rows, sorted by position, into shards of (vid, gene_id) pairs.

    A shard closes once it holds vids_per_shard distinct vids, but never between two rows at the same position, so
    each starting vid belongs to exactly one shard. A VCF record can still be read by two neighboring shards, since
    indel regions are padded, but each shard reports only its own starting vids. A vid in several genes has one row
    per gene, all in the same shard."""
    shard = []
    n_in_shard = 0
    last_vid = last_pos = None
    for vid, gene_id, position in rows:
        if vid != last_vid:
            if n_in_shard >= vids_per_shard and position != last_pos:
                yield shard
                shard, n_in_shard = [], 0
            n_in_shard += 1
        shard.append((vid, gene_id))
        last_vid, last_pos = vid, position
    if shard:
        yield shard


# ---------------------------------------------------------------------------------------------------------------------
# BigQuery
# ---------------------------------------------------------------------------------------------------------------------

def run_query(client, sql, params=()):
    """Run sql with the given query parameters and return (job, rows)."""
    from google.cloud import bigquery
    job = client.query(sql, job_config=bigquery.QueryJobConfig(query_parameters=list(params)))
    rows = list(job.result())
    return job, rows


def table_description(text, vat_table):
    # A JSON string is also a valid BigQuery string literal.
    return json.dumps(f"{text} Built from {vat_table} by GvsOppositeHaplotypePLP.")


def scoping_table_sql(fq, vat_table, plp_table, coding_table, partner_table, classifications):
    """The three CREATE OR REPLACE statements, in the order they must run. fq() makes a fully qualified table name."""
    plp_description = table_description(
        "VAT rows whose clinvar_classification includes one of: " + ", ".join(classifications) + ".", vat_table)
    coding_description = table_description(
        "Genes with at least one VAT row with a non-null aa_change, a proxy for protein-coding.", vat_table)
    partner_description = table_description(
        f"Every VAT vid in a gene that is in both {plp_table} and {coding_table}, one row per (vid, gene_id).",
        vat_table)
    plp_sql = f"""
        CREATE OR REPLACE TABLE {fq(plp_table)}
        OPTIONS (description = {plp_description})
        AS
        SELECT DISTINCT vid, clinvar_classification, contig, position, gene_id, gene_symbol
        FROM {fq(vat_table)}
        WHERE EXISTS (
          SELECT 1 FROM UNNEST(clinvar_classification) AS classification
          WHERE classification IN UNNEST(@plp_classifications)
        )
    """
    coding_sql = f"""
        CREATE OR REPLACE TABLE {fq(coding_table)}
        OPTIONS (description = {coding_description})
        AS
        SELECT gene_id
        FROM {fq(vat_table)}
        WHERE gene_id IS NOT NULL
        GROUP BY gene_id
        HAVING LOGICAL_OR(aa_change IS NOT NULL)
    """
    # Clustered for PrepareShards, which reads it by contig and position.
    partner_sql = f"""
        CREATE OR REPLACE TABLE {fq(partner_table)}
        CLUSTER BY contig, position
        OPTIONS (description = {partner_description})
        AS
        WITH plp_genes AS (
          SELECT DISTINCT p.gene_id
          FROM {fq(plp_table)} AS p
          JOIN {fq(coding_table)} AS c USING (gene_id)
        )
        SELECT DISTINCT v.vid, v.gene_id, v.contig, v.position
        FROM {fq(vat_table)} AS v
        JOIN plp_genes AS g USING (gene_id)
    """
    return plp_sql, coding_sql, partner_sql


def check_scoping_targets(vat_table, targets):
    """Exit unless the target names are distinct from each other and from the VAT."""
    if vat_table in targets or len(set(targets)) < len(targets):
        sys.exit(f"Scoping table names must be distinct from each other and from the VAT: {vat_table}, {targets}")


def create_scoping_tables(client, project_id, dataset, vat_table, plp_table, coding_table, partner_table, overwrite,
                          classifications, out_path="scoping_stats.json"):
    from google.api_core.exceptions import NotFound
    from google.cloud import bigquery

    if not vat_table:
        sys.exit("vat_table_name is required when create_scoping_tables is true")
    if not classifications:
        sys.exit("plp_classifications is empty")
    targets = (plp_table, coding_table, partner_table)
    check_scoping_targets(vat_table, targets)

    def fq(table):
        return f"`{project_id}.{dataset}.{table}`"

    existing = []
    for table in targets:
        try:
            client.get_table(f"{project_id}.{dataset}.{table}")
            existing.append(table)
        except NotFound:
            pass
    if existing and not overwrite:
        sys.exit(f"Scoping tables already exist in {project_id}.{dataset}: {', '.join(existing)}. Set "
                 "overwrite_scoping_tables to replace them, choose other table names, or set create_scoping_tables "
                 "to false to use them as they are.")

    bytes_processed = 0

    def run(sql, params=()):
        nonlocal bytes_processed
        job, rows = run_query(client, sql, params)
        bytes_processed += job.total_bytes_processed or 0
        return rows

    plp_sql, coding_sql, partner_sql = scoping_table_sql(fq, vat_table, plp_table, coding_table, partner_table,
                                                         classifications)
    run(plp_sql, [bigquery.ArrayQueryParameter("plp_classifications", "STRING", classifications)])
    run(coding_sql)
    run(partner_sql)

    counts = run(f"""
        SELECT
          (SELECT COUNT(*) FROM {fq(plp_table)}) AS plp_rows,
          (SELECT COUNT(DISTINCT vid) FROM {fq(plp_table)}) AS plp_vids,
          (SELECT COUNT(DISTINCT gene_id) FROM {fq(plp_table)}) AS plp_genes,
          (SELECT COUNT(*) FROM {fq(coding_table)}) AS coding_genes,
          (SELECT COUNT(*) FROM {fq(partner_table)}) AS partner_rows,
          (SELECT COUNT(DISTINCT vid) FROM {fq(partner_table)}) AS partner_vids,
          (SELECT COUNT(DISTINCT gene_id) FROM {fq(partner_table)}) AS partner_genes
    """)[0]
    stats = {
        "vat_table": vat_table,
        "plp_classifications": classifications,
        "replaced_existing_tables": existing,
        **dict(counts.items()),
        "bytes_processed": bytes_processed,
    }
    with open(out_path, "w") as f:
        json.dump(stats, f, indent=2)
    return stats


def prepare_shards(client, project_id, dataset, partner_table, plp_table, contig, intervals_path, vids_per_shard,
                   indel_padding, merge_gap, out_dir="."):
    """Write shards/shard_NNNNN.tar (start_vids.tsv and start_regions.tsv in each), plp_vids.tsv, plp_regions.tsv
    and prepare_stats.json under out_dir."""
    from google.cloud import bigquery

    intervals, other_contig_intervals = read_intervals(intervals_path, contig)
    if not intervals:
        sys.exit(f"No intervals on {contig} in {intervals_path}")

    contig_param = bigquery.ScalarQueryParameter("contig", "STRING", contig)
    interval_param = bigquery.ArrayQueryParameter("intervals", "STRUCT", [
        bigquery.StructQueryParameter(
            None,
            bigquery.ScalarQueryParameter("bed_start", "INT64", start),
            bigquery.ScalarQueryParameter("bed_end", "INT64", end))
        for start, end in intervals])

    # Starting vids: every partner vid inside the intervals, in position order so shards are contiguous.
    start_sql = f"""
        SELECT DISTINCT p.vid, p.gene_id, p.position
        FROM `{project_id}.{dataset}.{partner_table}` AS p, UNNEST(@intervals) AS i
        WHERE p.contig = @contig
          AND p.position BETWEEN i.bed_start + 1 AND i.bed_end
        ORDER BY p.position, p.vid, p.gene_id
    """
    job = client.query(start_sql, job_config=bigquery.QueryJobConfig(query_parameters=[contig_param, interval_param]))
    rows = ((row.vid, row.gene_id, row.position) for row in job.result(page_size=100000))
    shard_stats, genes, n_vids = write_shards(rows, contig, vids_per_shard, indel_padding, merge_gap, out_dir)
    if not n_vids:
        sys.exit(f"No partner vids on {contig} inside the intervals")

    # P/LP vids of every gene touched, wherever in the gene they lie.
    plp_sql = f"""
        SELECT DISTINCT vid, gene_id
        FROM `{project_id}.{dataset}.{plp_table}`
        WHERE contig = @contig AND gene_id IN UNNEST(@genes)
        ORDER BY vid, gene_id
    """
    job = client.query(plp_sql, job_config=bigquery.QueryJobConfig(query_parameters=[
        contig_param, bigquery.ArrayQueryParameter("genes", "STRING", sorted(genes))]))
    plp_rows = [(row.vid, row.gene_id) for row in job.result()]
    return write_plp_outputs(plp_rows, contig, intervals, other_contig_intervals, n_vids, genes, shard_stats,
                             indel_padding, merge_gap, out_dir)


def write_shards(rows, contig, vids_per_shard, indel_padding, merge_gap, out_dir="."):
    """Write one tar per shard of (vid, gene_id, position) rows. Returns (shard stats, genes seen, distinct vids)."""
    os.makedirs(os.path.join(out_dir, "shards"), exist_ok=True)
    shard_stats, genes = [], set()
    n_vids = 0

    def counted(rows):
        nonlocal n_vids
        last_vid = None
        for vid, gene_id, position in rows:
            if vid != last_vid:
                n_vids += 1
            genes.add(gene_id)
            last_vid = vid
            yield vid, gene_id, position

    for shard in assign_shards(counted(rows), vids_per_shard):
        name = f"shard_{len(shard_stats):05d}"
        shard_dir = os.path.join(out_dir, name)
        os.makedirs(shard_dir)
        with open(os.path.join(shard_dir, "start_vids.tsv"), "w") as f:
            for vid, gene_id in shard:
                f.write(f"{vid}\t{gene_id}\n")
        n_regions, bp = write_regions(os.path.join(shard_dir, "start_regions.tsv"), contig,
                                      {vid for vid, _ in shard}, indel_padding, merge_gap)
        with tarfile.open(os.path.join(out_dir, "shards", f"{name}.tar"), "w") as tar:
            for member in ("start_vids.tsv", "start_regions.tsv"):
                tar.add(os.path.join(shard_dir, member), arcname=member)
        shard_stats.append({"shard": name, "vid_gene_rows": len(shard), "regions": n_regions, "region_bp": bp})
    return shard_stats, genes, n_vids


def write_plp_outputs(plp_rows, contig, intervals, other_contig_intervals, n_vids, genes, shard_stats, indel_padding,
                      merge_gap, out_dir="."):
    with open(os.path.join(out_dir, "plp_vids.tsv"), "w") as f:
        for vid, gene_id in plp_rows:
            f.write(f"{vid}\t{gene_id}\n")
    n_plp_regions, plp_bp = write_regions(os.path.join(out_dir, "plp_regions.tsv"), contig,
                                          {vid for vid, _ in plp_rows}, indel_padding, merge_gap)
    stats = {
        "contig": contig,
        "intervals": len(intervals),
        "intervals_on_other_contigs_ignored": other_contig_intervals,
        "start_vids": n_vids,
        "genes": len(genes),
        "genes_with_plp": len({g for _, g in plp_rows}),
        "plp_vids": len({v for v, _ in plp_rows}),
        "plp_regions": n_plp_regions,
        "plp_region_bp": plp_bp,
        "shards": shard_stats,
    }
    with open(os.path.join(out_dir, "prepare_stats.json"), "w") as f:
        json.dump(stats, f, indent=2)
    return stats


PAIRS_COLUMNS = ("vid", "gene_id", "sample", "basis", "plp_vids")


def load_pairs(client, pairs_path, project_id, dataset, table, out_path="load_stats.json"):
    """Append an uncompressed pairs TSV, header included, to project_id.dataset.table, creating the table if needed.

    The table is never replaced, so runs over different contigs can share it. A run fails, and loads nothing, if the
    table already has rows for any chromosome in the file."""
    from google.cloud import bigquery

    target = f"{project_id}.{dataset}.{table}"
    staging = f"{target}_staging_{uuid.uuid4().hex[:12]}"

    with open(pairs_path) as f:
        expected_rows = sum(1 for _ in f) - 1

    # Never replaced: created only if missing, with the shape of the table built by hand for chr20.
    run_query(client, f"""
        CREATE TABLE IF NOT EXISTS `{target}` (
          vid STRING,
          gene_id STRING,
          sample STRING,
          basis STRING,
          plp_vids ARRAY<STRING>
        )
        CLUSTER BY vid
        OPTIONS (description = "Samples with a ClinVar P/LP variant on the other haplotype of the same gene as vid. From GvsOppositeHaplotypePLP.")
    """)

    # The staging table expires on its own in case the task dies before the finally below can drop it.
    staging_table = bigquery.Table(staging, schema=[bigquery.SchemaField(name, "STRING") for name in PAIRS_COLUMNS])
    staging_table.expires = datetime.datetime.now(datetime.timezone.utc) + datetime.timedelta(days=1)
    client.create_table(staging_table)
    try:
        with open(pairs_path, "rb") as f:
            client.load_table_from_file(f, staging, job_config=bigquery.LoadJobConfig(
                source_format=bigquery.SourceFormat.CSV,
                field_delimiter="\t",
                quote_character="",
                skip_leading_rows=1,
                write_disposition=bigquery.WriteDisposition.WRITE_EMPTY,
            )).result()
        staged = client.get_table(staging).num_rows
        if staged != expected_rows:
            sys.exit(f"Staged {staged} rows but {pairs_path} has {expected_rows}")

        # The chromosome is the vid's first field. Refuse any already present, so a rerun cannot double a contig.
        _, already = run_query(client, f"""
            WITH loading AS (SELECT DISTINCT SPLIT(vid, '-')[OFFSET(0)] AS chrom FROM `{staging}`)
            SELECT SPLIT(t.vid, '-')[OFFSET(0)] AS chrom, COUNT(*) AS n
            FROM `{target}` AS t
            WHERE SPLIT(t.vid, '-')[OFFSET(0)] IN (SELECT chrom FROM loading)
            GROUP BY chrom
            ORDER BY chrom
        """)
        if already:
            found = ", ".join(f"{row.chrom} ({row.n} rows)" for row in already)
            sys.exit(f"{target} already has rows for chromosome(s) {found}, so nothing was loaded. To reload "
                     f"them, first run e.g. DELETE FROM `{target}` WHERE SPLIT(vid, '-')[OFFSET(0)] = '<chrom>'.")

        job, _ = run_query(client, f"""
            INSERT INTO `{target}` (vid, gene_id, sample, basis, plp_vids)
            SELECT vid, gene_id, sample, basis, SPLIT(plp_vids, ',')
            FROM `{staging}`
        """)
        if job.num_dml_affected_rows != expected_rows:
            sys.exit(f"Inserted {job.num_dml_affected_rows} rows into {target}, expected {expected_rows}")
    finally:
        client.delete_table(staging, not_found_ok=True)

    _, by_chrom = run_query(client, f"""
        SELECT SPLIT(vid, '-')[OFFSET(0)] AS chrom, COUNT(*) AS n
        FROM `{target}`
        GROUP BY chrom
        ORDER BY chrom
    """)
    stats = {
        "table": target,
        "rows_loaded": expected_rows,
        "table_rows_by_chromosome": {row.chrom: row.n for row in by_chrom},
    }
    with open(out_path, "w") as f:
        json.dump(stats, f, indent=2)
    return stats


# ---------------------------------------------------------------------------------------------------------------------
# PhasePLPSites
# ---------------------------------------------------------------------------------------------------------------------

def read_vid_genes(path):
    """(vid, gene_id) pairs from a two-column TSV."""
    with open(path) as f:
        return [tuple(line.rstrip("\n").split("\t")) for line in f]


def phase_plp_sites(plp_vids_path, sites, calls, vcf_samples, split_log, realign_log, out_dir="."):
    """Write plp_haps.tsv.gz ((P/LP vid, sample, haplotype) for every carrier), unmatched_plp_vids.tsv and
    plp_stats.json under out_dir, from the normalized P/LP regions' records."""
    with open(plp_vids_path) as f:
        plp = {line.split("\t")[0] for line in f}
    found = {key(*fields) for fields in sites} & plp

    counts = {"1": 0, "2": 0, "12": 0, "U": 0, "H": 0}
    carriers_per_vid = {}
    with gzip.open(os.path.join(out_dir, "plp_haps.tsv.gz"), "wt") as out:
        for chrom, pos, ref, alt, sample, gt in calls:
            vid = key(chrom, pos, ref, alt)
            hap = hap_of(gt) if vid in plp else None
            if hap is None:
                continue
            counts[hap] += 1
            carriers_per_vid[vid] = carriers_per_vid.get(vid, 0) + 1
            out.write(f"{vid}\t{sample}\t{hap}\n")

    with open(os.path.join(out_dir, "unmatched_plp_vids.tsv"), "w") as f:
        for vid in sorted(plp - found):
            f.write(f"{vid}\n")

    split, realign = norm_counts(split_log), norm_counts(realign_log)
    stats = {
        "vcf_samples": vcf_samples,
        # Raw VCF records read, how many were multi-allelic, and how many split records left-alignment or trimming
        # changed. A nonzero `records_realigned` means the VCF was not already normalized.
        "records_read": split.get("total", 0),
        "records_multiallelic": split.get("split", 0),
        "records_realigned": realign.get("realigned", 0),
        "plp_vids": len(plp),
        "plp_snvs": sum(1 for v in plp if not is_indel(v)),
        "plp_indels": sum(1 for v in plp if is_indel(v)),
        "plp_vids_found": len(found),
        "plp_snvs_unmatched": sum(1 for v in plp - found if not is_indel(v)),
        "plp_indels_unmatched": sum(1 for v in plp - found if is_indel(v)),
        "plp_vids_with_carriers": len(carriers_per_vid),
        "max_carriers_of_one_plp_vid": max(carriers_per_vid.values(), default=0),
        "carrier_calls_by_haplotype": counts,
        "ref_mismatches": count_ref_mismatches(realign_log),
    }
    with open(os.path.join(out_dir, "plp_stats.json"), "w") as f:
        json.dump(stats, f, indent=2)
    return stats


# ---------------------------------------------------------------------------------------------------------------------
# ScanShard
# ---------------------------------------------------------------------------------------------------------------------

def classify_unmatched(vid, by_pos, indels_by_pos, indel_padding):
    """Why a starting vid matched no normalized record, judged against the shard's own normalized sites.

    'other_alleles_at_position' when the VCF has a record at the vid's position with other alleles; for indels,
    'same_length_indel_nearby' when an indel of the same length change sits within the padding (indel length survives
    normalization, so this suggests a representation difference left-alignment did not resolve); otherwise
    'no_record_at_position'. Returns (category, detail)."""
    _, pos, ref, alt = vid.split("-")
    pos = int(pos)
    if by_pos.get(pos):
        return "other_alleles_at_position", by_pos[pos]
    if len(ref) != len(alt):
        lo = bisect.bisect_left(indels_by_pos, (pos - indel_padding, -(1 << 40)))
        hi = bisect.bisect_right(indels_by_pos, (pos + indel_padding, 1 << 40))
        nearby = [str(p) for p, ilen in indels_by_pos[lo:hi] if ilen == len(alt) - len(ref)]
        if nearby:
            return "same_length_indel_nearby", nearby
    return "no_record_at_position", []


def site_index(sites):
    """From (chrom, pos, ref, alt) records: position -> ['REF>ALT', ...], and sorted (position, length change) for
    every indel."""
    by_pos = defaultdict(list)
    indels_by_pos = []
    for _, pos, ref, alt in sites:
        by_pos[int(pos)].append(f"{ref}>{alt}")
        if len(ref) != len(alt):
            indels_by_pos.append((int(pos), len(alt) - len(ref)))
    indels_by_pos.sort()
    return by_pos, indels_by_pos


def scan_shard(start_vids_path, plp_vids_path, plp_haps_path, sites, calls, split_log, realign_log, indel_padding,
               out_dir="."):
    """Write pairs.tsv.gz, undetermined.tsv.gz, unmatched_start_vids.tsv, classified_unmatched.tsv and
    shard_stats.json under out_dir.

    sites is the list of (chrom, pos, ref, alt) for every normalized record in the shard's regions, and calls the
    (chrom, pos, ref, alt, sample, gt) alt calls among them, or both None when the shard skipped the VCF because no
    sample carries a P/LP variant in its genes."""
    have_bcf = sites is not None
    sites = list(sites) if have_bcf else []

    start_genes = defaultdict(list)
    for vid, gene_id in read_vid_genes(start_vids_path):
        start_genes[vid].append(gene_id)
    shard_genes = {g for genes in start_genes.values() for g in genes}

    plp_genes = defaultdict(list)
    for vid, gene_id in read_vid_genes(plp_vids_path):
        if gene_id in shard_genes:
            plp_genes[vid].append(gene_id)

    # (gene, sample) -> [(P/LP vid, haplotype)]
    plp_calls = defaultdict(list)
    with gzip.open(plp_haps_path, "rt") as f:
        for line in f:
            vid, sample, hap = line.rstrip("\n").split("\t")
            for gene_id in plp_genes.get(vid, ()):
                plp_calls[(gene_id, sample)].append((vid, hap))

    stats = defaultdict(int)
    found = {key(*fields) for fields in sites} & start_genes.keys()
    unmatched = sorted(start_genes.keys() - found) if have_bcf else []
    with open(os.path.join(out_dir, "unmatched_start_vids.tsv"), "w") as f:
        for vid in unmatched:
            stats["start_indels_unmatched" if is_indel(vid) else "start_snvs_unmatched"] += 1
            f.write(f"{vid}\n")
    stats["start_vids"] = len(start_genes)
    stats["start_snvs"] = sum(1 for v in start_genes if not is_indel(v))
    stats["start_indels"] = sum(1 for v in start_genes if is_indel(v))
    stats["start_vids_found"] = len(found)
    split, realign = norm_counts(split_log), norm_counts(realign_log)
    stats["records_read"] = split.get("total", 0)
    stats["records_multiallelic"] = split.get("split", 0)
    stats["records_realigned"] = realign.get("realigned", 0)

    # `seen` holds every carrier's start call, not just the duplicates it exists to catch, so its size grows with the
    # number of start calls in the shard. A shard dense in common variants, in a gene whose P/LP variants have many
    # carriers, can need more than the task's memory: one shard failed at 16 GiB and passed at 32. See the ScanShard
    # runtime block in the WDL for how to get such a shard through.
    #
    # `seen` could be limited to the vids that more than one normalized record maps to (count the vids in sites),
    # since only those can repeat, and the output would be unchanged. It also keeps only the first of two calls that
    # normalize to the same (vid, gene_id, sample), so with conflicting haplotypes the answer depends on record order;
    # duplicate_calls_after_normalization counts every such call, and it was 0 on every Foxtrot shard. Both are kept
    # as they were when the Foxtrot results were produced, and gather-summary fails if the count is ever nonzero, so
    # an order-dependent answer cannot pass unnoticed.
    seen = set()
    with gzip.open(os.path.join(out_dir, "pairs.tsv.gz"), "wt") as pairs, \
            gzip.open(os.path.join(out_dir, "undetermined.tsv.gz"), "wt") as undetermined:
        for chrom, pos, ref, alt, sample, gt in (calls if have_bcf else ()):
            vid = key(chrom, pos, ref, alt)
            v_hap = hap_of(gt) if vid in start_genes else None
            if v_hap is None:
                continue
            stats["start_calls"] += 1
            if v_hap == "H":
                stats["haploid_calls_skipped"] += 1
                continue
            for gene_id in start_genes[vid]:
                if (vid, gene_id, sample) in seen:
                    stats["duplicate_calls_after_normalization"] += 1
                    continue
                seen.add((vid, gene_id, sample))
                relations = defaultdict(list)
                for plp_vid, p_hap in plp_calls.get((gene_id, sample), ()):
                    # A variant is not its own partner, even when hom-alt. See open question 6.
                    if plp_vid != vid:
                        relations[relation(p_hap, v_hap)].append(plp_vid)
                if relations["phased"] or relations["homalt"]:
                    basis = "phased" if relations["phased"] else "homalt"
                    stats[f"pairs_{basis}"] += 1
                    plps = ",".join(sorted(set(relations["phased"] + relations["homalt"])))
                    pairs.write(f"{vid}\t{gene_id}\t{sample}\t{basis}\t{plps}\n")
                elif relations["undetermined"]:
                    stats["pairs_undetermined"] += 1
                    plps = ",".join(sorted(set(relations["undetermined"])))
                    undetermined.write(f"{vid}\t{gene_id}\t{sample}\t{plps}\n")

    stats["ref_mismatches"] = count_ref_mismatches(realign_log)
    stats["scanned"] = have_bcf

    # start.bcf keeps every site in the shard's regions even where no carrier has an alt allele, so classifying the
    # unmatched vids needs no further VCF reads.
    by_pos, indels_by_pos = site_index(sites)
    with open(os.path.join(out_dir, "classified_unmatched.tsv"), "w") as out:
        for vid in unmatched:
            kind = "indel" if is_indel(vid) else "snv"
            category, detail = classify_unmatched(vid, by_pos, indels_by_pos, indel_padding)
            stats[f"unmatched_{kind}_{category}"] += 1
            out.write(f"{vid}\t{kind}\t{category}\t{','.join(detail[:10])}\n")

    with open(os.path.join(out_dir, "shard_stats.json"), "w") as f:
        json.dump(stats, f, indent=2)
    return dict(stats)


# ---------------------------------------------------------------------------------------------------------------------
# GatherResults and MergeContigs
# ---------------------------------------------------------------------------------------------------------------------

def rate(numerator, denominator):
    return numerator / denominator if denominator else None


def gather_summary(prepare, plp, shard_stats):
    """One contig's summary from its prepare stats, P/LP stats and per-shard stats (dicts)."""
    # A shard with no P/LP carriers skips the VCF, so it counts its starting vids but finds none and judges none
    # unmatched. The match rates therefore come from the scanned shards alone; the totals still cover every shard.
    shards, scanned = Counter(), Counter()
    for shard in shard_stats:
        shards.update(shard)
        if shard.get("scanned"):
            scanned.update(shard)

    prepare = dict(prepare)
    prepare.pop("shards")
    return {
        "prepare": prepare,
        "plp": plp,
        "shards": dict(sorted(shards.items())),
        "unscanned_shards": len(shard_stats) - shards["scanned"],
        "unscanned_start_vids": shards["start_vids"] - scanned["start_vids"],
        # Over scanned shards only; null when no starting vid of that class was scanned.
        "start_vid_match_rate": rate(scanned["start_vids_found"], scanned["start_vids"]),
        "start_snv_match_rate": rate(scanned["start_snvs"] - scanned["start_snvs_unmatched"], scanned["start_snvs"]),
        "start_indel_match_rate": rate(scanned["start_indels"] - scanned["start_indels_unmatched"],
                                       scanned["start_indels"]),
    }


def duplicate_call_error(shard_stats_by_path):
    """An error message naming every shard with duplicate calls after normalization, or None when there are none.

    scan_shard keeps the first of two calls that normalize to the same (vid, gene_id, sample), so where they disagree on
    haplotype the answer depends on record order. That never happened on Foxtrot; if it ever does, the run should stop
    rather than report results that might have come out differently."""
    offenders = [(path, stats["duplicate_calls_after_normalization"])
                 for path, stats in shard_stats_by_path
                 if stats.get("duplicate_calls_after_normalization", 0) > 0]
    if not offenders:
        return None
    total = sum(count for _, count in offenders)
    lines = [f"{total} start call(s) normalized to the same (vid, gene_id, sample) as an earlier call, in "
             f"{len(offenders)} shard(s). ScanShard keeps only the first such call, so where they disagree on "
             "haplotype the result depends on VCF record order. See the note on `seen` in scan_shard in "
             "opposite_haplotype_plp.py."]
    lines += [f"  {path}: {count}" for path, count in offenders]
    return "\n".join(lines)


def merge_summaries(contigs, summaries):
    """The per-contig summaries keyed by contig, in the order given."""
    return {contig: summary for contig, summary in zip(contigs, summaries)}


# ---------------------------------------------------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------------------------------------------------

def read_json(path):
    with open(path) as f:
        return json.load(f)


def read_lines(path):
    with open(path) as f:
        return [line.strip() for line in f if line.strip()]


def bigquery_client(project_id):
    from google.cloud import bigquery
    return bigquery.Client(project=project_id)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("create-scoping-tables")
    p.add_argument("--project-id", required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--vat-table", default="")
    p.add_argument("--plp-table", required=True)
    p.add_argument("--coding-table", required=True)
    p.add_argument("--partner-table", required=True)
    p.add_argument("--plp-classifications-file", required=True, help="One classification per line")
    p.add_argument("--overwrite", action="store_true")

    p = sub.add_parser("prepare-shards")
    p.add_argument("--project-id", required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--partner-table", required=True)
    p.add_argument("--plp-table", required=True)
    p.add_argument("--contig", required=True)
    p.add_argument("--intervals", default="", help="BED or Picard interval list; none means the whole contig")
    p.add_argument("--vids-per-shard", type=int, required=True)
    p.add_argument("--indel-padding", type=int, required=True)
    p.add_argument("--merge-gap", type=int, required=True)

    p = sub.add_parser("phase-plp-sites")
    p.add_argument("--plp-vids", required=True)
    p.add_argument("--bcf", required=True)
    p.add_argument("--vcf-sample-count", required=True, help="File holding the VCF's sample count")
    p.add_argument("--split-log", required=True)
    p.add_argument("--realign-log", required=True)

    p = sub.add_parser("scan-shard")
    p.add_argument("--start-vids", required=True)
    p.add_argument("--plp-vids", required=True)
    p.add_argument("--plp-haps", required=True)
    p.add_argument("--bcf", required=True, help="Absent when the shard skipped the VCF")
    p.add_argument("--split-log", required=True)
    p.add_argument("--realign-log", required=True)
    p.add_argument("--indel-padding", type=int, required=True)

    p = sub.add_parser("gather-summary")
    p.add_argument("--prepare-stats", required=True)
    p.add_argument("--plp-stats", required=True)
    p.add_argument("--output", default="summary.json")
    p.add_argument("shard_stats", nargs="+")

    p = sub.add_parser("merge-summaries")
    p.add_argument("--contigs-file", required=True, help="One contig per line, in the order of the summaries")
    p.add_argument("--output", default="summary.json")
    p.add_argument("summaries", nargs="+")

    p = sub.add_parser("load-pairs")
    p.add_argument("--pairs", required=True, help="Uncompressed pairs TSV with a header line")
    p.add_argument("--project-id", required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--table", required=True)

    args = parser.parse_args(argv)

    if args.command == "create-scoping-tables":
        create_scoping_tables(bigquery_client(args.project_id), args.project_id, args.dataset, args.vat_table,
                              args.plp_table, args.coding_table, args.partner_table, args.overwrite,
                              read_lines(args.plp_classifications_file))
    elif args.command == "prepare-shards":
        prepare_shards(bigquery_client(args.project_id), args.project_id, args.dataset, args.partner_table,
                       args.plp_table, args.contig, args.intervals, args.vids_per_shard, args.indel_padding,
                       args.merge_gap)
    elif args.command == "phase-plp-sites":
        with open(args.vcf_sample_count) as f:
            vcf_samples = int(f.read())
        phase_plp_sites(args.plp_vids, site_records(args.bcf), alt_call_records(args.bcf), vcf_samples,
                        args.split_log, args.realign_log)
    elif args.command == "scan-shard":
        have_bcf = os.path.exists(args.bcf)
        scan_shard(args.start_vids, args.plp_vids, args.plp_haps,
                   list(site_records(args.bcf)) if have_bcf else None,
                   alt_call_records(args.bcf) if have_bcf else None,
                   args.split_log, args.realign_log, args.indel_padding)
    elif args.command == "gather-summary":
        shard_stats = [read_json(path) for path in args.shard_stats]
        summary = gather_summary(read_json(args.prepare_stats), read_json(args.plp_stats), shard_stats)
        with open(args.output, "w") as f:
            json.dump(summary, f, indent=2)
        # Checked after summary.json is written, so the counts are there to inspect when this fails.
        error = duplicate_call_error(zip(args.shard_stats, shard_stats))
        if error:
            sys.exit(error)
    elif args.command == "merge-summaries":
        contigs = [line.rstrip("\n") for line in open(args.contigs_file)]
        with open(args.output, "w") as f:
            json.dump(merge_summaries(contigs, [read_json(path) for path in args.summaries]), f, indent=2)
    elif args.command == "load-pairs":
        load_pairs(bigquery_client(args.project_id), args.pairs, args.project_id, args.dataset, args.table)


if __name__ == "__main__":
    main()
