#!/usr/bin/env python3
"""Unit tests for opposite_haplotype_plp, the Python behind GvsOppositeHaplotypePLP.wdl.

Most tests feed synthetic bcftools query rows straight into phase_plp_sites and scan_shard, which is where the pairing
rules live. TestNormalizationWithBcftools runs the WDL's real bcftools pipeline on a tiny VCF, and is skipped where
bcftools is not installed. The BigQuery tasks are tested against a fake client that records the SQL it is sent, so
only their guards and control flow are covered here, not the SQL itself.
"""

import gzip
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from types import SimpleNamespace

import opposite_haplotype_plp as ohp


def write_lines(path, lines):
    with open(path, "w") as f:
        for line in lines:
            f.write(line + "\n")


def read_gz_lines(path):
    with gzip.open(path, "rt") as f:
        return [line.rstrip("\n") for line in f]


class TempDirTestCase(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir)

    def path(self, name):
        return os.path.join(self.dir, name)


class TestKeysAndHaplotypes(unittest.TestCase):
    def test_key_drops_chr_prefix(self):
        self.assertEqual(ohp.key("chr20", "100", "A", "G"), "20-100-A-G")
        self.assertEqual(ohp.key("X", "5", "AT", "A"), "X-5-AT-A")

    def test_is_indel(self):
        self.assertFalse(ohp.is_indel("20-100-A-G"))
        self.assertFalse(ohp.is_indel("20-100-AC-GT"))
        self.assertTrue(ohp.is_indel("20-100-AC-A"))
        self.assertTrue(ohp.is_indel("20-100-A-AC"))

    def test_hap_of(self):
        cases = {
            "1|0": "1", "0|1": "2", "1|1": "12", "0/1": "U", "1/0": "U", "1/1": "12",
            "1": "H", "0": None, "0|0": None, "./.": None, ".|1": "2", "1|.": "1",
        }
        for gt, expected in cases.items():
            with self.subTest(gt=gt):
                self.assertEqual(ohp.hap_of(gt), expected)

    def test_relation(self):
        cases = [
            ("1", "2", "phased"), ("2", "1", "phased"),
            ("1", "1", None), ("2", "2", None),
            ("12", "1", "homalt"), ("1", "12", "homalt"), ("12", "12", "homalt"),
            ("U", "1", "undetermined"), ("1", "U", "undetermined"),
            # homalt wins over unphased: a variant on both haplotypes is opposite anything.
            ("12", "U", "homalt"), ("U", "12", "homalt"),
            # The documented gap: a haploid P/LP call counts as opposite any diploid phased call.
            ("H", "1", "phased"), ("H", "2", "phased"),
        ]
        for p_hap, v_hap, expected in cases:
            with self.subTest(p_hap=p_hap, v_hap=v_hap):
                self.assertEqual(ohp.relation(p_hap, v_hap), expected)


class TestRegionsAndShards(TempDirTestCase):
    def test_vid_span_does_not_pad_snvs_or_mnps(self):
        self.assertEqual(ohp.vid_span("20-100-A-G", 50), (100, 100))
        self.assertEqual(ohp.vid_span("20-100-AC-GT", 50), (100, 101))

    def test_vid_span_pads_indels_and_clamps_at_one(self):
        self.assertEqual(ohp.vid_span("20-100-ACG-A", 50), (50, 153))
        self.assertEqual(ohp.vid_span("20-10-A-ATT", 50), (1, 63))

    def test_merge_regions_merges_within_gap_only(self):
        vids = ["20-100-A-G", "20-105-A-G", "20-200-A-G"]
        self.assertEqual(ohp.merge_regions(vids, 0, 4), [[100, 105], [200, 200]])
        # 105 is 5 bp after 100, so a gap of 3 keeps them apart.
        self.assertEqual(ohp.merge_regions(vids, 0, 3), [[100, 100], [105, 105], [200, 200]])

    def test_write_regions(self):
        n, bp = ohp.write_regions(self.path("r.tsv"), "chr20", {"20-100-A-G", "20-101-A-G"}, 0, 0)
        self.assertEqual((n, bp), (1, 2))
        with open(self.path("r.tsv")) as f:
            self.assertEqual(f.read(), "chr20\t100\t101\n")

    def test_read_intervals_bed(self):
        write_lines(self.path("i.bed"), ["track name=x", "# comment", "", "chr20\t99\t200", "chr21\t0\t10"])
        self.assertEqual(ohp.read_intervals(self.path("i.bed"), "chr20"), ([(99, 200)], 1))

    def test_read_intervals_interval_list_is_one_based(self):
        write_lines(self.path("i.txt"), ["@HD\tVN:1.6", "chr20\t100\t200\t+\tx"])
        self.assertEqual(ohp.read_intervals(self.path("i.txt"), "chr20"), ([(99, 200)], 0))
        write_lines(self.path("i.interval_list"), ["chr20\t100\t200\t+\tx"])
        self.assertEqual(ohp.read_intervals(self.path("i.interval_list"), "chr20"), ([(99, 200)], 0))

    def test_read_intervals_none_means_whole_contig(self):
        self.assertEqual(ohp.read_intervals("", "chr20"), ([(0, 1 << 40)], 0))

    def test_assign_shards_closes_at_size_but_not_within_a_position(self):
        rows = [
            ("20-1-A-G", "G1", 1),
            ("20-2-A-G", "G1", 2),
            ("20-2-A-T", "G1", 2),   # same position as the shard-closing vid: stays with it
            ("20-3-A-G", "G1", 3),
            ("20-3-A-G", "G2", 3),   # one vid in two genes: both rows in the same shard
            ("20-4-A-G", "G2", 4),
        ]
        shards = list(ohp.assign_shards(rows, 2))
        self.assertEqual(shards, [
            [("20-1-A-G", "G1"), ("20-2-A-G", "G1"), ("20-2-A-T", "G1")],
            [("20-3-A-G", "G1"), ("20-3-A-G", "G2"), ("20-4-A-G", "G2")],
        ])

    def test_assign_shards_empty(self):
        self.assertEqual(list(ohp.assign_shards([], 10)), [])

    def test_write_shards(self):
        rows = [("20-1-A-G", "G1", 1), ("20-2-A-G", "G1", 2), ("20-3-A-G", "G2", 3)]
        stats, genes, n_vids = ohp.write_shards(rows, "chr20", 2, 10, 0, self.dir)
        self.assertEqual((genes, n_vids), ({"G1", "G2"}, 3))
        self.assertEqual([s["shard"] for s in stats], ["shard_00000", "shard_00001"])
        self.assertEqual(sorted(os.listdir(self.path("shards"))), ["shard_00000.tar", "shard_00001.tar"])
        with open(self.path("shard_00001/start_vids.tsv")) as f:
            self.assertEqual(f.read(), "20-3-A-G\tG2\n")


class TestNormCounts(TempDirTestCase):
    def test_parses_summary_line(self):
        write_lines(self.path("n.log"), ["some warning",
                                         "Lines   total/split/joined/realigned/removed/skipped:\t7/1/0/2/0/0"])
        self.assertEqual(ohp.norm_counts(self.path("n.log")),
                         {"total": 7, "split": 1, "joined": 0, "realigned": 2, "removed": 0, "skipped": 0})

    def test_empty_log(self):
        write_lines(self.path("n.log"), [])
        self.assertEqual(ohp.norm_counts(self.path("n.log")), {})

    def test_ref_mismatches(self):
        write_lines(self.path("n.log"), ["REF_MISMATCH\tchr20\t5\tA\tC", "REF_MISMATCH\tchr20\t9\tA\tC", "other"])
        self.assertEqual(ohp.count_ref_mismatches(self.path("n.log")), 2)


class TestPhasePLPSites(TempDirTestCase):
    def test_records_carriers_and_unmatched(self):
        write_lines(self.path("plp_vids.tsv"), ["20-100-A-G\tG1", "20-200-C-T\tG1", "20-300-G-A\tG2"])
        write_lines(self.path("split.log"), ["Lines   total/split/joined/realigned/removed/skipped:\t3/1/0/0/0/0"])
        write_lines(self.path("realign.log"), ["Lines   total/split/joined/realigned/removed/skipped:\t4/0/0/1/0/0"])
        sites = [("chr20", "100", "A", "G"), ("chr20", "200", "C", "T"), ("chr20", "250", "A", "C")]
        calls = [
            ("chr20", "100", "A", "G", "S1", "1|0"),
            ("chr20", "100", "A", "G", "S2", "1|1"),
            ("chr20", "100", "A", "G", "S3", "0/1"),
            ("chr20", "200", "C", "T", "S1", "0|1"),
            ("chr20", "200", "C", "T", "S4", "1"),
            ("chr20", "250", "A", "C", "S1", "1|0"),   # not P/LP: ignored
        ]
        stats = ohp.phase_plp_sites(self.path("plp_vids.tsv"), sites, calls, 4, self.path("split.log"),
                                    self.path("realign.log"), self.dir)
        self.assertEqual(read_gz_lines(self.path("plp_haps.tsv.gz")), [
            "20-100-A-G\tS1\t1", "20-100-A-G\tS2\t12", "20-100-A-G\tS3\tU",
            "20-200-C-T\tS1\t2", "20-200-C-T\tS4\tH",
        ])
        with open(self.path("unmatched_plp_vids.tsv")) as f:
            self.assertEqual(f.read(), "20-300-G-A\n")
        self.assertEqual(stats["carrier_calls_by_haplotype"], {"1": 1, "2": 1, "12": 1, "U": 1, "H": 1})
        self.assertEqual((stats["plp_vids"], stats["plp_vids_found"], stats["plp_snvs_unmatched"]), (3, 2, 1))
        self.assertEqual((stats["records_read"], stats["records_multiallelic"], stats["records_realigned"]),
                         (3, 1, 1))
        self.assertEqual(stats["max_carriers_of_one_plp_vid"], 3)
        with open(self.path("plp_stats.json")) as f:
            self.assertEqual(json.load(f), stats)


class TestScanShard(TempDirTestCase):
    """P/LP variants: 20-100-A-G and 20-800-G-A in G1. Starting vids in G1, one of them also in G2."""

    def setUp(self):
        super().setUp()
        write_lines(self.path("start_vids.tsv"), [
            "20-100-A-G\tG1",       # itself P/LP
            "20-200-C-T\tG1",
            "20-300-A-AT\tG1",      # an indel
            "20-400-G-C\tG1", "20-400-G-C\tG2",
            "20-500-T-A\tG1",       # no record at its position
            "20-600-T-A\tG1",       # other alleles at its position
            "20-700-AC-A\tG1",      # same-length indel nearby
        ])
        write_lines(self.path("plp_vids.tsv"), ["20-100-A-G\tG1", "20-800-G-A\tG1", "20-900-G-A\tG3"])
        with gzip.open(self.path("plp_haps.tsv.gz"), "wt") as f:
            for line in ["20-100-A-G\tS1\t1", "20-800-G-A\tS1\t2",
                         "20-100-A-G\tS2\t12",
                         "20-100-A-G\tS3\tU",
                         "20-900-G-A\tS4\t1"]:
                f.write(line + "\n")
        write_lines(self.path("split.log"), [])
        write_lines(self.path("realign.log"), [])
        self.sites = [
            ("chr20", "100", "A", "G"), ("chr20", "200", "C", "T"), ("chr20", "300", "A", "AT"),
            ("chr20", "400", "G", "C"), ("chr20", "600", "T", "G"), ("chr20", "710", "GT", "G"),
        ]

    def scan(self, calls, sites=None):
        return ohp.scan_shard(self.path("start_vids.tsv"), self.path("plp_vids.tsv"), self.path("plp_haps.tsv.gz"),
                              self.sites if sites is None else sites, calls, self.path("split.log"),
                              self.path("realign.log"), 50, self.dir)

    def pairs(self):
        return read_gz_lines(self.path("pairs.tsv.gz"))

    def test_opposite_haplotype_is_a_phased_pair(self):
        # S1 has P/LP 100 on hap 1 and P/LP 800 on hap 2; a start call on hap 2 is opposite 100 only.
        stats = self.scan([("chr20", "200", "C", "T", "S1", "0|1")])
        self.assertEqual(self.pairs(), ["20-200-C-T\tG1\tS1\tphased\t20-100-A-G"])
        self.assertEqual(stats["pairs_phased"], 1)

    def test_same_haplotype_is_not_a_pair(self):
        self.scan([("chr20", "200", "C", "T", "S4", "1|0")])   # S4's only P/LP is in G3
        self.assertEqual(self.pairs(), [])
        self.scan([("chr20", "300", "A", "AT", "S1", "1|0")])  # hap 1 is opposite 800 only
        self.assertEqual(self.pairs(), ["20-300-A-AT\tG1\tS1\tphased\t20-800-G-A"])

    def test_hom_alt_pairs_are_homalt(self):
        self.scan([("chr20", "200", "C", "T", "S2", "1|0")])
        self.assertEqual(self.pairs(), ["20-200-C-T\tG1\tS2\thomalt\t20-100-A-G"])

    def test_phased_takes_precedence_and_lists_all_partners(self):
        # S1 hom-alt at the start: opposite both 100 and 800, which are both reported, as 'homalt'.
        self.scan([("chr20", "200", "C", "T", "S1", "1|1")])
        self.assertEqual(self.pairs(), ["20-200-C-T\tG1\tS1\thomalt\t20-100-A-G,20-800-G-A"])

    def test_unphased_is_undetermined(self):
        stats = self.scan([("chr20", "200", "C", "T", "S3", "0|1")])
        self.assertEqual(self.pairs(), [])
        self.assertEqual(read_gz_lines(self.path("undetermined.tsv.gz")), ["20-200-C-T\tG1\tS3\t20-100-A-G"])
        self.assertEqual(stats["pairs_undetermined"], 1)

    def test_a_variant_is_not_its_own_partner(self):
        # S2 is hom-alt for 100, and 100 is its only P/LP call.
        self.scan([("chr20", "100", "A", "G", "S2", "1|1")])
        self.assertEqual(self.pairs(), [])

    def test_partners_come_from_the_same_gene_only(self):
        # 400 is in G1 and G2; S1's P/LP calls are in G1, so only the G1 row pairs.
        self.scan([("chr20", "400", "G", "C", "S1", "0|1")])
        self.assertEqual(self.pairs(), ["20-400-G-C\tG1\tS1\tphased\t20-100-A-G"])

    def test_haploid_start_calls_are_skipped(self):
        stats = self.scan([("chr20", "200", "C", "T", "S1", "1")])
        self.assertEqual(self.pairs(), [])
        self.assertEqual(stats["haploid_calls_skipped"], 1)

    def test_duplicate_calls_keep_the_first_and_are_counted(self):
        # Documents current behavior: the second call for the same (vid, gene, sample) is dropped, so with
        # conflicting haplotypes the result depends on record order. gather-summary fails on the count, so such a
        # run stops there (see TestSummaries).
        calls = [("chr20", "200", "C", "T", "S1", "1|0"), ("chr20", "200", "C", "T", "S1", "0|1")]
        stats = self.scan(calls)
        self.assertEqual(self.pairs(), ["20-200-C-T\tG1\tS1\tphased\t20-800-G-A"])
        self.assertEqual(stats["duplicate_calls_after_normalization"], 1)
        self.scan(list(reversed(calls)))
        self.assertEqual(self.pairs(), ["20-200-C-T\tG1\tS1\tphased\t20-100-A-G"])

    def test_unmatched_start_vids_are_classified(self):
        stats = self.scan([])
        with open(self.path("unmatched_start_vids.tsv")) as f:
            self.assertEqual(f.read().split(), ["20-500-T-A", "20-600-T-A", "20-700-AC-A"])
        with open(self.path("classified_unmatched.tsv")) as f:
            self.assertEqual(f.read().splitlines(), [
                "20-500-T-A\tsnv\tno_record_at_position\t",
                "20-600-T-A\tsnv\tother_alleles_at_position\tT>G",
                "20-700-AC-A\tindel\tsame_length_indel_nearby\t710",
            ])
        self.assertEqual((stats["start_vids"], stats["start_vids_found"], stats["start_snvs_unmatched"],
                          stats["start_indels_unmatched"]), (7, 4, 2, 1))
        self.assertTrue(stats["scanned"])

    def test_skipped_shard_counts_vids_but_judges_none(self):
        stats = ohp.scan_shard(self.path("start_vids.tsv"), self.path("plp_vids.tsv"), self.path("plp_haps.tsv.gz"),
                               None, None, self.path("split.log"), self.path("realign.log"), 50, self.dir)
        self.assertFalse(stats["scanned"])
        self.assertEqual((stats["start_vids"], stats["start_vids_found"]), (7, 0))
        self.assertNotIn("start_snvs_unmatched", stats)
        self.assertEqual(self.pairs(), [])
        with open(self.path("unmatched_start_vids.tsv")) as f:
            self.assertEqual(f.read(), "")


class TestClassifyUnmatched(unittest.TestCase):
    def setUp(self):
        self.by_pos, self.indels = ohp.site_index([
            ("chr20", "100", "A", "G"), ("chr20", "150", "AC", "A"), ("chr20", "400", "A", "ATT")])

    def test_other_alleles_at_position_wins(self):
        self.assertEqual(ohp.classify_unmatched("20-100-A-T", self.by_pos, self.indels, 50),
                         ("other_alleles_at_position", ["A>G"]))

    def test_same_length_indel_nearby_respects_padding_and_length(self):
        self.assertEqual(ohp.classify_unmatched("20-120-GT-G", self.by_pos, self.indels, 50),
                         ("same_length_indel_nearby", ["150"]))
        self.assertEqual(ohp.classify_unmatched("20-120-GT-G", self.by_pos, self.indels, 10)[0],
                         "no_record_at_position")
        self.assertEqual(ohp.classify_unmatched("20-120-G-GT", self.by_pos, self.indels, 50)[0],
                         "no_record_at_position")

    def test_snvs_never_look_for_nearby_indels(self):
        self.assertEqual(ohp.classify_unmatched("20-151-C-T", self.by_pos, self.indels, 50),
                         ("no_record_at_position", []))


class TestSummaries(unittest.TestCase):
    PREPARE = {"contig": "chr20", "start_vids": 160, "shards": [{"shard": "shard_00000"}]}

    def test_rates_use_scanned_shards_only(self):
        scanned = {"start_vids": 100, "start_snvs": 80, "start_indels": 20, "start_vids_found": 60,
                   "start_snvs_unmatched": 25, "start_indels_unmatched": 15, "scanned": True}
        skipped = {"start_vids": 60, "start_snvs": 50, "start_indels": 10, "start_vids_found": 0, "scanned": False}
        summary = ohp.gather_summary(self.PREPARE, {"plp_vids": 1}, [scanned, skipped])
        self.assertEqual(summary["start_vid_match_rate"], 0.6)
        self.assertEqual(summary["start_snv_match_rate"], 55 / 80)
        self.assertEqual(summary["start_indel_match_rate"], 5 / 20)
        self.assertEqual((summary["unscanned_shards"], summary["unscanned_start_vids"]), (1, 60))
        self.assertEqual(summary["shards"]["start_vids"], 160)
        self.assertNotIn("shards", summary["prepare"])
        self.assertIn("shards", self.PREPARE, "gather_summary must not modify its input")

    def test_rates_are_null_when_nothing_was_scanned(self):
        skipped = {"start_vids": 60, "start_snvs": 60, "start_indels": 0, "start_vids_found": 0, "scanned": False}
        summary = ohp.gather_summary(self.PREPARE, {}, [skipped])
        self.assertIsNone(summary["start_vid_match_rate"])
        self.assertIsNone(summary["start_snv_match_rate"])
        self.assertIsNone(summary["start_indel_match_rate"])

    def test_duplicate_call_error_is_none_when_count_is_absent_or_zero(self):
        self.assertIsNone(ohp.duplicate_call_error([("a.json", {"start_calls": 5}),
                                                    ("b.json", {"duplicate_calls_after_normalization": 0})]))

    def test_duplicate_call_error_names_each_offending_shard(self):
        error = ohp.duplicate_call_error([("a.json", {"duplicate_calls_after_normalization": 2}),
                                          ("b.json", {}),
                                          ("c.json", {"duplicate_calls_after_normalization": 1})])
        self.assertIn("3 start call(s)", error)
        self.assertIn("2 shard(s)", error)
        self.assertIn("  a.json: 2", error)
        self.assertIn("  c.json: 1", error)
        self.assertNotIn("b.json", error)

    def test_gather_summary_command_fails_on_duplicates_after_writing_the_summary(self):
        with tempfile.TemporaryDirectory() as d:
            def write(name, obj):
                path = os.path.join(d, name)
                with open(path, "w") as f:
                    json.dump(obj, f)
                return path
            prepare = write("prepare.json", self.PREPARE)
            plp = write("plp.json", {})
            clean = write("clean.json", {"start_vids": 1, "scanned": True})
            dup = write("dup.json", {"start_vids": 1, "scanned": True, "duplicate_calls_after_normalization": 1})
            out = os.path.join(d, "summary.json")

            ohp.main(["gather-summary", "--prepare-stats", prepare, "--plp-stats", plp, "--output", out, clean])
            self.assertTrue(os.path.exists(out))
            os.remove(out)

            with self.assertRaises(SystemExit) as cm:
                ohp.main(["gather-summary", "--prepare-stats", prepare, "--plp-stats", plp, "--output", out,
                          clean, dup])
            self.assertIn(f"{dup}: 1", str(cm.exception.code))
            with open(out) as f:
                self.assertEqual(json.load(f)["shards"]["duplicate_calls_after_normalization"], 1)

    def test_merge_summaries_keys_by_contig_in_order(self):
        merged = ohp.merge_summaries(["chr2", "chr1"], [{"a": 1}, {"b": 2}])
        self.assertEqual(list(merged.items()), [("chr2", {"a": 1}), ("chr1", {"b": 2})])


class FakeJob:
    def __init__(self, rows=(), num_dml_affected_rows=None):
        self.rows = list(rows)
        self.num_dml_affected_rows = num_dml_affected_rows
        self.total_bytes_processed = 0

    def result(self, page_size=None):
        return self.rows


class FakeClient:
    """Answers queries from a callback, keeps track of tables, and records everything it is sent."""

    def __init__(self, answer=lambda sql: FakeJob(), existing=(), staged_rows=0):
        self.answer = answer
        self.existing = set(existing)
        self.staged_rows = staged_rows
        self.queries, self.deleted = [], []

    def query(self, sql, job_config=None):
        self.queries.append(sql)
        return self.answer(sql)

    def get_table(self, name):
        from google.api_core.exceptions import NotFound
        if name not in self.existing:
            raise NotFound(name)
        return SimpleNamespace(num_rows=self.staged_rows)

    def create_table(self, table):
        self.existing.add(f"{table.project}.{table.dataset_id}.{table.table_id}")

    def load_table_from_file(self, f, destination, job_config=None):
        return FakeJob()

    def delete_table(self, name, not_found_ok=False):
        self.deleted.append(name)
        self.existing.discard(name)


class TestCreateScopingTablesGuards(TempDirTestCase):
    def create(self, client, vat="vat", names=("plp", "coding", "partner"), overwrite=False,
               classifications=("pathogenic",)):
        return ohp.create_scoping_tables(client, "p", "d", vat, *names, overwrite, list(classifications),
                                         out_path=self.path("stats.json"))

    def test_requires_vat(self):
        with self.assertRaises(SystemExit):
            self.create(FakeClient(), vat="")

    def test_requires_classifications(self):
        with self.assertRaises(SystemExit):
            self.create(FakeClient(), classifications=())

    def test_names_must_be_distinct(self):
        for names in [("a", "a", "b"), ("vat", "b", "c")]:
            with self.subTest(names=names), self.assertRaises(SystemExit):
                self.create(FakeClient(), names=names)

    def test_existing_tables_fail_without_overwrite(self):
        client = FakeClient(existing={"p.d.coding"})
        with self.assertRaises(SystemExit) as cm:
            self.create(client)
        self.assertIn("coding", str(cm.exception))
        self.assertEqual(client.queries, [], "nothing should be built")

    def test_overwrite_replaces_and_reports(self):
        counts = SimpleNamespace(items=lambda: [("plp_rows", 3)])
        client = FakeClient(answer=lambda sql: FakeJob([counts] if "COUNT" in sql else []),
                            existing={"p.d.coding"})
        stats = self.create(client, overwrite=True)
        self.assertEqual(stats["replaced_existing_tables"], ["coding"])
        self.assertEqual(stats["plp_rows"], 3)
        self.assertEqual(len(client.queries), 4)
        self.assertIn("CLUSTER BY contig, position", client.queries[2])


class TestLoadPairs(TempDirTestCase):
    def setUp(self):
        super().setUp()
        write_lines(self.path("pairs.tsv"), ["vid\tgene_id\tsample\tbasis\tplp_vids",
                                             "20-1-A-G\tG1\tS1\tphased\t20-2-C-T",
                                             "20-3-A-G\tG1\tS1\thomalt\t20-2-C-T,20-4-C-T"])

    def answer(self, already):
        def answer(sql):
            if "WITH loading" in sql:
                return FakeJob([SimpleNamespace(chrom="20", n=5)] if already else [])
            if "INSERT INTO" in sql:
                return FakeJob(num_dml_affected_rows=2)
            if "GROUP BY chrom" in sql:
                return FakeJob([SimpleNamespace(chrom="20", n=2)])
            return FakeJob()
        return answer

    def load(self, client):
        return ohp.load_pairs(client, self.path("pairs.tsv"), "p", "d", "pairs", out_path=self.path("stats.json"))

    def test_loads_and_drops_staging(self):
        client = FakeClient(answer=self.answer(already=False), staged_rows=2)
        stats = self.load(client)
        self.assertEqual(stats["rows_loaded"], 2)
        self.assertTrue(any("CREATE TABLE IF NOT EXISTS" in q for q in client.queries))
        self.assertEqual(len(client.deleted), 1)
        self.assertIn("p.d.pairs_staging_", client.deleted[0])

    def test_refuses_a_chromosome_already_loaded_and_still_drops_staging(self):
        client = FakeClient(answer=self.answer(already=True), staged_rows=2)
        with self.assertRaises(SystemExit) as cm:
            self.load(client)
        self.assertIn("already has rows for chromosome(s) 20", str(cm.exception))
        self.assertFalse(any("INSERT INTO" in q for q in client.queries))
        self.assertEqual(len(client.deleted), 1)

    def test_refuses_when_the_staged_row_count_is_wrong(self):
        client = FakeClient(answer=self.answer(already=False), staged_rows=1)
        with self.assertRaises(SystemExit):
            self.load(client)
        self.assertFalse(any("INSERT INTO" in q for q in client.queries))
        self.assertEqual(len(client.deleted), 1)


@unittest.skipUnless(shutil.which("bcftools"), "bcftools not installed")
class TestNormalizationWithBcftools(TempDirTestCase):
    """The WDL's split-and-left-align pipeline, then phase_plp_sites and scan_shard on its output.

    The reference has a run of A's at 101-106 after a C at 100, so a one-base deletion written anywhere in the run
    left-aligns to 20-100-CA-C. A multi-allelic record checks that splitting keeps phase."""

    def setUp(self):
        super().setUp()
        seq = list("G" * 300)
        seq[99] = "C"
        for p in range(100, 106):
            seq[p] = "A"
        seq[106] = "T"
        seq[199] = "G"
        with open(self.path("ref.fa"), "w") as f:
            f.write(">chr20\n" + "".join(seq) + "\n")
        with open(self.path("ref.fa.fai"), "w") as f:
            f.write("chr20\t300\t7\t300\t301\n")
        header = ["##fileformat=VCFv4.2", "##contig=<ID=chr20,length=300>",
                  '##INFO=<ID=AC,Number=A,Type=Integer,Description="AC">',
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2"]
        records = ["chr20\t104\t.\tAA\tA\t.\t.\tAC=1\tGT\t1|0\t0|0",          # P/LP deletion, written mid-run
                   "chr20\t200\t.\tG\tA,T\t.\t.\tAC=1,1\tGT\t2|1\t0|1"]        # start vids, multi-allelic
        write_lines(self.path("in.vcf"), header + records)

    def normalize(self, out):
        cmd = (f"bcftools view --output-type u {self.path('in.vcf')}"
               f" | bcftools annotate --remove INFO --output-type u"
               f" | bcftools norm --multiallelics -any --output-type u 2> {self.path('split.log')}"
               f" | bcftools norm --fasta-ref {self.path('ref.fa')} --check-ref w --output-type b"
               f" --output {self.path(out)} 2> {self.path('realign.log')}")
        subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)

    def test_pipeline_left_aligns_splits_and_pairs(self):
        self.normalize("n.bcf")
        bcf = self.path("n.bcf")
        write_lines(self.path("plp_vids.tsv"), ["20-100-CA-C\tG1"])
        plp_stats = ohp.phase_plp_sites(self.path("plp_vids.tsv"), ohp.site_records(bcf), ohp.alt_call_records(bcf),
                                        2, self.path("split.log"), self.path("realign.log"), self.dir)
        self.assertEqual(plp_stats["plp_vids_found"], 1)
        self.assertEqual(plp_stats["records_realigned"], 1)
        self.assertEqual(read_gz_lines(self.path("plp_haps.tsv.gz")), ["20-100-CA-C\tS1\t1"])

        write_lines(self.path("start_vids.tsv"), ["20-200-G-A\tG1", "20-200-G-T\tG1"])
        ohp.scan_shard(self.path("start_vids.tsv"), self.path("plp_vids.tsv"), self.path("plp_haps.tsv.gz"),
                       list(ohp.site_records(bcf)), ohp.alt_call_records(bcf), self.path("split.log"),
                       self.path("realign.log"), 50, self.dir)
        # S1 is 2|1 at 200: T on hap 1 (same as the deletion), A on hap 2 (opposite it).
        self.assertEqual(read_gz_lines(self.path("pairs.tsv.gz")), ["20-200-G-A\tG1\tS1\tphased\t20-100-CA-C"])


if __name__ == "__main__":
    unittest.main()
