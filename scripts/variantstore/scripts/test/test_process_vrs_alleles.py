import unittest
from collections import namedtuple
from unittest.mock import patch

import process_vrs_alleles as pva

PROJECT = "test-project"
DATASET = "test_dataset"
SAMPLES = [12, 3, 7]

SampleRow = namedtuple("SampleRow", ["sample_id"])
IdRow = namedtuple("IdRow", ["vrs_allele_id"])
PairRow = namedtuple("PairRow", ["sample_id", "vrs_allele_id"])


def _norm(sql):
    """Collapse all runs of whitespace to single spaces so assertions are formatting-independent."""
    return " ".join(sql.split())


class TestVrsAlleleSql(unittest.TestCase):
    """Intent-level guards on the SQL builders (no BigQuery client required)."""

    def test_sample_ids_render_as_sorted_literals(self):
        # Literals, so BigQuery can prune the sample_id-partitioned vet tables.
        sql = _norm(pva.clean_up_scratch_sql(PROJECT, DATASET, SAMPLES))
        self.assertIn("sample_id IN (3, 7, 12)", sql)

    def test_empty_sample_ids_rejected(self):
        # An empty IN () is a syntax error; worse, a builder that dropped the filter would touch every sample.
        with self.assertRaises(ValueError):
            pva.clean_up_scratch_sql(PROJECT, DATASET, [])

    def test_insert_targets_vrs_allele_and_skips_existing_ids(self):
        sql = _norm(pva.vrs_allele_insert_sql(PROJECT, DATASET, SAMPLES))
        self.assertIn(f"INSERT INTO `{PROJECT}.{DATASET}.vrs_allele`", sql)
        self.assertIn("t.vrs_allele_id IS NULL", sql)
        self.assertIn("GROUP BY s.vrs_allele_id", sql)
        self.assertIn("s.sample_id IN (3, 7, 12)", sql)

    def test_insert_writes_every_vrs_allele_column(self):
        sql = _norm(pva.vrs_allele_insert_sql(PROJECT, DATASET, SAMPLES))
        for column in pva.VRS_ALLELE_COLUMNS:
            self.assertIn(column, sql)
        self.assertNotIn("sample_id)", sql.split("SELECT")[0])  # not in the INSERT column list

    def test_conflict_check_compares_scratch_with_existing_rows(self):
        sql = _norm(pva.conflicting_ids_sql(PROJECT, DATASET, SAMPLES))
        self.assertIn(f"`{PROJECT}.{DATASET}.vrs_allele_scratch`", sql)
        self.assertIn(f"`{PROJECT}.{DATASET}.vrs_allele`", sql)
        self.assertIn("COUNT(DISTINCT TO_JSON_STRING(STRUCT(", sql)

    def test_vet_table_name_follows_ingest(self):
        # IngestUtils.getTableNumber: sample ids 1-4000 are in vet_001, 4001-8000 in vet_002.
        self.assertEqual(pva.vet_table_name(1), "vet_001")
        self.assertEqual(pva.vet_table_name(4000), "vet_001")
        self.assertEqual(pva.vet_table_name(4001), "vet_002")
        self.assertEqual(pva.vet_table_name(543210), "vet_136")
        with self.assertRaises(ValueError):
            pva.vet_table_name(0)

    def test_missing_check_names_each_vet_table_with_its_own_samples(self):
        # No vet_* wildcard: it also matches tables such as vet_001_weight_10k, which BigQuery rejects.
        [sql] = pva.missing_vet_ids_sqls(PROJECT, DATASET, [4001, 12, 3, 9000])
        sql = _norm(sql)
        self.assertNotIn("vet_*", sql)
        self.assertNotIn("_TABLE_SUFFIX", sql)
        self.assertIn(f"FROM `{PROJECT}.{DATASET}.vet_001` WHERE sample_id IN (3, 12)", sql)
        self.assertIn(f"FROM `{PROJECT}.{DATASET}.vet_002` WHERE sample_id IN (4001)", sql)
        self.assertIn(f"FROM `{PROJECT}.{DATASET}.vet_003` WHERE sample_id IN (9000)", sql)
        self.assertIn("a.vrs_allele_id IS NULL", sql)

    def test_missing_check_batches_vet_tables(self):
        # One query over many vet tables fails on partition metadata, so each reads at most VET_TABLES_PER_QUERY.
        samples = [t * pva.SAMPLES_PER_VET_TABLE + 1 for t in range(25)]  # one sample in each of vet_001..vet_025
        sqls = [_norm(sql) for sql in pva.missing_vet_ids_sqls(PROJECT, DATASET, samples)]
        self.assertEqual(len(sqls), 3)
        self.assertEqual([sql.count("SELECT sample_id, vrs_allele_ids FROM") for sql in sqls], [10, 10, 5])
        self.assertIn("vet_001`", sqls[0])
        self.assertIn("vet_011`", sqls[1])
        self.assertIn("vet_025`", sqls[2])

    def test_missing_check_rejects_empty_sample_ids(self):
        with self.assertRaises(ValueError):
            pva.missing_vet_ids_sqls(PROJECT, DATASET, [])

    def test_missing_check_ignores_spanning_deletion_placeholder(self):
        # vet.vrs_allele_ids holds '' for a `*` ALT; it has no vrs_allele row and must not be reported.
        [sql] = pva.missing_vet_ids_sqls(PROJECT, DATASET, SAMPLES)
        self.assertIn("vet_id != ''", _norm(sql))

    def test_clean_up_is_scoped_delete(self):
        sql = _norm(pva.clean_up_scratch_sql(PROJECT, DATASET, SAMPLES))
        self.assertTrue(sql.startswith(f"DELETE FROM `{PROJECT}.{DATASET}.vrs_allele_scratch`"), sql)
        self.assertIn("WHERE sample_id IN (3, 7, 12)", sql)


class FakeBigQuery:
    """Stands in for _execute: answers each query by its label and records the order they ran in."""

    def __init__(self, samples=SAMPLES, conflicting=(), missing=(), duplicates=()):
        self.answers = {
            "vrs_allele_scratch samples": [SampleRow(s) for s in samples],
            "vrs_allele conflicting ids": [IdRow(i) for i in conflicting],
            "vet vrs_allele_ids missing from vrs_allele": [PairRow(s, i) for s, i in missing],
            "vrs_allele duplicate ids": [IdRow(i) for i in duplicates],
        }
        self.labels = []

    def __call__(self, client, label, sql):
        self.labels.append(label)
        return {"results": self.answers.get(label, [])}


class TestProcessVrsAlleles(unittest.TestCase):
    """The order of operations: every check runs before the scratch rows are deleted, and a failed
    check leaves them in place."""

    def run_with(self, fake):
        with patch.object(pva, "_execute", fake):
            pva.process_vrs_alleles(PROJECT, DATASET, client=object())

    def test_clean_run_merges_checks_then_deletes(self):
        fake = FakeBigQuery()
        self.run_with(fake)
        self.assertEqual(fake.labels, [
            "vrs_allele_scratch samples",
            "vrs_allele conflicting ids",
            "vrs_allele",
            "vet vrs_allele_ids missing from vrs_allele",
            "vrs_allele duplicate ids",
            "vrs_allele_scratch",
        ])

    def test_empty_scratch_does_nothing(self):
        fake = FakeBigQuery(samples=[])
        self.run_with(fake)
        self.assertEqual(fake.labels, ["vrs_allele_scratch samples"])

    def test_conflicting_ids_abort_before_merge(self):
        fake = FakeBigQuery(conflicting=["ga4gh:VA.clash"])
        with self.assertRaisesRegex(RuntimeError, "ga4gh:VA.clash"):
            self.run_with(fake)
        self.assertNotIn("vrs_allele", fake.labels)
        self.assertNotIn("vrs_allele_scratch", fake.labels)

    def test_missing_vet_ids_abort_before_delete(self):
        fake = FakeBigQuery(missing=[(7, "ga4gh:VA.dangling")])
        with self.assertRaisesRegex(RuntimeError, "ga4gh:VA.dangling"):
            self.run_with(fake)
        self.assertNotIn("vrs_allele_scratch", fake.labels)

    def test_missing_check_runs_once_per_batch_and_stops_at_first_finding(self):
        many = [t * pva.SAMPLES_PER_VET_TABLE + 1 for t in range(25)]  # three batches of vet tables
        fake = FakeBigQuery(samples=many)
        self.run_with(fake)
        self.assertEqual(fake.labels.count("vet vrs_allele_ids missing from vrs_allele"), 3)

        fake = FakeBigQuery(samples=many, missing=[(1, "ga4gh:VA.dangling")])
        with self.assertRaisesRegex(RuntimeError, "ga4gh:VA.dangling"):
            self.run_with(fake)
        self.assertEqual(fake.labels.count("vet vrs_allele_ids missing from vrs_allele"), 1)
        self.assertNotIn("vrs_allele_scratch", fake.labels)

    def test_duplicate_ids_abort_before_delete(self):
        fake = FakeBigQuery(duplicates=["ga4gh:VA.twice"])
        with self.assertRaisesRegex(RuntimeError, "ga4gh:VA.twice"):
            self.run_with(fake)
        self.assertNotIn("vrs_allele_scratch", fake.labels)


if __name__ == "__main__":
    unittest.main()
