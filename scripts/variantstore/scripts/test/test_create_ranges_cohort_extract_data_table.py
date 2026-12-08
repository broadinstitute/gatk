import random
import re
import unittest

import create_ranges_cohort_extract_data_table as crc

# BigQuery's limit on the length of an unresolved GoogleSQL query.
MAX_QUERY_CHARACTERS = 1024 * 1024


def _selected(predicate, universe):
    """The ids in `universe` that `predicate` (as built by build_sample_id_filter) selects."""
    ranges = [(int(a), int(b)) for a, b in re.findall(r'sample_id BETWEEN (\d+) AND (\d+)', predicate)]
    singles = set()
    for in_list in re.findall(r'sample_id IN \(([\d,]+)\)', predicate):
        singles.update(int(s) for s in in_list.split(','))
    return {s for s in universe if s in singles or any(a <= s <= b for a, b in ranges)}


def _samples_by_table(sample_ids):
    by_table = {}
    for s in sample_ids:
        by_table.setdefault((s - 1) // crc.SAMPLES_PER_PARTITION + 1, []).append(s)
    return by_table


class TestBuildSampleIdFilter(unittest.TestCase):

    def test_whole_table_is_one_between(self):
        self.assertEqual(crc.build_sample_id_filter(range(4001, 8001)), "sample_id BETWEEN 4001 AND 8000")

    def test_scattered_ids_stay_in_an_in_list(self):
        self.assertEqual(crc.build_sample_id_filter([7, 3, 11]), "sample_id IN (3,7,11)")

    def test_short_runs_go_in_the_in_list_and_long_runs_become_between(self):
        self.assertEqual(crc.build_sample_id_filter([1, 2, 5, 6, 7, 9]),
                         "(sample_id BETWEEN 5 AND 7 OR sample_id IN (1,2,9))")

    def test_unsorted_and_duplicate_ids(self):
        self.assertEqual(crc.build_sample_id_filter([3, 1, 2, 2, 1]), "sample_id BETWEEN 1 AND 3")

    def test_empty_is_an_error(self):
        with self.assertRaises(ValueError):
            crc.build_sample_id_filter([])

    def test_selects_exactly_the_given_ids(self):
        rng = random.Random(1826)
        universe = range(1, 4001)
        for density in (0.01, 0.3, 0.7, 0.99):
            samples = [s for s in universe if rng.random() < density]
            with self.subTest(density=density):
                self.assertEqual(_selected(crc.build_sample_id_filter(samples), universe), set(samples))


class TestParquetExportQueryLength(unittest.TestCase):

    def _vet_sql(self, sample_ids):
        return crc.build_vet_parquet_export_sql("p.d", _samples_by_table(sample_ids), "gs://b/vet/vet_000/vet_000_*.parquet", "V2", "")

    def test_whole_190k_callset_fits(self):
        # With literal IN lists this export ran to about 1.2 million characters, over BigQuery's limit.
        sql = self._vet_sql(range(1, 190001))
        self.assertLess(len(sql), 20000)
        self.assertEqual(sql.count("UNION ALL"), 47)
        ref_sql = crc.build_ref_parquet_export_sql("p.d", _samples_by_table(range(1, 190001)),
                                                   "gs://b/ref_ranges/ref_ranges_000/ref_ranges_000_*.parquet", True, "")
        self.assertLess(len(ref_sql), 20000)

    def test_5k_cohort_from_500k_fits(self):
        # The Researcher Workbench shape: a cohort scattered across every table, so few runs collapse.
        cohort = random.Random(500).sample(range(1, 500001), 5000)
        sql = self._vet_sql(cohort)
        self.assertLess(len(sql), MAX_QUERY_CHARACTERS)
        self.assertEqual(sql.count("UNION ALL"), 124)


if __name__ == '__main__':
    unittest.main()
