import base64
import hashlib
import io
import tempfile
import unittest
from pathlib import Path

import compute_vrs_ids as cvi

# Two synthetic chromosomes. On chrA, 1-based positions 11-20 are a (CA)5 run preceded by T at position 10, so an
# insertion of CA after that T is reference-derived and normalizes to a ReferenceLengthExpression spanning the run.
CHR_A = "GATTACAGGT" + "CACACACACA" + "GGCTTGAAGT" + "CCACCACCACCA" + "TTGACGGATC"
CHR_B = "ACGTTGCAAGGCTTACGATCGGATCCTAGG"


def refget(sequence):
    return "SQ." + base64.urlsafe_b64encode(hashlib.sha512(sequence.encode("ascii")).digest()[:24]).decode("ascii")


def write_refseq_dir(directory, chromosomes):
    with open(directory / "manifest.tsv", "w") as m:
        m.write("# assembly: GCF_TEST.1_Synthetic\n")
        m.write("contig\taccession\tlength\trefget\n")
        for i, (contig, sequence) in enumerate(chromosomes.items()):
            m.write(f"{contig}\tNC_99999{i}.1\t{len(sequence)}\t{refget(sequence)}\n")
            (directory / f"{contig}.seq").write_text(sequence)


def rows(output):
    lines = output.getvalue().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


class TestComputeVrsIds(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.refseq_dir = Path(self.tmp.name)
        write_refseq_dir(self.refseq_dir, {"chrA": CHR_A, "chrB": CHR_B})

    def tearDown(self):
        self.tmp.cleanup()

    def compute(self, vids):
        out = io.StringIO()
        counts = cvi.compute(vids, self.refseq_dir, out)
        return rows(out), counts

    def test_header_is_the_table_column_order(self):
        out = io.StringIO()
        cvi.compute([], self.refseq_dir, out)
        self.assertEqual(out.getvalue(), "\t".join(cvi.OUTPUT_COLUMNS) + "\n")
        self.assertEqual(cvi.OUTPUT_COLUMNS[0], "vrs_allele_id")
        self.assertEqual(cvi.OUTPUT_COLUMNS[-1], "vid")

    def test_snv_is_a_literal_state(self):
        (row,), _ = self.compute(["A-4-T-C"])
        self.assertTrue(row["vrs_allele_id"].startswith("ga4gh:VA."))
        self.assertTrue(row["vrs_location_id"].startswith("ga4gh:SL."))
        self.assertEqual(row["refget_accession"], refget(CHR_A))
        self.assertEqual((row["ref_genome_coord_start"], row["ref_genome_coord_end"]), ("3", "4"))
        self.assertEqual(row["state_type"], cvi.LITERAL)
        self.assertEqual(row["state_sequence"], "C")
        self.assertEqual((row["state_length"], row["state_repeat_subunit_length"]), ("", ""))
        self.assertEqual(row["vid"], "A-4-T-C")

    def test_repeat_insertion_is_a_reference_length_state_with_null_sequence(self):
        # One more CA in the (CA)5 run: VRS expands it across the whole run, positions 11-20, i.e. interbase 10-20.
        (row,), _ = self.compute(["A-10-T-TCA"])
        self.assertEqual(row["state_type"], cvi.REFERENCE_LENGTH)
        self.assertEqual((row["ref_genome_coord_start"], row["ref_genome_coord_end"]), ("10", "20"))
        self.assertEqual(row["state_length"], "12")
        self.assertEqual(row["state_repeat_subunit_length"], "2")
        # As in VS-2058's vrs_allele, a ReferenceLengthExpression carries no sequence.
        self.assertEqual(row["state_sequence"], "")

    def test_equivalent_repeat_insertions_get_one_id(self):
        # The same insertion written one base into the run must normalize to the same allele.
        rows_, _ = self.compute(["A-10-T-TCA", "A-11-C-CAC"])
        self.assertEqual(rows_[0]["vrs_allele_id"], rows_[1]["vrs_allele_id"])

    def test_ref_mismatch_fails_rather_than_identifying_another_variant(self):
        # Position 4 of chrA is T. vrs-python would ignore the wrong REF and return an ID; the check must stop it.
        with self.assertRaisesRegex(ValueError, "does not match RefSeq"):
            self.compute(["A-4-G-C"])

    def test_contigs_are_loaded_one_at_a_time(self):
        rows_, counts = self.compute(["A-4-T-C", "B-2-C-G"])
        self.assertEqual(counts, {"chrA": 1, "chrB": 1})
        self.assertEqual(rows_[1]["refget_accession"], refget(CHR_B))

    def test_a_contig_seen_again_after_another_fails(self):
        with self.assertRaisesRegex(ValueError, "appears again"):
            self.compute(["A-4-T-C", "B-2-C-G", "A-5-T-G"])

    def test_unknown_contig_fails(self):
        with self.assertRaisesRegex(ValueError, "not in"):
            self.compute(["C-1-A-G"])

    def test_malformed_vid_fails(self):
        with self.assertRaisesRegex(ValueError, "malformed vid"):
            self.compute(["A-four-T-C"])

    def test_digest_matches_vrs_python(self):
        from ga4gh.core import sha512t24u
        self.assertEqual(cvi.sha512t24u(CHR_A), "SQ." + sha512t24u(CHR_A.encode("ascii")))

    def test_a_sequence_with_a_different_digest_fails(self):
        # Same length, one base changed far from the vid, so the REF check alone would pass.
        (self.refseq_dir / "chrA.seq").write_text(CHR_A[:-1] + "A")
        with self.assertRaisesRegex(ValueError, "chrA.seq has digest"):
            self.compute(["A-4-T-C"])

    def test_a_sequence_with_a_different_length_fails(self):
        (self.refseq_dir / "chrA.seq").write_text(CHR_A + "A")
        with self.assertRaisesRegex(ValueError, f"chrA.seq has {len(CHR_A) + 1} bases"):
            self.compute(["A-4-T-C"])

    def test_reference_metadata_names_the_assembly_and_each_sequence(self):
        self.assertEqual(cvi.reference_metadata(self.refseq_dir / "manifest.tsv"), {
            "reference_assembly": "GCF_TEST.1_Synthetic",
            "reference_sequences": [
                {"contig": "chrA", "refseq_accession": "NC_999990.1", "refget_accession": refget(CHR_A)},
                {"contig": "chrB", "refseq_accession": "NC_999991.1", "refget_accession": refget(CHR_B)}]})

    def test_a_manifest_without_an_assembly_line_fails(self):
        manifest = self.refseq_dir / "manifest.tsv"
        manifest.write_text("".join(manifest.read_text().splitlines(keepends=True)[1:]))
        with self.assertRaisesRegex(ValueError, "must start with a line '# assembly: <assembly>'"):
            self.compute(["A-4-T-C"])

    def test_an_assembly_line_without_its_prefix_fails(self):
        manifest = self.refseq_dir / "manifest.tsv"
        manifest.write_text(manifest.read_text().replace("# assembly: GCF_TEST", "GCF_TEST"))
        with self.assertRaisesRegex(ValueError, "must start with a line"):
            cvi.reference_metadata(manifest)

    def test_a_manifest_with_an_empty_assembly_fails(self):
        manifest = self.refseq_dir / "manifest.tsv"
        manifest.write_text(manifest.read_text().replace("GCF_TEST.1_Synthetic", ""))
        with self.assertRaisesRegex(ValueError, "must start with a line"):
            cvi.reference_metadata(manifest)

    def test_a_manifest_with_two_assemblies_on_the_line_fails(self):
        manifest = self.refseq_dir / "manifest.tsv"
        manifest.write_text(manifest.read_text().replace("GCF_TEST.1_Synthetic", "GCF_A GCF_B"))
        with self.assertRaisesRegex(ValueError, "must start with a line"):
            cvi.reference_metadata(manifest)

    def test_one_proxy_holds_only_the_current_contig(self):
        proxy = cvi.make_data_proxy(cvi.read_manifest(self.refseq_dir))
        proxy.load("chrA", CHR_A)
        proxy.load("chrB", CHR_B)
        self.assertEqual(proxy.get_sequence(refget(CHR_B), 0, 4), "ACGT")
        with self.assertRaises(KeyError):
            proxy.get_sequence(refget(CHR_A), 0, 4)

    def test_main_reads_a_gzipped_file_with_a_header(self):
        import gzip
        vids = self.refseq_dir / "vids.txt.gz"
        with gzip.open(vids, "wt") as f:
            f.write("vid\nA-4-T-C\n")
        output = self.refseq_dir / "out.tsv"
        cvi.main(["--vids", str(vids), "--refseq-dir", str(self.refseq_dir), "--output", str(output)])
        lines = output.read_text().splitlines()
        self.assertEqual(len(lines), 2)
        self.assertTrue(lines[1].endswith("\tA-4-T-C"))


if __name__ == "__main__":
    unittest.main()
