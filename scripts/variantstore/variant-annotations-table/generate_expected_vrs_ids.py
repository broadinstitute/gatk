#!/usr/bin/env python3
"""Write the expected output of GvsCreateVrsIdTable for the quickstart integration test (VS-2060).

Reads a VAT TSV (the expected `vat_complete.bgz.tsv.gz` of GvsQuickstartVATIntegration), keeps the vids with
gvs_all_sc above --sample-count-threshold, and computes each one's VRS Allele with vrs-python's AlleleTranslator from
the vid in gnomAD form. The workflow instead builds the Allele itself and calls normalize, so this shares no vid
parsing, coordinate conversion or column mapping with compute_vrs_ids.py: only vrs-python. The output is gzipped,
with the workflow's header and columns, so the test can compare the two after sorting.

The translator needs vrs-python's extras. On a machine without PostgreSQL's pg_config (macOS by default), install
the psycopg2 binary wheel instead of building it:

    printf 'psycopg2 ; sys_platform == "never"\\n' > override.txt
    uv venv vrsenv && VIRTUAL_ENV=vrsenv uv pip install psycopg2-binary 'ga4gh.vrs[extras]==2.3.3' --override override.txt
    vrsenv/bin/python -I generate_expected_vrs_ids.py --vat vat_complete.bgz.tsv.gz --refseq-dir refseq \\
        --sample-count-threshold 2 --output vrs_ids.tsv.gz

--refseq-dir holds manifest.tsv and <contig>.seq files, as staged for GetReference's refseq_chromosomes_dir.
"""
import argparse
import csv
import gzip
import importlib.metadata
import sys
from collections import defaultdict
from pathlib import Path

VRS_PYTHON_VERSION = "2.3.3"
COLUMNS = ["vrs_allele_id", "vrs_location_id", "refget_accession", "ref_genome_coord_start", "ref_genome_coord_end",
           "state_type", "state_sequence", "state_length", "state_repeat_subunit_length", "vid"]


def public_vids(vat_path, threshold):
    """vid -> contig for every vid with gvs_all_sc > threshold. The VAT repeats each vid once per transcript."""
    vids = {}
    with gzip.open(vat_path, "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if int(row["gvs_all_sc"]) > threshold:
                vids[row["vid"]] = "chr" + row["vid"].split("-", 1)[0]
    return vids


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--vat", required=True, type=Path)
    parser.add_argument("--refseq-dir", required=True, type=Path)
    parser.add_argument("--sample-count-threshold", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    installed = importlib.metadata.version("ga4gh.vrs")
    if installed != VRS_PYTHON_VERSION:
        sys.exit(f"vrs-python {VRS_PYTHON_VERSION} is required, found {installed}")
    from ga4gh.vrs.dataproxy import _DataProxy
    from ga4gh.vrs.extras.translator import AlleleTranslator

    with open(args.refseq_dir / "manifest.tsv") as f:
        # The first line names the assembly (`# assembly: ...`); the table follows.
        manifest = {r["contig"]: r for r in csv.DictReader((line for line in f if not line.startswith("#")),
                                                           delimiter="\t")}

    by_contig = defaultdict(list)
    for vid, contig in public_vids(args.vat, args.sample_count_threshold).items():
        by_contig[contig].append(vid)

    current = {}

    class Proxy(_DataProxy):
        def _contig(self, identifier):
            for contig, m in manifest.items():
                if identifier in (m["refget"], f"ga4gh:{m['refget']}", f"refseq:{m['accession']}",
                                  f"GRCh38:{contig}", f"GRCh38:{contig.removeprefix('chr')}"):
                    return contig
            raise KeyError(identifier)

        def get_sequence(self, identifier, start=None, end=None):
            contig = self._contig(identifier)
            assert contig == current["contig"], (contig, current["contig"])
            return current["sequence"][start:end]

        def get_metadata(self, identifier):
            contig = self._contig(identifier)
            m = manifest[contig]
            return {"length": int(m["length"]), "alphabet": "ACGT",
                    "aliases": [f"ga4gh:{m['refget']}", f"refseq:{m['accession']}", f"GRCh38:{contig}",
                                f"GRCh38:{contig.removeprefix('chr')}"]}

    translator = AlleleTranslator(data_proxy=Proxy())
    n = 0
    with gzip.open(args.output, "wt") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for contig in sorted(by_contig):
            current["contig"], current["sequence"] = contig, None
            current["sequence"] = (args.refseq_dir / f"{contig}.seq").read_text()
            for vid in by_contig[contig]:
                _, pos, ref, _ = vid.split("-")
                pos = int(pos)
                if current["sequence"][pos - 1:pos - 1 + len(ref)] != ref:
                    sys.exit(f"{vid}: REF does not match RefSeq")
                allele = translator.translate_from(vid, "gnomad")
                s = allele.state
                literal = s.type == "LiteralSequenceExpression"
                out.write("\t".join(map(str, [
                    allele.id, allele.location.id, manifest[contig]["refget"], allele.location.start,
                    allele.location.end, s.type, s.sequence.root if literal else "",
                    "" if literal else s.length, "" if literal else s.repeatSubunitLength, vid])) + "\n")
                n += 1
            print(f"{contig}: {len(by_contig[contig])}", file=sys.stderr)
    print(f"wrote {n} rows to {args.output} with vrs-python {installed}", file=sys.stderr)


if __name__ == "__main__":
    main()
