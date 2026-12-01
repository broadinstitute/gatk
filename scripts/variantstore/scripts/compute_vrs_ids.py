"""Compute GA4GH VRS Allele IDs for VAT vids with vrs-python, against RefSeq sequences served from memory (VS-2060).

Input is a file of vids (CHROM-POS-REF-ALT, as in the VAT, with no chr prefix), one per line, optionally gzipped,
optionally with a `vid` header line. Output is a tab-separated file with one header line and one row per vid, in the
column order of the public VRS ID table, with null written as an empty field:

    vrs_allele_id vrs_location_id refget_accession ref_genome_coord_start ref_genome_coord_end
    state_type state_sequence state_length state_repeat_subunit_length vid

The VRS columns match the vrs_allele table that GVS ingest writes (VS-2058), including a null state_sequence for a
ReferenceLengthExpression.

Sequences come from --refseq-dir, which holds manifest.tsv and one <contig>.seq file per chromosome: the uppercase RefSeq sequence with no header or newlines. Only the contigs the vids
name need be present. Each contig is loaded once, so sort the input by contig to keep memory to one chromosome; the
run fails if a contig reappears after another one. Each sequence is checked against its manifest length and refget
digest when it is loaded, so any copy of the directory can be used.

manifest.tsv names the assembly on its first line, then has a tab-separated header and one row per chromosome:

    # assembly: GCF_000001405.40_GRCh38.p14
    contig  accession     length     refget
    chr1    NC_000001.11  248956422  SQ.Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO

GvsCreateVrsIdTable records the assembly and accessions in the table's metadata with reference_metadata(), so this
module is the only parser of the format.

vrs-python normalizes from the vid's position, REF length and ALT, and never reads REF itself. A vid whose REF does not
match RefSeq would therefore get the ID of a different variant without any error, so every REF is checked against the
sequence first and the run fails if any differs.
"""
import argparse
import base64
import csv
import gzip
import hashlib
import importlib.metadata
import sys
import time
from pathlib import Path

VRS_PYTHON_VERSION = "2.3.3"

OUTPUT_COLUMNS = [
    "vrs_allele_id",
    "vrs_location_id",
    "refget_accession",
    "ref_genome_coord_start",
    "ref_genome_coord_end",
    "state_type",
    "state_sequence",
    "state_length",
    "state_repeat_subunit_length",
    "vid",
]

ASSEMBLY_PREFIX = "# assembly: "
LITERAL = "LiteralSequenceExpression"
REFERENCE_LENGTH = "ReferenceLengthExpression"


def parse_manifest(path):
    """(assembly, {contig: row}) from a manifest.tsv. Fails unless the first line names exactly one assembly."""
    with open(path) as f:
        lines = f.read().splitlines()
    first = lines[0] if lines else ""
    assembly = first.removeprefix(ASSEMBLY_PREFIX).strip()
    if not first.startswith(ASSEMBLY_PREFIX) or len(assembly.split()) != 1:
        raise ValueError(f"{path} must start with a line '{ASSEMBLY_PREFIX}<assembly>', found '{first}'")
    return assembly, {row["contig"]: row for row in csv.DictReader(lines[1:], delimiter="\t")}


def read_manifest(refseq_dir):
    return parse_manifest(Path(refseq_dir) / "manifest.tsv")[1]


def reference_metadata(path):
    """The reference fields of the VRS ID table's metadata, from a manifest.tsv."""
    assembly, rows = parse_manifest(path)
    return {"reference_assembly": assembly,
            "reference_sequences": [{"contig": r["contig"], "refseq_accession": r["accession"],
                                     "refget_accession": r["refget"]} for r in rows.values()]}


def sha512t24u(sequence):
    """The GA4GH sequence digest: base64url of the first 24 bytes of the SHA-512, as in refget accessions."""
    return "SQ." + base64.urlsafe_b64encode(hashlib.sha512(sequence.encode("ascii")).digest()[:24]).decode("ascii")


def read_sequence(refseq_dir, contig, manifest_row):
    """Read <contig>.seq and check it is the sequence the manifest names.

    The IDs name the manifest's refget accession, while normalization and the REF check read the file. A file that is
    not that sequence (a different assembly, a masked or truncated copy) would give IDs that name one sequence but were
    normalized on another, with no other error, so the run fails unless the file's length and digest match.
    """
    sequence = (Path(refseq_dir) / f"{contig}.seq").read_text()
    if len(sequence) != int(manifest_row["length"]):
        raise ValueError(f"{contig}.seq has {len(sequence)} bases, but manifest.tsv says {manifest_row['length']}")
    digest = sha512t24u(sequence)
    if digest != manifest_row["refget"]:
        raise ValueError(f"{contig}.seq has digest {digest}, but manifest.tsv names {manifest_row['refget']}")
    return sequence


def read_vids(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            vid = line.strip()
            if vid and vid != "vid":
                yield vid


def parse_vid(vid):
    """Split a vid into (contig, 1-based position, REF, ALT), with the contig in chr form."""
    parts = vid.split("-")
    if len(parts) != 4 or not parts[1].isdigit() or not parts[2] or not parts[3]:
        raise ValueError(f"malformed vid: {vid}")
    chrom, pos, ref, alt = parts
    return "chr" + chrom.removeprefix("chr"), int(pos), ref.upper(), alt.upper()


def make_data_proxy(manifest):
    """One data proxy for the whole run, holding only the current contig's sequence.

    vrs-python's _DataProxy caches translate_sequence_identifier with functools.lru_cache, which keeps a reference to
    every proxy instance it is called on. A proxy per contig would keep every chromosome loaded so far alive; in the
    VS-2060 benchmark that ran a 3.75 GB machine out of memory by chr10.
    """
    from ga4gh.vrs.dataproxy import _DataProxy

    contig_of = {}
    for contig, m in manifest.items():
        for name in (f"ga4gh:{m['refget']}", m["refget"], f"refseq:{m['accession']}",
                     f"GRCh38:{contig}", f"GRCh38:{contig.removeprefix('chr')}"):
            contig_of[name] = contig

    class CurrentContigDataProxy(_DataProxy):
        def __init__(self):
            super().__init__()
            self.contig = None
            self.sequence = None

        def load(self, contig, sequence):
            self.contig, self.sequence = contig, sequence

        def get_sequence(self, identifier, start=None, end=None):
            if contig_of[identifier] != self.contig:
                raise KeyError(f"{identifier} is not the loaded contig {self.contig}")
            return self.sequence[start:end]

        def get_metadata(self, identifier):
            contig = contig_of[identifier]
            m = manifest[contig]
            return {"length": int(m["length"]), "alphabet": "ACGT",
                    "aliases": sorted(n for n, c in contig_of.items() if c == contig and n != m["refget"])}

    return CurrentContigDataProxy()


def vrs_row(data_proxy, refget, vid, pos, ref, alt):
    from ga4gh.core import ga4gh_identify
    from ga4gh.vrs import models
    from ga4gh.vrs.normalize import normalize

    allele = models.Allele(
        location=models.SequenceLocation(
            sequenceReference=models.SequenceReference(refgetAccession=refget),
            start=pos - 1, end=pos - 1 + len(ref)),
        state=models.LiteralSequenceExpression(sequence=alt))
    allele = normalize(allele, data_proxy)
    allele.location.id = ga4gh_identify(allele.location)
    allele.id = ga4gh_identify(allele)
    state = allele.state
    if state.type == LITERAL:
        sequence, length, repeat_subunit_length = state.sequence.root, "", ""
    elif state.type == REFERENCE_LENGTH:
        sequence, length, repeat_subunit_length = "", state.length, state.repeatSubunitLength
    else:
        raise ValueError(f"{vid}: unexpected VRS state type {state.type}")
    return [allele.id, allele.location.id, refget, allele.location.start, allele.location.end,
            state.type, sequence, length, repeat_subunit_length, vid]


def compute(vids, refseq_dir, out):
    """Write one output row per vid to `out`; returns per-contig counts. Raises on the first bad vid."""
    manifest = read_manifest(refseq_dir)
    data_proxy = make_data_proxy(manifest)
    out.write("\t".join(OUTPUT_COLUMNS) + "\n")
    counts, done = {}, set()
    for vid in vids:
        contig, pos, ref, alt = parse_vid(vid)
        if contig != data_proxy.contig:
            if contig in done:
                raise ValueError(f"{vid}: contig {contig} appears again after {data_proxy.contig}; sort the input")
            if contig not in manifest:
                raise ValueError(f"{vid}: contig {contig} is not in {refseq_dir}/manifest.tsv")
            if data_proxy.contig:
                done.add(data_proxy.contig)
            data_proxy.load(contig, None)  # free the previous chromosome before reading the next
            t0 = time.time()
            data_proxy.load(contig, read_sequence(refseq_dir, contig, manifest[contig]))
            print(f"loaded and verified {contig} in {time.time() - t0:.1f} s", file=sys.stderr)
        refseq_ref = data_proxy.sequence[pos - 1:pos - 1 + len(ref)]
        if refseq_ref != ref:
            raise ValueError(f"{vid}: REF {ref} does not match RefSeq {manifest[contig]['accession']}, which has "
                             f"{refseq_ref or 'nothing'} at {contig}:{pos}")
        out.write("\t".join(map(str, vrs_row(data_proxy, manifest[contig]["refget"], vid, pos, ref, alt))) + "\n")
        counts[contig] = counts.get(contig, 0) + 1
    return counts


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--vids", required=True, help="file of vids, one per line, optionally gzipped")
    parser.add_argument("--refseq-dir", required=True, help="directory with manifest.tsv and <contig>.seq files")
    parser.add_argument("--output", required=True, help="output TSV")
    args = parser.parse_args(argv)

    installed = importlib.metadata.version("ga4gh.vrs")
    if installed != VRS_PYTHON_VERSION:
        sys.exit(f"vrs-python {VRS_PYTHON_VERSION} is required, found {installed}")

    t0 = time.time()
    with open(args.output, "w") as out:
        counts = compute(read_vids(args.vids), args.refseq_dir, out)
    for contig, n in counts.items():
        print(f"{contig}\t{n}", file=sys.stderr)
    print(f"computed {sum(counts.values())} VRS IDs in {time.time() - t0:.1f} s with vrs-python {installed}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
