"""Build the curated INSDC viral polyprotein processed-products table for GDC viruses.

Extracts verified INSDC ``mat_peptide`` / ``sig_peptide`` / ``propeptide`` slices
via :func:`orfdata.products_from_genbank` from pinned NCBI RefSeq and GenBank
records sharing identical genomic DNA with the GDC ``GRCh38.d1.vd1`` viral
references, keyed strictly by ``(genome_sha256, protein_sha256)`` so mature
products attach only to exact matching precursor translations.
"""

import argparse
import gzip
import hashlib
import json
import tarfile
from pathlib import Path

from orfdata.genbank import parse as parse_genbank
from orfdata.rna import products_from_genbank

SCHEMA = "orfdata.viral_products.v1"

# Each entry pairs a GDC viral reference with the RefSeq and GenBank records
# verified to carry the exact same genome sequence.
TARGET_RECORDS = (
    ("HCV-1", "NC_004102.1", "AF009606.1"),
    ("HCV-2", "NC_009823.1", "AF177036.1"),
    ("HIV-1", "NC_001802.1", "AF033819.3"),
    ("HTLV-1", "NC_001436.1", "AF033817.1"),
)


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def build(refseq_dir: Path, records_archive: Path) -> dict:
    """Extract and key processed peptide products by exact genome and protein SHA-256."""
    tf = tarfile.open(records_archive, "r:gz")
    members = {m.name.split("/")[-1]: m for m in tf.getmembers() if m.isfile()}

    entries = []
    seen_keys = set()
    for virus, rs_acc, gb_acc in TARGET_RECORDS:
        rs_raw = gzip.open(refseq_dir / f"{rs_acc}.gb.gz", "rt").read()
        gb_member = members[f"genbank__{gb_acc}.gb.gz"]
        gb_stream = tf.extractfile(gb_member)
        if gb_stream is None:
            raise ValueError(f"Could not read {gb_acc} from archive")
        gb_raw = gzip.decompress(gb_stream.read()).decode("utf-8")

        rs_rec = parse_genbank(rs_raw)
        gb_rec = parse_genbank(gb_raw)
        if rs_rec.sequence != gb_rec.sequence:
            raise ValueError(f"RefSeq {rs_acc} and GenBank {gb_acc} DNA sequences disagree for {virus}")
        genome_sha = _sha256(rs_rec.sequence)

        # Prefer RefSeq mat_peptides first; fall back to GenBank for precursor translations
        # unique to the GenBank record (such as AF033819.3 5'-partial pol AAC82598.2).
        for rec in (rs_rec, gb_rec):
            for feat in rec.features:
                if feat.kind != "CDS":
                    continue
                quals = dict(feat.qualifiers)
                translation = quals.get("translation", "")
                if not translation:
                    continue
                products = products_from_genbank(rec, feat)
                if not products:
                    continue
                prot_sha = _sha256(translation)
                key = (genome_sha, prot_sha)
                if key in seen_keys:
                    continue
                seen_keys.add(key)
                entries.append({
                    "virus": virus,
                    "source_accession": rec.accession_version,
                    "genome_sha256": genome_sha,
                    "precursor_protein_id": quals.get("protein_id", ""),
                    "precursor_gene": quals.get("gene", ""),
                    "protein_sha256": prot_sha,
                    "protein_length": len(translation),
                    "products": [p.to_dict() for p in products],
                })

    entries.sort(key=lambda e: (e["virus"], e["source_accession"], e["precursor_protein_id"]))
    return {"schema": SCHEMA, "entries": entries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refseq_dir", type=Path)
    parser.add_argument("records_archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    payload = json.dumps(build(args.refseq_dir, args.records_archive), indent=2, sort_keys=True) + "\n"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(payload, encoding="utf-8")
    print(hashlib.sha256(args.output.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
