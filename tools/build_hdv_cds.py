"""Rebuild the offline non-GDC HDV (NC_001653.2) CDS catalogue from NCBI RefSeq.

HDV is absent from the historical GRCh38.d1.vd1 GDC viral inventory and was
classified IARC Group 1 in June 2025 (Volume 139). Its circular minus-sense
genomic RNA encodes two overlapping antigenomic CDSs: S-HDAg (NP_077804.1) and
ADAR1 RNA-edited L-HDAg (NP_597693.2), kept without modifying genomic DNA or
overriding the organism's genetic code.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

from orfdata.genbank import parse as parse_record
from orfdata.viral_annotation import exon_blocks, extract, translate

ACCESSION = "NC_001653.2"
SOURCE_URL = (
    "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?"
    "id=NC_001653.2&db=nuccore&report=genbank&retmode=text"
)
TAXONOMY_SOURCE = "https://ictv.global/report/chapter/kolmioviridae/kolmioviridae/deltavirus"
CANCER_EVIDENCE = (
    "IARC Group 1 (Volume 139, June 2025; carcinogenic to humans in coinfection/superinfection with HBV)"
)
HOST_ASSOCIATIONS = [
    {
        "taxon_id": 9606,
        "species": "homo_sapiens",
        "evidence_kind": "documented_curated",
        "source": (
            "ICTV Deltavirus italiense (Kolmioviridae) and NCBI RefSeq NC_001653.2 "
            "/note='isolated from human serum'"
        ),
        "checked_date": "2026-12-16",
    },
    {
        "taxon_id": 9598,
        "species": "pan_troglodytes",
        "evidence_kind": "experimental",
        "source": (
            "NCBI RefSeq NC_001653.2 /note='HindIII site of chimpanzee-derived HDV RNA; "
            "isolated from human serum'"
        ),
        "checked_date": "2026-12-16",
    },
]
HOST_SOURCE = "; ".join(
    f"{item['taxon_id']}:{item['evidence_kind']}:{item['source']}"
    for item in HOST_ASSOCIATIONS
)


def build(source: bytes) -> dict:
    """Build the checksummed HDV coding catalogue from the raw NC_001653.2 GenBank record."""
    record = parse_record(source.decode("utf-8"))
    if record.accession_version != ACCESSION or not record.circular:
        raise ValueError(f"Expected circular RefSeq record {ACCESSION}")
    sequence = record.sequence
    definitions = []
    coding_blocks = {}
    for feature in record.features:
        if feature.kind != "CDS":
            continue
        q: dict[str, list[str]] = {}
        for key, value in feature.qualifiers:
            q.setdefault(key, []).append(value)
        exons = exon_blocks(feature.location)
        strands = {s for _, _, s in exons}
        if strands != {"-"} or int(q.get("codon_start", ["1"])[0]) != 1:
            raise ValueError("Expected minus-strand antigenomic HDV CDS features with codon_start=1")
        protein_id = q["protein_id"][0]
        blocks = [[start, end] for start, end, _ in exons]
        coding = extract(sequence, exons)
        protein = q["translation"][0]
        table = int(q.get("transl_table", ["1"])[0])
        edits = []
        if "transl_except" in q and "RNA editing" in " ".join(q.get("note", [])):
            # ADAR1 edits the antigenomic amber stop codon UAG (complement 1013..1015,
            # coding offset 585..587) at its middle A (offset 586, genomic position 1014)
            # to I/G, producing UGG (Trp) without altering the genomic reference DNA.
            edit_offset = 586
            if coding[edit_offset - 1 : edit_offset + 2] != "TAG":
                raise ValueError(f"Expected amber stop TAG at editing site of {protein_id}")
            edited_coding = coding[:edit_offset] + "G" + coding[edit_offset + 1 :]
            if translate(edited_coding, table=table) != protein or len(edited_coding) != 3 * (len(protein) + 1):
                raise ValueError(f"ADAR1-edited translation mismatch for {protein_id}")
            edits.append({
                "position": edit_offset,
                "reference_base": "A",
                "edited_base": "G",
                "source": f"NCBI RefSeq {ACCESSION} ADAR1",
                "evidence": f"amber/W RNA editing; /transl_except={q['transl_except'][0]}",
                "kind": "substitution",
            })
        else:
            if translate(coding, table=table) != protein or len(coding) != 3 * (len(protein) + 1):
                raise ValueError(f"Source translation mismatch for {protein_id}")
        entry = dict(
            protein_id=protein_id,
            gene=(q.get("gene") or [None])[0],
            product=q["product"][0],
            protein_sequence=protein,
            translation_table=table,
            strand="-",
            phase=0,
            start_complete=True,
            stop_complete=True,
        )
        if edits:
            entry["edits"] = edits
        definitions.append(entry)
        coding_blocks[protein_id] = blocks

    if len(definitions) != 2:
        raise ValueError(f"Expected 2 HDV CDS features (S-HDAg and L-HDAg), found {len(definitions)}")

    provenance = dict(
        accession=ACCESSION,
        url=SOURCE_URL,
        sha256=hashlib.sha256(source).hexdigest(),
    )
    reference = dict(
        id=ACCESSION,
        taxon_id=12475,
        species="hepatitis_delta_virus",
        length=len(sequence),
        sequence_md5=hashlib.md5(sequence.encode("ascii"), usedforsecurity=False).hexdigest(),
        sequence_sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest(),
        source=provenance,
        native_to_reference_rotation=0,
        coding_blocks=coding_blocks,
        reference_sequence=sequence,
        host_taxon_ids=[9606, 9598],
        host_source=HOST_SOURCE,
        host_associations=HOST_ASSOCIATIONS,
        cancer_evidence=CANCER_EVIDENCE,
        aliases=["HDV", "HDV-1"],
        virus=dict(
            group="HDV",
            genus="Deltavirus",
            type="HDV",
            ictv_species="Deltavirus italiense",
            taxonomy_status="classified",
            taxonomy_source=TAXONOMY_SOURCE,
        ),
    )
    return dict(
        schema="orfdata.viral_cds.v2",
        source=provenance,
        scope=(
            "Two RefSeq NC_001653.2 antigenomic CDSs (S-HDAg and ADAR1 RNA-edited L-HDAg) on circular "
            "minus-sense HDV genomic RNA; separate from the historical GRCh38.d1.vd1 GDC inventory"
        ),
        references=[reference],
        cds=definitions,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genbank", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.genbank.read_bytes()
    if args.genbank.suffix == ".gz":
        raw = gzip.decompress(raw)
    payload = json.dumps(build(raw), sort_keys=True, separators=(",", ":")).encode() + b"\n"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(gzip.compress(payload, mtime=0))
    print(hashlib.sha256(args.output.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
