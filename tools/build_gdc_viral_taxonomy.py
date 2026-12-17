"""Build the curated host-association, ICTV taxonomy, and cancer-evidence table for all 200 GDC viral entries.

Inputs are the pinned ``gdc-viruses-records.tar.gz`` archive, the packaged GDC
coverage/PaVE/GenBank tables, and ``orfdata/data/viral/subsets.json`` (IARC
Monographs Volume 139 / June 2025). Every host association distinguishes
documented/curated host, isolation host, and unknown host range; pending
papillomavirus isolates without ICTV species assignment remain explicitly
``pending_classification``.
"""

import argparse
import gzip
import hashlib
import json
import tarfile
from pathlib import Path

import pandas as pd

from orfdata.genbank import parse as parse_genbank
from orfdata.reference_table import write_table
from orfdata.viral_annotation import genus as lineage_genus
from orfdata.viral_annotation import source_host
from orfdata.viral_coverage import viral_panel_coverage
from orfdata.viral_registry import GDC_VIRUSES

TAXONOMY_SCHEMA = "orfdata.viral_taxonomy.v1"
TAXONOMY_COLUMNS = (
    "index",
    "abbreviation",
    "group",
    "genus",
    "virus_type",
    "ictv_species",
    "taxonomy_status",
    "taxonomy_source",
    "host_taxon_ids",
    "host_evidence_kind",
    "host_source",
    "cancer_evidence",
    "aliases",
    "refseq_accession",
    "annotation_notes",
)
RECORDS_ARCHIVE_SHA256 = "fa4e15f38b665a937eef1481ff685171f61dba8fb99ddc9b3f41e96d55fa810a"
CHECKED_DATE = "2026-12-16"

_ICTV_PAPILLOMA = "https://ictv.global/report/chapter/papillomaviridae/taxonomy/papillomaviridae"

_NON_HPV_CURATION = {
    "CMV ( HHV-5)": {
        "group": "CMV",
        "virus_type": "CMV",
        "ictv_species": "Cytomegalovirus humanbeta5",
        "taxonomy_source": "https://ictv.global/report/chapter/orthoherpesviridae/orthoherpesviridae/cytomegalovirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": (
            f"9606:documented_curated:ICTV Cytomegalovirus humanbeta5 and GenBank AY446894.2 "
            f"/host=Homo sapiens ({CHECKED_DATE})"
        ),
        "cancer_evidence": (
            "IARC Group 2B (Volume 139, June 2025; possibly carcinogenic to humans; "
            "limited human evidence for childhood acute lymphoblastic leukaemia)"
        ),
        "aliases": "HCMV,HHV-5",
        "refseq_accession": "NC_006273.2",
        "annotation_notes": "UL30A initiates at declared non-AUG ACG via /transl_except=(pos:complement(38131..38133),aa:Met)",
    },
    "EBV (HHV-4)": {
        "group": "EBV",
        "virus_type": "EBV",
        "ictv_species": "Lymphocryptovirus humangamma4",
        "taxonomy_source": "https://ictv.global/report/chapter/orthoherpesviridae/orthoherpesviridae/lymphocryptovirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": (
            f"9606:documented_curated:ICTV Lymphocryptovirus humangamma4 and RefSeq NC_007605.1 "
            f"/host=Homo sapiens ({CHECKED_DATE})"
        ),
        "cancer_evidence": (
            "IARC Group 1 (carcinogenic to humans; Burkitt, Hodgkin and NK/T-cell lymphoma, "
            "nasopharyngeal and gastric carcinoma)"
        ),
        "aliases": "chrEBV,HHV-4",
        "refseq_accession": "NC_007605.1",
        "annotation_notes": "LMP-2A splices across the circular terminal-repeat gap (left out as unsupported circular intron)",
    },
    "HBV": {
        "group": "HBV",
        "virus_type": "HBV",
        "ictv_species": "Orthohepadnavirus hominoidei",
        "taxonomy_source": "https://ictv.global/report/chapter/hepadnaviridae/hepadnaviridae/orthohepadnavirus",
        "host_taxon_ids": "9606,9598",
        "host_evidence_kind": "documented_curated",
        "host_source": (
            f"9606:documented_curated:ICTV Orthohepadnavirus hominoidei natural human host ({CHECKED_DATE}); "
            f"9598:documented_curated:ICTV Orthohepadnavirus hominoidei hominoid/chimpanzee host ({CHECKED_DATE})"
        ),
        "cancer_evidence": "IARC Group 1 (carcinogenic to humans; hepatocellular carcinoma)",
        "aliases": "HBV",
        "refseq_accession": "NC_003977.1",
        "annotation_notes": "Circular 3,215 bp genome; polymerase CDS wraps the circular origin",
    },
    "HCV-1": {
        "group": "HCV",
        "virus_type": "HCV-1",
        "ictv_species": "Orthohepacivirus hominis",
        "taxonomy_source": "https://ictv.global/report/chapter/flaviviridae/flaviviridae/hepacivirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": f"9606:documented_curated:ICTV Orthohepacivirus hominis ({CHECKED_DATE})",
        "cancer_evidence": "IARC Group 1 (carcinogenic to humans; hepatocellular carcinoma, non-Hodgkin lymphoma)",
        "aliases": "HCV-1",
        "refseq_accession": "NC_004102.1",
        "annotation_notes": (
            "RefSeq NC_004102.1 (identical RNA/cDNA) annotates 10 polyprotein mat_peptides "
            "plus +1 frameshift F/ARFP protein NP_803170.1"
        ),
    },
    "HCV-2": {
        "group": "HCV",
        "virus_type": "HCV-2",
        "ictv_species": "Orthohepacivirus hominis",
        "taxonomy_source": "https://ictv.global/report/chapter/flaviviridae/flaviviridae/hepacivirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": f"9606:documented_curated:ICTV Orthohepacivirus hominis ({CHECKED_DATE})",
        "cancer_evidence": "IARC Group 1 (carcinogenic to humans; hepatocellular carcinoma, non-Hodgkin lymphoma)",
        "aliases": "HCV-2",
        "refseq_accession": "NC_009823.1",
        "annotation_notes": "RefSeq NC_009823.1 (identical RNA/cDNA) annotates 10 polyprotein mat_peptides",
    },
    "HIV-1": {
        "group": "HIV",
        "virus_type": "HIV-1",
        "ictv_species": "Lentivirus humimdef1",
        "taxonomy_source": "https://ictv.global/report/chapter/retroviridae/retroviridae/lentivirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": f"9606:documented_curated:ICTV Lentivirus humimdef1 ({CHECKED_DATE})",
        "cancer_evidence": (
            "IARC Group 1 (carcinogenic to humans via immunosuppression; distinct from "
            "direct tumour-cell viral drivers such as HTLV-1)"
        ),
        "aliases": "HIV-1",
        "refseq_accession": "NC_001802.1",
        "annotation_notes": (
            "RefSeq NC_001802.1 (identical sequence) annotates -1 slippage gag-pol, antisense asp, "
            "nef amber /transl_except=(pos:8712..8714,aa:Trp), and 15 mature/signal peptides"
        ),
    },
    "HIV-2": {
        "group": "HIV",
        "virus_type": "HIV-2",
        "ictv_species": "Lentivirus humimdef2",
        "taxonomy_source": "https://ictv.global/report/chapter/retroviridae/retroviridae/lentivirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": f"9606:documented_curated:ICTV Lentivirus humimdef2 ({CHECKED_DATE})",
        "cancer_evidence": "IARC Group 2B (possibly carcinogenic to humans via immunosuppression)",
        "aliases": "HIV-2",
        "refseq_accession": "NC_001722.1",
        "annotation_notes": "RefSeq NC_001722.1 shares identical sequence with GenBank M30502.1",
    },
    "HHV-8, KSHV": {
        "group": "KSHV",
        "virus_type": "KSHV",
        "ictv_species": "Rhadinovirus humangamma8",
        "taxonomy_source": "https://ictv.global/report/chapter/orthoherpesviridae/orthoherpesviridae/rhadinovirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": (
            f"9606:documented_curated:ICTV Rhadinovirus humangamma8 and GenBank AF148805.2 "
            f"/host=Homo sapiens ({CHECKED_DATE})"
        ),
        "cancer_evidence": "IARC Group 1 (carcinogenic to humans; Kaposi sarcoma, primary effusion lymphoma)",
        "aliases": "KSHV,HHV-8",
        "refseq_accession": "NC_009333.1",
        "annotation_notes": "Includes both latent (e.g. ORF73/LANA) and spliced lytic (e.g. ORF50/RTA) CDS paths",
    },
    "HTLV-1": {
        "group": "HTLV",
        "virus_type": "HTLV-1",
        "ictv_species": "Deltaretrovirus priTlym1",
        "taxonomy_source": "https://ictv.global/report/chapter/retroviridae/retroviridae/deltaretrovirus",
        "host_taxon_ids": "9606,9598",
        "host_evidence_kind": "documented_curated",
        "host_source": (
            f"9606:documented_curated:ICTV Deltaretrovirus priTlym1 human host ({CHECKED_DATE}); "
            f"9598:documented_curated:ICTV Deltaretrovirus priTlym1 primate host ({CHECKED_DATE})"
        ),
        "cancer_evidence": (
            "IARC Group 1 (carcinogenic to humans; adult T-cell leukaemia/lymphoma; direct causal agent, "
            "not generalized to HTLV-2 or HIV)"
        ),
        "aliases": "HTLV-1",
        "refseq_accession": "NC_001436.1",
        "annotation_notes": (
            "Includes -1 ribosomal slippage gag-pro (base 1718) and double -1 slippage gag-pro-pol "
            "(bases 1718 and 2245) plus 5 INSDC mat_peptides"
        ),
    },
    "MCV": {
        "group": "Polyomavirus",
        "virus_type": "MCPyV",
        "ictv_species": "Alphapolyomavirus quintihominis",
        "taxonomy_source": "https://ictv.global/report/chapter/polyomaviridae/polyomaviridae/alphapolyomavirus",
        "host_taxon_ids": "9606",
        "host_evidence_kind": "documented_curated",
        "host_source": (
            f"9606:documented_curated:ICTV Alphapolyomavirus quintihominis and GenBank HM011556.1 "
            f"/host=Homo sapiens ({CHECKED_DATE})"
        ),
        "cancer_evidence": "IARC Group 1 (Volume 139, June 2025; carcinogenic to humans; Merkel cell carcinoma)",
        "aliases": "MCPyV,MCV",
        "refseq_accession": "NC_010277.2",
        "annotation_notes": "Circular 5,387 bp genome; spliced Large T antigen CDS; distinct from SV40",
    },
    "SV40": {
        "group": "Polyomavirus",
        "virus_type": "SV40",
        "ictv_species": "Betapolyomavirus macacae",
        "taxonomy_source": "https://ictv.global/report/chapter/polyomaviridae/polyomaviridae/betapolyomavirus",
        "host_taxon_ids": "9544",
        "host_evidence_kind": "documented_curated",
        "host_source": (
            f"9544:documented_curated:ICTV Betapolyomavirus macacae natural host Macaca mulatta ({CHECKED_DATE})"
        ),
        "cancer_evidence": (
            "IARC Group 3 (unclassifiable as to carcinogenicity to humans; natural host Macaca mulatta; "
            "historical GDC reference only, does not inherit MCPyV Group 1 classification)"
        ),
        "aliases": "SV40",
        "refseq_accession": "NC_001669.1",
        "annotation_notes": "Circular 5,243 bp genome; non-human natural host (Macaca mulatta, taxon 9544)",
    },
}

_GROUP_2A_HPVS = frozenset({"HPV68"})


def _hpv_cancer_evidence(abbrev: str, group1: set[str], group_1_2a_2b: set[str]) -> str:
    if abbrev in group1:
        return "IARC Group 1 (carcinogenic to humans)"
    if abbrev in _GROUP_2A_HPVS:
        return "IARC Group 2A (probably carcinogenic to humans)"
    if abbrev in group_1_2a_2b:
        return "IARC Group 2B (possibly carcinogenic to humans)"
    return "Unclassified / IARC Group 3 (GDC inclusion is not a carcinogenicity claim)"


def build(records_archive: Path) -> bytes:
    """Build deterministic 200-row GDC viral taxonomy/host TSV from pinned records."""
    archive_bytes = records_archive.read_bytes()
    if hashlib.sha256(archive_bytes).hexdigest() != RECORDS_ARCHIVE_SHA256:
        raise ValueError("gdc-viruses-records.tar.gz checksum mismatch")

    cov = viral_panel_coverage(installed=False)
    pave_summary = GDC_VIRUSES.source_summary("pave")
    subsets_data = json.loads(
        (Path(__file__).resolve().parent.parent / "orfdata/data/viral/subsets.json").read_text(encoding="utf-8")
    )
    group1 = set(subsets_data["subsets"]["cancer-causing"]["abbreviations"])
    group_any = set(subsets_data["subsets"]["cancer-associated"]["abbreviations"])

    tf = tarfile.open(records_archive, "r:gz")
    members = {m.name.split("/")[-1]: m for m in tf.getmembers() if m.isfile()}

    rows = []
    for row in cov.itertuples(index=False):
        abbrev = str(row.abbreviation)
        matched = [k for k in members if k.startswith(f"genbank__{row.genbank}")]
        if len(matched) != 1:
            raise ValueError(f"Expected one GenBank record for {abbrev} ({row.genbank}), found {matched}")
        raw_gb = tf.extractfile(members[matched[0]])
        if raw_gb is None:
            raise ValueError(f"Could not read {matched[0]} from archive")
        rec = parse_genbank(gzip.decompress(raw_gb.read()).decode("utf-8"))
        rec_genus = lineage_genus(rec.lineage)
        rec_host = source_host(rec)

        if abbrev in _NON_HPV_CURATION:
            cur = _NON_HPV_CURATION[abbrev]
            rows.append(dict(
                index=int(row.index),
                abbreviation=abbrev,
                group=cur["group"],
                genus=rec_genus,
                virus_type=cur["virus_type"],
                ictv_species=cur["ictv_species"],
                taxonomy_status="classified",
                taxonomy_source=cur["taxonomy_source"],
                host_taxon_ids=cur["host_taxon_ids"],
                host_evidence_kind=cur["host_evidence_kind"],
                host_source=cur["host_source"],
                cancer_evidence=cur["cancer_evidence"],
                aliases=cur["aliases"],
                refseq_accession=cur["refseq_accession"],
                annotation_notes=cur["annotation_notes"],
            ))
            continue

        # Papillomavirus row
        last_lineage = rec.lineage[-1] if rec.lineage else ""
        has_species = last_lineage.startswith(("Alpha", "Beta", "Gamma", "Mu", "Nu")) and " " in last_lineage
        ictv_species = last_lineage if has_species else ""
        pave_notes = str(row.pave_notes or "")
        pending = "Pending classification" in pave_notes or not has_species
        taxonomy_status = "pending_classification" if pending else "classified"
        taxonomy_source = (
            f"{_ICTV_PAPILLOMA} (via {rec.accession_version})"
            if has_species
            else f"PaVE {row.pave_id} ({pave_notes or 'unclassified'})"
        )
        pave_state = str(pave_summary.at[abbrev, "state"]) if abbrev in pave_summary.index else "unavailable"

        if pave_state == "published":
            host_taxon_ids = "9606"
            host_evidence_kind = "documented_curated"
            parts = [f"PaVE {row.pave_id} /host=Homo sapiens ({CHECKED_DATE})"]
            if rec_host:
                parts.append(f"GenBank {rec.accession_version} /host={rec_host}")
            host_source = f"9606:documented_curated:{'; '.join(parts)}"
        elif rec_host and rec_host.split(";")[0].strip().lower() == "homo sapiens":
            host_taxon_ids = "9606"
            host_evidence_kind = "isolation_host"
            host_source = f"9606:isolation_host:GenBank {rec.accession_version} /host={rec_host}"
        else:
            # Neither PaVE published nor GenBank /host recorded: keep unknown rather than guessing.
            host_taxon_ids = ""
            host_evidence_kind = "unknown"
            host_source = (
                f"No GenBank /host qualifier on {rec.accession_version} and PaVE {row.pave_id} is {pave_state}"
            )

        notes = []
        if pave_notes:
            notes.append(f"PaVE: {pave_notes}")
        if abbrev in ("HPV63", "HPV65"):
            notes.append("GenBank record contains 1 CDS with non-canonical start conflicting with conceptual translation")
        if abbrev in ("HPV171", "HPV175"):
            notes.append("GenBank record contains 1 CDS with an ambiguous nucleotide base (kept out of ORFs)")
        if abbrev in ("HPV2", "HPV8", "HPV51"):
            notes.append("GenBank submission annotates 0 CDSs; gap-filled from identical PaVE molecule when installed")

        rows.append(dict(
            index=int(row.index),
            abbreviation=abbrev,
            group="HPV",
            genus=rec_genus,
            virus_type=abbrev,
            ictv_species=ictv_species,
            taxonomy_status=taxonomy_status,
            taxonomy_source=taxonomy_source,
            host_taxon_ids=host_taxon_ids,
            host_evidence_kind=host_evidence_kind,
            host_source=host_source,
            cancer_evidence=_hpv_cancer_evidence(abbrev, group1, group_any),
            aliases="",
            refseq_accession=str(row.refseq or ""),
            annotation_notes="; ".join(notes),
        ))

    if len(rows) != 200:
        raise ValueError(f"Expected 200 taxonomy rows, got {len(rows)}")
    return write_table(
        pd.DataFrame(rows),
        schema=TAXONOMY_SCHEMA,
        columns=TAXONOMY_COLUMNS,
        metadata={
            "panel": GDC_VIRUSES.panel,
            "source_archive_sha256": RECORDS_ARCHIVE_SHA256,
            "checked_date": CHECKED_DATE,
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records_archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(build(args.records_archive))
    print(hashlib.sha256(args.output.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
