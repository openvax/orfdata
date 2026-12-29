"""Real-source tests for curated viral host/ICTV taxonomy (#104), non-GDC HDV (#96),
hepatitis/retrovirus/polyomavirus/herpesvirus/HPV family references (#93-#98, #91).

Uses real NCBI RefSeq and GenBank fixtures under ``tests/data/viral/`` and
``tests/data/viral_records/``.
"""

import gzip
import hashlib
import json
from importlib.resources import files
from pathlib import Path

import pandas as pd
import pytest
from conftest import VIRAL_CONTEXT, serve_records
from test_proteome import write_genome

from orfdata import Proteome, ReferenceContext
from orfdata import viral_panel as viral_panel_module
from orfdata.genbank import parse as parse_genbank
from orfdata.record_sources import GENBANK_SOURCE, reference_source
from orfdata.rna import products_from_genbank
from orfdata.source_cds import source_cds_orf
from orfdata.viral import (
    HostAssociation,
    download_viral_references,
    viral_orfs,
    viral_panel_coverage,
    viral_reference,
    viral_reference_sequence,
    viral_references,
    viral_taxonomy,
)
from orfdata.viral_annotation import exon_blocks, partial_ends
from tools.build_hdv_cds import build as build_hdv

VIRAL_DIR = Path(__file__).parent / "data" / "viral"
RECORDS_DIR = Path(__file__).parent / "data" / "viral_records"

FAMILY_PANEL = (
    ("CMV ( HHV-5)", "AY446894.2"),
    ("EBV (HHV-4)", "AJ507799.2"),
    ("HBV", "X04615.1"),
    ("HCV-1", "AF009606.1"),
    ("HIV-2", "M30502.1"),
    ("HHV-8, KSHV", "AF148805.2"),
    ("HTLV-1", "AF033817.1"),
    ("MCV", "HM011556.1"),
    ("SV40", "J02400.1"),
    ("HPV-mRTRX7", "U85660.1"),
    ("HPV-mSD2", "KC113191.1"),
)


def _read_gb(accession: str) -> str:
    return gzip.open(RECORDS_DIR / f"{accession}.gb.gz", "rt").read()


@pytest.fixture(scope="module")
def family_collection(tmp_path_factory):
    """Build an offline installed collection spanning every cancer-relevant GDC family."""
    patch = pytest.MonkeyPatch()
    inventory = pd.DataFrame([
        {
            "index": index,
            "name": abbrev,
            "abbreviation": abbrev,
            "refseq": "",
            "genbank": accession,
            "pave_id": "",
            "pave_notes": "",
            "bundled_reference_id": "",
            "coding_models": pd.NA,
            "status": "not_bundled",
            "available": False,
            "contexts": (VIRAL_CONTEXT,),
        }
        for index, (abbrev, accession) in enumerate(FAMILY_PANEL, 1)
    ])
    inventory["coding_models"] = inventory["coding_models"].astype("Int64")
    patch.setattr(viral_panel_module, "viral_panel_coverage", lambda **options: inventory)
    serve_records(patch, {accession: _read_gb(accession) for _, accession in FAMILY_PANEL})
    ledger = reference_source(GENBANK_SOURCE).build_ledger(inventory, timeout=1)
    patch.setattr(viral_panel_module, "_primary_ledger", lambda collection, rows: ledger.loc[rows["abbreviation"]])
    root = tmp_path_factory.mktemp("viral-families")
    download_viral_references(species="human", cache_root=str(root))
    patch.undo()
    return str(root)


# ---------------------------------------------------------------------------
# #104 — Curated host associations & ICTV taxonomy across all 200 GDC entries + HDV
# ---------------------------------------------------------------------------


def test_viral_taxonomy_curates_all_200_gdc_entries_and_non_gdc_hdv():
    full = viral_taxonomy()
    gdc_only = viral_taxonomy(include_non_gdc=False)
    assert len(gdc_only) == 200
    assert len(full) == 201
    assert set(full["panel"]) == {"GRCh38.d1.vd1", "non-GDC"}
    assert set(gdc_only["abbreviation"]) == set(viral_panel_coverage(installed=False)["abbreviation"])

    # Multi-host selection: chimpanzee (9598) returns HBV, HTLV-1, and non-GDC HDV.
    chimp = viral_taxonomy(host="chimpanzee")
    assert set(chimp["virus_type"]) == {"HBV", "HTLV-1", "HDV"}
    assert viral_taxonomy(host=9598).equals(chimp)

    # Non-human natural host: rhesus macaque (9544) returns SV40 only; SV40 is NOT human-host.
    macaque = viral_taxonomy(host="macaque")
    assert list(macaque["virus_type"]) == ["SV40"]
    assert macaque.iloc[0]["ictv_species"] == "Betapolyomavirus macacae"
    human = viral_taxonomy(host="human")
    assert "SV40" not in set(human["virus_type"])

    # Unqualified host: HPV-mRTRX7 (no GenBank /host and PaVE unavailable) stays unknown, never guessed human.
    rtrx7 = viral_taxonomy(virus_type="HPV-mRTRX7").squeeze()
    assert rtrx7["host_taxon_ids"] == "" and rtrx7["host_evidence_kind"] == "unknown"
    assert "HPV-mRTRX7" not in set(human["virus_type"])

    # Pending classification: 13 pending HPV-m* isolates remain explicitly pending_classification with empty ICTV species.
    pending = gdc_only[gdc_only["taxonomy_status"] == "pending_classification"]
    assert len(pending) == 14  # 13 unclassified + HPV-mRTRX7 pending at PaVE
    assert int((gdc_only["ictv_species"] == "").sum()) == 13
    msd2 = viral_taxonomy(virus_type="HPV-mSD2").squeeze()
    assert msd2["ictv_species"] == "" and msd2["host_evidence_kind"] == "isolation_host"

    # Distinct cancer evidence labels: MCPyV Group 1 vs SV40 Group 3; CMV Group 2B; HTLV-1 direct vs HIV immunosuppression.
    by_type = full.set_index("virus_type")
    assert "Group 1" in by_type.loc["MCPyV", "cancer_evidence"]
    assert "Group 3" in by_type.loc["SV40", "cancer_evidence"]
    assert "Group 2B" in by_type.loc["CMV", "cancer_evidence"]
    assert "immunosuppression" in by_type.loc["HIV-1", "cancer_evidence"]
    assert "direct causal agent" in by_type.loc["HTLV-1", "cancer_evidence"]
    assert "chrEBV" in by_type.loc["EBV", "aliases"]

    with pytest.raises(ValueError, match="host"):
        viral_taxonomy(host="unicorn")


# ---------------------------------------------------------------------------
# #96 — Offline non-GDC HDV (NC_001653.2) and HBV/HCV polyprotein products
# ---------------------------------------------------------------------------


def test_hdv_bundled_reference_rebuilds_and_models_adar1_rna_editing():
    raw = gzip.decompress((VIRAL_DIR / "NC_001653.2.gb.gz").read_bytes())
    packaged = json.loads(gzip.decompress(files("orfdata").joinpath("data/viral/hdv-refseq-CDS.json.gz").read_bytes()))
    assert build_hdv(raw) == packaged

    # Separately selected non-GDC reference: absent from the 200-row historical GDC snapshot.
    assert viral_panel_coverage(installed=False, search="NC_001653").empty
    assert len(viral_panel_coverage(installed=False)) == 200

    (hdv,) = viral_references(virus_type="HDV", installed=False)
    assert hdv.id == "NC_001653.2" and hdv.taxon_id == 12475
    assert hdv.ictv_species == "Deltavirus italiense" and hdv.genus == "Deltavirus"
    assert hdv.host_taxon_ids == (9606, 9598)
    assert len(hdv.host_associations) == 2
    assert all(isinstance(a, HostAssociation) for a in hdv.host_associations)
    assert hdv.host_associations[0].evidence_kind == "documented_curated"
    assert hdv.host_associations[1].evidence_kind == "experimental"
    assert "Group 1" in hdv.cancer_evidence
    assert viral_references(host="chimpanzee", installed=False) == (hdv,)

    dna = viral_reference_sequence("NC_001653.2")
    assert len(dna) == 1682 and dna == hdv.dna
    orfs = {o.orf_id: o for o in viral_orfs(dna)}
    assert set(orfs) == {"NP_077804.1", "NP_597693.2"}
    s_hdag, l_hdag = orfs["NP_077804.1"], orfs["NP_597693.2"]
    assert s_hdag.transcript.strand == "-" and len(s_hdag.protein_sequence) == 195
    assert s_hdag.recoding_events == ()
    assert l_hdag.transcript.strand == "-" and len(l_hdag.protein_sequence) == 214
    assert l_hdag.protein_sequence[:195] == s_hdag.protein_sequence
    assert l_hdag.protein_sequence[195] == "W"  # ADAR1 amber/W site
    # Genomic DNA stays unedited TAG while edited RNA has TGG with explicit RNAEdit provenance.
    assert l_hdag.transcript.reference_sequence[585:588] == "TAG"
    assert l_hdag.transcript.sequence[585:588] == "TGG"
    (edit_event,) = l_hdag.recoding_events
    assert (edit_event.kind, edit_event.coding_offset, edit_event.codon, edit_event.residue) == (
        "rna_editing", 586, "TGG", "W",
    )
    assert edit_event.genomic_positions == (1014,)
    # Mutating a single base rejects exact-sequence matching.
    mutated = ("C" if dna[0] != "C" else "A") + dna[1:]
    with pytest.raises(ValueError, match="No unique released"):
        viral_orfs(mutated)


def test_hcv1_polyprotein_carries_ten_mature_peptides_and_frameshift_f_protein(family_collection):
    # Installed GDC HCV-1 (AF009606.1) automatically carries all 10 curated INSDC mat_peptides.
    hcv1 = viral_reference("AF009606.1", cache_root=family_collection)
    assert hcv1.group == "HCV" and hcv1.ictv_species == "Orthohepacivirus hominis"
    (poly,) = hcv1.orfs
    assert len(poly.protein_sequence) == 3011
    assert len(poly.products) == 10
    assert [p.name for p in poly.products[:3]] == ["core protein", "envelope protein E1", "envelope protein E2"]
    assert poly.products[-1].name == "RNA-dependent RNA polymerase NS5B"
    # Map a genomic base at the core/E1 cleavage boundary (precursor residue index 191).
    e1_start_pos = poly.coding_positions[3 * 191]
    mapped = {m["product_name"]: m for m in poly.map_products(e1_start_pos, genome_build="AF009606.1")}
    assert mapped["envelope protein E1"]["region"] == "N_terminal_cleavage"
    assert mapped["core protein"]["region"] == "cleavage_flank_downstream"

    # RefSeq NC_004102.1 shares exact DNA with AF009606.1 and also annotates +1 frameshift F/ARFP protein.
    rs_rec = parse_genbank(_read_gb("NC_004102.1"))
    assert hashlib.sha256(rs_rec.sequence.encode("ascii")).hexdigest() == hcv1.sequence_sha256
    f_feat = next(f for f in rs_rec.features if f.kind == "CDS" and dict(f.qualifiers).get("protein_id") == "NP_803170.1")
    f_quals = dict(f_feat.qualifiers)
    f_blocks = tuple((a, b) for a, b, _ in exon_blocks(f_feat.location))
    ctx = ReferenceContext(41856, "hepatitis_c_virus_1", "NC_004102.1", "NCBI RefSeq", "NC_004102.1")
    f_orf = source_cds_orf(
        rs_rec.sequence, f_blocks, "+", context=ctx, label="NC_004102.1",
        accession="NC_004102.1", protein_id="NP_803170.1", gene="POLY",
        source="NCBI RefSeq NC_004102.1", protein=f_quals["translation"],
        translation_table=1, start_complete=True,
    )
    assert f_orf.protein_sequence == f_quals["translation"]


# ---------------------------------------------------------------------------
# #97 — HTLV-1 + HIV-1 / HIV-2 (slippage, antisense asp, nef readthrough, products)
# ---------------------------------------------------------------------------


def test_htlv1_and_hiv_preserve_slippage_antisense_products_and_cancer_distinction(family_collection):
    htlv1 = viral_reference("AF033817.1", cache_root=family_collection)
    assert htlv1.host_taxon_ids == (9606, 9598)
    assert "direct causal agent" in htlv1.cancer_evidence
    htlv_orfs = {o.orf_id: o for o in htlv1.orfs}
    assert len(htlv_orfs) == 6
    assert len(htlv_orfs["AAC82581.1"].products) == 1  # p15NC-p14PR-p95RT/IN on double-slippage gag-pro-pol
    assert len(htlv_orfs["AAC82579.1"].products) == 2  # p19 MA, p24 CA
    assert len(htlv_orfs["AAC82582.1"].products) == 2  # gp46 SU, p21 TM

    # HIV-2 (M30502.1) installed reference.
    hiv2 = viral_reference("M30502.1", cache_root=family_collection)
    assert hiv2.ictv_species == "Lentivirus humimdef2" and "Group 2B" in hiv2.cancer_evidence
    assert hiv2.coding_models == 9

    # HIV-1 RefSeq NC_001802.1: -1 slippage gag-pol, antisense asp, nef amber readthrough, 15 processed peptides.
    hiv1_rec = parse_genbank(_read_gb("NC_001802.1"))
    ctx = ReferenceContext(11676, "hiv_1", "NC_001802.1", "NCBI RefSeq", "NC_001802.1")
    by_gene = {}
    total_products = 0
    for feat in hiv1_rec.features:
        if feat.kind != "CDS":
            continue
        quals = dict(feat.qualifiers)
        blks = exon_blocks(feat.location)
        strand = blks[0][2]
        blocks = tuple((a, b) for a, b, _ in blks)
        start_partial, _ = partial_ends(feat.location)
        recoded = {123: "W"} if quals.get("protein_id") == "NP_057857.2" else None  # HXB2 nef /transl_except
        prods = products_from_genbank(hiv1_rec, feat)
        total_products += len(prods)
        orf = source_cds_orf(
            hiv1_rec.sequence, blocks, strand, context=ctx, label="NC_001802.1",
            accession="NC_001802.1", protein_id=quals["protein_id"], gene=quals.get("gene", ""),
            source="NCBI RefSeq NC_001802.1", protein=quals["translation"],
            translation_table=1, start_complete=not start_partial,
            recoded=recoded, products=prods,
        )
        by_gene[quals.get("gene", quals["protein_id"])] = orf
    assert len(by_gene) == 10 and total_products == 15
    assert by_gene["asp"].transcript.strand == "-"
    assert by_gene["gag-pol"].recoding_events[0].shift == -1
    assert len(by_gene["gag-pol"].products) == 6
    assert by_gene["nef"].recoding_events[0].kind == "stop_readthrough"
    assert by_gene["nef"].recoding_events[0].residue == "W"


# ---------------------------------------------------------------------------
# #98, #95, #94, #93 — MCPyV vs SV40, CMV, EBV/KSHV, HPV unknown/pending + Proteome
# ---------------------------------------------------------------------------


def test_polyomavirus_herpesvirus_and_hpv_families_with_proteome_host_guard(family_collection, tmp_path):
    # #98: MCPyV (Group 1, human 9606) vs SV40 (Group 3, macaque 9544) under Polyomavirus.
    polys = viral_references(group="Polyomavirus", cache_root=family_collection)
    assert {r.virus_type for r in polys} == {"MCPyV", "SV40"}
    mcpyv = viral_reference("HM011556.1", cache_root=family_collection)
    sv40 = viral_reference("J02400.1", cache_root=family_collection)
    assert mcpyv.host_taxon_ids == (9606,) and "Group 1" in mcpyv.cancer_evidence
    assert sv40.host_taxon_ids == (9544,) and "Group 3" in sv40.cancer_evidence
    assert viral_references(host="macaque", cache_root=family_collection) == (sv40,)
    assert any(len(o.coding_blocks) > 1 for o in mcpyv.orfs)  # Spliced Large T antigen

    # #95: CMV Group 2B + UL30A declared ACG start + spliced UL36.
    cmv = viral_reference("AY446894.2", cache_root=family_collection)
    assert "Group 2B" in cmv.cancer_evidence and cmv.ictv_species == "Cytomegalovirus humanbeta5"
    cmv_orfs = {o.transcript.gene_name: o for o in cmv.orfs}
    assert cmv_orfs["UL30A"].start_codon == "ACG"
    assert len(cmv_orfs["UL36"].coding_blocks) == 2

    # #94: EBV chrEBV alias & exact-sequence binding + KSHV latent (ORF73) and spliced lytic (ORF50).
    (ebv,) = viral_references(virus_type="chrEBV", cache_root=family_collection)
    assert ebv.id == "AJ507799.2" and "chrEBV" in ebv.aliases
    ebv_orfs = viral_orfs(ebv.dna, contig="chrEBV", cache_root=family_collection)
    assert ebv_orfs and all(o.transcript.contig == "chrEBV" for o in ebv_orfs)
    kshv = viral_reference("AF148805.2", cache_root=family_collection)
    kshv_orfs = {o.transcript.gene_name: o for o in kshv.orfs}
    assert len(kshv_orfs["ORF50"].coding_blocks) == 2  # spliced lytic RTA
    assert len(kshv_orfs["ORF73"].coding_blocks) == 1  # latent LANA

    # #93 & #104: Unknown-host HPV-mRTRX7 and isolation-host pending HPV-mSD2.
    rtrx7 = viral_reference("U85660.1", cache_root=family_collection)
    msd2 = viral_reference("KC113191.1", cache_root=family_collection)
    assert rtrx7.host_taxon_ids == () and rtrx7.host_associations == ()
    assert msd2.ictv_species == "" and msd2.taxonomy_status == "pending_classification"
    assert msd2.host_taxon_ids == (9606,) and msd2.host_associations[0].evidence_kind == "isolation_host"

    # Curated installed human references work in Proteome.build; non-human SV40 and unknown-host HPV-mRTRX7 fail closed.
    human = write_genome(tmp_path / "human", "GRCh38", "homo_sapiens")
    try:
        combined = Proteome.build(human, viral=[mcpyv, "HDV"])
        assert combined.summary()["kinds"]["viral"] == mcpyv.coding_models + 2
        with pytest.raises(ValueError, match="no recorded host matching homo_sapiens"):
            Proteome.build(human, viral=sv40)
        with pytest.raises(ValueError, match="installed collection"):
            Proteome.build(human, viral=rtrx7)
    finally:
        human.close()
