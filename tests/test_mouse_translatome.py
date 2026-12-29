"""Tests for Wang et al. 2021 mouse developmental translatome and PXD025201 proteomics importer."""

import json
import zipfile
from pathlib import Path

import pytest

from orfdata import ScopedTarget
from orfdata.datasets import DatasetRegistry, build_dataset
from orfdata.measurements import DatasetManifest
from orfdata.sources.mouse_translatome import (
    import_mouse_translatome,
    mouse_translatome_coverage,
    parse_gse94982_column,
    parse_nonnegative_float,
)

ROOT = Path(__file__).parent / "data/mouse_translatome"


@pytest.fixture
def mouse_fixture():
    manifest = DatasetManifest.from_dict(json.loads((ROOT / "manifest.json").read_text()))
    inputs = {asset.asset_id: ROOT / asset.asset_id for asset in manifest.sources}
    return manifest, inputs


def build_fixture(mouse_fixture, tmp_path):
    manifest, inputs = mouse_fixture
    return build_dataset(
        manifest,
        lambda paths, out: import_mouse_translatome(paths, out, manifest),
        source_paths=inputs,
        cache_root=tmp_path,
    )


def test_mouse_translatome_registry_discovery_and_coverage_offline(monkeypatch):
    import requests

    monkeypatch.setattr(
        requests.sessions.Session,
        "request",
        lambda *a, **k: pytest.fail("Offline discovery contacted network"),
    )
    registry = DatasetRegistry()
    manifest = registry.info("wang-mouse-developmental-translatome", "2026-12-17.1")
    assert manifest in registry.list(species="mouse", assay="ribo_seq")
    assert manifest in registry.list(taxon_id=10090, assay="rna_seq")
    assert manifest in registry.list(taxon_id=10090, assay="digest_ms")
    assert manifest not in registry.list(species="human")

    ref, = manifest.references
    assert ref.genome_build == "GRCm38"
    assert ref.annotation_name == "gencode" and ref.annotation_version == "M18"
    assert ref.strain == "C57BL/6"

    cov = manifest.coverage
    assert cov["genes"] == 22055
    assert cov["rna_ribo_samples"] == 24
    assert cov["mouse_ncorfs"] == 9555
    assert cov["uorfs"] == 6702 and cov["dorfs"] == 830 and cov["lncrna_smorfs"] == 2023
    assert cov["ncorfs_with_ms_evidence"] == 827
    assert cov["protein_groups"] == 6453
    assert cov["proteomics_tissues"] == ("Brain", "Liver")
    assert cov["proteomics_missing_tissues"] == ("Heart", "Kidney", "Lung", "Retina")
    assert cov["total_measurements"] == 1161888
    assert all(s.redistributable for s in manifest.sources)

    audit = mouse_translatome_coverage()
    assert audit["mouse_ncorfs_table_s7"]["total_orfs"] == 9555
    assert audit["proteomics_pxd025201"]["custom_ncorfs_in_protein_groups"] == 0
    assert audit["proteomics_pxd025201"]["pairing_basis_to_riboseq"] == "biological_replicate"


def test_mouse_stages_pairing_ncorfs_and_proteomics_gap(mouse_fixture, tmp_path):
    dataset = build_fixture(mouse_fixture, tmp_path)
    ref, = dataset.manifest.references

    # Developmental stages E15.5 and P42 remain strictly separate samples
    samples = {s.sample_id: s for s in dataset.samples()}
    assert samples["gse:E15.5:Brain:rep1"].condition == "E15.5"
    assert samples["gse:P42:Brain:rep1"].condition == "P42"
    assert samples["gse:E15.5:Brain:rep1"].attributes["strain"] == "C57BL/6"

    # Technical LC-MS/MS replicates share biological sample_id (no replicate inflation)
    ms_assays = [a for a in dataset.assays() if a.kind == "digest_ms"]
    assert len(ms_assays) == 8
    e15_brain_rep1_ms = [a for a in ms_assays if a.sample_id == "pxd:E15.5:Brain:rep1"]
    assert sorted(a.technical_replicate for a in e15_brain_rep1_ms) == ["1", "2"]

    # Pairing audit: Brain has biological_replicate MS links; Heart has explicit missing mate
    pairs = {p.pair_id: p for p in dataset.pairings()}
    assert pairs["rna_ribo:E15.5:Brain:rep1"].basis == "same_specimen"
    assert pairs["ribo_ms:E15.5:Brain:rep1:EB1-1"].basis == "biological_replicate"
    assert pairs["ribo_ms_unmatched:E15.5:Heart:rep1"].right_assay_id is None
    assert pairs["ribo_ms_unmatched:P42:Heart:rep2"].right_assay_id is None

    # Same-specimen RNA/RPF query & translation efficiency works identically to human/yeast
    gnai3 = ScopedTarget(ref, "gene", "ENSMUSG00000000001.4", "gencode-m18")
    e15_match, = dataset.matched_measurements(
        allowed_bases=["same_specimen"],
        pair_ids=["rna_ribo:E15.5:Brain:rep1"],
        left_target=gnai3,
        right_target=gnai3,
    )
    p42_match, = dataset.matched_measurements(
        allowed_bases=["same_specimen"],
        pair_ids=["rna_ribo:P42:Brain:rep1"],
        left_target=gnai3,
        right_target=gnai3,
    )
    e15_te = e15_match.ratio(
        e15_match.right[0],
        e15_match.left[0],
        measurement_id="te:gnai3:e15",
        method="RPF_TPM / RNA_TPM",
        normalization={"scope": "gse94982_exon_tpm"},
    )
    p42_te = p42_match.ratio(
        p42_match.right[0],
        p42_match.left[0],
        measurement_id="te:gnai3:p42",
        method="RPF_TPM / RNA_TPM",
        normalization={"scope": "gse94982_exon_tpm"},
    )
    assert e15_te.quantity == "translation_efficiency"
    assert p42_te.quantity == "translation_efficiency"
    assert e15_te.value != pytest.approx(p42_te.value)

    # Actual mouse ncORFs preserved with coordinates, blocks, sequences, MS flag, and host-gene accounting
    mappings = {m.source_identifier: m for m in dataset.mappings()}
    assert len(mappings) == 3
    uorf = next(m for m in mappings.values() if m.evidence["orf_type"] == "uORF")
    dorf = next(m for m in mappings.values() if m.evidence["orf_type"] == "dORF")
    lnc = next(m for m in mappings.values() if m.evidence["orf_type"] == "lncRNA_smORF")
    assert uorf.evidence["host_gene_in_coding_tpm"] is True
    assert dorf.evidence["ms_evidence"] is True
    assert lnc.evidence["host_gene_in_coding_tpm"] is False
    assert uorf.evidence["blocks"] and uorf.evidence["aa_seq"].endswith("*")

    # PXD025201 protein groups keep unresolved attribution, zero=not_measured, and decoy/contaminant flags
    ref_maps = list(dataset.reference_mappings())
    assert len(ref_maps) == 4
    assert all(rm.status == "unresolved" for rm in ref_maps)
    assert any(rm.validation["is_reverse"] for rm in ref_maps)
    assert any(rm.validation["is_contaminant"] for rm in ref_maps)
    ms_obs = [m for m in dataset.measurements() if m.unit == "intensity"]
    assert len(ms_obs) == 32
    assert any(m.status == "not_measured" and m.value is None for m in ms_obs)
    assert any(m.status == "measured" and m.value > 0 for m in ms_obs)


def test_mouse_translatome_parsers_and_atomic_failure(mouse_fixture, tmp_path):
    assert parse_gse94982_column("E15_mrna_brain_1") == ("E15.5", "rna", "Brain", "1")
    assert parse_gse94982_column("P42_ribo_retina_2") == ("P42", "ribo", "Retina", "2")
    with pytest.raises(ValueError):
        parse_gse94982_column("bad_header")
    for bad in (True, -1, float("nan"), float("inf"), "NA"):
        with pytest.raises(ValueError):
            parse_nonnegative_float(bad)

    manifest, inputs = mouse_fixture
    bad_pg = tmp_path / "bad_maxquant.zip"
    with zipfile.ZipFile(bad_pg, "w") as zout:
        zout.writestr(
            "proteinGroups.txt",
            "Protein IDs\tQ-value\tScore\tReverse\tPotential contaminant\tOnly identified by site\tIntensity WRONG\nP1\t0\t10\t\t\t\t100\n",
        )
    out = tmp_path / "failed.sqlite"
    with pytest.raises(ValueError, match="disagree with SDRF"):
        import_mouse_translatome({**inputs, "maxquant_txt.zip": bad_pg}, out, manifest)
    assert not out.exists()
