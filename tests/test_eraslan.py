"""Eraslan et al. 2019 companion human tissue major-isoform, exon/intron, and PTR tests."""

import csv
import gzip
import io
import json
import zipfile
from dataclasses import replace
from pathlib import Path

import pytest

from orfdata import ScopedTarget
from orfdata.datasets import DatasetRegistry, build_dataset
from orfdata.measurements import DatasetManifest
from orfdata.sources.eraslan import (
    MAJOR_ISOFORM_RULE,
    eraslan_companion_coverage,
    import_eraslan,
    parse_log10_value,
    parse_natural_ibaq,
    parse_read_count,
)

ROOT = Path(__file__).parent / "data/eraslan"
WANG_GTF = Path(__file__).parent / "data/wang/annotation.gtf.gz"


@pytest.fixture
def eraslan_fixture():
    manifest = DatasetManifest.from_dict(json.loads((ROOT / "manifest.json").read_text()))
    inputs = {asset.asset_id: ROOT / asset.asset_id for asset in manifest.sources}
    return manifest, inputs


def build_fixture(eraslan_fixture, tmp_path):
    manifest, inputs = eraslan_fixture
    return build_dataset(
        manifest,
        lambda paths, output: import_eraslan(paths, output, manifest),
        source_paths=inputs,
        cache_root=tmp_path,
    )


def test_eraslan_registry_discovery_and_coverage_offline(monkeypatch):
    import requests

    monkeypatch.setattr(
        requests.sessions.Session,
        "request",
        lambda *a, **k: pytest.fail("Offline discovery contacted network"),
    )
    registry = DatasetRegistry()
    manifest = registry.info("eraslan-human-tissue-companion", "2026-12-17.1")
    wang = registry.info("wang-human-tissue-abundance", "2026-10-12.1")

    assert manifest in registry.list(species="human", assay="rna_seq")
    assert manifest in registry.list(taxon_id=9606, assay="digest_ms")
    assert manifest not in registry.list(species="mouse")
    assert manifest.coverage["samples"] == 29
    assert manifest.coverage["reanalysis_of"] == "wang-human-tissue-abundance"
    assert manifest.coverage["independent_study"] is False
    assert manifest.coverage["additional_biological_replicate"] is False
    assert manifest.coverage["total_measurements"] == 2856867
    assert manifest.coverage["series"]["ev1_protein_ibaq"]["rows"] == 15210
    assert manifest.coverage["series"]["ev1_protein_ibaq"]["unique_genes"] == 13664
    assert manifest.coverage["series"]["ev2_exonic_reads"]["rows"] == 13044
    assert manifest.coverage["series"]["ev2_exonic_reads"]["replicate_runs"] == 54
    assert manifest.coverage["series"]["ev3_mrna_log10"]["rows"] == 11575

    # Shared Wang sample sheet pinned by identical SHA-256
    eraslan_sources = {s.asset_id: s for s in manifest.sources}
    wang_sources = {s.asset_id: s for s in wang.sources}
    assert eraslan_sources["wang_samples.zip"].sha256 == wang_sources["protein.zip"].sha256
    assert all(s.redistributable for s in manifest.sources)

    metadata = registry.download_metadata("eraslan-human-tissue-companion")
    assert metadata["distribution"]["redistributable"] is True
    assert metadata["assets"] == {}

    audit = eraslan_companion_coverage()
    assert audit["dataset_id"] == "eraslan-human-tissue-companion"
    assert audit["reanalysis_of"] == "wang-human-tissue-abundance"
    assert audit["independent_study"] is False
    assert audit["total_measurements"] == 2856867
    assert audit["ev3_matched_log10_matrix"]["rows"] == 11575
    assert audit["ncorf_wide_atlas"] is False


def test_eraslan_ev1_ev2_ev3_semantics_and_non_duplication(eraslan_fixture, tmp_path):
    dataset = build_fixture(eraslan_fixture, tmp_path)
    samples = {s.tissue: s for s in dataset.samples()}
    assert set(samples) == {"Adrenal gland", "Colon", "Duodenum", "Heart"}
    assert "Bone marrow" not in samples
    assert {t: s.sample_id for t, s in samples.items()} == {
        "Adrenal gland": "V122",
        "Colon": "V269",
        "Duodenum": "V145",
        "Heart": "V191",
    }
    for sample in samples.values():
        assert sample.biological_unit_id == sample.sample_id
        assert sample.attributes["reanalysis_of"] == "wang-human-tissue-abundance"
        assert sample.attributes["independent_study"] is False
        assert sample.attributes["additional_biological_replicate"] is False

    assays = list(dataset.assays())
    # 4 EV1 + 8 EV2 exonic (2+1+2+3 reps) + 8 EV2 intronic + 4 EV3 mRNA + 4 EV3 protein = 28
    assert len(assays) == 28
    assert all(a.attributes["additional_biological_replicate"] is False for a in assays)
    assert all(a.attributes["reanalysis_of"] == "wang-human-tissue-abundance" for a in assays)
    heart_exonic = [
        a for a in assays if a.sample_id == "V191" and a.attributes.get("region") == "exonic"
    ]
    assert sorted(a.technical_replicate for a in heart_exonic) == ["1", "2", "3"]

    all_obs = {m.measurement_id: m for m in dataset.measurements()}
    assert len(all_obs) == 156

    ref, = dataset.manifest.references

    # EV1: unquantified zeros are not_measured with value=None; scientific notation preserved
    ev1_obs = [m for m in all_obs.values() if m.measurement_id.startswith("ev1_protein_ibaq:")]
    assert len(ev1_obs) == 28
    assert sum(1 for m in ev1_obs if m.status == "not_measured") == 4
    assert all(m.value is None for m in ev1_obs if m.status == "not_measured")
    tspan6_duo = next(
        m
        for m in ev1_obs
        if m.provenance["gene_id"] == "ENSG00000000003" and m.sample_id == "V145"
    )
    assert tspan6_duo.provenance["native_value"] == "1.93e+08"
    assert tspan6_duo.value == pytest.approx(1.93e8)
    assert tspan6_duo.scale == "linear"

    # EV2: exonic and intronic zeros are genuine measured zeros
    a1cf_tx = ScopedTarget(ref, "transcript", "ENST00000373993", "ensembl")
    a1cf_ev2_v122 = list(dataset.measurements(target=a1cf_tx, sample_id="V122"))
    assert len(a1cf_ev2_v122) == 4  # 2 replicates x (exonic, intronic)
    a1cf_exonic = [m for m in a1cf_ev2_v122 if m.provenance["region"] == "exonic"]
    assert len(a1cf_exonic) == 2
    assert all(m.status == "measured" and m.value == 0.0 and m.unit == "read_count" for m in a1cf_exonic)

    # EV3: TSPAN6 absent from EV3; A1CF Adrenal is jointly masked NA with padded raw text
    tspan6_gene = ScopedTarget(ref, "gene", "ENSG00000000003", "ensembl")
    assert list(dataset.measurements(target=tspan6_gene)) == []

    a1cf_gene = ScopedTarget(ref, "gene", "ENSG00000148584", "ensembl")
    a1cf_ev3_v122 = list(dataset.measurements(target=a1cf_gene, sample_id="V122"))
    assert len(a1cf_ev3_v122) == 3
    for obs in a1cf_ev3_v122:
        assert obs.status == "missing"
        assert obs.value is None
        assert obs.scale == "log" and obs.log_base == 10.0
        assert obs.provenance["native_value"].strip() == "NA"
    a1cf_ptr_v122 = next(m for m in a1cf_ev3_v122 if m.quantity == "protein_rna_ratio")
    assert a1cf_ptr_v122.origin == "derived"
    assert len(a1cf_ptr_v122.input_measurements) == 2

    # EV3 measured PTR derives from EV3 protein and mRNA and links associated EV1 row
    arf5_gene = ScopedTarget(ref, "gene", "ENSG00000004059", "ensembl")
    arf5_v122 = {m.quantity: m for m in dataset.measurements(target=arf5_gene, sample_id="V122")}
    assert arf5_v122["rna_abundance"].value == pytest.approx(2.637)
    assert arf5_v122["protein_abundance"].value == pytest.approx(8.050)
    assert arf5_v122["protein_rna_ratio"].value == pytest.approx(5.413)
    assert arf5_v122["protein_rna_ratio"].origin == "derived"
    assert arf5_v122["protein_rna_ratio"].input_measurements == (
        arf5_v122["protein_abundance"].measurement_id,
        arf5_v122["rna_abundance"].measurement_id,
    )
    ev1_link = all_obs[arf5_v122["protein_abundance"].provenance["associated_ev1_measurement"]]
    assert ev1_link.value == pytest.approx(112020000.0)


def test_eraslan_major_isoform_metadata_never_overclaims_unique_peptides(eraslan_fixture, tmp_path):
    dataset = build_fixture(eraslan_fixture, tmp_path)
    ref, = dataset.manifest.references

    # Multi-isoform GCLC: 2 EV1 protein groups stay unresolved ReferenceMappings
    gclc_major = ScopedTarget(ref, "protein", "ENSP00000229416", "ensembl")
    gclc_minor = ScopedTarget(ref, "protein", "ENSP00000423615", "ensembl")
    assert list(dataset.measurements(target=gclc_major)) == []
    assert list(dataset.mapped_measurements(gclc_major)) == []

    major_views = list(
        dataset.mapped_measurements(gclc_major, mapping_statuses=["unresolved"], sample_id="V269")
    )
    minor_views = list(
        dataset.mapped_measurements(gclc_minor, mapping_statuses=["unresolved"], sample_id="V269")
    )
    assert len(major_views) == 1 and major_views[0].measurement.value == pytest.approx(57790000.0)
    assert len(minor_views) == 1 and minor_views[0].measurement.status == "not_measured"
    assert minor_views[0].measurement.value is None

    # Major-isoform relations explicitly declare analysis metadata, not unique-peptide proof
    gclc_relations = [
        r
        for r in dataset.relations()
        if r.relation == "canonical_translation" and r.right == gclc_major
    ]
    assert len(gclc_relations) == 2  # gene->protein and transcript->protein
    for rel in gclc_relations:
        assert rel.evidence["major_isoform_rule"] == MAJOR_ISOFORM_RULE
        assert rel.evidence["not_proof_of_isoform_unique_peptides"] is True

    # Protein-group context relations cannot produce ratios via Match.ratio
    group_rel = next(
        r
        for r in dataset.relations()
        if r.relation == "gene_protein_group_context" and r.left.identifier == "ENSG00000004059"
    )
    assert group_rel.cardinality == "many_to_many"


def test_eraslan_matched_measurements_and_pyensembl_canonical_vs_ncorf_api(
    eraslan_fixture, tmp_path
):
    from pyensembl import Genome

    dataset = build_fixture(eraslan_fixture, tmp_path / "data")
    ref, = dataset.manifest.references

    gtf_path = tmp_path / "ensembl83.gtf"
    gtf_path.write_bytes(gzip.decompress(WANG_GTF.read_bytes()))
    genome = Genome(
        reference_name="GRCh38",
        annotation_name="ensembl",
        annotation_version=83,
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path / "genome"),
    )
    genome.species = "human"
    genome.index()

    arf5_gene_obj = genome.gene_by_id("ENSG00000004059")
    arf5_target = ScopedTarget.from_pyensembl(
        arf5_gene_obj, kind="gene", namespace="ensembl", context=ref
    )
    arf5_tx_obj = genome.transcript_by_id("ENST00000000233")
    arf5_tx_target = ScopedTarget.from_pyensembl(
        arf5_tx_obj, kind="transcript", namespace="ensembl", context=ref
    )

    # Canonical PyEnsembl gene and transcript queries work directly
    assert len(list(dataset.measurements(target=arf5_target, sample_id="V122"))) == 3
    assert len(list(dataset.measurements(target=arf5_tx_target, sample_id="V122"))) == 4

    # Matched RNA/protein comparison requires explicit adjacent_donor_tissue pairing
    assert list(dataset.matched_measurements(allowed_bases=["same_material"])) == []
    match, = dataset.matched_measurements(
        allowed_bases=["adjacent_donor_tissue"],
        pair_ids=["ev3_mrna:ev3_protein:V122"],
        left_target=arf5_target,
        right_target=arf5_target,
        left_filters={"unit": "FPKM", "scale": "log", "log_base": 10.0},
        right_filters={"unit": "iBAQ", "scale": "log", "log_base": 10.0},
    )
    assert match.left[0].value == pytest.approx(2.637)
    assert match.right[0].value == pytest.approx(8.050)
    assert match.pairing.evidence["reanalysis_of"] == "wang-human-tissue-abundance"

    # Alternative ORF target uses the exact same API and never inherits canonical gene abundance
    alt_orf = ScopedTarget(ref, "orf", "c12riboseqorf99", "gencode-riboseq")
    assert list(dataset.measurements(target=alt_orf)) == []

    # Wrong Ensembl release is rejected loudly
    with pytest.raises(ValueError, match="annotation_version"):
        ScopedTarget.from_pyensembl(
            arf5_gene_obj,
            kind="gene",
            namespace="ensembl",
            context=replace(ref, annotation_version="84"),
        )


@pytest.mark.parametrize("bad", (True, None, -1, float("nan"), float("inf"), "NA", "1e-999"))
def test_eraslan_natural_ibaq_parser_rejects_invalid_cells(bad):
    with pytest.raises(ValueError):
        parse_natural_ibaq(bad)


@pytest.mark.parametrize("bad", (True, None, -1, 1.5, "1.5", "-3", "NA", ""))
def test_eraslan_read_count_parser_rejects_invalid_cells(bad):
    with pytest.raises(ValueError):
        parse_read_count(bad)


@pytest.mark.parametrize("bad", (True, None, float("nan"), float("inf"), "", "nan", "N/A"))
def test_eraslan_log10_parser_rejects_invalid_cells(bad):
    with pytest.raises(ValueError):
        parse_log10_value(bad)


def test_eraslan_log10_parser_handles_padded_na_and_negative_log_values():
    assert parse_log10_value("    NA") is None
    assert parse_log10_value("   NA") is None
    assert parse_log10_value("  -0.425") == pytest.approx(-0.425)


@pytest.mark.parametrize(
    "corruption",
    ("ptr_arithmetic", "joint_mask", "ev1_zero_measured_in_ev3", "bad_tissue_header"),
)
def test_eraslan_importer_fails_atomically_on_corrupted_inputs(
    eraslan_fixture, tmp_path, corruption
):
    manifest, inputs = eraslan_fixture
    altered_inputs = dict(inputs)

    def rewrite_tsv_zip(asset_id, member, mutator):
        with zipfile.ZipFile(inputs[asset_id]) as src, src.open(member) as raw:
            rows = list(csv.reader(io.TextIOWrapper(raw, encoding="utf-8"), delimiter="\t"))
        mutator(rows)
        buf = io.StringIO()
        csv.writer(buf, delimiter="\t", lineterminator="\n").writerows(rows)
        dest = tmp_path / asset_id
        with zipfile.ZipFile(dest, "w") as out:
            out.writestr(member, buf.getvalue().encode("utf-8"))
        altered_inputs[asset_id] = dest

    def mutate_arf5_ev3(col_index, new_value):
        def apply(rows):
            for row in rows[1:]:
                if row[1] == "ENSG00000004059":
                    row[col_index] = new_value

        return apply

    if corruption == "ptr_arithmetic":
        rewrite_tsv_zip("ev3.zip", "Table_EV3/Table_EV3.tsv", mutate_arf5_ev3(12, "9.999"))
    elif corruption == "joint_mask":
        rewrite_tsv_zip("ev3.zip", "Table_EV3/Table_EV3.tsv", mutate_arf5_ev3(12, "   NA"))
    elif corruption == "ev1_zero_measured_in_ev3":
        # Set ARF5 Adrenal EV1 iBAQ to 0 while EV3 Adrenal protein remains measured
        def zero_arf5(rows):
            for row in rows[1:]:
                if row[0] == "ENSG00000004059":
                    row[3] = "0"

        rewrite_tsv_zip("ev1.zip", "Table_EV1/Table_EV1.tsv", zero_arf5)
    elif corruption == "bad_tissue_header":
        rewrite_tsv_zip("ev1.zip", "Table_EV1/Table_EV1.tsv", lambda rows: rows[0].__setitem__(3, "Unknown_iBAQ"))

    output = tmp_path / "corrupted.sqlite"
    with pytest.raises(ValueError):
        import_eraslan(altered_inputs, output, manifest)
    assert not output.exists()
