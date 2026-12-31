"""TransCODE MS non-HLA, run-level HLA, synthetic validation, annotation outcome, and PRM tests."""

import hashlib
from dataclasses import replace
from pathlib import Path

import openpyxl
import pytest

from orfdata import ScopedTarget
from orfdata.datasets import DatasetRegistry, build_dataset
from orfdata.sources.transcode import (
    import_transcode,
    parse_prm_workbook,
    strip_peptide_modifications,
    transcode_source_coverage,
)

FIXTURES = Path(__file__).parent / "data/transcode"


def write_xlsx(path, sheet_name, rows):
    wb = openpyxl.Workbook()
    ws = wb.active
    assert ws is not None
    ws.title = sheet_name
    for row in rows:
        ws.append(list(row))
    wb.save(path)
    wb.close()
    return path


def make_transcode_fixture_inputs(tmp_path):
    """Build license-clean inputs combining real MIT/CC0 files with schema-exact minimal workbooks."""
    run_counts_path = FIXTURES / "run_counts_slice.tsv"
    run_lines = [line.strip().split("\t") for line in run_counts_path.read_text().splitlines() if line.strip()]

    # Table S8 covering every (dataset, ms_run_name) present in the real MIT run_counts_slice.tsv.
    s8_rows = [
        [
            "dataset", "PA_sample_id", "sample_category", "PA_experiment_tag",
            "PA_experiment_title", "ms_run_name", "psm_count", "HLA_class",
            "disease_state", "sample_type", "hla_typing", "Used for binding predictions",
        ]
    ]
    seen_ds_run = set()
    for _, sample_id, psm_count, dataset, tag, ms_run in run_lines:
        if (dataset, ms_run) in seen_ds_run:
            continue
        seen_ds_run.add((dataset, ms_run))
        s8_rows.append([
            dataset, int(sample_id), "Melanoma" if "Melanoma" in tag else "Cell Lines",
            tag, f"Experiment {tag}", ms_run, int(psm_count) * 100, "I",
            "TUMORAL" if "melanoma" in tag.lower() else "HEALTHY",
            "Cancer_non-cell line" if "melanoma" in tag.lower() else "Non-cancer_cell line",
            "A0201", "Yes",
        ])

    table_s2 = write_xlsx(
        tmp_path / "table_s2.xlsx",
        "Table S2",
        [
            [
                "PeptideAtlas identifier", "Ribo-Seq_ORF", "orf_biotype", "chrm", "starts", "ends",
                "strand", "transcript", "gene_id", "gene_name", "gene_biotype", "rank",
                "n_peptides_in_entry", "protein_category", "peptide_PSMs", "exclude", "sequence",
                "length", "Final_tier", "manual evaluation rank", "notes", "USI",
                "n_other_mappings", "Other mappings",
            ],
            [
                "CONTRIB_GENCODE_c11riboseqorf4", "c11riboseqorf4", "uoORF", "11", "800000", "800300",
                "-", "ENST00000300001", "ENSG00000177595", "PIDD1", "protein_coding", 1, 2,
                "indistinguishable representative", 10, None, "ATPGHTGCLSPGCPDQPAR", 19,
                "Tier 1A, novel protein", 1, "excellent", "mzspec:PXD000001:run1:scan:1:ATPGHTGCLSPGCPDQPAR/3",
                0, None,
            ],
            [
                "CONTRIB_GENCODE_c11riboseqorf4", "c11riboseqorf4", "uoORF", "11", "800000", "800300",
                "-", "ENST00000300001", "ENSG00000177595", "PIDD1", "protein_coding", 1, 2,
                "subsumed", 4, "Maps2Core", "AAGGLSR", 7,
                None, 6, "excluded core match", "mzspec:PXD000001:run1:scan:2:AAGGLSR/2",
                2, "ENSP00000329466.6,P06727",
            ],
            [
                "DECOY_CONTRIB_GENCODE_c1norep1", "DECOY_c1norep1", "uORF", "1", "1000", "1200",
                "+", "ENST00000000001", "ENSG00000000001", "DECOY1", "protein_coding", 9, 1,
                "weak", 1, None, "MDECTYPEPTIDEK", 14,
                "FP", 6, "decoy", None, 0, None,
            ],
        ],
    )
    table_s3 = write_xlsx(
        tmp_path / "table_s3.xlsx",
        "Table S3",
        [
            [
                "PeptideAtlas.identifier", "Ribo-Seq_ORF", "orf_biotype", "chrm", "starts", "ends",
                "strand", "transcript", "gene_id", "gene_name", "gene_biotype", "rank",
                "n_peptides_in_entry", "HPP.Category", "n_covered_residues.by.peptides.>=.8aa",
                "Meets.HPP+.prior.to.manual.validation",
                "Initial.tier.for.level.of.evidence.prior.to.manual.inspection",
                "Final.tier.for.level.of.evidence", "n_hla_peptides", "n_other_mappings",
                "Other.mappings", "Manual.inspection.of.GWIPS-Viz.RiboSeq.Data", "PIF",
                "Uniformity", "RiboSeq_data_source", "Commentary.on.peptide.evidence",
                "Commentary.on.annotation",
            ],
            [
                "CONTRIB_GENCODE_c11riboseqorf4", "c11riboseqorf4", "uoORF", "11", "800000", "800300",
                "-", "ENST00000300001", "ENSG00000177595", "PIDD1", "protein_coding", 1, 2,
                "HPP+", 19, True, "Tier 1A", "Tier 1A, novel protein", 0, 0, None,
                "Excellent", 0.91, 0.88, "Ji_et_al_2015", "Strong non-HLA support", "Novel protein locus",
            ],
        ],
    )
    table_s4 = write_xlsx(
        tmp_path / "table_s4.xlsx",
        "Sheet1",
        [
            [
                "Visual match score (5 stars)", "HLA?", "Peptide", "Charge",
                "Synth dot product", "MS2PIP dot product", "PepCentric",
                "%CE and Fragmentation from Publication Source", "Original USI",
                "Synthetic spectrum interim USI", "MS2PIP USI",
            ],
            [
                5, "non-HLA", "ATPGHTGC[+57]LSPGC[+57]PDQPAR", 3,
                0.981, 0.962, "match", "30% HCD",
                "mzspec:PXD000001:run1:scan:1:ATPGHTGCLSPGCPDQPAR/3",
                "mzspec:PXD990004:synth:scan:10:ATPGHTGCLSPGCPDQPAR/3",
                "mzspec:MS2PIP:HCD:scan:1:ATPGHTGCLSPGCPDQPAR/3",
            ],
            [
                5, "HLA", "KIILSKISV", 2,
                0.955, 0.941, "match", "28% HCD",
                "mzspec:PXD009531:run:scan:5:KIILSKISV/2",
                "mzspec:PXD990004:synth:scan:11:KIILSKISV/2",
                "mzspec:MS2PIP:HCD:scan:1:KIILSKISV/2",
            ],
            # Excel average footer row (blank Peptide) must be skipped explicitly and counted.
            [None, None, None, None, 0.968, 0.9515, None, None, None, None, None],
        ],
    )
    table_s6 = write_xlsx(
        tmp_path / "table_s6.xlsx",
        "Table S6",
        [
            [
                "PeptideAtlas.identifier", "Ribo-Seq_ORF", "orf_biotype", "chrm", "starts", "ends",
                "strand", "transcript", "gene_id", "gene_name", "gene_biotype", "rank",
                "n_peptides_in_entry", "protein_category", "peptide_PSMs", "sequence", "length",
                "msrun_hla_classes", "notes", "USI", "n_orf_per_peptide", "n_peptide_per_orf",
                "n_other_mappings", "Other.mappings",
            ],
            [
                "CONTRIB_GENCODE_c7riboseqorf56", "c7riboseqorf56", "uORF", "7", "66205483", "66240404",
                "+", "ENST00000304842", "ENSG00000169902", "TPST1", "protein_coding", 1, 1,
                "indistinguishable representative", 28, "KIILSKISV", 9, "I", "excellent",
                "mzspec:PXD009531:run:scan:5:KIILSKISV/2", 1, 1, 0, None,
            ],
            [
                "CONTRIB_GENCODE_c10norep59", "c10norep59", "lncRNA-ORF", "10", "100000", "100200",
                "+", "ENST00000400001", "ENSG00000200001", "GENE10", "lncRNA", 2, 1,
                "weak", 11, "EAGGSEAATAR", 11, "I", "shared",
                "mzspec:PXD004894:run:scan:9:EAGGSEAATAR/2", 2, 1, 2,
                "CONTRIB_GENCODE_c10norep60,Q8NAU0",
            ],
        ],
    )
    table_s7 = write_xlsx(
        tmp_path / "table_s7.xlsx",
        "Table S7",
        [
            [
                "PeptideAtlas.identifier", "Ribo-Seq_ORF", "orf_biotype", "chrm", "starts", "ends",
                "strand", "transcript", "gene_id", "gene_name", "gene_biotype", "n_peptides_in_entry",
                "orf_length", "Initial.tier.for.level.of.evidence.prior.to.manual.inspection",
                "Final.tier.for.level.of.evidence", "Category", "n_psms", "n_covered_residues",
                "Percent.coverage", "n_other_mappings", "other_mappings",
                "Manual.inspection.of.GWIPS-Viz.RiboSeq.Data", "PIF", "Uniformity",
                "Riboseq_data_source", "Riboseq notes", "HLA_class",
            ],
            [
                "CONTRIB_GENCODE_c7riboseqorf56", "c7riboseqorf56", "uORF", "7", "66205483", "66240404",
                "+", "ENST00000304842", "ENSG00000169902", "TPST1", "protein_coding", 1, 39,
                "Tier 1B", "Tier 1B", "HPP+", 28, 9, 0.23, 0, None, "Sufficient", 0.84, 0.79,
                "Ji_et_al_2015", None, "I",
            ],
            [
                "CONTRIB_GENCODE_c10norep59", "c10norep59", "lncRNA-ORF", "10", "100000", "100200",
                "+", "ENST00000400001", "ENSG00000200001", "GENE10", "lncRNA", 1, 45,
                "Tier 2B", "Tier 2B", "weak", 11, 11, 0.24, 2, "CONTRIB_GENCODE_c10norep60,Q8NAU0",
                "Sufficient", 0.72, 0.65, "Chen_et_al_2020", None, "I",
            ],
        ],
    )
    table_s8 = write_xlsx(tmp_path / "table_s8.xlsx", "Table S8", s8_rows)
    table_s12 = write_xlsx(
        tmp_path / "table_s12.xlsx",
        "Sheet1",
        [
            [
                "Ribo-Seq_ORF", "orf_biotype", "gene_name", "New locus gene ID",
                "Final.tier.for.level.of.evidence", "non-HLA peptides", "HLA peptides",
                "annotation decision",
            ],
            ["c7riboseqorf56", "uORF", "TPST1", None, "Tier 1B", "no", "yes", "peptidein"],
            ["c11riboseqorf4", "uoORF", "PIDD1", "ENSG00000293685", "Tier 1A, novel protein", "yes", "no", "Novel protein"],
        ],
    )
    table_s15 = write_xlsx(
        tmp_path / "table_s15.xlsx",
        "Table S15",
        [
            ["Value", "Metric"],
            [573579510, "PSMs"],
            [0.0001, "Model-based PSM FDR threshold"],
            [641, "Decoy PSMs"],
        ],
    )
    table_s16 = write_xlsx(
        tmp_path / "table_s16.xlsx",
        "Table S16",
        [
            ["Value", "Metric"],
            [28089642, "PSMs"],
            [0.0005, "Model-based PSM FDR threshold"],
            [136, "Decoy PSMs"],
        ],
    )
    inputs = dict(
        table_s2=table_s2,
        table_s3=table_s3,
        table_s4=table_s4,
        table_s6=table_s6,
        table_s7=table_s7,
        table_s8=table_s8,
        table_s12=table_s12,
        table_s15=table_s15,
        table_s16=table_s16,
        run_counts=run_counts_path,
        prm_zenotof=FIXTURES / "PXD066599_ZenoTOF8600.xlsx",
        prm_astral=FIXTURES / "PXD066599_OrbitrapAstral.xlsx",
    )
    packaged = DatasetRegistry().info("transcode-human-ms-evidence")
    sources = tuple(
        replace(
            asset,
            url=f"https://example.invalid/{Path(inputs[asset.asset_id]).name}",
            sha256=hashlib.sha256(Path(inputs[asset.asset_id]).read_bytes()).hexdigest(),
            size=Path(inputs[asset.asset_id]).stat().st_size,
        )
        for asset in packaged.sources
    )
    coverage = dict(
        nonhla_peptides=3,
        nonhla_orfs=1,
        hla_peptides=2,
        hla_orfs=2,
        hla_ms_runs_table_s8=24,
        hla_run_level_observations=24,
        hla_samples_observed=4,
        hla_runs_observed=24,
        synthetic_validations=2,
        synthetic_footer_rows_skipped=1,
        annotation_outcomes=2,
        peptideins=1,
        prm_observations=14,
        prm_heavy_isotope_ratios_supplied=False,
        orf_specific_abundance=False,
    )
    manifest = replace(packaged, sources=sources, coverage=coverage)
    return manifest, inputs


def test_transcode_registry_is_build_only_and_separates_licenses():
    registry = DatasetRegistry()
    manifest = registry.info("transcode-human-ms-evidence")
    assert not registry.published("transcode-human-ms-evidence")
    meta = registry.download_metadata("transcode-human-ms-evidence")
    assert meta["distribution"]["redistributable"] is False
    by_id = {asset.asset_id: asset for asset in manifest.sources}
    # Nature supplementary tables are CC BY-NC-ND 4.0 and never redistributed;
    # author run counts (MIT) and PXD066599 PRM tables (CC0) are redistributable.
    assert by_id["table_s2"].redistributable is False
    assert by_id["table_s2"].license_url == "https://creativecommons.org/licenses/by-nc-nd/4.0/"
    assert by_id["run_counts"].redistributable is True
    assert by_id["prm_zenotof"].redistributable is True
    assert set(manifest.assay_kinds) == {"digest_ms", "mhc_ms", "targeted_ms"}

    audit = transcode_source_coverage()
    assert audit["reconciliation"]["hla_run_level_observations"] == 51179
    assert audit["reconciliation"]["hla_run_level_linked_to_table_s8"] == 51179
    assert audit["reconciliation"]["peptideins_table_s12"] == 121
    assert audit["prm_audit_pxd066599"]["heavy_isotope_ratios_supplied"] is False


def test_transcode_real_prm_workbooks_and_modification_stripping():
    assert strip_peptide_modifications("[TMT6plex]-SASSATQVHK[TMT6plex]") == "SASSATQVHK"
    assert strip_peptide_modifications("NC[Carbamidomethyl]GDSPYSELGLR") == "NCGDSPYSELGLR"
    assert strip_peptide_modifications("PAAPPAPGPGQL (corrected)") == "PAAPPAPGPGQL"
    assert strip_peptide_modifications("ATPGHTGC[+57]LSPGC[+57]PDQPAR") == "ATPGHTGCLSPGCPDQPAR"

    zeno = parse_prm_workbook(FIXTURES / "PXD066599_ZenoTOF8600.xlsx", instrument="Sciex ZenoTOF 8600")
    astral = parse_prm_workbook(FIXTURES / "PXD066599_OrbitrapAstral.xlsx", instrument="Thermo Orbitrap Astral")
    assert len(zeno) == 12
    assert len(astral) == 2
    assert {o["peptide"] for o in zeno} == {"AEPLQTAGQAGR", "ATPGHTGCLSPGCPDQPAR"}
    assert {o["cell_line"] for o in zeno} == {"HEK293", "HeLa S3", "K562"}
    assert all(o["total_area"] > 0 for o in zeno + astral)


def test_transcode_import_links_run_level_pooled_nonhla_synthetic_prm_and_outcomes(tmp_path):
    manifest, inputs = make_transcode_fixture_inputs(tmp_path)
    dataset = build_dataset(
        manifest,
        lambda inp, out: import_transcode(inp, out, manifest),
        cache_root=tmp_path / "cache",
        source_paths=inputs,
    )
    ref = manifest.references[0]

    # 1. Run-level vs biological sample separation and exact pooled PSM lineage for TPST1 KIILSKISV.
    kiil = ScopedTarget(ref, "peptide", "KIILSKISV", "amino-acid-sequence")
    kiil_ms = list(dataset.measurements(target=kiil))
    run_ms = [m for m in kiil_ms if m.assay_id.startswith("hla_run:")]
    pooled_ms = [m for m in kiil_ms if m.assay_id == "transcode_hla_build_2023_11"]
    synth_ms = [m for m in kiil_ms if m.assay_id == "transcode_synthetic_validation"]
    assert len(run_ms) == 13
    # 13 MS runs span only 3 distinct PeptideAtlas biological samples (repeated runs != biological replicates).
    assert len({m.sample_id for m in run_ms}) == 3
    assert len(pooled_ms) == 1
    assert pooled_ms[0].origin == "derived"
    assert pooled_ms[0].value == sum(m.value for m in run_ms) == 28.0
    assert set(pooled_ms[0].input_measurements) == {m.measurement_id for m in run_ms}
    assert len(synth_ms) == 1
    assert synth_ms[0].unit == "validated_synthetic_spectrum"
    assert synth_ms[0].provenance["visual_match_stars"] == 5.0
    assert synth_ms[0].provenance["distinct_from_community_spectrum_review"] is True

    # 2. Shared peptide EAGGSEAATAR is never duplicated across ORFs and keeps ambiguous TargetMapping.
    shared = ScopedTarget(ref, "peptide", "EAGGSEAATAR", "amino-acid-sequence")
    shared_runs = [m for m in dataset.measurements(target=shared) if m.assay_id.startswith("hla_run:")]
    assert len(shared_runs) == 11
    assert len({m.sample_id for m in shared_runs}) == 1
    mappings = {m.mapping_id: m for m in dataset.mappings()}
    hla_shared_map = next(m for m in mappings.values() if m.source_identifier == "EAGGSEAATAR")
    assert hla_shared_map.status == "ambiguous"
    assert len(hla_shared_map.targets) == 3  # c10norep59, c10norep60, Q8NAU0
    hla_unique_map = next(m for m in mappings.values() if m.source_identifier == "KIILSKISV")
    assert hla_unique_map.status == "unique"

    # 3. Non-HLA peptides keep excluded (Maps2Core) and DECOY rows explicitly without dropping them.
    decoy_map = next(m for m in mappings.values() if m.source_identifier == "MDECTYPEPTIDEK")
    assert decoy_map.status == "unmapped" and "Decoy" in decoy_map.reason
    excluded_map = next(m for m in mappings.values() if m.source_identifier == "AAGGLSR")
    assert excluded_map.status == "unresolved" and "Maps2Core" in excluded_map.reason
    pidd1_orf = ScopedTarget(ref, "orf", "c11riboseqorf4", "gencode_phase1")
    pidd1_ms, = dataset.measurements(target=pidd1_orf)
    assert pidd1_ms.value == 14.0
    assert pidd1_ms.derivation["non_excluded_peptides"] == 1
    assert pidd1_ms.derivation["excluded_peptides"] == 1
    assert pidd1_ms.provenance["annotation_decision"] == "Novel protein"
    assert pidd1_ms.provenance["is_peptidein"] is False
    assert pidd1_ms.provenance["functional_protein_proof"] is False

    # 4. Table S12 annotation outcomes separate peptidein from novel protein and from community reviews.
    relations = {r.relation_id: r for r in dataset.relations()}
    assert relations["s12:c7riboseqorf56"].evidence["is_peptidein"] is True
    assert relations["s12:c7riboseqorf56"].evidence["functional_protein_proof"] is False
    assert relations["s12:c11riboseqorf4"].evidence["annotation_decision"] == "Novel protein"

    # 5. PRIDE PXD066599 PRM observations stay under targeted_ms with explicit uncalibrated light-area provenance.
    prm_pep = ScopedTarget(ref, "peptide", "AEPLQTAGQAGR", "amino-acid-sequence")
    prm_ms = list(dataset.measurements(target=prm_pep))
    assert len(prm_ms) == 7
    assert {m.unit for m in prm_ms} == {"skyline_transition_area"}
    assert all(m.provenance["heavy_isotope_ratios_supplied"] is False for m in prm_ms)
    assays = {a.assay_id: a for a in dataset.assays()}
    assert assays[prm_ms[0].assay_id].kind == "targeted_ms"
    assert assays[prm_ms[0].assay_id].calibration["isotope_standard_ratios_supplied"] is False


def test_transcode_import_rejects_pooled_psm_mismatch(tmp_path):
    manifest, inputs = make_transcode_fixture_inputs(tmp_path)
    # Tamper Table S6 KIILSKISV peptide_PSMs from 28 to 999 -> must fail reconciliation loudly.
    bad_s6 = write_xlsx(
        tmp_path / "bad_s6.xlsx",
        "Table S6",
        [
            [
                "PeptideAtlas.identifier", "Ribo-Seq_ORF", "orf_biotype", "chrm", "starts", "ends",
                "strand", "transcript", "gene_id", "gene_name", "gene_biotype", "rank",
                "n_peptides_in_entry", "protein_category", "peptide_PSMs", "sequence", "length",
                "msrun_hla_classes", "notes", "USI", "n_orf_per_peptide", "n_peptide_per_orf",
                "n_other_mappings", "Other.mappings",
            ],
            [
                "CONTRIB_GENCODE_c7riboseqorf56", "c7riboseqorf56", "uORF", "7", "66205483", "66240404",
                "+", "ENST00000304842", "ENSG00000169902", "TPST1", "protein_coding", 1, 1,
                "indistinguishable representative", 999, "KIILSKISV", 9, "I", "excellent",
                "mzspec:PXD009531:run:scan:5:KIILSKISV/2", 1, 1, 0, None,
            ],
        ],
    )
    inputs["table_s6"] = bad_s6
    sources = tuple(
        replace(
            asset,
            sha256=hashlib.sha256(Path(inputs[asset.asset_id]).read_bytes()).hexdigest(),
            size=Path(inputs[asset.asset_id]).stat().st_size,
        )
        if asset.asset_id == "table_s6"
        else asset
        for asset in manifest.sources
    )
    bad_manifest = replace(manifest, sources=sources)
    with pytest.raises(ValueError, match="HLA pooled PSM reconciliation mismatch"):
        build_dataset(
            bad_manifest,
            lambda inp, out: import_transcode(inp, out, bad_manifest),
            cache_root=tmp_path / "bad_cache",
            source_paths=inputs,
        )
