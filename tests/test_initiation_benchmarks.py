"""Offline validation suite for orfdata.translation_initiation.benchmarks (#259)."""

import csv
import json
from pathlib import Path

import pytest

from orfdata.translation_initiation import StartEvidence
from orfdata.translation_initiation.benchmark_sources import (
    BENCHMARK_SOURCES,
    resolve_benchmark_source,
)
from orfdata.translation_initiation.benchmarks import (
    BenchmarkTranscriptCase,
    assign_grouped_split,
    check_noderer_context_overlap,
    cluster_bootstrap_ci,
    evaluate_ambrosini_screen,
    evaluate_curated_controls,
    evaluate_diaz_de_arce_non_aug,
    evaluate_orfdata_evidence,
    evaluate_plassmeyer_screen,
    evaluate_sample_screen,
    run_initiation_benchmarks,
    spearman_rank_correlation,
    write_benchmark_reports,
)

CONTROLS_PATH = Path(__file__).parent / "data" / "initiation" / "curated_controls.json"
FIXTURE_DIR = Path(__file__).parent / "data" / "initiation" / "benchmark_fixture"


def offline_source_paths():
    return {
        "sample_gsm3130443": FIXTURE_DIR / "sample_snv_fixture.csv.gz",
        "ambrosini_counts": FIXTURE_DIR / "ambrosini_counts_fixture.tsv.gz",
        "ambrosini_fasta": FIXTURE_DIR / "ambrosini_fasta_fixture.fa.gz",
        "plassmeyer_mmc2": FIXTURE_DIR / "plassmeyer_mmc2_fixture.xlsx",
        "plassmeyer_mmc3": FIXTURE_DIR / "plassmeyer_mmc3_fixture.xlsx",
        "plassmeyer_mmc4": FIXTURE_DIR / "plassmeyer_mmc4_fixture.xlsx",
        "diaz_de_arce_supp": FIXTURE_DIR / "diaz_de_arce_synthetic_fixture.txt",
    }


def make_offline_orfdata_cases():
    controls = json.loads(CONTROLS_PATH.read_text())["transcripts"]
    cases = []
    # Multi-start coding transcripts (with CDS + upstream uORF evidence)
    hr = controls["HR"]
    cases.append(
        BenchmarkTranscriptCase(
            transcript_id=hr["transcript_id"],
            gene_id="ENSG_HR",
            gene_name="HR",
            sequence=hr["sequence"],
            transcript_version="ensembl115",
            cds_start=hr["cds_start"],
            cds_end=hr["cds_end"],
            known_orf_starts=(302,),
            known_orf_classes=("uORF",),
            known_orf_codons=("ATG",),
            evidence=(
                StartEvidence(
                    start_offset=302,
                    evidence_type="riboseq_orf",
                    source="fixture",
                    codon="ATG",
                    study_count=3,
                ),
            ),
        )
    )
    mlh1 = controls["MLH1"]
    cases.append(
        BenchmarkTranscriptCase(
            transcript_id=mlh1["transcript_id"],
            gene_id="ENSG_MLH1",
            gene_name="MLH1",
            sequence=mlh1["sequence"],
            transcript_version="ensembl87",
            cds_start=mlh1["cds_start"],
            cds_end=mlh1["cds_end"],
            known_orf_starts=(105,),
            known_orf_classes=("uORF",),
            known_orf_codons=("ATG",),
            evidence=(
                StartEvidence(
                    start_offset=105,
                    evidence_type="riboseq_orf",
                    source="fixture",
                    codon="ATG",
                    study_count=2,
                ),
            ),
        )
    )
    # General coding transcripts without catalog ncORF
    for gene_key in ("ELANE", "GATA4", "NCF1"):
        entry = controls[gene_key]
        cases.append(
            BenchmarkTranscriptCase(
                transcript_id=entry["transcript_id"],
                gene_id=f"ENSG_{gene_key}",
                gene_name=gene_key,
                sequence=entry["sequence"],
                transcript_version=f"ensembl{entry['ensembl_release']}",
                cds_start=entry["cds_start"],
                cds_end=entry["cds_end"],
                known_orf_starts=(),
                known_orf_classes=(),
                known_orf_codons=(),
                evidence=(),
            )
        )
    # Noncoding lncRNA catalog transcripts (single and multi-ORF)
    lnc1_seq = "CCCCCCCCCGCCACCATGGGCAAATAGCCCCCCATGGCCGGGAAATAA"
    cases.append(
        BenchmarkTranscriptCase(
            transcript_id="ENST_LNC1",
            gene_id="ENSG_LNC1",
            gene_name="LNC1",
            sequence=lnc1_seq,
            transcript_version="fixture",
            cds_start=None,
            cds_end=None,
            known_orf_starts=(15,),
            known_orf_classes=("lncRNA",),
            known_orf_codons=("ATG",),
            evidence=(
                StartEvidence(
                    start_offset=15,
                    evidence_type="riboseq_orf",
                    source="fixture",
                    codon="ATG",
                    study_count=2,
                ),
            ),
        )
    )
    lnc2_seq = "AAAAAACCGCCACCATGAAAGGGCCCTAGCCCCCCCCCCATGCCCGGGAAATAA"
    cases.append(
        BenchmarkTranscriptCase(
            transcript_id="ENST_LNC2",
            gene_id="ENSG_LNC2",
            gene_name="LNC2",
            sequence=lnc2_seq,
            transcript_version="fixture",
            cds_start=None,
            cds_end=None,
            known_orf_starts=(14, 39),
            known_orf_classes=("lncRNA", "lncRNA"),
            known_orf_codons=("ATG", "ATG"),
            evidence=(
                StartEvidence(start_offset=14, evidence_type="riboseq_orf", source="fixture", codon="ATG", study_count=2),
                StartEvidence(start_offset=39, evidence_type="riboseq_orf", source="fixture", codon="ATG", study_count=2),
            ),
        )
    )
    # Non-AUG annotated CDS (excluded from AUG-only CDS baseline denominator explicitly!)
    non_aug_seq = "CCCCCCGCCACCGTGGCCGGGAAATAA"
    cases.append(
        BenchmarkTranscriptCase(
            transcript_id="ENST_EIF4G2_SYN",
            gene_id="ENSG_EIF4G2_SYN",
            gene_name="EIF4G2_SYN",
            sequence=non_aug_seq,
            transcript_version="fixture",
            cds_start=12,
            cds_end=27,
            known_orf_starts=(),
            known_orf_classes=(),
            known_orf_codons=(),
            evidence=(),
        )
    )
    return tuple(cases)


def test_all_18_curated_assay_specific_checks_pass():
    controls = json.loads(CONTROLS_PATH.read_text())
    results = evaluate_curated_controls(controls)
    assert len(results) == 18
    failed = [r for r in results if not r.passed]
    assert not failed, f"Failed curated checks: {failed}"
    # Verify explicit negative and conflicting outcomes remain visible.
    by_id = {r.check_id: r for r in results}
    assert by_id["01_mlh1_c1ag_reporter"].keeps_uncertainty_or_negative_visible is True
    assert by_id["02_mlh1_c1ag_cell_free_negative"].keeps_uncertainty_or_negative_visible is True
    assert by_id["03_brca2_exon2_skip"].keeps_uncertainty_or_negative_visible is True
    assert by_id["06_ifngr2_c1ag_residual_non_aug"].keeps_uncertainty_or_negative_visible is True
    assert by_id["11_ncf1_var2_coding_bases"].keeps_uncertainty_or_negative_visible is True
    assert by_id["12_ncf1_var4_outside_window"].keeps_uncertainty_or_negative_visible is True
    assert by_id["13_plassmeyer_hpr_dual_mechanism"].keeps_uncertainty_or_negative_visible is True
    assert by_id["14_plassmeyer_nsd2_short_vs_full"].keeps_uncertainty_or_negative_visible is True


def test_grouped_split_cluster_bootstrap_spearman_and_noderer_overlap():
    # Deterministic grouping by gene/context keeps isoforms together.
    assert assign_grouped_split("ENSG000001") == assign_grouped_split("ENSG000001")
    splits = {assign_grouped_split(f"ENSG{i:05d}") for i in range(100)}
    assert splits == {"held_out", "development"}

    # Exact Spearman rank correlation including ties.
    assert spearman_rank_correlation([1.0, 2.0, 3.0, 4.0], [10.0, 20.0, 30.0, 40.0]) == pytest.approx(1.0)
    assert spearman_rank_correlation([1.0, 2.0, 3.0, 4.0], [40.0, 30.0, 20.0, 10.0]) == pytest.approx(-1.0)
    assert spearman_rank_correlation([1.0, 1.0, 1.0], [1.0, 2.0, 3.0]) is None

    # Cluster bootstrap CI stays bounded in [0, 1] and is deterministic.
    clusters = {f"ctx_{i}": [1.0, 1.0] if i % 4 else [0.0, 0.0] for i in range(20)}
    ci1 = cluster_bootstrap_ci(clusters, n_boot=200, seed=42)
    ci2 = cluster_bootstrap_ci(clusters, n_boot=200, seed=42)
    assert ci1 == ci2
    assert ci1[0] is not None and ci1[1] is not None and 0.0 <= ci1[0] <= 0.75 <= ci1[1] <= 1.0

    # Noderer Table S2 overlap distinguishes complete AUG windows from non-AUG/ambiguous windows.
    ov = check_noderer_context_overlap(["GCCACCATGGG", "GCCACCATGGG", "GCCACCCTGGG", "NNNNNNATGGG"])
    assert ov["evaluated_windows"] == 4
    assert ov["exact_noderer_table_matches"] == 2
    assert ov["unique_11mer_aug_contexts"] == 1


def test_orfdata_evidence_benchmark_separates_modes_and_baselines():
    cases = make_offline_orfdata_cases()
    res = evaluate_orfdata_evidence(cases, split="all", n_boot=100)
    assert res["unassessed_non_aug_cds"] == 1
    assert res["codon_stratification"]["GTG"] == 1
    assert res["codon_stratification"]["ATG"] >= 7

    by_slice_method = {(r.slice_name, r.method): r for r in res["rows"]}
    # Same eligible denominator across baselines and #258 within each slice.
    for slice_name in ("coding_with_ncorf", "coding_general", "noncoding_catalog"):
        eligs = {r.eligible for r in res["rows"] if r.slice_name == slice_name}
        assert len(eligs) == 1 and next(iter(eligs)) >= 2

    # Annotation-informed retains 100% canonical CDS frame; evidence-informed recovers known ORFs.
    assert by_slice_method[("coding_with_ncorf", "orfdata_annotation_frame")].accuracy_resolved == 1.0
    assert by_slice_method[("coding_with_ncorf", "orfdata_evidence_informed")].accuracy_resolved == 1.0
    assert by_slice_method[("noncoding_catalog", "orfdata_evidence_informed")].topk_recall == 1.0
    # Multi-ORF lncRNA with two equally supported starts abstains cleanly in evidence-informed mode!
    assert by_slice_method[("noncoding_catalog", "orfdata_evidence_informed")].abstention_rate == 0.5


def test_offline_screen_evaluators_and_report_export(tmp_path):
    paths = offline_source_paths()
    s_res = evaluate_sample_screen(source_paths=paths, n_boot=50)
    assert s_res["valid_pairs"] >= 8 and s_res["reference_intervals"] >= 5
    assert s_res["isolated_rules"]["isolated_overlapping_uaug_gain"][1] >= 1
    assert s_res["isolated_rules"]["isolated_extension_gain_repression_countercheck"][1] >= 1

    a_res = evaluate_ambrosini_screen(source_paths=paths, n_boot=50)
    assert a_res["distinct_pairs"] >= 10 and a_res["reference_contexts"] >= 2

    p_res = evaluate_plassmeyer_screen(source_paths=paths, n_boot=50)
    assert p_res["selected_pairs"] == 8 and p_res["native_aug_in_window"] < p_res["panel_total"]

    d_res = evaluate_diaz_de_arce_non_aug(source_paths=paths)
    assert d_res["total_contexts"] == 20
    assert d_res["per_codon"]["CUG"]["fold_k2_vs_k0"] > d_res["per_codon"]["AAG"]["fold_k2_vs_k0"]

    # Unified runner + Markdown and TSV writers.
    report = run_initiation_benchmarks(
        orfdata_cases=make_offline_orfdata_cases(),
        controls_payload=json.loads(CONTROLS_PATH.read_text()),
        source_paths=paths,
        split="all",
        n_boot=50,
    )
    written = write_benchmark_reports(report, tmp_path / "bench_out")
    md = written["markdown"].read_text()
    assert "# Initiation model validation benchmarks" in md
    assert "18/18 passed" in md
    assert "sample_gse114002" in md and "ambrosini_gse210035" in md and "plassmeyer_pmc12859497" in md
    assert "C\\|T" in md and "G\\|A" in md
    for line in md.splitlines():
        if line.startswith("| `13_plassmeyer_hpr_dual_mechanism`"):
            # Unescaped pipe delimiters should match the 9-column curated table (10 unescaped pipes).
            assert len(line.replace("\\|", "").split("|")) - 1 == 10

    with open(written["summary_tsv"]) as fh:
        summary_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(summary_rows) == len(report["summary_rows"])
    with open(written["curated_tsv"]) as fh:
        curated_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(curated_rows) == 18 and all(r["passed"] == "True" for r in curated_rows)


def test_resolve_benchmark_source_never_downloads_implicitly(tmp_path):
    assert "diaz_de_arce_supp" in BENCHMARK_SOURCES
    assert BENCHMARK_SOURCES["diaz_de_arce_supp"].redistributable is False
    with pytest.raises(FileNotFoundError, match="not cached locally"):
        resolve_benchmark_source("sample_gsm3130443", cache_root=tmp_path, download=False)
    with pytest.raises(KeyError, match="Unknown benchmark source"):
        resolve_benchmark_source("not_a_source", cache_root=tmp_path, download=False)
