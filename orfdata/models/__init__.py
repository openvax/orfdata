"""Transcript-wide competing translation initiation site (TIS) and ORF selection models.

Provides :func:`assess_initiation` for single mature transcripts or assembled
RNA fragments and :func:`compare_initiation` for paired reference-versus-
alternate TIS comparisons matched by zero-based base origin. Distinct from
:mod:`orfdata.model` which holds bound reference ORF data types.
"""

from os import PathLike

from .benchmark_sources import (
    AMBROSINI_UPSTREAM_PREFIX,
    BENCHMARK_SOURCES,
    SAMPLE_EGFP_SEQUENCE,
    SAMPLE_LEADER_25NT,
    BenchmarkSourceAsset,
    resolve_benchmark_source,
)
from .benchmarks import (
    BenchmarkMetricRow,
    BenchmarkTranscriptCase,
    CuratedCheckResult,
    assign_grouped_split,
    build_orfdata_cases_from_catalog,
    check_noderer_context_overlap,
    cluster_bootstrap_ci,
    evaluate_ambrosini_screen,
    evaluate_curated_controls,
    evaluate_diaz_de_arce_non_aug,
    evaluate_orfdata_evidence,
    evaluate_plassmeyer_screen,
    evaluate_sample_multi_uaug_flux,
    evaluate_sample_screen,
    pearson_correlation,
    render_benchmark_markdown,
    run_initiation_benchmarks,
    spearman_rank_correlation,
    write_benchmark_reports,
)
from .candidates import (
    ALL_NEAR_COGNATE_CODONS,
    DEFAULT_NEAR_COGNATE_CODONS,
    CandidateStart,
    classify_codon,
    classify_orf_relation,
    enumerate_candidates,
    find_stop_offsets_by_frame,
)
from .compare import (
    InitiationComparison,
    PairedCandidate,
    compare_initiation,
    format_comparison_table,
)
from .flux import (
    EXPLORATORY_FLUX_CAVEAT,
    FluxComparison,
    ScanningFluxParams,
    ScanningFluxResult,
    SiteFlux,
    compare_scanning_flux,
    estimate_capture_fraction,
    simulate_scanning_flux,
)
from .ranking import (
    FramePreservingSelection,
    InitiationAssessment,
    InitiationSelection,
    OutputDirectionAssessment,
    RankedCandidate,
    assess_initiation,
    build_scanning_frontier,
    experimental_model_conflicts,
    format_candidate_table,
    format_initiation_summary,
    pairwise_model_consensus,
    select_frame_preserving,
    select_leading_initiation,
    select_provisional_main_orfs,
)
from .routes import (
    REINITIATION_MAX_AA,
    REINITIATION_MIN_SPACING_NT,
    RouteAssessment,
    UpstreamBlocker,
    assess_routes,
    classify_aug_strength,
)
from .scoring import (
    NODERER_STRONG_THRESHOLD,
    NODERER_WEAK_THRESHOLD,
    SCORE_FLOAT_ATOL,
    SCORE_FLOAT_RTOL,
    KozakSummary,
    ScoreComparison,
    ScoreDelta,
    SiteScore,
    SiteScorer,
    compare_allele_scores,
    compare_site_scores,
    score_kozak,
    score_noderer,
    scores_numerically_equal,
)
from .titer import (
    TITER_FLANK_LENGTH,
    TITER_GAO_ACTIVE_CODONS,
    TITER_GAO_TEST_ASSET,
    TITER_MODEL_COUNT,
    TITER_PRIOR_ASSET,
    TITER_PROVENANCE,
    TITER_UPSTREAM_REVISION,
    TITER_UPSTREAM_SHORT_REV,
    TITER_WEIGHT_ASSETS,
    TITER_WEIGHTS_ENV_VAR,
    TITER_WINDOW_LENGTH,
    TiterEnsemble,
    TiterModelWeights,
    TiterPrediction,
    TiterSiteScorer,
    TiterSourceAsset,
    clear_titer_cache,
    compute_binary_roc_pr,
    encode_titer_windows,
    evaluate_titer_gao_validation,
    forward_titer_model,
    load_titer_ensemble,
    load_titer_model_weights,
    predict_titer_context,
    predict_titer_contexts,
    read_titer_prior_dict,
    resolve_titer_asset,
    resolve_titer_weight_paths,
    titer_site_scorer,
    validate_titer_site,
)
from .transcript import (
    ALL_EVIDENCE_TYPES,
    START_SPECIFIC_EVIDENCE_TYPES,
    SUPPORTING_EVIDENCE_TYPES,
    CoordinateMap,
    StartEvidence,
    TranscriptInput,
    evidence_from_transcript_orfs,
    normalize_transcript_input,
    normalize_transcript_sequence,
)
from .translationai import TranslationAISiteScorer


def get_tis_scorer(
    name: str, *, weights_dir: str | PathLike[str] | None = None, download: bool = False
) -> SiteScorer:
    """Load an optional translation initiation scorer for ``extra_scorers``.

    Parameters
    ----------
    name : str
        ``titer`` or ``translationai``. Noderer and Kozak context are
        already computed for each candidate by ``enumerate_candidates``.
    weights_dir : path-like, optional
        A local model directory. By default use the model's environment
        variable or, for TITER, ORFdata's cache.
    download : bool
        Explicitly allow missing TITER weights to be downloaded. TranslationAI
        requires local files and does not support downloads.

    Returns
    -------
    SiteScorer
        A reporting-only scorer. The standard start-site selection is unchanged.
    """
    if name == "titer":
        return titer_site_scorer(weights_dir=weights_dir, download=download)
    if name == "translationai":
        if download:
            raise ValueError("TranslationAI requires local weights. Omit download=True.")
        return TranslationAISiteScorer(weights_dir)
    raise ValueError(f"Unknown translation initiation scorer {name!r}. Choose titer or translationai.")


__all__ = [
    "ALL_EVIDENCE_TYPES",
    "ALL_NEAR_COGNATE_CODONS",
    "AMBROSINI_UPSTREAM_PREFIX",
    "BENCHMARK_SOURCES",
    "BenchmarkMetricRow",
    "BenchmarkSourceAsset",
    "BenchmarkTranscriptCase",
    "CandidateStart",
    "CoordinateMap",
    "CuratedCheckResult",
    "DEFAULT_NEAR_COGNATE_CODONS",
    "EXPLORATORY_FLUX_CAVEAT",
    "FluxComparison",
    "FramePreservingSelection",
    "InitiationAssessment",
    "InitiationComparison",
    "InitiationSelection",
    "KozakSummary",
    "NODERER_STRONG_THRESHOLD",
    "NODERER_WEAK_THRESHOLD",
    "OutputDirectionAssessment",
    "PairedCandidate",
    "REINITIATION_MAX_AA",
    "REINITIATION_MIN_SPACING_NT",
    "RankedCandidate",
    "RouteAssessment",
    "SAMPLE_EGFP_SEQUENCE",
    "SAMPLE_LEADER_25NT",
    "SCORE_FLOAT_ATOL",
    "SCORE_FLOAT_RTOL",
    "START_SPECIFIC_EVIDENCE_TYPES",
    "SUPPORTING_EVIDENCE_TYPES",
    "ScanningFluxParams",
    "ScanningFluxResult",
    "ScoreComparison",
    "ScoreDelta",
    "SiteFlux",
    "SiteScore",
    "SiteScorer",
    "StartEvidence",
    "TITER_FLANK_LENGTH",
    "TITER_GAO_ACTIVE_CODONS",
    "TITER_GAO_TEST_ASSET",
    "TITER_MODEL_COUNT",
    "TITER_PRIOR_ASSET",
    "TITER_PROVENANCE",
    "TITER_UPSTREAM_REVISION",
    "TITER_UPSTREAM_SHORT_REV",
    "TITER_WEIGHTS_ENV_VAR",
    "TITER_WEIGHT_ASSETS",
    "TITER_WINDOW_LENGTH",
    "TiterEnsemble",
    "TiterModelWeights",
    "TiterPrediction",
    "TiterSiteScorer",
    "TranslationAISiteScorer",
    "TiterSourceAsset",
    "TranscriptInput",
    "UpstreamBlocker",
    "assess_initiation",
    "assess_routes",
    "assign_grouped_split",
    "build_orfdata_cases_from_catalog",
    "build_scanning_frontier",
    "check_noderer_context_overlap",
    "classify_aug_strength",
    "classify_codon",
    "classify_orf_relation",
    "clear_titer_cache",
    "cluster_bootstrap_ci",
    "compare_allele_scores",
    "compare_initiation",
    "compare_scanning_flux",
    "compare_site_scores",
    "compute_binary_roc_pr",
    "encode_titer_windows",
    "enumerate_candidates",
    "estimate_capture_fraction",
    "evaluate_ambrosini_screen",
    "evaluate_curated_controls",
    "evaluate_diaz_de_arce_non_aug",
    "evaluate_orfdata_evidence",
    "evaluate_plassmeyer_screen",
    "evaluate_sample_multi_uaug_flux",
    "evaluate_sample_screen",
    "evaluate_titer_gao_validation",
    "evidence_from_transcript_orfs",
    "experimental_model_conflicts",
    "find_stop_offsets_by_frame",
    "format_candidate_table",
    "format_comparison_table",
    "format_initiation_summary",
    "forward_titer_model",
    "get_tis_scorer",
    "load_titer_ensemble",
    "load_titer_model_weights",
    "normalize_transcript_input",
    "normalize_transcript_sequence",
    "pairwise_model_consensus",
    "pearson_correlation",
    "predict_titer_context",
    "predict_titer_contexts",
    "read_titer_prior_dict",
    "render_benchmark_markdown",
    "resolve_benchmark_source",
    "resolve_titer_asset",
    "resolve_titer_weight_paths",
    "run_initiation_benchmarks",
    "score_kozak",
    "score_noderer",
    "scores_numerically_equal",
    "select_frame_preserving",
    "select_leading_initiation",
    "select_provisional_main_orfs",
    "simulate_scanning_flux",
    "spearman_rank_correlation",
    "titer_site_scorer",
    "validate_titer_site",
    "write_benchmark_reports",
]
