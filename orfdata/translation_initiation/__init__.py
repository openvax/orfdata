"""Transcript-wide competing translation initiation site (TIS) and ORF selection models.

Use ``predict_start_sites`` for one transcript, ``compare_start_sites`` for a
reference and alternate transcript, and ``score_start_codon_context`` for a
single candidate. The ``benchmarks`` submodule contains evaluation datasets
and metrics. Transcript-level efficiency models live in ``orfdata.translation_efficiency``.
"""

from os import PathLike

from ..initiation_context import (
    InitiationContext,
    InitiationEfficiency,
    annotate_initiation_context,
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
    compare_start_sites,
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
    build_scanning_frontier,
    experimental_model_conflicts,
    format_candidate_table,
    format_initiation_summary,
    pairwise_model_consensus,
    predict_start_sites,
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
    score_start_codon_context,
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
    "CandidateStart",
    "CoordinateMap",
    "DEFAULT_NEAR_COGNATE_CODONS",
    "EXPLORATORY_FLUX_CAVEAT",
    "FluxComparison",
    "FramePreservingSelection",
    "InitiationAssessment",
    "InitiationComparison",
    "InitiationContext",
    "InitiationEfficiency",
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
    "annotate_initiation_context",
    "predict_start_sites",
    "assess_routes",
    "build_scanning_frontier",
    "classify_aug_strength",
    "classify_codon",
    "classify_orf_relation",
    "clear_titer_cache",
    "compare_allele_scores",
    "compare_start_sites",
    "compare_scanning_flux",
    "compare_site_scores",
    "compute_binary_roc_pr",
    "encode_titer_windows",
    "enumerate_candidates",
    "estimate_capture_fraction",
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
    "predict_titer_context",
    "predict_titer_contexts",
    "read_titer_prior_dict",
    "resolve_titer_asset",
    "resolve_titer_weight_paths",
    "score_kozak",
    "score_noderer",
    "score_start_codon_context",
    "scores_numerically_equal",
    "select_frame_preserving",
    "select_leading_initiation",
    "select_provisional_main_orfs",
    "simulate_scanning_flux",
    "titer_site_scorer",
    "validate_titer_site",
]
