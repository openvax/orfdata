"""Compatibility imports for orfdata.translation_initiation through 0.x."""

import sys
import warnings
from importlib import import_module

from ..translation_initiation import *  # noqa: F403
from ..translation_initiation import __all__ as public_names
from ..translation_initiation import compare_start_sites as compare_initiation
from ..translation_initiation import predict_start_sites as assess_initiation
from ..translation_initiation.benchmark_sources import (
    AMBROSINI_UPSTREAM_PREFIX,
    BENCHMARK_SOURCES,
    SAMPLE_EGFP_SEQUENCE,
    SAMPLE_LEADER_25NT,
    BenchmarkSourceAsset,
    resolve_benchmark_source,
)
from ..translation_initiation.benchmarks import (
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

warnings.warn(
    "orfdata.models is deprecated and will be removed in orfdata 1.0.0. "
    "Use orfdata.translation_initiation.predict_start_sites and compare_start_sites "
    "in place of assess_initiation and compare_initiation.",
    DeprecationWarning,
    stacklevel=2,
)

# Deep imports and existing pickles must resolve to the very same classes.
for path in (
    "benchmark_sources",
    "benchmarks",
    "candidates",
    "compare",
    "flux",
    "ranking",
    "routes",
    "scoring",
    "titer",
    "transcript",
    "translationai",
):
    module = import_module(f"orfdata.translation_initiation.{path}")
    sys.modules[f"{__name__}.{path}"] = module
    if "." not in path:
        globals()[path] = module

__all__ = [
    *public_names,
    "assess_initiation",
    "compare_initiation",
    "AMBROSINI_UPSTREAM_PREFIX",
    "BENCHMARK_SOURCES",
    "SAMPLE_EGFP_SEQUENCE",
    "SAMPLE_LEADER_25NT",
    "BenchmarkSourceAsset",
    "resolve_benchmark_source",
    "BenchmarkMetricRow",
    "BenchmarkTranscriptCase",
    "CuratedCheckResult",
    "assign_grouped_split",
    "build_orfdata_cases_from_catalog",
    "check_noderer_context_overlap",
    "cluster_bootstrap_ci",
    "evaluate_ambrosini_screen",
    "evaluate_curated_controls",
    "evaluate_diaz_de_arce_non_aug",
    "evaluate_orfdata_evidence",
    "evaluate_plassmeyer_screen",
    "evaluate_sample_multi_uaug_flux",
    "evaluate_sample_screen",
    "pearson_correlation",
    "render_benchmark_markdown",
    "run_initiation_benchmarks",
    "spearman_rank_correlation",
    "write_benchmark_reports",
]
