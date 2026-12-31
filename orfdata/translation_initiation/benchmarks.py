"""Reproducible validation and benchmarking for transcript-wide initiation models (#259).

Evaluates :mod:`orfdata.translation_initiation` against:
1. Held-out ORFdata annotated CDSs and experimentally supported noncanonical ORFs
   (grouped strictly by gene/isoform/study, separating sequence-only,
   annotation-informed, and evidence-informed modes).
2. Sample et al. (2019, GSE114002 / GSM3130443): 1,941 SNV pairs across 784
   reference intervals measuring mean ribosome load (occupancy).
3. Ambrosini et al. (2022, GSE210035): 4,988 distinct AUG-preserving pairs
   across 224 reference contexts measuring EGFP/mCherry fluorescence (protein).
4. Plassmeyer et al. (2025, PMC12859497): 51 selected reporter pairs from a
   1,507-construct panel contrasting HEK polysome/total RNA (occupancy) with
   luciferase (protein), distinguishing short constructs from full leaders.
5. Diaz de Arce et al. (2018, PMC5778536): 9,216 non-AUG TIS reporter contexts
   across 9 near-cognate codons as an independent check on sequence context.
6. All 18 assay-specific curated clinical and experimental checks.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import math
import random
import zipfile
from collections import defaultdict
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import pandas as pd

from ..initiation_context import predict_initiation_efficiency
from ..version import __version__
from .benchmark_sources import (
    AMBROSINI_UPSTREAM_PREFIX,
    BENCHMARK_SOURCES,
    SAMPLE_EGFP_SEQUENCE,
    SAMPLE_LEADER_25NT,
    resolve_benchmark_source,
)
from .compare import compare_start_sites
from .flux import ScanningFluxParams, simulate_scanning_flux
from .ranking import predict_start_sites
from .scoring import SiteScore, SiteScorer, score_kozak
from .transcript import (
    CoordinateMap,
    StartEvidence,
    TranscriptInput,
    evidence_from_transcript_orfs,
)


@dataclass(frozen=True, slots=True)
class BenchmarkMetricRow:
    """One standardized benchmark summary row for Markdown and TSV reporting."""

    benchmark: str
    slice_name: str
    outcome_dimension: str
    method: str
    total: int
    eligible: int
    unassessed: int
    resolved: int
    correct: int | None
    coverage: float | None
    abstention_rate: float | None
    accuracy_resolved: float | None
    error_resolved: float | None
    topk_recall: float | None
    magnitude_spearman: float | None
    ci_low: float | None
    ci_high: float | None
    cluster_unit: str
    cluster_count: int
    notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        """Serialize this metric row to a flat dictionary for TSV/JSON export."""
        return {
            "benchmark": self.benchmark,
            "slice_name": self.slice_name,
            "outcome_dimension": self.outcome_dimension,
            "method": self.method,
            "total": self.total,
            "eligible": self.eligible,
            "unassessed": self.unassessed,
            "resolved": self.resolved,
            "correct": self.correct,
            "coverage": None if self.coverage is None else round(self.coverage, 4),
            "abstention_rate": None if self.abstention_rate is None else round(self.abstention_rate, 4),
            "accuracy_resolved": None if self.accuracy_resolved is None else round(self.accuracy_resolved, 4),
            "error_resolved": None if self.error_resolved is None else round(self.error_resolved, 4),
            "topk_recall": None if self.topk_recall is None else round(self.topk_recall, 4),
            "magnitude_spearman": None if self.magnitude_spearman is None else round(self.magnitude_spearman, 4),
            "ci_low": None if self.ci_low is None else round(self.ci_low, 4),
            "ci_high": None if self.ci_high is None else round(self.ci_high, 4),
            "cluster_unit": self.cluster_unit,
            "cluster_count": self.cluster_count,
            "notes": self.notes,
        }


@dataclass(frozen=True, slots=True)
class CuratedCheckResult:
    """Outcome of one of the 18 assay-specific curated checks."""

    check_id: str
    gene: str
    variant_or_construct: str
    transcript_version: str
    assay: str
    outcome_dimension: str
    expected_behavior: str
    observed_summary: str
    passed: bool
    keeps_uncertainty_or_negative_visible: bool
    citation: str

    def to_dict(self) -> dict[str, Any]:
        """Serialize this curated check result to a flat dictionary."""
        return {
            "check_id": self.check_id,
            "gene": self.gene,
            "variant_or_construct": self.variant_or_construct,
            "transcript_version": self.transcript_version,
            "assay": self.assay,
            "outcome_dimension": self.outcome_dimension,
            "expected_behavior": self.expected_behavior,
            "observed_summary": self.observed_summary,
            "passed": self.passed,
            "keeps_uncertainty_or_negative_visible": self.keeps_uncertainty_or_negative_visible,
            "citation": self.citation,
        }


@dataclass(frozen=True, slots=True)
class BenchmarkTranscriptCase:
    """One versioned transcript case for ORFdata evidence benchmarking."""

    transcript_id: str
    gene_id: str
    gene_name: str
    sequence: str
    transcript_version: str
    cds_start: int | None
    cds_end: int | None
    known_orf_starts: tuple[int, ...]
    known_orf_classes: tuple[str, ...]
    known_orf_codons: tuple[str, ...]
    evidence: tuple[StartEvidence, ...]
    study_group: str = "gencode_phase1"


def assign_grouped_split(group_id: str, *, holdout_fraction: float = 0.5) -> str:
    """Assign ``group_id`` deterministically to ``"held_out"`` or ``"development"``.

    All isoforms, genes, shared reference contexts, or studies mapped to the
    same ``group_id`` stay in the same split.
    """
    if not 0.0 < holdout_fraction < 1.0:
        raise ValueError("holdout_fraction must lie strictly between 0 and 1")
    digest = hashlib.sha256(str(group_id).encode("utf-8")).hexdigest()
    value = int(digest[:8], 16) / float(16**8)
    return "held_out" if value < holdout_fraction else "development"


def rank_values(values: Sequence[float]) -> list[float]:
    """Compute 1-based average ranks for Spearman correlation without SciPy."""
    n = len(values)
    indexed = sorted(enumerate(values), key=lambda pair: pair[1])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[indexed[k][0]] = avg_rank
        i = j + 1
    return ranks


def pearson_correlation(x: Sequence[float], y: Sequence[float]) -> float | None:
    """Compute Pearson product-moment correlation, or ``None`` if undefined."""
    n = len(x)
    if n < 2 or n != len(y):
        return None
    mx = sum(x) / n
    my = sum(y) / n
    num = sum((a - mx) * (b - my) for a, b in zip(x, y, strict=True))
    dx = math.sqrt(sum((a - mx) ** 2 for a in x))
    dy = math.sqrt(sum((b - my) ** 2 for b in y))
    if dx == 0.0 or dy == 0.0:
        return None
    return num / (dx * dy)


def spearman_rank_correlation(x: Sequence[float], y: Sequence[float]) -> float | None:
    """Compute exact Spearman rank correlation with average tie handling."""
    if len(x) < 2 or len(x) != len(y):
        return None
    return pearson_correlation(rank_values(x), rank_values(y))


def cluster_bootstrap_ci(
    cluster_outcomes: Mapping[str, Sequence[float]],
    *,
    n_boot: int = 500,
    seed: int = 20261221,
) -> tuple[float | None, float | None]:
    """Compute a deterministic 95% cluster-bootstrap confidence interval for a mean rate.

    Resamples clusters (genes, reference intervals, or reference contexts) with
    replacement so uncertainty reflects correlated observations sharing a
    reference locus or gene.
    """
    keys = sorted(k for k, vals in cluster_outcomes.items() if vals)
    if len(keys) < 2:
        return None, None
    sums = [sum(cluster_outcomes[k]) for k in keys]
    counts = [len(cluster_outcomes[k]) for k in keys]
    n_clusters = len(keys)
    rng = random.Random(seed)
    estimates: list[float] = []
    for _ in range(n_boot):
        tot_s = 0.0
        tot_c = 0
        for _ in range(n_clusters):
            idx = rng.randrange(n_clusters)
            tot_s += sums[idx]
            tot_c += counts[idx]
        if tot_c > 0:
            estimates.append(tot_s / tot_c)
    if not estimates:
        return None, None
    estimates.sort()
    lo_idx = max(0, int(0.025 * len(estimates)))
    hi_idx = min(len(estimates) - 1, int(0.975 * len(estimates)))
    return estimates[lo_idx], estimates[hi_idx]


def check_noderer_context_overlap(windows_11nt: Sequence[str]) -> dict[str, Any]:
    """Audit overlap between evaluated 11-base windows and Noderer 2014 Table S2.

    Noderer et al. (2014) Table S2 exhaustively tabulates all 4^8 = 65,536
    unambiguous 11-base AUG contexts (``-6..-1 AUG +4..+5``) measured in a
    synthetic eGFP FACS-seq reporter. Every complete unambiguous AUG window is
    therefore present in Table S2 by lookup-table design, whereas transcript
    competition, gene identity, non-AUG codons, and paired outcomes are
    external to Table S2.
    """
    total = len(windows_11nt)
    scorable_aug = 0
    unique_scorable: set[str] = set()
    for w in windows_11nt:
        norm = w.upper().replace("U", "T")
        if len(norm) == 11 and norm[6:9] == "ATG" and all(b in "ACGT" for b in norm):
            scorable_aug += 1
            unique_scorable.add(norm)
    return {
        "evaluated_windows": total,
        "exact_noderer_table_matches": scorable_aug,
        "unique_11mer_aug_contexts": len(unique_scorable),
        "noderer_table_size": 65536,
        "note": (
            "Noderer Table S2 exhaustively covers all 65,536 synthetic 11-nt AUG flanks; "
            "transcript competition, multi-start routes, and endogenous/paired outcomes are out-of-sample."
        ),
    }


def make_rate_row(
    *,
    benchmark: str,
    slice_name: str,
    outcome_dimension: str,
    method: str,
    total: int,
    eligible: int,
    resolved: int,
    correct: int | None,
    cluster_hits: Mapping[str, Sequence[float]],
    cluster_unit: str,
    topk_recall: float | None = None,
    magnitude_spearman: float | None = None,
    notes: str = "",
    n_boot: int = 500,
) -> BenchmarkMetricRow:
    """Build a :class:`BenchmarkMetricRow` with derived coverage, abstention, error, and cluster CI."""
    unassessed = max(0, total - eligible)
    cov = (resolved / eligible) if eligible > 0 else None
    abst = (1.0 - cov) if cov is not None else None
    acc = (correct / resolved) if (correct is not None and resolved > 0) else None
    err = (1.0 - acc) if acc is not None else None
    ci_lo, ci_hi = cluster_bootstrap_ci(cluster_hits, n_boot=n_boot)
    cluster_count = sum(1 for v in cluster_hits.values() if v)
    return BenchmarkMetricRow(
        benchmark=benchmark,
        slice_name=slice_name,
        outcome_dimension=outcome_dimension,
        method=method,
        total=total,
        eligible=eligible,
        unassessed=unassessed,
        resolved=resolved,
        correct=correct,
        coverage=cov,
        abstention_rate=abst,
        accuracy_resolved=acc,
        error_resolved=err,
        topk_recall=topk_recall,
        magnitude_spearman=magnitude_spearman,
        ci_low=ci_lo,
        ci_high=ci_hi,
        cluster_unit=cluster_unit,
        cluster_count=cluster_count,
        notes=notes,
    )


def build_orfdata_cases_from_catalog(
    genome: Any,
    catalog: Any,
    *,
    transcript_version_label: str = "ensembl115",
    max_transcripts: int | None = None,
    include_general_coding_contigs: Sequence[str] = (),
) -> tuple[BenchmarkTranscriptCase, ...]:
    """Bind ORFdata catalogue records to versioned PyEnsembl transcripts for benchmarking."""
    by_tx: dict[str, list[Any]] = defaultdict(list)
    for rec in catalog.records:
        by_tx[rec.transcript_id].append(rec)

    cases: list[BenchmarkTranscriptCase] = []
    seen_tids: set[str] = set()
    tids = sorted(by_tx.keys())
    if max_transcripts is not None:
        tids = tids[:max_transcripts]

    for tid in tids:
        recs = by_tx[tid]
        try:
            tx = genome.transcript_by_id(tid)
        except ValueError:
            continue
        seq = getattr(tx, "sequence", None)
        if not seq:
            continue
        seq = str(seq).upper()
        bound = []
        for rec in recs:
            try:
                bound.append(rec.bind(tx))
            except Exception:
                continue
        if not bound:
            continue
        is_coding = bool(tx.is_protein_coding and tx.complete and tx.contains_start_codon)
        cds_start = tx.first_start_codon_spliced_offset if is_coding else None
        cds_end = (tx.last_stop_codon_spliced_offset + 1) if is_coding else None
        ev = evidence_from_transcript_orfs(bound)
        known_starts = tuple(sorted({b.start for b in bound}))
        known_classes = tuple(b.orf_type or b.cds_relation or "unknown" for b in bound)
        known_codons = tuple(b.start_codon or seq[b.start : b.start + 3] for b in bound)
        seen_tids.add(tx.id)
        cases.append(
            BenchmarkTranscriptCase(
                transcript_id=tx.id,
                gene_id=tx.gene_id,
                gene_name=tx.gene_name or tx.gene_id,
                sequence=seq,
                transcript_version=transcript_version_label,
                cds_start=cds_start,
                cds_end=cds_end,
                known_orf_starts=known_starts,
                known_orf_classes=known_classes,
                known_orf_codons=known_codons,
                evidence=ev,
                study_group=getattr(catalog, "source", "gencode_phase1") or "gencode_phase1",
            )
        )

    for contig in include_general_coding_contigs:
        for gene in genome.genes(contig=contig):
            if gene.biotype != "protein_coding":
                continue
            coding = [
                t
                for t in gene.transcripts
                if t.is_protein_coding and t.complete and t.contains_start_codon
            ]
            if not coding:
                continue
            tx = max(coding, key=lambda t: (len(t.protein_sequence or ""), t.id))
            if tx.id in seen_tids or not tx.sequence:
                continue
            seq = str(tx.sequence).upper()
            cds_start = tx.first_start_codon_spliced_offset
            cds_end = tx.last_stop_codon_spliced_offset + 1
            seen_tids.add(tx.id)
            cases.append(
                BenchmarkTranscriptCase(
                    transcript_id=tx.id,
                    gene_id=tx.gene_id,
                    gene_name=tx.gene_name or tx.gene_id,
                    sequence=seq,
                    transcript_version=transcript_version_label,
                    cds_start=cds_start,
                    cds_end=cds_end,
                    known_orf_starts=(),
                    known_orf_classes=(),
                    known_orf_codons=(),
                    evidence=(),
                    study_group=f"general_coding_chr{contig}",
                )
            )
    return tuple(cases)


def evaluate_orfdata_evidence(
    cases: Sequence[BenchmarkTranscriptCase],
    *,
    split: str = "held_out",
    extra_scorers: Sequence[SiteScorer] = (),
    n_boot: int = 500,
) -> dict[str, Any]:
    """Evaluate baselines and #258 on ORFdata annotated and experimentally supported starts.

    Keeps all isoforms of a gene in the same split via
    :func:`assign_grouped_split`. Masks held-out CDS starts and site-specific
    evidence in sequence-only tests, and evaluates annotation-informed and
    evidence-informed modes separately on identical eligible sets.
    """
    selected = [
        c
        for c in cases
        if split == "all" or assign_grouped_split(c.gene_id) == split
    ]

    # Separate slices:
    # 1. coding_with_ncorf (multi-start transcripts with annotated CDS + catalog ncORF)
    # 2. coding_general (protein-coding transcripts without catalog ncORF)
    # 3. noncoding_catalog (lncRNA / processed_transcript catalog ORFs, no CDS)
    slices: dict[str, list[BenchmarkTranscriptCase]] = {
        "coding_with_ncorf": [],
        "coding_general": [],
        "noncoding_catalog": [],
    }
    unassessed_non_aug_cds = 0
    unassessed_no_aug = 0
    codon_counts: dict[str, int] = defaultdict(int)
    class_counts: dict[str, int] = defaultdict(int)
    context_windows: list[str] = []

    for c in selected:
        for cod in c.known_orf_codons:
            codon_counts[cod] += 1
        for cls in c.known_orf_classes:
            class_counts[cls] += 1
        if c.cds_start is not None:
            cds_cod = c.sequence[c.cds_start : c.cds_start + 3]
            codon_counts[cds_cod] += 1
            if c.cds_start >= 6 and c.cds_start + 5 <= len(c.sequence):
                context_windows.append(c.sequence[c.cds_start - 6 : c.cds_start + 5])
            if cds_cod != "ATG":
                unassessed_non_aug_cds += 1
                continue
            if c.known_orf_starts:
                slices["coding_with_ncorf"].append(c)
            else:
                slices["coding_general"].append(c)
        elif c.known_orf_starts:
            slices["noncoding_catalog"].append(c)

    rows: list[BenchmarkMetricRow] = []

    for slice_name, slice_cases in slices.items():
        if not slice_cases:
            continue
        is_coding_slice = slice_name != "noncoding_catalog"
        method_names = [
            "first_aug",
            "longest_aug",
            "max_noderer",
            "orfdata_seq_only",
        ]
        if is_coding_slice:
            method_names.extend(["first_in_frame_aug", "orfdata_annotation_frame"])
        if slice_name in ("coding_with_ncorf", "noncoding_catalog"):
            method_names.append("orfdata_evidence_informed")

        # Track metrics on identical eligible transcripts per slice.
        elig_count = 0
        stats: dict[str, dict[str, Any]] = {
            m: {
                "resolved": 0,
                "correct_any": 0,
                "correct_cds": 0,
                "topk_any": 0,
                "multi_recalls": [],
                "cluster_any": defaultdict(list),
                "cluster_cds": defaultdict(list),
            }
            for m in method_names
        }

        for case in slice_cases:
            a_seq = predict_start_sites(
                TranscriptInput(
                    case.sequence,
                    transcript_id=case.transcript_id,
                    gene_name=case.gene_name,
                    five_prime_complete=True,
                    three_prime_complete=True,
                ),
                include_near_cognate=False,
                extra_scorers=extra_scorers,
            )
            augs = a_seq.aug_candidates()
            if not augs:
                unassessed_no_aug += 1
                continue
            elig_count += 1

            known_any = set(case.known_orf_starts)
            if case.cds_start is not None:
                known_any.add(case.cds_start)
            known_cds = {case.cds_start} if case.cds_start is not None else set()

            first_aug = augs[0].start_offset
            longest_aug = max(augs, key=lambda x: (x.aa_length, -x.start_offset)).start_offset
            scored = [x for x in augs if x.noderer_score and x.noderer_score.is_scored]
            max_nod = (
                max(
                    scored,
                    key=lambda x: (
                        x.noderer_score.value if x.noderer_score and x.noderer_score.value is not None else -1,
                        -x.start_offset,
                    ),
                ).start_offset
                if scored
                else None
            )
            seq_lead = a_seq.leading_initiation.primary_offset
            seq_front = tuple(
                dict.fromkeys(
                    ([seq_lead] if seq_lead is not None else [])
                    + list(a_seq.leading_initiation.alternative_offsets)
                )
            )
            seq_top5 = tuple(rc.start_offset for rc in a_seq.ranked_candidates[:5])

            preds: dict[str, tuple[int | None, tuple[int, ...]]] = {
                "first_aug": (first_aug, (first_aug,)),
                "longest_aug": (longest_aug, (longest_aug,)),
                "max_noderer": (max_nod, (max_nod,) if max_nod is not None else ()),
                "orfdata_seq_only": (seq_lead, seq_front or seq_top5),
            }

            if is_coding_slice:
                assert case.cds_start is not None
                in_frame_augs = [
                    x
                    for x in augs
                    if (x.start_offset - case.cds_start) % 3 == 0
                    and (case.cds_end is None or x.end_offset == case.cds_end)
                ]
                first_if = in_frame_augs[0].start_offset if in_frame_augs else None
                a_ann = predict_start_sites(
                    TranscriptInput(
                        case.sequence,
                        transcript_id=case.transcript_id,
                        gene_name=case.gene_name,
                        cds_start=case.cds_start,
                        cds_end=case.cds_end,
                        five_prime_complete=True,
                        three_prime_complete=True,
                    ),
                    include_near_cognate=False,
                    extra_scorers=extra_scorers,
                )
                ann_best = a_ann.frame_preserving.best_offset
                ann_top = tuple(
                    dict.fromkeys(
                        ([ann_best] if ann_best is not None else [])
                        + list(a_ann.frame_preserving.alternative_offsets)
                    )
                )
                preds["first_in_frame_aug"] = (first_if, (first_if,) if first_if is not None else ())
                preds["orfdata_annotation_frame"] = (ann_best, ann_top)

            if "orfdata_evidence_informed" in method_names:
                a_ev = predict_start_sites(
                    TranscriptInput(
                        case.sequence,
                        transcript_id=case.transcript_id,
                        gene_name=case.gene_name,
                        cds_start=case.cds_start,
                        cds_end=case.cds_end,
                        evidence=case.evidence,
                        five_prime_complete=True,
                        three_prime_complete=True,
                    ),
                    include_near_cognate=False,
                    extra_scorers=extra_scorers,
                )
                ev_lead = a_ev.leading_initiation.primary_offset
                ev_top = tuple(
                    dict.fromkeys(
                        ([ev_lead] if ev_lead is not None else [])
                        + list(a_ev.leading_initiation.alternative_offsets)
                    )
                )
                preds["orfdata_evidence_informed"] = (ev_lead, ev_top)

            for m in method_names:
                pred, topk = preds[m]
                st = stats[m]
                if pred is not None:
                    st["resolved"] += 1
                    hit_any = 1.0 if pred in known_any else 0.0
                    st["correct_any"] += int(hit_any)
                    st["cluster_any"][case.gene_id].append(hit_any)
                    if is_coding_slice:
                        hit_cds = 1.0 if pred in known_cds else 0.0
                        st["correct_cds"] += int(hit_cds)
                        st["cluster_cds"][case.gene_id].append(hit_cds)
                if any(x in known_any for x in topk):
                    st["topk_any"] += 1
                if len(known_any) >= 2:
                    rec_frac = len(known_any & set(topk)) / len(known_any)
                    st["multi_recalls"].append(rec_frac)

        for m in method_names:
            st = stats[m]
            use_cds = slice_name == "coding_general" or m in ("first_in_frame_aug", "orfdata_annotation_frame")
            outcome_dim = "site_and_frame_cds" if use_cds else "site_recovery_any_known"
            correct_val = st["correct_cds"] if use_cds else st["correct_any"]
            cluster_map = st["cluster_cds"] if use_cds else st["cluster_any"]
            topk_rate = (st["topk_any"] / elig_count) if elig_count > 0 else None
            multi_note = ""
            if st["multi_recalls"]:
                mean_multi = sum(st["multi_recalls"]) / len(st["multi_recalls"])
                multi_note = f"multi_start_mean_recall={mean_multi:.3f}"
            if slice_name == "coding_with_ncorf" and not use_cds and st["resolved"] > 0:
                cds_rate = st["correct_cds"] / st["resolved"]
                multi_note = (multi_note + "; " if multi_note else "") + f"cds_top1={cds_rate:.3f}"
            rows.append(
                make_rate_row(
                    benchmark="orfdata_evidence",
                    slice_name=slice_name,
                    outcome_dimension=outcome_dim,
                    method=m,
                    total=len(slice_cases),
                    eligible=elig_count,
                    resolved=st["resolved"],
                    correct=correct_val,
                    cluster_hits=cluster_map,
                    cluster_unit="gene_id",
                    topk_recall=topk_rate,
                    notes=multi_note,
                    n_boot=n_boot,
                )
            )

    return {
        "split": split,
        "selected_transcripts": len(selected),
        "unassessed_non_aug_cds": unassessed_non_aug_cds,
        "unassessed_no_aug": unassessed_no_aug,
        "codon_stratification": dict(sorted(codon_counts.items())),
        "orf_class_stratification": dict(sorted(class_counts.items())),
        "noderer_context_overlap": check_noderer_context_overlap(context_windows),
        "rows": rows,
    }


def evaluate_sample_screen(
    *,
    source_paths: Mapping[str, str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    n_boot: int = 500,
) -> dict[str, Any]:
    """Reproduce Sample et al. (GSE114002 / GSM3130443) SNV MRL rules and benchmark #258."""
    csv_path = resolve_benchmark_source(
        "sample_gsm3130443",
        source_paths=source_paths,
        cache_root=cache_root,
        download=download,
    )
    df = pd.read_csv(csv_path, low_memory=False)
    snv = df[df["library"] == "snv"].copy()
    norm = snv[snv["info4"] == "normal"]
    var = snv[snv["info4"] == "variant"]
    pairs = norm.merge(var, on="info2", suffixes=("_ref", "_alt"))

    egfp_stop = next(
        j
        for j in range(3, len(SAMPLE_EGFP_SEQUENCE) - 2, 3)
        if SAMPLE_EGFP_SEQUENCE[j : j + 3] in ("TAA", "TAG", "TGA")
    )
    main_pos = len(SAMPLE_LEADER_25NT) + 50
    main_end = main_pos + egfp_stop + 3
    full_len = main_pos + len(SAMPLE_EGFP_SEQUENCE)
    cmap = CoordinateMap.identity(full_len)
    stops = frozenset({"TAA", "TAG", "TGA"})

    def find_uorfs_simple(utr50: str) -> dict[int, tuple[str, int | None, str]]:
        seq = SAMPLE_LEADER_25NT + utr50 + SAMPLE_EGFP_SEQUENCE
        found: dict[int, tuple[str, int | None, str]] = {}
        for i in range(0, main_pos):
            if seq[i : i + 3] == "ATG":
                stop = None
                for j in range(i + 3, len(seq) - 2, 3):
                    if seq[j : j + 3] in stops:
                        stop = j
                        break
                in_frame = (main_pos - i) % 3 == 0
                if stop is not None and stop + 3 <= main_pos:
                    kind = "uorf"
                elif in_frame:
                    kind = "extension"
                else:
                    kind = "overlap"
                found[i] = (kind, stop, seq[max(0, i - 6) : i + 5])
        return found

    valid_pairs = 0
    intervals: set[str] = set()
    isolated_rules: dict[str, dict[str, Any]] = {
        "isolated_overlapping_uaug_gain": {"hits": 0, "total": 0, "clusters": defaultdict(list)},
        "isolated_overlapping_uaug_loss": {"hits": 0, "total": 0, "clusters": defaultdict(list)},
        "isolated_uorf_gain_or_loss": {"hits": 0, "total": 0, "clusters": defaultdict(list)},
        "isolated_extension_gain_repression_countercheck": {"hits": 0, "total": 0, "clusters": defaultdict(list)},
    }
    # Full-panel method comparisons on identical 1,941 eligible SNV pairs:
    panel_methods = ("compare_initiation", "uaug_count_baseline", "main_noderer_baseline")
    panel_stats: dict[str, dict[str, Any]] = {
        m: {"resolved": 0, "correct": 0, "clusters": defaultdict(list)}
        for m in panel_methods
    }
    mech_breakdown: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    context_windows: list[str] = []

    for row in pairs.to_dict("records"):
        a = row["utr_ref"]
        b = row["utr_alt"]
        if not isinstance(a, str) or not isinstance(b, str) or len(a) != 50 or len(b) != 50:
            continue
        if any(ch not in "ACGT" for ch in a + b):
            continue
        diffs = [i for i in range(50) if a[i] != b[i]]
        if len(diffs) != 1:
            continue
        rl_ref = float(row["rl_ref"])
        rl_alt = float(row["rl_alt"])
        if rl_ref <= 0 or rl_alt <= 0:
            continue
        valid_pairs += 1
        interval_id = str(row["info2"])
        intervals.add(interval_id)
        log2_fc = math.log2(rl_alt / rl_ref)
        seq_ref = SAMPLE_LEADER_25NT + a + SAMPLE_EGFP_SEQUENCE
        seq_alt = SAMPLE_LEADER_25NT + b + SAMPLE_EGFP_SEQUENCE
        context_windows.append(seq_ref[main_pos - 6 : main_pos + 5])

        # Isolated mechanistic rules from #259:
        seq_pos = len(SAMPLE_LEADER_25NT) + diffs[0]
        o_ref = find_uorfs_simple(a)
        o_alt = find_uorfs_simple(b)
        if not (main_pos - 6 <= seq_pos <= main_pos + 4):
            gained = sorted(set(o_alt) - set(o_ref))
            lost = sorted(set(o_ref) - set(o_alt))
            shared = sorted(set(o_ref) & set(o_alt))
            if not any(o_ref[p] != o_alt[p] for p in shared) and len(gained) + len(lost) == 1:
                if len(gained) == 1:
                    kind = o_alt[gained[0]][0]
                    if kind == "overlap":
                        ok = 1.0 if log2_fc < 0 else 0.0
                        isolated_rules["isolated_overlapping_uaug_gain"]["total"] += 1
                        isolated_rules["isolated_overlapping_uaug_gain"]["hits"] += int(ok)
                        isolated_rules["isolated_overlapping_uaug_gain"]["clusters"][interval_id].append(ok)
                    elif kind == "uorf":
                        ok = 1.0 if log2_fc < 0 else 0.0
                        isolated_rules["isolated_uorf_gain_or_loss"]["total"] += 1
                        isolated_rules["isolated_uorf_gain_or_loss"]["hits"] += int(ok)
                        isolated_rules["isolated_uorf_gain_or_loss"]["clusters"][interval_id].append(ok)
                    elif kind == "extension":
                        ok = 1.0 if log2_fc < 0 else 0.0
                        isolated_rules["isolated_extension_gain_repression_countercheck"]["total"] += 1
                        isolated_rules["isolated_extension_gain_repression_countercheck"]["hits"] += int(ok)
                        isolated_rules["isolated_extension_gain_repression_countercheck"]["clusters"][interval_id].append(ok)
                else:
                    kind = o_ref[lost[0]][0]
                    if kind == "overlap":
                        ok = 1.0 if log2_fc > 0 else 0.0
                        isolated_rules["isolated_overlapping_uaug_loss"]["total"] += 1
                        isolated_rules["isolated_overlapping_uaug_loss"]["hits"] += int(ok)
                        isolated_rules["isolated_overlapping_uaug_loss"]["clusters"][interval_id].append(ok)
                    elif kind == "uorf":
                        ok = 1.0 if log2_fc > 0 else 0.0
                        isolated_rules["isolated_uorf_gain_or_loss"]["total"] += 1
                        isolated_rules["isolated_uorf_gain_or_loss"]["hits"] += int(ok)
                        isolated_rules["isolated_uorf_gain_or_loss"]["clusters"][interval_id].append(ok)

        # Baseline 1: naive uAUG count change (treats every upstream AUG gain as repressive).
        delta_uaug = len(o_alt) - len(o_ref)
        if delta_uaug != 0:
            pred_inc = delta_uaug < 0
            ok = 1.0 if ((pred_inc and log2_fc > 0) or (not pred_inc and log2_fc < 0)) else 0.0
            panel_stats["uaug_count_baseline"]["resolved"] += 1
            panel_stats["uaug_count_baseline"]["correct"] += int(ok)
            panel_stats["uaug_count_baseline"]["clusters"][interval_id].append(ok)

        # Baseline 2: main-AUG Noderer score delta alone.
        nr = predict_initiation_efficiency(seq_ref, main_pos)
        na = predict_initiation_efficiency(seq_alt, main_pos)
        if nr is not None and na is not None and na.efficiency != nr.efficiency:
            pred_inc = na.efficiency > nr.efficiency
            ok = 1.0 if ((pred_inc and log2_fc > 0) or (not pred_inc and log2_fc < 0)) else 0.0
            panel_stats["main_noderer_baseline"]["resolved"] += 1
            panel_stats["main_noderer_baseline"]["correct"] += int(ok)
            panel_stats["main_noderer_baseline"]["clusters"][interval_id].append(ok)

        # #258 compare_start_sites:
        cmp = compare_start_sites(
            TranscriptInput(seq_ref, cds_start=main_pos, cds_end=main_end, five_prime_complete=True, three_prime_complete=True),
            TranscriptInput(seq_alt, five_prime_complete=True, three_prime_complete=True),
            cmap,
            include_near_cognate=False,
        )
        out = cmp.canonical_output
        if out.direction in ("increased", "decreased"):
            ok = 1.0 if ((out.direction == "increased" and log2_fc > 0) or (out.direction == "decreased" and log2_fc < 0)) else 0.0
            panel_stats["compare_initiation"]["resolved"] += 1
            panel_stats["compare_initiation"]["correct"] += int(ok)
            panel_stats["compare_initiation"]["clusters"][interval_id].append(ok)
            mech_key = "+".join(out.mechanisms)
            mech_breakdown[mech_key][1] += 1
            mech_breakdown[mech_key][0] += int(ok)

    rows: list[BenchmarkMetricRow] = []
    for rule_name, info in isolated_rules.items():
        rows.append(
            make_rate_row(
                benchmark="sample_gse114002",
                slice_name=rule_name,
                outcome_dimension="ribosome_loading_direction",
                method="mechanistic_rule_reproduction",
                total=info["total"],
                eligible=info["total"],
                resolved=info["total"],
                correct=info["hits"],
                cluster_hits=info["clusters"],
                cluster_unit="reference_interval",
                notes="Negative countercheck (extension != repression)"
                if "extension" in rule_name
                else "Isolated SNV rule reproduction",
                n_boot=n_boot,
            )
        )
    for m in panel_methods:
        st = panel_stats[m]
        rows.append(
            make_rate_row(
                benchmark="sample_gse114002",
                slice_name="all_snv_pairs",
                outcome_dimension="ribosome_loading_direction",
                method=m,
                total=valid_pairs,
                eligible=valid_pairs,
                resolved=st["resolved"],
                correct=st["correct"],
                cluster_hits=st["clusters"],
                cluster_unit="reference_interval",
                notes="Same eligible 1,941 SNV pairs across methods",
                n_boot=n_boot,
            )
        )
    return {
        "valid_pairs": valid_pairs,
        "reference_intervals": len(intervals),
        "isolated_rules": {k: (v["hits"], v["total"]) for k, v in isolated_rules.items()},
        "mechanism_breakdown": {k: tuple(v) for k, v in sorted(mech_breakdown.items(), key=lambda x: -x[1][1])},
        "noderer_context_overlap": check_noderer_context_overlap(context_windows),
        "rows": rows,
    }


def evaluate_sample_multi_uaug_flux(
    *,
    source_paths: Mapping[str, str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    split: str = "held_out",
    min_total_reads: int = 100,
    params: ScanningFluxParams = ScanningFluxParams(),
) -> dict[str, Any]:
    """Benchmark exploratory scanning flux on Sample et al. human 5' UTRs grouped by gene.

    Evaluates :func:`~orfdata.translation_initiation.simulate_scanning_flux` against simple
    baselines (``neg_uaug_count``, ``main_noderer``, ``flux_main_only``,
    ``flux_no_reinit``) across single- and multi-uAUG human 5' UTR leaders
    from Sample et al. (GSE114002 / GSM3130443 ``library == "human_utrs"``),
    reporting Spearman rank correlation and Pearson correlation against
    measured mean ribosome load (``rl``).

    Parameters
    ----------
    source_paths : mapping of str to path, optional
        Optional local file override keyed by ``"sample_gsm3130443"``.
    cache_root : str or os.PathLike, optional
        Optional ORFdata cache root override.
    download : bool, optional
        If ``True``, fetch ``sample_gsm3130443`` via :class:`~orfdata.SourceStore`.
    split : {"held_out", "train", "all"}, optional
        Deterministic gene-grouped split via :func:`assign_grouped_split`
        (default ``"held_out"``).
    min_total_reads : int, optional
        Minimum read-count filter on Sample ``total`` column (default ``100``).
    params : ScanningFluxParams, optional
        Scanning-flux model parameters.

    Returns
    -------
    dict of str to Any
        Per-slice correlations, counts, and :class:`BenchmarkMetricRow` entries.
    """
    path = resolve_benchmark_source(
        "sample_gsm3130443",
        source_paths=source_paths,
        cache_root=cache_root,
        download=download,
    )
    df = pd.read_csv(path, compression="gzip", low_memory=False)
    human = df[
        (df["library"] == "human_utrs")
        & df["utr"].notna()
        & df["rl"].notna()
        & (df["total"] >= min_total_reads)
    ].copy()

    main_pos = len(SAMPLE_LEADER_25NT) + 50
    egfp_stop_rel = next(
        p for p in range(3, len(SAMPLE_EGFP_SEQUENCE) - 2, 3)
        if SAMPLE_EGFP_SEQUENCE[p : p + 3] in ("TAA", "TAG", "TGA")
    )
    cds_end = main_pos + egfp_stop_rel + 3
    no_reinit_params = ScanningFluxParams(
        capture_scale=params.capture_scale,
        max_capture=params.max_capture,
        reinit_max=0.0,
        reinit_length_scale_aa=params.reinit_length_scale_aa,
        reinit_spacing_scale_nt=params.reinit_spacing_scale_nt,
        reinit_max_aa=params.reinit_max_aa,
        fallback_kozak_efficiencies=params.fallback_kozak_efficiencies,
    )

    records: list[dict[str, Any]] = []
    for row in human[["utr", "rl", "info1"]].to_dict("records"):
        utr = str(row["utr"]).upper().replace("U", "T")
        if len(utr) != 50 or any(b not in "ACGT" for b in utr):
            continue
        gene = str(row["info1"]) if pd.notna(row["info1"]) else utr
        if split != "all" and assign_grouped_split(gene) != split:
            continue
        seq = SAMPLE_LEADER_25NT + utr + SAMPLE_EGFP_SEQUENCE
        assessment = predict_start_sites(
            seq,
            cds_start=main_pos,
            cds_end=cds_end,
            five_prime_complete=True,
            three_prime_complete=True,
            include_near_cognate=False,
        )
        uaug_count = sum(1 for c in assessment.candidates if c.is_aug and c.start_offset < main_pos)
        main_cand = assessment.candidate_at(main_pos)
        main_nod = (
            float(main_cand.noderer_score.value)
            if main_cand is not None
            and main_cand.noderer_score is not None
            and main_cand.noderer_score.is_scored
            and main_cand.noderer_score.value is not None
            else 80.0
        )
        flux_full = simulate_scanning_flux(assessment, params=params)
        flux_nr = simulate_scanning_flux(assessment, params=no_reinit_params)
        records.append(
            {
                "gene": gene,
                "rl": float(row["rl"]),
                "uaug_count": uaug_count,
                "neg_uaug": -float(uaug_count),
                "main_noderer": main_nod,
                "flux_frame": float(flux_full.canonical_frame_flux or 0.0),
                "flux_main_only": float(flux_full.canonical_cds_flux or 0.0),
                "flux_no_reinit": float(flux_nr.canonical_frame_flux or 0.0),
            }
        )

    slices = (
        ("human_utrs_all", records),
        ("human_utrs_uaug_ge1", [r for r in records if r["uaug_count"] >= 1]),
        ("human_utrs_uaug_eq1", [r for r in records if r["uaug_count"] == 1]),
        ("human_utrs_uaug_ge2", [r for r in records if r["uaug_count"] >= 2]),
        ("human_utrs_uaug_ge3", [r for r in records if r["uaug_count"] >= 3]),
    )
    methods = (
        ("neg_uaug_count", "neg_uaug"),
        ("main_noderer", "main_noderer"),
        ("exploratory_flux_main_only", "flux_main_only"),
        ("exploratory_flux_no_reinit", "flux_no_reinit"),
        ("exploratory_scanning_flux", "flux_frame"),
    )

    rows: list[BenchmarkMetricRow] = []
    slice_summary: dict[str, dict[str, Any]] = {}
    for slice_name, subset in slices:
        if not subset:
            continue
        y = [r["rl"] for r in subset]
        n_genes = len({r["gene"] for r in subset})
        s_info: dict[str, Any] = {"n": len(subset), "genes": n_genes, "methods": {}}
        for method_name, field in methods:
            xs = [r[field] for r in subset]
            rho = spearman_rank_correlation(xs, y)
            pear = pearson_correlation(xs, y)
            s_info["methods"][method_name] = {"spearman_rho": rho, "pearson_r": pear}
            rows.append(
                BenchmarkMetricRow(
                    benchmark="sample_multi_uaug_flux",
                    slice_name=slice_name,
                    outcome_dimension="ribosome_loading_magnitude",
                    method=method_name,
                    total=len(subset),
                    eligible=len(subset),
                    unassessed=0,
                    resolved=len(subset),
                    correct=None,
                    coverage=1.0,
                    abstention_rate=0.0,
                    accuracy_resolved=None,
                    error_resolved=None,
                    topk_recall=None,
                    magnitude_spearman=rho,
                    ci_low=None,
                    ci_high=None,
                    cluster_unit="gene_id",
                    cluster_count=n_genes,
                    notes=(
                        f"split={split}; pearson_r={pear:.3f}"
                        if pear is not None
                        else f"split={split}; constant predictor"
                    ),
                )
            )
        slice_summary[slice_name] = s_info

    return {
        "split": split,
        "evaluated_utrs": len(records),
        "params": params.to_dict(),
        "slices": slice_summary,
        "rows": rows,
    }


def evaluate_ambrosini_screen(
    *,
    source_paths: Mapping[str, str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    n_boot: int = 500,
) -> dict[str, Any]:
    """Reproduce Ambrosini et al. (GSE210035) protein reporter metrics and benchmark #258."""
    counts_path = resolve_benchmark_source(
        "ambrosini_counts",
        source_paths=source_paths,
        cache_root=cache_root,
        download=download,
    )
    fasta_path = resolve_benchmark_source(
        "ambrosini_fasta",
        source_paths=source_paths,
        cache_root=cache_root,
        download=download,
    )
    raw = pd.read_csv(counts_path, sep="\t")
    for lib in ("A", "B"):
        cols = [f"gate{i}_{lib}" for i in range(1, 5)]
        raw[f"tot_{lib}"] = raw[cols].sum(axis=1)
        col_sums = raw[cols].sum(axis=0)
        norm = raw[cols].div(col_sums, axis=1)
        norm_sum = norm.sum(axis=1)
        raw[f"wmg_{lib}"] = (
            norm[cols[0]] * 1.0
            + norm[cols[1]] * 2.0
            + norm[cols[2]] * 3.0
            + norm[cols[3]] * 4.0
        ) / norm_sum
    raw_map = raw.set_index("library_sequences").to_dict("index")

    wt_by_gene: dict[str, str] = {}
    entries: list[tuple[str, str]] = []
    opener: Callable[..., Any] = gzip.open if str(fasta_path).endswith(".gz") else open
    with opener(fasta_path, "rt") as handle:
        header: str | None = None
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:]
            elif header is not None:
                seq = line.upper()
                entries.append((header, seq))
                if "_" not in header:
                    wt_by_gene[header] = seq
                header = None

    seen_pairs: set[tuple[str, str]] = set()
    records: list[dict[str, Any]] = []
    context_windows: list[str] = []
    # Fixed EGFP tail after the 11-mer so compare_start_sites sees a stopped complete ORF.
    tail = "CCCGGGAAATAA"
    cmap_amb = CoordinateMap.identity(len(AMBROSINI_UPSTREAM_PREFIX) + 11 + len(tail))

    for header, alt_seq in entries:
        if "_" not in header:
            continue
        parts = header.split("_")
        gene, ref_seq = parts[0], parts[1].upper()
        if wt_by_gene.get(gene) != ref_seq:
            continue
        if len(ref_seq) != 11 or len(alt_seq) != 11:
            continue
        if ref_seq[4:7] != "ATG" or alt_seq[4:7] != "ATG" or ref_seq == alt_seq:
            continue
        if (ref_seq, alt_seq) in seen_pairs:
            continue
        r_ref = raw_map.get(ref_seq)
        r_alt = raw_map.get(alt_seq)
        if r_ref is None or r_alt is None:
            continue
        if min(r_ref["tot_A"], r_ref["tot_B"], r_alt["tot_A"], r_alt["tot_B"]) <= 0:
            continue
        seen_pairs.add((ref_seq, alt_seq))
        d_a = float(r_alt["wmg_A"] - r_ref["wmg_A"])
        d_b = float(r_alt["wmg_B"] - r_ref["wmg_B"])
        d_mean = 0.5 * (d_a + d_b)
        diffs = tuple(i for i in range(11) if ref_seq[i] != alt_seq[i])
        ref_full = AMBROSINI_UPSTREAM_PREFIX + ref_seq + tail
        alt_full = AMBROSINI_UPSTREAM_PREFIX + alt_seq + tail
        context_windows.append(ref_full[:11])
        s_ref = predict_initiation_efficiency(ref_full, 6)
        s_alt = predict_initiation_efficiency(alt_full, 6)
        assert s_ref is not None and s_alt is not None
        delta_nod = s_alt.efficiency - s_ref.efficiency
        ci_sep = (s_alt.lower_bound > s_ref.upper_bound) or (s_ref.lower_bound > s_alt.upper_bound)
        cmp = compare_start_sites(
            TranscriptInput(ref_full, gene_name=gene, cds_start=6, cds_end=len(ref_full), five_prime_complete=True, three_prime_complete=True),
            TranscriptInput(alt_full, gene_name=gene, five_prime_complete=True, three_prime_complete=True),
            cmap_amb,
            include_near_cognate=False,
        )
        records.append(
            {
                "gene": gene,
                "ref_context": ref_seq,
                "alt_context": alt_seq,
                "d_a": d_a,
                "d_b": d_b,
                "d_mean": d_mean,
                "lib_agree": (d_a > 0) == (d_b > 0),
                "diffs": diffs,
                "single_kozak": len(diffs) == 1 and 0 <= diffs[0] <= 3,
                "upstream_only": all(i < 4 for i in diffs),
                "has_coding": any(i >= 7 for i in diffs),
                "delta_nod": delta_nod,
                "ci_sep": ci_sep,
                "model_direction": cmp.canonical_output.direction,
            }
        )

    slices: list[tuple[str, list[dict[str, Any]]]] = [
        ("all_aug_preserving_pairs", records),
        ("single_kozak_minus4_to_minus1", [r for r in records if r["single_kozak"]]),
        ("upstream_only_substitutions", [r for r in records if r["upstream_only"]]),
        ("coding_involving_plus4_to_plus7", [r for r in records if r["has_coding"]]),
    ]
    rows: list[BenchmarkMetricRow] = []
    for slice_name, subset in slices:
        if not subset:
            continue
        # Method 1: Noderer point-estimate sign (abstain only on exact ties)
        nod_res = 0
        nod_ok = 0
        nod_clusters: dict[str, list[float]] = defaultdict(list)
        # Method 2: #258 compare_start_sites (conservative CI-separated + coding-flank guard)
        mod_res = 0
        mod_ok = 0
        mod_clusters: dict[str, list[float]] = defaultdict(list)
        xs_nod: list[float] = []
        ys_prot: list[float] = []
        lib_agree_cnt = 0

        for r in subset:
            if r["lib_agree"]:
                lib_agree_cnt += 1
            xs_nod.append(float(r["delta_nod"]))
            ys_prot.append(float(r["d_mean"]))
            if r["delta_nod"] != 0:
                nod_res += 1
                ok = 1.0 if ((r["delta_nod"] > 0 and r["d_mean"] > 0) or (r["delta_nod"] < 0 and r["d_mean"] < 0)) else 0.0
                nod_ok += int(ok)
                nod_clusters[r["ref_context"]].append(ok)
            if r["model_direction"] in ("increased", "decreased"):
                mod_res += 1
                ok = 1.0 if ((r["model_direction"] == "increased" and r["d_mean"] > 0) or (r["model_direction"] == "decreased" and r["d_mean"] < 0)) else 0.0
                mod_ok += int(ok)
                mod_clusters[r["ref_context"]].append(ok)

        rho = spearman_rank_correlation(xs_nod, ys_prot)
        lib_rate = lib_agree_cnt / len(subset)
        tied_cnt = len(subset) - nod_res
        rows.append(
            make_rate_row(
                benchmark="ambrosini_gse210035",
                slice_name=slice_name,
                outcome_dimension="protein_output_direction_and_magnitude",
                method="noderer_point_direction",
                total=len(subset),
                eligible=len(subset),
                resolved=nod_res,
                correct=nod_ok,
                cluster_hits=nod_clusters,
                cluster_unit="reference_context",
                magnitude_spearman=rho,
                notes=f"tied={tied_cnt}; replicate_lib_agree={lib_agree_cnt}/{len(subset)} ({100*lib_rate:.1f}%)",
                n_boot=n_boot,
            )
        )
        rows.append(
            make_rate_row(
                benchmark="ambrosini_gse210035",
                slice_name=slice_name,
                outcome_dimension="protein_output_direction_and_magnitude",
                method="compare_initiation",
                total=len(subset),
                eligible=len(subset),
                resolved=mod_res,
                correct=mod_ok,
                cluster_hits=mod_clusters,
                cluster_unit="reference_context",
                magnitude_spearman=rho,
                notes="Conservative CI-separated upstream calls; coding-flank edits abstain",
                n_boot=n_boot,
            )
        )

    single_kozak = [r for r in records if r["single_kozak"]]
    sk_non_tied = [r for r in single_kozak if r["delta_nod"] != 0]
    sk_nod_agree = sum(
        1 for r in sk_non_tied if (r["delta_nod"] > 0) == (r["d_mean"] > 0)
    )
    sk_lib_agree = sum(1 for r in single_kozak if r["lib_agree"])
    return {
        "distinct_pairs": len(records),
        "reference_contexts": len({r["ref_context"] for r in records}),
        "single_kozak_total": len(single_kozak),
        "single_kozak_tied": len(single_kozak) - len(sk_non_tied),
        "single_kozak_non_tied": len(sk_non_tied),
        "single_kozak_noderer_agree": sk_nod_agree,
        "single_kozak_lib_agree": sk_lib_agree,
        "noderer_context_overlap": check_noderer_context_overlap(context_windows),
        "rows": rows,
    }


def coordinate_map_for_pair(ref_seq: str, alt_seq: str) -> CoordinateMap:
    """Build an exact base-origin :class:`CoordinateMap` for a single-edit pair."""
    if len(ref_seq) == len(alt_seq):
        return CoordinateMap.identity(len(ref_seq))
    prefix = 0
    limit = min(len(ref_seq), len(alt_seq))
    while prefix < limit and ref_seq[prefix] == alt_seq[prefix]:
        prefix += 1
    suffix = 0
    while (
        suffix < limit - prefix
        and ref_seq[len(ref_seq) - 1 - suffix] == alt_seq[len(alt_seq) - 1 - suffix]
    ):
        suffix += 1
    return CoordinateMap.from_edits(
        len(ref_seq),
        [(prefix, len(ref_seq) - suffix, len(alt_seq) - suffix - prefix)],
    )


def evaluate_plassmeyer_screen(
    *,
    source_paths: Mapping[str, str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    n_boot: int = 500,
) -> dict[str, Any]:
    """Reproduce Plassmeyer et al. (PMC12859497) polysome-vs-luciferase and short-vs-full benchmarks."""
    mmc2 = resolve_benchmark_source("plassmeyer_mmc2", source_paths=source_paths, cache_root=cache_root, download=download)
    mmc3 = resolve_benchmark_source("plassmeyer_mmc3", source_paths=source_paths, cache_root=cache_root, download=download)
    mmc4 = resolve_benchmark_source("plassmeyer_mmc4", source_paths=source_paths, cache_root=cache_root, download=download)

    s13 = pd.read_excel(mmc2, sheet_name="S1.3 MPRA Library Variants")
    s24 = pd.read_excel(mmc3, sheet_name="S2.4 Polysome-Total RNA Enrichm")
    s3 = pd.read_excel(mmc4, sheet_name="S3 Luciferase Reporter Assay")

    # Audit native main AUG presence in design windows (never pad clipped inputs!).
    total_panel = len(s13)
    native_aug_in_window = 0
    for row in s13.to_dict("records"):
        seq = str(row["RefSequence"]).upper()
        pos = row["FinalATGPos"]
        if pd.notna(pos):
            idx = int(pos) - 1
            if 0 <= idx <= len(seq) - 3 and seq[idx : idx + 3] == "ATG":
                native_aug_in_window += 1

    # Contrast HEK polysome/total RNA (S2.4, occupancy) vs luciferase (S3, protein output) on matched SeqID.
    merged51 = s3.merge(s24, on="SeqID", suffixes=("_luc", "_mpra")).merge(s13, on="SeqID")
    mpra_vals = [float(x) for x in merged51["logFC"]]
    luc_vals = [float(x) for x in merged51["LFC"]]
    assay_agree = sum(1 for a, b in zip(mpra_vals, luc_vals, strict=True) if (a > 0) == (b > 0))
    assay_spearman = spearman_rank_correlation(mpra_vals, luc_vals)

    # Evaluate compare_start_sites on BOTH short clipped constructs AND full leaders (SequenceOI/AltSequenceOI)
    # against BOTH endpoints independently (polysome occupancy vs luciferase protein output).
    short_occ_res = short_occ_ok = 0
    short_luc_res = short_luc_ok = 0
    full_occ_res = full_occ_ok = 0
    full_luc_res = full_luc_ok = 0
    short_occ_cl: dict[str, list[float]] = defaultdict(list)
    short_luc_cl: dict[str, list[float]] = defaultdict(list)
    full_occ_cl: dict[str, list[float]] = defaultdict(list)
    full_luc_cl: dict[str, list[float]] = defaultdict(list)
    short_eligible = 0
    full_eligible = 0

    merged_records = merged51.to_dict("records")
    for row in merged_records:
        gene = str(row["SYMBOL_luc"])
        mpra_fc = float(row["logFC"])
        luc_fc = float(row["LFC"])

        # Short construct (never pad clipped 5'/3' ends!)
        s_ref = str(row["RefSequence"]).upper()
        s_alt = str(row["AltSequence"]).upper()
        pos = row["FinalATGPos"]
        s_cds = None
        if pd.notna(pos):
            idx = int(pos) - 1
            if 0 <= idx <= len(s_ref) - 3 and s_ref[idx : idx + 3] == "ATG":
                s_cds = idx
        if s_cds is not None and all(b in "ACGT" for b in s_ref + s_alt):
            short_eligible += 1
            cmp_s = compare_start_sites(
                TranscriptInput(s_ref, gene_name=gene, cds_start=s_cds, five_prime_complete=False, three_prime_complete=False),
                TranscriptInput(s_alt, gene_name=gene, five_prime_complete=False, three_prime_complete=False),
                coordinate_map_for_pair(s_ref, s_alt),
                include_near_cognate=False,
            )
            d = cmp_s.canonical_output.direction
            if d in ("increased", "decreased"):
                short_occ_res += 1
                ok_occ = 1.0 if ((d == "increased" and mpra_fc > 0) or (d == "decreased" and mpra_fc < 0)) else 0.0
                short_occ_ok += int(ok_occ)
                short_occ_cl[gene].append(ok_occ)

                short_luc_res += 1
                ok_luc = 1.0 if ((d == "increased" and luc_fc > 0) or (d == "decreased" and luc_fc < 0)) else 0.0
                short_luc_ok += int(ok_luc)
                short_luc_cl[gene].append(ok_luc)

        # Full leader construct (SequenceOI / AltSequenceOI)
        f_ref = str(row["SequenceOI"]).upper() if pd.notna(row["SequenceOI"]) else ""
        f_alt = str(row["AltSequenceOI"]).upper() if pd.notna(row["AltSequenceOI"]) else ""
        f_pos = row["RelCodingStart"]
        f_cds = None
        if f_ref and pd.notna(f_pos):
            # RelCodingStart is 1-based in S1.3; check 0-based (idx - 1) and exact idx cleanly.
            raw_idx = int(f_pos)
            for cand_idx in (raw_idx - 1, raw_idx):
                if 0 <= cand_idx <= len(f_ref) - 3 and f_ref[cand_idx : cand_idx + 3] == "ATG":
                    f_cds = cand_idx
                    break
        if f_cds is not None and f_alt and all(b in "ACGT" for b in f_ref + f_alt):
            full_eligible += 1
            cmp_f = compare_start_sites(
                TranscriptInput(f_ref, gene_name=gene, cds_start=f_cds, five_prime_complete=True),
                TranscriptInput(f_alt, gene_name=gene, five_prime_complete=True),
                coordinate_map_for_pair(f_ref, f_alt),
                include_near_cognate=False,
            )
            d = cmp_f.canonical_output.direction
            if d in ("increased", "decreased"):
                full_occ_res += 1
                ok_occ = 1.0 if ((d == "increased" and mpra_fc > 0) or (d == "decreased" and mpra_fc < 0)) else 0.0
                full_occ_ok += int(ok_occ)
                full_occ_cl[gene].append(ok_occ)

                full_luc_res += 1
                ok_luc = 1.0 if ((d == "increased" and luc_fc > 0) or (d == "decreased" and luc_fc < 0)) else 0.0
                full_luc_ok += int(ok_luc)
                full_luc_cl[gene].append(ok_luc)

    assay_clusters: dict[str, list[float]] = defaultdict(list)
    for row in merged_records:
        gene = str(row["SYMBOL_luc"])
        assay_clusters[gene].append(1.0 if (float(row["logFC"]) > 0) == (float(row["LFC"]) > 0) else 0.0)

    rows = [
        make_rate_row(
            benchmark="plassmeyer_pmc12859497",
            slice_name="mpra_polysome_vs_luciferase_51",
            outcome_dimension="occupancy_vs_protein_concordance",
            method="assay_cross_comparison",
            total=len(merged51),
            eligible=len(merged51),
            resolved=len(merged51),
            correct=assay_agree,
            cluster_hits=assay_clusters,
            cluster_unit="gene",
            magnitude_spearman=assay_spearman,
            notes=f"native_aug_in_1507_design_windows={native_aug_in_window}/{total_panel}",
            n_boot=n_boot,
        ),
        make_rate_row(
            benchmark="plassmeyer_pmc12859497",
            slice_name="short_constructs_51",
            outcome_dimension="ribosome_loading_direction",
            method="compare_initiation",
            total=len(merged51),
            eligible=short_eligible,
            resolved=short_occ_res,
            correct=short_occ_ok,
            cluster_hits=short_occ_cl,
            cluster_unit="gene",
            notes="Clipped short constructs (no padding); unassessed lack native AUG in window",
            n_boot=n_boot,
        ),
        make_rate_row(
            benchmark="plassmeyer_pmc12859497",
            slice_name="short_constructs_51",
            outcome_dimension="protein_output_direction",
            method="compare_initiation",
            total=len(merged51),
            eligible=short_eligible,
            resolved=short_luc_res,
            correct=short_luc_ok,
            cluster_hits=short_luc_cl,
            cluster_unit="gene",
            notes="Clipped short constructs evaluated against luciferase protein reporter",
            n_boot=n_boot,
        ),
        make_rate_row(
            benchmark="plassmeyer_pmc12859497",
            slice_name="full_leaders_51",
            outcome_dimension="ribosome_loading_direction",
            method="compare_initiation",
            total=len(merged51),
            eligible=full_eligible,
            resolved=full_occ_res,
            correct=full_occ_ok,
            cluster_hits=full_occ_cl,
            cluster_unit="gene",
            notes="Full transcript leaders (SequenceOI) evaluated against HEK polysome/total RNA",
            n_boot=n_boot,
        ),
        make_rate_row(
            benchmark="plassmeyer_pmc12859497",
            slice_name="full_leaders_51",
            outcome_dimension="protein_output_direction",
            method="compare_initiation",
            total=len(merged51),
            eligible=full_eligible,
            resolved=full_luc_res,
            correct=full_luc_ok,
            cluster_hits=full_luc_cl,
            cluster_unit="gene",
            notes="Full transcript leaders (SequenceOI) evaluated against luciferase protein reporter",
            n_boot=n_boot,
        ),
    ]
    return {
        "panel_total": total_panel,
        "native_aug_in_window": native_aug_in_window,
        "selected_pairs": len(merged51),
        "polysome_vs_luciferase_agree": assay_agree,
        "polysome_vs_luciferase_spearman": assay_spearman,
        "rows": rows,
    }


def evaluate_diaz_de_arce_non_aug(
    *,
    source_paths: Mapping[str, str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
) -> dict[str, Any]:
    """Evaluate Kozak key-position context stratification across Diaz de Arce et al. non-AUG starts."""
    path = resolve_benchmark_source(
        "diaz_de_arce_supp",
        source_paths=source_paths,
        cache_root=cache_root,
        download=download,
    )
    if str(path).endswith(".zip"):
        with zipfile.ZipFile(path) as zf:
            df = pd.read_csv(zf.open("nar-01911-h-2017-File009.txt"), sep="\t")
    else:
        df = pd.read_csv(path, sep="\t")

    per_codon: dict[str, dict[str, Any]] = {}
    rows: list[BenchmarkMetricRow] = []
    for codon_rna, grp in df.groupby(df["TIS Sequence"].str.slice(4, 7)):
        codon_str = str(codon_rna)
        by_k: dict[int, list[float]] = {0: [], 1: [], 2: []}
        ks: list[float] = []
        effs: list[float] = []
        for seq_8, eff in zip(grp["TIS Sequence"], grp["TIS Efficiency"], strict=True):
            # 8-mer is [-4,-3,-2,-1] + codon[+1,+2,+3] + [+4]
            kz = score_kozak(str(seq_8).upper().replace("U", "T"), 4)
            k = kz.key_positions_matching
            val = float(eff)
            by_k[k].append(val)
            ks.append(float(k))
            effs.append(val)
        med = {
            k: (sorted(v)[len(v) // 2] if v else None)
            for k, v in by_k.items()
        }
        rho = spearman_rank_correlation(ks, effs)
        fold_2_vs_0 = (
            (med[2] / med[0])
            if (med[2] is not None and med[0] is not None and med[0] > 0)
            else None
        )
        per_codon[codon_str] = {
            "count": len(effs),
            "median_k0": med[0],
            "median_k1": med[1],
            "median_k2": med[2],
            "fold_k2_vs_k0": None if fold_2_vs_0 is None else round(fold_2_vs_0, 2),
            "spearman_kozak_matches": None if rho is None else round(rho, 4),
        }
        rows.append(
            BenchmarkMetricRow(
                benchmark="diaz_de_arce_pmc5778536",
                slice_name=f"codon_{codon_str}",
                outcome_dimension="non_aug_context_efficiency",
                method="kozak_key_matches",
                total=len(effs),
                eligible=len(effs),
                unassessed=0,
                resolved=len(effs),
                correct=None,
                coverage=1.0,
                abstention_rate=0.0,
                accuracy_resolved=None,
                error_resolved=None,
                topk_recall=None,
                magnitude_spearman=rho,
                ci_low=None,
                ci_high=None,
                cluster_unit="context_8mer",
                cluster_count=len(effs),
                notes=(
                    f"med(k=0)={med[0]}, med(k=1)={med[1]}, med(k=2)={med[2]}, "
                    f"fold(2/0)={None if fold_2_vs_0 is None else round(fold_2_vs_0, 2)}"
                ),
            )
        )
    return {
        "total_contexts": len(df),
        "per_codon": per_codon,
        "rows": rows,
    }


def evaluate_curated_controls(
    controls_payload: Mapping[str, Any],
    *,
    titer_scorer: SiteScorer | None = None,
) -> tuple[CuratedCheckResult, ...]:
    """Run all 18 assay-specific curated checks on real Ensembl and Plassmeyer sequences.

    When ``titer_scorer`` is supplied (for example from
    :func:`~orfdata.translation_initiation.titer_site_scorer`), checks #01 (*MLH1* ``c.1A>G``)
    and #03 (*BRCA2* exon 2 skip) score competing starts directly with TITER
    rather than using the recorded #257 reference values.
    """
    tx = controls_payload["transcripts"]
    plass = controls_payload["plassmeyer_controls"]
    checks: list[CuratedCheckResult] = []

    # 1. MLH1 c.1A>G GFP reporter (Parsons et al. PMC4041856)
    mlh1 = tx["MLH1"]
    st, end, s_wt = mlh1["cds_start"], mlh1["cds_end"], mlh1["sequence"]
    s_mut = s_wt[:st] + "G" + s_wt[st + 1 :]
    ref_mlh1 = TranscriptInput(s_wt, transcript_id=mlh1["transcript_id"], gene_name="MLH1", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True)
    alt_mlh1 = TranscriptInput(s_mut, transcript_id=mlh1["transcript_id"] + ":c.1A>G", gene_name="MLH1", five_prime_complete=True, three_prime_complete=True)
    cmp_mlh1 = compare_start_sites(ref_mlh1, alt_mlh1, CoordinateMap.identity(len(s_wt)))

    def titer_mlh1_recorded(_seq: str, off: int, codon: str, _table: int) -> SiteScore | None:
        if codon != "ATG":
            return None
        if off == st + 88:
            return SiteScore("titer_context", 0.595583, "titer_context_score", provenance="issue257")
        if off == st + 102:
            return SiteScore("titer_context", 0.271155, "titer_context_score", provenance="issue257")
        return None

    mlh1_scorer = titer_scorer if titer_scorer is not None else titer_mlh1_recorded
    mlh1_titer_selects = bool(getattr(mlh1_scorer, "affects_selection", True))
    cmp_mlh1_titer = compare_start_sites(ref_mlh1, alt_mlh1, CoordinateMap.identity(len(s_wt)), extra_scorers=(mlh1_scorer,))
    titer_mlh1_expected = (
        cmp_mlh1_titer.leading_initiation.status == "unresolved_alternatives"
        if mlh1_titer_selects
        else cmp_mlh1_titer.leading_initiation.primary_offset == st + 102
    )
    ok1 = (
        cmp_mlh1.leading_initiation.primary_offset == st + 102
        and (st + 88) in cmp_mlh1.leading_initiation.alternative_offsets
        and cmp_mlh1.frame_preserving.best_offset == st + 102
        and cmp_mlh1.frame_preserving.residue_delta_n_term == -34
        and titer_mlh1_expected
        and bool(cmp_mlh1_titer.leading_initiation.model_conflicts)
    )
    checks.append(
        CuratedCheckResult(
            check_id="01_mlh1_c1ag_reporter",
            gene="MLH1",
            variant_or_construct="c.1A>G (GFP reporter)",
            transcript_version="ENST00000231790.6 (Ensembl 87)",
            assay="GFP_reporter",
            outcome_dimension="site_choice_and_frame",
            expected_behavior="Prefer c.103 (722 aa, dN=-34, Noderer 92) over c.89 (5 aa, Noderer 51); abstain with conflict if TITER (0.596 vs 0.271) is added",
            observed_summary=(
                f"noderer_lead={cmp_mlh1.leading_initiation.primary_offset} (c.103), "
                f"frame_dN={cmp_mlh1.frame_preserving.residue_delta_n_term}, "
                f"with_titer={cmp_mlh1_titer.leading_initiation.status}"
            ),
            passed=ok1,
            keeps_uncertainty_or_negative_visible=bool(cmp_mlh1_titer.leading_initiation.model_conflicts),
            citation="Parsons et al. (2015) PMC4041856",
        )
    )

    # 2. MLH1 c.1A>G cell-free negative experiment & MMR deficiency (Parsons et al.)
    neg_ev = StartEvidence(
        start_offset=st + 102,
        evidence_type="negative_experiment",
        source="Parsons2015",
        assay="cell_free_translation",
        condition="full_mutant_template_no_detectable_protein; forced_delta34_MMR_deficient",
        is_supporting=False,
    )
    rep_ev = StartEvidence(
        start_offset=st + 102,
        evidence_type="reporter_preferred",
        source="Parsons2015",
        assay="GFP_reporter",
        condition="reporter_fusion_construct",
        is_supporting=True,
    )
    alt_mlh1_ev = TranscriptInput(
        s_mut,
        transcript_id=mlh1["transcript_id"] + ":c.1A>G",
        gene_name="MLH1",
        cds_start=st,
        cds_end=end,
        evidence=(rep_ev, neg_ev),
        five_prime_complete=True,
        three_prime_complete=True,
    )
    ass_mlh1_ev = predict_start_sites(alt_mlh1_ev)
    cand_c103 = ass_mlh1_ev.candidate_at(st + 102)
    ok2 = (
        cand_c103 is not None
        and cand_c103.has_negative_experiment is True
        and "conflicting_negative_experiment_recorded" in ass_mlh1_ev.leading_initiation.reasons
    )
    checks.append(
        CuratedCheckResult(
            check_id="02_mlh1_c1ag_cell_free_negative",
            gene="MLH1",
            variant_or_construct="c.1A>G (cell-free + MMR)",
            transcript_version="ENST00000231790.6 (Ensembl 87)",
            assay="cell_free_translation_and_MMR",
            outcome_dimension="endogenous_production_and_function",
            expected_behavior="Keep explicit negative cell-free observation and MMR deficiency visible alongside reporter hypothesis",
            observed_summary=(
                f"has_negative={cand_c103.has_negative_experiment if cand_c103 else False}, "
                f"reasons={ass_mlh1_ev.leading_initiation.reasons}"
            ),
            passed=ok2,
            keeps_uncertainty_or_negative_visible=ok2,
            citation="Parsons et al. (2015) PMC4041856",
        )
    )

    # 3. BRCA2 c.67+3A>G exon 2 skipped (Parsons et al. PMC4041856)
    brca2 = tx["BRCA2"]
    e1_len, e2_len = brca2["exon_lengths"][0], brca2["exon_lengths"][1]
    s_b2_wt = brca2["sequence"]
    s_b2_alt = s_b2_wt[:e1_len] + s_b2_wt[e1_len + e2_len :]
    ref_b2 = TranscriptInput(s_b2_wt, transcript_id=brca2["transcript_id"], gene_name="BRCA2", cds_start=brca2["cds_start"], cds_end=brca2["cds_end"], five_prime_complete=True, three_prime_complete=True)
    alt_b2 = TranscriptInput(s_b2_alt, transcript_id=brca2["transcript_id"] + ":skip_ex2", gene_name="BRCA2", five_prime_complete=True, three_prime_complete=True)
    cm_b2 = CoordinateMap.from_edits(len(s_b2_wt), [(e1_len, e1_len + e2_len, 0)])
    cmp_b2 = compare_start_sites(ref_b2, alt_b2, cm_b2)
    c323_ref, c370_ref = brca2["cds_start"] + 322, brca2["cds_start"] + 369
    c323_alt, c370_alt = c323_ref - e2_len, c370_ref - e2_len

    def titer_brca2_recorded(_seq: str, off: int, codon: str, _table: int) -> SiteScore | None:
        if codon != "ATG":
            return None
        if off == c323_alt:
            return SiteScore("titer_context", 0.222911, "titer_context_score", provenance="issue257")
        if off == c370_alt:
            return SiteScore("titer_context", 0.325485, "titer_context_score", provenance="issue257")
        return None

    brca2_scorer = titer_scorer if titer_scorer is not None else titer_brca2_recorded
    brca2_titer_selects = bool(getattr(brca2_scorer, "affects_selection", True))
    cmp_b2_titer = compare_start_sites(ref_b2, alt_b2, cm_b2, extra_scorers=(brca2_scorer,))
    p323 = cmp_b2.pair_for_ref(c323_ref)
    p370 = cmp_b2.pair_for_ref(c370_ref)
    titer_b2_expected = (
        cmp_b2_titer.leading_initiation.status == "unresolved_alternatives"
        if brca2_titer_selects
        else cmp_b2_titer.leading_initiation.primary_offset == c323_alt
    )
    ok3 = (
        cmp_b2.leading_initiation.primary_offset == c323_alt
        and cmp_b2.frame_preserving.best_offset == c370_alt
        and cmp_b2.frame_preserving.residue_delta_n_term == -123
        and p323 is not None and p323.noderer_delta is not None and p323.noderer_delta.delta == 0 and p323.route_changed
        and p370 is not None and p370.noderer_delta is not None and p370.noderer_delta.delta == 0 and p370.route_changed
        and titer_b2_expected
        and bool(cmp_b2_titer.leading_initiation.model_conflicts)
    )
    checks.append(
        CuratedCheckResult(
            check_id="03_brca2_exon2_skip",
            gene="BRCA2",
            variant_or_construct="c.67+3A>G (exon 2 skipped)",
            transcript_version="ENST00000380152.7 (Ensembl 87)",
            assay="GFP_reporter",
            outcome_dimension="site_choice_vs_frame_preservation",
            expected_behavior="Site choice favors out-of-frame c.323 (Noderer 100) while frame preservation selects c.370 (dN=-123, Noderer 78); local scores unchanged, routes changed",
            observed_summary=(
                f"lead={cmp_b2.leading_initiation.primary_offset} (c.323), "
                f"frame={cmp_b2.frame_preserving.best_offset} (c.370, dN={cmp_b2.frame_preserving.residue_delta_n_term}), "
                f"with_titer={cmp_b2_titer.leading_initiation.status}"
            ),
            passed=ok3,
            keeps_uncertainty_or_negative_visible=bool(cmp_b2_titer.leading_initiation.model_conflicts),
            citation="Parsons et al. (2015) PMC4041856",
        )
    )

    # 4. ELANE start disruption preserves multiple shorter products
    elane = tx["ELANE"]
    st, end, seq = elane["cds_start"], elane["cds_end"], elane["sequence"]
    ref_el = TranscriptInput(seq, transcript_id=elane["transcript_id"], gene_name="ELANE", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True)
    cmp_el_loss = compare_start_sites(
        ref_el,
        TranscriptInput(seq[:st] + "G" + seq[st + 1 :], gene_name="ELANE", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    el_in_frame = {cmp_el_loss.frame_preserving.best_offset, *cmp_el_loss.frame_preserving.alternative_offsets}
    ok4 = {st + 129, st + 195, st + 459} <= el_in_frame
    checks.append(
        CuratedCheckResult(
            check_id="04_elane_start_disruption",
            gene="ELANE",
            variant_or_construct="c.1A>G (start disruption)",
            transcript_version="ENST00000263621 (Ensembl 115)",
            assay="immunoblot_and_iPSC_myelopoiesis",
            outcome_dimension="multiple_products",
            expected_behavior="Preserve multiple shorter in-frame products (Met44, Met66, Met154) after start disruption",
            observed_summary=f"best={cmp_el_loss.frame_preserving.best_offset}, alts={cmp_el_loss.frame_preserving.alternative_offsets[:4]}",
            passed=ok4,
            keeps_uncertainty_or_negative_visible=len(el_in_frame) >= 3,
            citation="Tidwell et al. (2014) Blood, PMC3901069",
        )
    )

    # 5. ELANE c.-3A>T retains full-length protein while weakening Kozak
    cmp_el_m3 = compare_start_sites(
        ref_el,
        TranscriptInput(seq[: st - 3] + "T" + seq[st - 2 :], gene_name="ELANE", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    ok5 = (
        cmp_el_m3.frame_preserving.status == "canonical_retained"
        and cmp_el_m3.frame_preserving.best_offset == st
        and cmp_el_m3.canonical_output.direction == "decreased"
        and (st + 129) in cmp_el_m3.frame_preserving.alternative_offsets
    )
    p_el_m3 = cmp_el_m3.pair_for_ref(st)
    el_nd = p_el_m3.noderer_delta if p_el_m3 is not None else None
    checks.append(
        CuratedCheckResult(
            check_id="05_elane_c_minus3_a_to_t",
            gene="ELANE",
            variant_or_construct="c.-3A>T",
            transcript_version="ENST00000263621 (Ensembl 115)",
            assay="immunoblot_and_reporter",
            outcome_dimension="frame_retention_and_output_direction",
            expected_behavior="Retain full-length canonical protein while weakening Kozak (104->89) and retaining shorter downstream products",
            observed_summary=(
                f"frame={cmp_el_m3.frame_preserving.status}, "
                f"output={cmp_el_m3.canonical_output.direction}, "
                f"noderer={el_nd.ref_value if el_nd else None}->{el_nd.alt_value if el_nd else None}"
            ),
            passed=ok5,
            keeps_uncertainty_or_negative_visible=True,
            citation="Tidwell et al. (2014) Blood, PMC3901069",
        )
    )

    # 6. IFNGR2 c.1A>G allows residual expression with exact non-AUG start unresolved
    ifngr2 = tx["IFNGR2"]
    st, end, seq = ifngr2["cds_start"], ifngr2["cds_end"], ifngr2["sequence"]
    cmp_if = compare_start_sites(
        TranscriptInput(seq, transcript_id=ifngr2["transcript_id"], gene_name="IFNGR2", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(seq[:st] + "G" + seq[st + 1 :], gene_name="IFNGR2", five_prime_complete=True, three_prime_complete=True, supported_non_aug_offsets=(st + 9,)),
        CoordinateMap.identity(len(seq)),
    )
    ok6 = (
        st in cmp_if.frame_preserving.proximal_non_aug_offsets
        and (st + 9) in cmp_if.frame_preserving.proximal_non_aug_offsets
        and "residual_non_aug_possible_unresolved" in cmp_if.canonical_output.mechanisms
        and cmp_if.canonical_output.direction == "decreased"
    )
    checks.append(
        CuratedCheckResult(
            check_id="06_ifngr2_c1ag_residual_non_aug",
            gene="IFNGR2",
            variant_or_construct="c.1A>G",
            transcript_version="ENST00000290219 (Ensembl 115)",
            assay="patient_cells_and_expression_rescue",
            outcome_dimension="residual_protein_and_function",
            expected_behavior="Allow residual expression after c.1A>G via proximal non-AUG starts (GTG/ACG/CTGs) with exact non-AUG start unresolved",
            observed_summary=(
                f"output={cmp_if.canonical_output.direction}, "
                f"proximal_non_aug={cmp_if.frame_preserving.proximal_non_aug_offsets[:6]}, "
                f"mechanisms={cmp_if.canonical_output.mechanisms}"
            ),
            passed=ok6,
            keeps_uncertainty_or_negative_visible="residual_non_aug_possible_unresolved" in cmp_if.canonical_output.mechanisms,
            citation="Oleaga-Quintas et al. (2018) Hum Mol Genet 27(22):3919",
        )
    )

    # 7. CDKN2A c.-34G>T gains overlapping AUG and reduces p16 translation
    cdkn2a = tx["CDKN2A"]
    st, end, seq = cdkn2a["cds_start"], cdkn2a["cds_end"], cdkn2a["sequence"]
    cmp_cd = compare_start_sites(
        TranscriptInput(seq, transcript_id=cdkn2a["transcript_id"], gene_name="CDKN2A", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(seq[: st - 34] + "T" + seq[st - 33 :], gene_name="CDKN2A", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    ok7 = (
        cmp_cd.canonical_output.direction == "decreased"
        and "overlapping_uorf_gained" in cmp_cd.canonical_output.mechanisms
    )
    checks.append(
        CuratedCheckResult(
            check_id="07_cdkn2a_c_minus34_g_to_t",
            gene="CDKN2A",
            variant_or_construct="c.-34G>T",
            transcript_version="ENST00000304494 (Ensembl 87)",
            assay="melanoma_kindred_and_reporter",
            outcome_dimension="protein_output_direction",
            expected_behavior="Gain of overlapping uAUG reduces p16 translation",
            observed_summary=f"output={cmp_cd.canonical_output.direction}, mechanisms={cmp_cd.canonical_output.mechanisms}",
            passed=ok7,
            keeps_uncertainty_or_negative_visible=True,
            citation="Liu et al. (1999) Nat Genet, PMID 9916806",
        )
    )

    # 8. HR U2HR start loss increases HR translation with unchanged main-start score
    hr = tx["HR"]
    st, end, seq = hr["cds_start"], hr["cds_end"], hr["sequence"]
    cmp_hr = compare_start_sites(
        TranscriptInput(seq, transcript_id=hr["transcript_id"], gene_name="HR", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(seq[:303] + "C" + seq[304:], gene_name="HR", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    p_hr_main = cmp_hr.pair_for_ref(st)
    ok8 = (
        cmp_hr.canonical_output.direction == "increased"
        and "uorf_lost" in cmp_hr.canonical_output.mechanisms
        and p_hr_main is not None
        and p_hr_main.noderer_delta is not None
        and p_hr_main.noderer_delta.delta == 0
        and p_hr_main.route_changed
    )
    checks.append(
        CuratedCheckResult(
            check_id="08_hr_u2hr_start_loss",
            gene="HR",
            variant_or_construct="U2HR 2T>C",
            transcript_version="ENST00000381418 (Ensembl 115)",
            assay="MUHH_genetics_and_luciferase",
            outcome_dimension="protein_output_direction",
            expected_behavior="Loss of inhibitory 34-aa U2HR increases HR translation while main-start local score stays unchanged",
            observed_summary=(
                f"output={cmp_hr.canonical_output.direction}, "
                f"main_delta={p_hr_main.noderer_delta.delta if p_hr_main and p_hr_main.noderer_delta else None}, "
                f"route_changed={p_hr_main.route_changed if p_hr_main else None}"
            ),
            passed=ok8,
            keeps_uncertainty_or_negative_visible=True,
            citation="Wen et al. (2009) Nat Genet, PMID 19122663",
        )
    )

    # 9. GATA4 c.-6G>C Kozak context check (lower Noderer point estimate 92->91, overlapping CI kept visible)
    gata4 = tx["GATA4"]
    st, end, seq = gata4["cds_start"], gata4["cds_end"], gata4["sequence"]
    cmp_g4 = compare_start_sites(
        TranscriptInput(seq, transcript_id=gata4["transcript_id"], gene_name="GATA4", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(seq[: st - 6] + "C" + seq[st - 5 :], gene_name="GATA4", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    p_g4 = cmp_g4.pair_for_ref(st)
    ok9 = (
        p_g4 is not None
        and p_g4.kozak_changed is True
        and p_g4.noderer_delta is not None
        and p_g4.noderer_delta.direction == "decreased"
        and "kozak_weakened" in cmp_g4.canonical_output.mechanisms
    )
    g4_nd = p_g4.noderer_delta if p_g4 is not None else None
    checks.append(
        CuratedCheckResult(
            check_id="09_gata4_c_minus6_g_to_c",
            gene="GATA4",
            variant_or_construct="c.-6G>C",
            transcript_version="ENST00000532059 (Ensembl 115)",
            assay="functional_translation_assay",
            outcome_dimension="protein_output_direction",
            expected_behavior="Detect weakened -6 Kozak context (Noderer 92->91, overlapping CI); keep small-effect uncertainty visible",
            observed_summary=(
                f"noderer={g4_nd.ref_value if g4_nd else None}->{g4_nd.alt_value if g4_nd else None} "
                f"(ci_sep={g4_nd.ci_separated if g4_nd else None}), output={cmp_g4.canonical_output.direction}"
            ),
            passed=ok9,
            keeps_uncertainty_or_negative_visible=(cmp_g4.canonical_output.direction == "unknown"),
            citation="Mohan et al. (2014) AJMG A, PMID 25099673",
        )
    )

    # 10. F8 c.-3G>C and c.-1C>T relative reductions
    f8 = tx["F8"]
    st, end, seq = f8["cds_start"], f8["cds_end"], f8["sequence"]
    ref_f8 = TranscriptInput(seq, transcript_id=f8["transcript_id"], gene_name="F8", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True)
    cmp_f8_m3 = compare_start_sites(ref_f8, TranscriptInput(seq[: st - 3] + "C" + seq[st - 2 :], five_prime_complete=True, three_prime_complete=True), CoordinateMap.identity(len(seq)))
    cmp_f8_m1 = compare_start_sites(ref_f8, TranscriptInput(seq[: st - 1] + "T" + seq[st:], five_prime_complete=True, three_prime_complete=True), CoordinateMap.identity(len(seq)))
    p_f8_m3 = cmp_f8_m3.pair_for_ref(st)
    p_f8_m1 = cmp_f8_m1.pair_for_ref(st)
    d_m3 = p_f8_m3.noderer_delta.delta if p_f8_m3 is not None and p_f8_m3.noderer_delta is not None else None
    d_m1 = p_f8_m1.noderer_delta.delta if p_f8_m1 is not None and p_f8_m1.noderer_delta is not None else None
    ok10 = (
        cmp_f8_m3.canonical_output.direction == "decreased"
        and cmp_f8_m1.canonical_output.direction == "decreased"
        and d_m3 is not None and d_m1 is not None and d_m3 < d_m1 < 0
    )
    checks.append(
        CuratedCheckResult(
            check_id="10_f8_kozak_relative_reductions",
            gene="F8",
            variant_or_construct="c.-3G>C and c.-1C>T",
            transcript_version="ENST00000360256 (Ensembl 115)",
            assay="luciferase_Huh7_HepG2",
            outcome_dimension="protein_output_direction_and_relative_magnitude",
            expected_behavior="Both reduce translation, with c.-3G>C stronger reduction than c.-1C>T",
            observed_summary=f"c.-3G>C delta={d_m3} ({cmp_f8_m3.canonical_output.direction}), c.-1C>T delta={d_m1} ({cmp_f8_m1.canonical_output.direction})",
            passed=ok10,
            keeps_uncertainty_or_negative_visible=True,
            citation="Gallet et al. (2026) Haemophilia, PMID 43194573",
        )
    )

    # 11. NCF1 Var 2 (+5..+7 G>A, protein +69.2%, Noderer 103->81, coding bases)
    ncf1 = tx["NCF1"]
    st, end, seq = ncf1["cds_start"], ncf1["cds_end"], ncf1["sequence"]
    ref_ncf = TranscriptInput(seq, transcript_id=ncf1["transcript_id"], gene_name="NCF1", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True)
    cmp_v2 = compare_start_sites(ref_ncf, TranscriptInput(seq[: st + 4] + "AAA" + seq[st + 7 :], five_prime_complete=True, three_prime_complete=True), CoordinateMap.identity(len(seq)))
    p_v2 = cmp_v2.pair_for_ref(st)
    ok11 = (
        p_v2 is not None
        and p_v2.noderer_delta is not None
        and (p_v2.noderer_delta.ref_value, p_v2.noderer_delta.alt_value) == (103, 81)
        and p_v2.coding_flank_changed is True
        and cmp_v2.canonical_output.direction == "unknown"
        and "coding_sequence_altered_near_start" in cmp_v2.canonical_output.mechanisms
    )
    checks.append(
        CuratedCheckResult(
            check_id="11_ncf1_var2_coding_bases",
            gene="NCF1",
            variant_or_construct="Var 2 (+5..+7 G>A, Raji +69.2% protein)",
            transcript_version="ENST00000289473 (Ensembl 115)",
            assay="Raji_clone_western_and_polysome",
            outcome_dimension="protein_output_confounder_limit",
            expected_behavior="Noderer goes 103->81 while protein rose +69.2%; abstain on coding-base edit rather than predicting decrease",
            observed_summary=f"noderer=103->81, coding_flank=True, output={cmp_v2.canonical_output.direction}",
            passed=ok11,
            keeps_uncertainty_or_negative_visible=(cmp_v2.canonical_output.direction == "unknown"),
            citation="Ambrosini et al. (2022) NAR, PMC9561285",
        )
    )

    # 12. NCF1 Var 4 (+6..+7 G>A, protein +49.7%, Noderer 103->103, outside Noderer window)
    cmp_v4 = compare_start_sites(ref_ncf, TranscriptInput(seq[: st + 5] + "AA" + seq[st + 7 :], five_prime_complete=True, three_prime_complete=True), CoordinateMap.identity(len(seq)))
    p_v4 = cmp_v4.pair_for_ref(st)
    ok12 = (
        p_v4 is not None
        and p_v4.noderer_delta is not None
        and (p_v4.noderer_delta.ref_value, p_v4.noderer_delta.alt_value) == (103, 103)
        and p_v4.coding_flank_changed is True
        and cmp_v4.canonical_output.direction == "unknown"
        and "coding_sequence_altered_near_start" in cmp_v4.canonical_output.mechanisms
    )
    checks.append(
        CuratedCheckResult(
            check_id="12_ncf1_var4_outside_window",
            gene="NCF1",
            variant_or_construct="Var 4 (+6..+7 G>A, Raji +49.7% protein)",
            transcript_version="ENST00000289473 (Ensembl 115)",
            assay="Raji_clone_western_and_polysome",
            outcome_dimension="protein_output_confounder_limit",
            expected_behavior="Noderer stays 103->103 while protein rose +49.7%; flag coding bases outside -6..+5 window and abstain",
            observed_summary=f"noderer=103->103, coding_flank=True, output={cmp_v4.canonical_output.direction}",
            passed=ok12,
            keeps_uncertainty_or_negative_visible=(cmp_v4.canonical_output.direction == "unknown"),
            citation="Ambrosini et al. (2022) NAR, PMC9561285",
        )
    )

    # 13. Plassmeyer HPR: gains AUG AND shortens previous overlap (luciferase +5.9-fold vs MPRA -0.14)
    hpr = plass["HPR"]
    cmp_hpr = compare_start_sites(
        TranscriptInput(hpr["full_ref_sequence"], gene_name="HPR", cds_start=hpr["full_ref_cds_start_0based"], five_prime_complete=True),
        TranscriptInput(hpr["full_alt_sequence"], gene_name="HPR", five_prime_complete=True),
        coordinate_map_for_pair(hpr["full_ref_sequence"], hpr["full_alt_sequence"]),
    )
    ok13 = (
        "uorf_overlap_resolved" in cmp_hpr.canonical_output.mechanisms
        and "overlapping_uorf_gained" in cmp_hpr.canonical_output.mechanisms
        and "multiple_conflicting_mechanisms" in cmp_hpr.canonical_output.mechanisms
    )
    checks.append(
        CuratedCheckResult(
            check_id="13_plassmeyer_hpr_dual_mechanism",
            gene="HPR",
            variant_or_construct=hpr["seq_id"],
            transcript_version=hpr["ensembl_tx_id"],
            assay="HEK_MPRA_and_luciferase",
            outcome_dimension="conflicting_mechanisms_and_assays",
            expected_behavior="Detect both newly gained AUG and shortening of previous overlapping uoORF (luciferase +5.9-fold vs MPRA -0.14)",
            observed_summary=f"output={cmp_hpr.canonical_output.direction}, mechanisms={cmp_hpr.canonical_output.mechanisms}",
            passed=ok13,
            keeps_uncertainty_or_negative_visible=(cmp_hpr.canonical_output.direction == "unknown"),
            citation="Plassmeyer et al. (2025) PMC12859497",
        )
    )

    # 14. Plassmeyer NSD2: truncated short construct vs full leader reversal
    nsd2 = plass["NSD2"]
    cmp_nsd2_short = compare_start_sites(
        TranscriptInput(nsd2["short_ref_sequence"], gene_name="NSD2", five_prime_complete=False, three_prime_complete=False),
        TranscriptInput(nsd2["short_alt_sequence"], gene_name="NSD2", five_prime_complete=False, three_prime_complete=False),
        coordinate_map_for_pair(nsd2["short_ref_sequence"], nsd2["short_alt_sequence"]),
    )
    cmp_nsd2_full = compare_start_sites(
        TranscriptInput(nsd2["full_ref_sequence"], gene_name="NSD2", cds_start=nsd2["full_ref_cds_start_0based"], five_prime_complete=True),
        TranscriptInput(nsd2["full_alt_sequence"], gene_name="NSD2", five_prime_complete=True),
        coordinate_map_for_pair(nsd2["full_ref_sequence"], nsd2["full_alt_sequence"]),
    )
    ok14 = (
        cmp_nsd2_short.canonical_output.direction == "unknown"
        and cmp_nsd2_full.canonical_output.direction == "decreased"
        and "uorf_gained" in cmp_nsd2_full.canonical_output.mechanisms
    )
    checks.append(
        CuratedCheckResult(
            check_id="14_plassmeyer_nsd2_short_vs_full",
            gene="NSD2",
            variant_or_construct=nsd2["seq_id"],
            transcript_version=nsd2["ensembl_tx_id"],
            assay="HEK_MPRA_vs_LCL_and_luciferase",
            outcome_dimension="truncated_vs_full_leader",
            expected_behavior="Distinguish clipped construct lacking native AUG (unknown; MPRA +0.10) from full leader gaining repressive uORF (decreased; luc -0.97, LCL protein down)",
            observed_summary=(
                f"short={cmp_nsd2_short.canonical_output.direction}, "
                f"full={cmp_nsd2_full.canonical_output.direction} ({cmp_nsd2_full.canonical_output.mechanisms})"
            ),
            passed=ok14,
            keeps_uncertainty_or_negative_visible=(cmp_nsd2_short.canonical_output.direction == "unknown"),
            citation="Plassmeyer et al. (2025) PMC12859497",
        )
    )

    # 15. Plassmeyer SMC5: clipped construct uncertainty vs full leader & post-translational buffering
    smc5 = plass["SMC5"]
    cmp_smc5_short = compare_start_sites(
        TranscriptInput(smc5["short_ref_sequence"], gene_name="SMC5", cds_start=smc5["short_atg_pos_0based"], five_prime_complete=False, three_prime_complete=False),
        TranscriptInput(smc5["short_alt_sequence"], gene_name="SMC5", five_prime_complete=False, three_prime_complete=False),
        coordinate_map_for_pair(smc5["short_ref_sequence"], smc5["short_alt_sequence"]),
    )
    cmp_smc5_full = compare_start_sites(
        TranscriptInput(smc5["full_ref_sequence"], gene_name="SMC5", cds_start=smc5["full_ref_cds_start_0based"], five_prime_complete=True),
        TranscriptInput(smc5["full_alt_sequence"], gene_name="SMC5", five_prime_complete=True),
        coordinate_map_for_pair(smc5["full_ref_sequence"], smc5["full_alt_sequence"]),
    )
    ok15 = (
        "missing_5prime_flank_uncertain" in cmp_smc5_short.canonical_output.mechanisms
        and cmp_smc5_short.canonical_output.confidence == "low"
        and "overlapping_uorf_lost" in cmp_smc5_full.canonical_output.mechanisms
        and cmp_smc5_full.canonical_output.direction == "increased"
    )
    checks.append(
        CuratedCheckResult(
            check_id="15_plassmeyer_smc5_short_vs_full",
            gene="SMC5",
            variant_or_construct=smc5["seq_id"],
            transcript_version=smc5["ensembl_tx_id"],
            assay="HEK_MPRA_luciferase_and_LCL_western",
            outcome_dimension="truncated_vs_full_leader_and_buffering",
            expected_behavior="Flag clipped short construct uncertainty while detecting deleted overlapping uAUG (reporter up; steady-state LCL protein buffered by SMC5/6 complex)",
            observed_summary=(
                f"short={cmp_smc5_short.canonical_output.direction} (conf={cmp_smc5_short.canonical_output.confidence}), "
                f"full={cmp_smc5_full.canonical_output.direction} ({cmp_smc5_full.canonical_output.mechanisms})"
            ),
            passed=ok15,
            keeps_uncertainty_or_negative_visible=("missing_5prime_flank_uncertain" in cmp_smc5_short.canonical_output.mechanisms),
            citation="Plassmeyer et al. (2025) PMC12859497",
        )
    )

    # 16. BRCA1 c.68_69delAG Met128 minigene evidence
    brca1 = tx["BRCA1"]
    st, end, seq = brca1["cds_start"], brca1["cds_end"], brca1["sequence"]
    s_del = seq[: st + 67] + seq[st + 69 :]
    met128 = st + 127 * 3 - 2
    met297 = st + 296 * 3 - 2
    cm_b1 = CoordinateMap.from_edits(len(seq), [(st + 67, st + 69, 0)])
    ev_m128 = StartEvidence(
        start_offset=met128,
        evidence_type="reporter_preferred",
        source="Buisson2006",
        assay="minigene_reinitiation",
        condition="minigene_construct_NMD_escape",
    )
    cmp_b1_m128 = compare_start_sites(
        TranscriptInput(seq, transcript_id=brca1["transcript_id"], gene_name="BRCA1", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(s_del, gene_name="BRCA1:c.68_69delAG", evidence=(ev_m128,), five_prime_complete=True, three_prime_complete=True),
        cm_b1,
    )
    ok16 = (
        cmp_b1_m128.frame_preserving.best_offset == met128
        and cmp_b1_m128.frame_preserving.residue_delta_n_term == -127
        and met297 in cmp_b1_m128.frame_preserving.alternative_offsets
        and "frameshift_with_reinitiation_opportunity" in cmp_b1_m128.canonical_output.mechanisms
    )
    checks.append(
        CuratedCheckResult(
            check_id="16_brca1_185delag_met128_minigene",
            gene="BRCA1",
            variant_or_construct="c.68_69delAG (Met128 minigene)",
            transcript_version="ENST00000357654 (Ensembl 115)",
            assay="minigene_translation_reinitiation",
            outcome_dimension="reinitiation_site_and_frame",
            expected_behavior="Detect early ter39 frameshift stop and preserve context-dependent Met128 (dN=-127) reinitiation while keeping Met297 discoverable",
            observed_summary=(
                f"frame_best={cmp_b1_m128.frame_preserving.best_offset} (dN={cmp_b1_m128.frame_preserving.residue_delta_n_term}), "
                f"met297_in_alts={met297 in cmp_b1_m128.frame_preserving.alternative_offsets}"
            ),
            passed=ok16,
            keeps_uncertainty_or_negative_visible=(met297 in cmp_b1_m128.frame_preserving.alternative_offsets),
            citation="Buisson et al. (2006) Hum Mutat, PMID 16941470",
        )
    )

    # 17. BRCA1 c.68_69delAG Met297 tumor-cell evidence
    ev_m297 = StartEvidence(
        start_offset=met297,
        evidence_type="reporter_preferred",
        source="Wang2016",
        assay="tumor_cell_RINGless_BRCA1",
        condition="BRCA1_185delAG_tumor_cells",
    )
    cmp_b1_m297 = compare_start_sites(
        TranscriptInput(seq, transcript_id=brca1["transcript_id"], gene_name="BRCA1", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(s_del, gene_name="BRCA1:c.68_69delAG", evidence=(ev_m297,), five_prime_complete=True, three_prime_complete=True),
        cm_b1,
    )
    ok17 = (
        cmp_b1_m297.frame_preserving.best_offset == met297
        and cmp_b1_m297.frame_preserving.residue_delta_n_term == -296
        and met128 in cmp_b1_m297.frame_preserving.alternative_offsets
    )
    checks.append(
        CuratedCheckResult(
            check_id="17_brca1_185delag_met297_tumor",
            gene="BRCA1",
            variant_or_construct="c.68_69delAG (Met297 tumor cells)",
            transcript_version="ENST00000357654 (Ensembl 115)",
            assay="tumor_cell_endogenous_isoform",
            outcome_dimension="reinitiation_site_and_frame",
            expected_behavior="Preserve context-dependent Met297 (dN=-296) tumor-cell reinitiation independently of Met128",
            observed_summary=(
                f"frame_best={cmp_b1_m297.frame_preserving.best_offset} (dN={cmp_b1_m297.frame_preserving.residue_delta_n_term}), "
                f"met128_in_alts={met128 in cmp_b1_m297.frame_preserving.alternative_offsets}"
            ),
            passed=ok17,
            keeps_uncertainty_or_negative_visible=(met128 in cmp_b1_m297.frame_preserving.alternative_offsets),
            citation="Wang et al. (2016) JCI, 87033",
        )
    )

    # 18. TMPRSS2-ERG T1:E4 fusion M4a
    tm1 = tx["TMPRSS2_EX1"]["sequence"]
    erg = tx["ERG"]
    erg_e4_off = sum(erg["exon_lengths"][:3])
    fusion = tm1 + erg["sequence"][erg_e4_off:]
    m4a = len(tm1) + 78
    fusion_mut = fusion[:m4a] + "GCG" + fusion[m4a + 3 :]
    cm_fus = CoordinateMap.from_aligned_blocks(
        len(erg["sequence"]), len(fusion), [(erg_e4_off, len(tm1), len(erg["sequence"]) - erg_e4_off)]
    )
    cmp_fus = compare_start_sites(
        TranscriptInput(erg["sequence"], transcript_id=erg["transcript_id"], gene_name="ERG", cds_start=erg["cds_start"], cds_end=erg["cds_end"], five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(fusion, transcript_id="TMPRSS2_T1:ERG_E4", gene_name="TMPRSS2-ERG", junction_offsets=(len(tm1),), five_prime_complete=True, three_prime_complete=True),
        cm_fus,
    )
    cmp_m4a = compare_start_sites(
        TranscriptInput(fusion, transcript_id="TMPRSS2_T1:ERG_E4", gene_name="TMPRSS2-ERG", cds_start=m4a, junction_offsets=(len(tm1),), five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(fusion_mut, transcript_id="TMPRSS2_T1:ERG_E4:M4a_mut", gene_name="TMPRSS2-ERG", junction_offsets=(len(tm1),), five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(fusion)),
    )
    ok18 = (
        cmp_fus.leading_initiation.primary_offset == m4a
        and cmp_fus.frame_preserving.best_offset == m4a
        and len(tm1) < m4a
        and cmp_m4a.lost_annotated_start is not None
        and cmp_m4a.canonical_output.direction == "likely_abolished_or_severely_reduced"
    )
    checks.append(
        CuratedCheckResult(
            check_id="18_tmprss2_erg_t1e4_m4a",
            gene="TMPRSS2-ERG",
            variant_or_construct="T1:E4 fusion and M4a mutation",
            transcript_version="ENST00000332149_E1:ENST00000398919_E4+",
            assay="fusion_construct_mutagenesis",
            outcome_dimension="site_choice_and_output_direction",
            expected_behavior="Junction lies upstream of ERG exon 4 M4a; M4a leads and mutating M4a abolishes expression",
            observed_summary=(
                f"junction={len(tm1)} < m4a={m4a}, lead={cmp_fus.leading_initiation.primary_offset}, "
                f"m4a_mut_output={cmp_m4a.canonical_output.direction}"
            ),
            passed=ok18,
            keeps_uncertainty_or_negative_visible=True,
            citation="Zammarchi et al. (2013) PLoS ONE, PMC3589450",
        )
    )

    return tuple(checks)


def run_initiation_benchmarks(
    *,
    orfdata_cases: Sequence[BenchmarkTranscriptCase] = (),
    controls_payload: Mapping[str, Any] | None = None,
    source_paths: Mapping[str, str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    split: str = "held_out",
    include_screens: Sequence[str] = ("sample", "ambrosini", "plassmeyer", "diaz_de_arce"),
    n_boot: int = 500,
    titer_ensemble: Any | None = None,
    include_titer_gao: bool = False,
    titer_weights_dir: str | PathLike[str] | None = None,
    titer_data_zip_path: str | PathLike[str] | None = None,
    titer_prior_path: str | PathLike[str] | None = None,
) -> dict[str, Any]:
    """Run all configured initiation benchmark suites and assemble a unified report dictionary."""
    all_rows: list[BenchmarkMetricRow] = []
    sections: dict[str, Any] = {}
    model_versions: list[str] = ["noderer2014", "kozak_prior", "orfdata.translation_initiation"]
    active_titer_scorer: SiteScorer | None = None

    if titer_ensemble is not None:
        from .titer import titer_site_scorer

        active_titer_scorer = titer_site_scorer(titer_ensemble)
        model_versions.append("titer_context")

    if orfdata_cases:
        orf_res = evaluate_orfdata_evidence(orfdata_cases, split=split, n_boot=n_boot)
        sections["orfdata_evidence"] = orf_res
        all_rows.extend(orf_res["rows"])

    if "sample" in include_screens:
        s_res = evaluate_sample_screen(
            source_paths=source_paths, cache_root=cache_root, download=download, n_boot=n_boot
        )
        sections["sample"] = s_res
        all_rows.extend(s_res["rows"])

    if "ambrosini" in include_screens:
        a_res = evaluate_ambrosini_screen(
            source_paths=source_paths, cache_root=cache_root, download=download, n_boot=n_boot
        )
        sections["ambrosini"] = a_res
        all_rows.extend(a_res["rows"])

    if "plassmeyer" in include_screens:
        p_res = evaluate_plassmeyer_screen(
            source_paths=source_paths, cache_root=cache_root, download=download, n_boot=n_boot
        )
        sections["plassmeyer"] = p_res
        all_rows.extend(p_res["rows"])

    if "diaz_de_arce" in include_screens:
        d_res = evaluate_diaz_de_arce_non_aug(
            source_paths=source_paths, cache_root=cache_root, download=download
        )
        sections["diaz_de_arce"] = d_res
        all_rows.extend(d_res["rows"])

    if include_titer_gao:
        from .titer import evaluate_titer_gao_validation

        gao_res = evaluate_titer_gao_validation(
            ensemble=titer_ensemble,
            weights_dir=titer_weights_dir,
            data_zip_path=titer_data_zip_path,
            prior_path=titer_prior_path,
            cache_root=cache_root,
            download=download,
        )
        sections["titer_gao_test"] = gao_res
        if "titer_context" not in model_versions:
            model_versions.append("titer_context")
        total_gao = gao_res["positives"] + gao_res["negatives"]
        all_rows.append(
            BenchmarkMetricRow(
                benchmark="titer_gao_test",
                slice_name="active_codons_all",
                outcome_dimension="qti_seq_tis_classification",
                method="titer_sequence_score",
                total=total_gao,
                eligible=total_gao,
                unassessed=0,
                resolved=total_gao,
                correct=None,
                coverage=1.0,
                abstention_rate=0.0,
                accuracy_resolved=None,
                error_resolved=None,
                topk_recall=None,
                magnitude_spearman=None,
                ci_low=None,
                ci_high=None,
                cluster_unit="site",
                cluster_count=total_gao,
                notes=(
                    f"pos={gao_res['positives']}; neg={gao_res['negatives']}; "
                    f"AUROC={gao_res['sequence_score_auroc']:.4f}; "
                    f"AP={gao_res['sequence_score_ap']:.4f}"
                ),
            )
        )
        all_rows.append(
            BenchmarkMetricRow(
                benchmark="titer_gao_test",
                slice_name="active_codons_all",
                outcome_dimension="qti_seq_tis_classification",
                method="titer_combined_score",
                total=total_gao,
                eligible=total_gao,
                unassessed=0,
                resolved=total_gao,
                correct=None,
                coverage=1.0,
                abstention_rate=0.0,
                accuracy_resolved=None,
                error_resolved=None,
                topk_recall=None,
                magnitude_spearman=None,
                ci_low=None,
                ci_high=None,
                cluster_unit="site",
                cluster_count=total_gao,
                notes=(
                    f"pos={gao_res['positives']}; neg={gao_res['negatives']}; "
                    f"AUROC={gao_res['combined_score_auroc']:.4f}; "
                    f"AP={gao_res['combined_score_ap']:.4f}"
                ),
            )
        )

    curated: tuple[CuratedCheckResult, ...] = ()
    if controls_payload is not None:
        curated = evaluate_curated_controls(controls_payload, titer_scorer=active_titer_scorer)
        sections["curated_controls"] = {
            "total": len(curated),
            "passed": sum(1 for c in curated if c.passed),
            "checks": curated,
        }

    return {
        "orfdata_version": __version__,
        "model_versions": tuple(model_versions),
        "split_policy": (
            f"{split} (deterministic SHA-256 grouped by gene_id, keeping isoforms and studies together)"
        ),
        "combined_probability_decision": (
            "Combined translation probabilities are intentionally not fitted. Held-out results "
            "show low replicate agreement on weak upstream Kozak edits (50.5% in Ambrosini), "
            "modest occupancy-to-protein concordance (Spearman rho=0.225 in Plassmeyer), and "
            "coding-flank confounders (NCF1 Var 2 / Var 4). Keeping native units, abstentions, "
            "and unassigned fold_change prevents overclaiming calibration."
        ),
        "source_pins": {
            k: {"url": v.url, "sha256": v.sha256, "size": v.size, "license": v.license}
            for k, v in BENCHMARK_SOURCES.items()
        },
        "summary_rows": tuple(all_rows),
        "curated_checks": curated,
        "sections": sections,
    }


def format_pct(value: float | None) -> str:
    """Format a proportion as a compact percentage string or dash."""
    return "-" if value is None else f"{100.0 * value:.1f}%"


def escape_md_cell(value: object) -> str:
    """Escape pipe characters so embedded identifiers do not split Markdown table cells."""
    return str(value).replace("|", "\\|")


def render_benchmark_markdown(report: Mapping[str, Any], *, title: str = "Initiation model validation benchmarks") -> str:
    """Render a complete, human-readable Markdown report from :func:`run_initiation_benchmarks`."""
    lines = [
        f"# {title}",
        "",
        f"ORFdata {report['orfdata_version']} · Models: `{', '.join(report['model_versions'])}`",
        "",
        f"- **Split policy**: {report['split_policy']}",
        f"- **Combined probabilities**: {report['combined_probability_decision']}",
        "",
        "## Summary metrics",
        "",
        "| Benchmark | Slice | Outcome | Method | Eligible / Total | Coverage | Abstention | Accuracy (resolved) | Error (resolved) | Top-k / frontier | 95% cluster CI | Spearman ρ | Notes |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- |",
    ]
    for row in report["summary_rows"]:
        ci_str = (
            f"[{100*row.ci_low:.1f}%, {100*row.ci_high:.1f}%] ({row.cluster_count} {row.cluster_unit})"
            if row.ci_low is not None and row.ci_high is not None
            else "-"
        )
        rho_str = "-" if row.magnitude_spearman is None else f"{row.magnitude_spearman:.3f}"
        lines.append(
            f"| {row.benchmark} | {row.slice_name} | {row.outcome_dimension} | `{row.method}` | "
            f"{row.eligible}/{row.total} | {format_pct(row.coverage)} | {format_pct(row.abstention_rate)} | "
            f"{format_pct(row.accuracy_resolved)} | {format_pct(row.error_resolved)} | "
            f"{format_pct(row.topk_recall)} | {ci_str} | {rho_str} | {row.notes} |"
        )

    curated: Sequence[CuratedCheckResult] = report.get("curated_checks", ())
    if curated:
        passed = sum(1 for c in curated if c.passed)
        lines.extend(
            [
                "",
                f"## Curated assay-specific checks ({passed}/{len(curated)} passed)",
                "",
                "| Check | Gene | Variant / Construct | Transcript | Assay | Outcome | Status | Observed | Citation |",
                "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
            ]
        )
        for chk in curated:
            status = "PASS" if chk.passed else "FAIL"
            lines.append(
                f"| `{escape_md_cell(chk.check_id)}` | {escape_md_cell(chk.gene)} | "
                f"{escape_md_cell(chk.variant_or_construct)} | "
                f"`{escape_md_cell(chk.transcript_version)}` | {escape_md_cell(chk.assay)} | "
                f"{escape_md_cell(chk.outcome_dimension)} | "
                f"{status} | {escape_md_cell(chk.observed_summary)} | {escape_md_cell(chk.citation)} |"
            )

    sections = report.get("sections", {})
    if "orfdata_evidence" in sections:
        orf = sections["orfdata_evidence"]
        ov = orf["noderer_context_overlap"]
        lines.extend(
            [
                "",
                "## ORFdata evidence stratification and training-data overlap",
                "",
                f"- Selected transcripts: {orf['selected_transcripts']} "
                f"(unassessed non-AUG CDS: {orf['unassessed_non_aug_cds']}, no AUG: {orf['unassessed_no_aug']})",
                f"- Start codon counts: `{orf['codon_stratification']}`",
                f"- ORF class counts: `{orf['orf_class_stratification']}`",
                f"- Noderer Table S2 overlap: {ov['exact_noderer_table_matches']}/{ov['evaluated_windows']} "
                f"({ov['unique_11mer_aug_contexts']} unique 11-mer AUG contexts; {ov['note']})",
            ]
        )

    return "\n".join(lines) + "\n"


def write_benchmark_reports(
    report: Mapping[str, Any],
    output_dir: str | PathLike[str],
    *,
    title: str = "Initiation model validation benchmarks",
) -> dict[str, Path]:
    """Write Markdown summary plus machine-readable TSV tables to ``output_dir``."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    md_path = out / "report.md"
    summary_tsv = out / "summary.tsv"
    curated_tsv = out / "curated_checks.tsv"

    md_path.write_text(render_benchmark_markdown(report, title=title))

    rows: Sequence[BenchmarkMetricRow] = report["summary_rows"]
    if rows:
        fieldnames = list(rows[0].to_dict().keys())
        with open(summary_tsv, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow(row.to_dict())

    curated: Sequence[CuratedCheckResult] = report.get("curated_checks", ())
    if curated:
        c_fields = list(curated[0].to_dict().keys())
        with open(curated_tsv, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=c_fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for chk in curated:
                writer.writerow(chk.to_dict())

    return {
        "markdown": md_path,
        "summary_tsv": summary_tsv,
        "curated_tsv": curated_tsv,
    }
