"""Local initiation context scoring, comparability checks, and score deltas."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Callable

from ..initiation_context import annotate_initiation_context, predict_initiation_efficiency
from .transcript import normalize_transcript_sequence

# Empirical anchors from Noderer et al. (2014) mammalian AUG FACS-seq reporter
# units (median across human Ensembl canonical CDSs is 89, Q25=78, Q10=69;
# Kozak 0-key-match median is 63, 1-key-match median is 87, 2-key-match median is 89).
# These are qualitative scanning/leaky-scanning anchors, not calibrated in vivo probabilities.
NODERER_WEAK_THRESHOLD = 70
NODERER_STRONG_THRESHOLD = 85

# Numerical tie tolerance for floating-point site/allele score comparisons (#264).
# Prevents float32 BLAS batch-tiling roundoff (~1e-9 to 1e-8) from turning
# identical scored windows into spurious directional changes or broken ties.
SCORE_FLOAT_RTOL = 1e-6
SCORE_FLOAT_ATOL = 1e-6

SiteScorer = Callable[[str, int, str, int], "SiteScore | None"]


@dataclass(frozen=True, slots=True)
class SiteScore:
    """One model's score (or explicit unscored status) for a proposed start site.

    Numeric scores stay in their native model units with explicit applicability
    and provenance. Unscorable sites or lost starts keep ``value=None`` rather
    than substituting zero.
    """

    model: str
    value: float | int | None
    units: str
    lower_bound: float | int | None = None
    upper_bound: float | int | None = None
    applicable: bool = True
    unavailable_reason: str | None = None
    window_start: int | None = None
    window_end: int | None = None
    provenance: str | None = None
    affects_selection: bool = True

    @property
    def is_scored(self) -> bool:
        """Whether a numeric score is available and applicable."""
        return self.applicable and self.value is not None

    def to_dict(self) -> dict[str, Any]:
        """Serialize this score record to a JSON-compatible dictionary."""
        return {
            "model": self.model,
            "value": self.value,
            "units": self.units,
            "lower_bound": self.lower_bound,
            "upper_bound": self.upper_bound,
            "applicable": self.applicable,
            "unavailable_reason": self.unavailable_reason,
            "window_start": self.window_start,
            "window_end": self.window_end,
            "provenance": self.provenance,
            "affects_selection": self.affects_selection,
        }


@dataclass(frozen=True, slots=True)
class KozakSummary:
    """Observed Kozak flank summary for any candidate start codon."""

    display: str | None
    minus3_base: str | None
    plus4_base: str | None
    minus3_purine: bool | None
    plus4_g: bool | None
    key_positions_observed: int
    key_positions_matching: int
    status: str
    interpretation: str

    def to_dict(self) -> dict[str, Any]:
        """Serialize this Kozak summary to a JSON-compatible dictionary."""
        return {
            "display": self.display,
            "minus3_base": self.minus3_base,
            "plus4_base": self.plus4_base,
            "minus3_purine": self.minus3_purine,
            "plus4_g": self.plus4_g,
            "key_positions_observed": self.key_positions_observed,
            "key_positions_matching": self.key_positions_matching,
            "status": self.status,
            "interpretation": self.interpretation,
        }


@dataclass(frozen=True, slots=True)
class ScoreComparison:
    """Pairwise ordering between two sites scored by the same comparable model."""

    model: str
    relation: str
    delta: float | None
    ci_separated: bool
    units: str

    def to_dict(self) -> dict[str, Any]:
        """Serialize this comparison to a JSON-compatible dictionary."""
        return {
            "model": self.model,
            "relation": self.relation,
            "delta": self.delta,
            "ci_separated": self.ci_separated,
            "units": self.units,
        }


@dataclass(frozen=True, slots=True)
class ScoreDelta:
    """Allele-to-allele score difference for one site under one model."""

    model: str
    ref_value: float | int | None
    alt_value: float | int | None
    delta: float | int | None
    direction: str
    ci_separated: bool
    units: str
    unavailable_reason: str | None = None

    def to_dict(self) -> dict[str, Any]:
        """Serialize this allele score delta to a JSON-compatible dictionary."""
        return {
            "model": self.model,
            "ref_value": self.ref_value,
            "alt_value": self.alt_value,
            "delta": self.delta,
            "direction": self.direction,
            "ci_separated": self.ci_separated,
            "units": self.units,
            "unavailable_reason": self.unavailable_reason,
        }


def score_start_codon_context(
    sequence: str,
    start_offset: int,
    *,
    scorer: SiteScorer | None = None,
    translation_table: int = 1,
) -> SiteScore | None:
    """Score one proposed translation initiation site (TIS) in a mature transcript.

    Parameters
    ----------
    sequence : str
        Transcript-oriented DNA or RNA. Supply the full transcript for models
        that use long-range context.
    start_offset : int
        Zero-based position of the first base of the proposed codon.
    scorer : SiteScorer, optional
        A scorer such as one returned by ``get_tis_scorer``. The default
        Noderer model scores AUG only. Each scorer decides which codons it
        supports, including non-AUG codons such as CUG.
    translation_table : int
        NCBI genetic code number passed to the scorer.

    Returns
    -------
    SiteScore or None
        Model-specific units and a value, or an explicit reason the site
        could not be scored. A custom scorer may abstain by returning None.

    Raises
    ------
    ValueError
        If the offset does not identify a complete codon or the transcript
        contains an invalid nucleotide.
    """
    sequence = normalize_transcript_sequence(sequence)
    if scorer is None:
        return score_noderer(sequence, start_offset, translation_table=translation_table)
    if type(start_offset) is not int or not 0 <= start_offset <= len(sequence) - 3:
        raise ValueError("start_offset must identify a complete codon in the sequence")
    codon = sequence[start_offset : start_offset + 3]
    return scorer(sequence, start_offset, codon, translation_table)


def score_noderer(
    sequence: str,
    start_offset: int,
    *,
    translation_table: int = 1,
) -> SiteScore:
    """Evaluate Noderer et al. (2014) mammalian AUG initiation efficiency with explicit missingness.

    Parameters
    ----------
    sequence : str
        Normalized DNA-alphabet transcript sequence.
    start_offset : int
        Zero-based offset of the proposed start codon.
    translation_table : int, optional
        NCBI genetic code table ID (default ``1``). Nonstandard tables (such as
        mitochondrial table 2) return an explicit inapplicable score.

    Returns
    -------
    SiteScore
        Native Noderer reporter units and 95% bounds, or ``value=None`` with
        the exact ``unavailable_reason``.
    """
    if type(start_offset) is not int or not 0 <= start_offset <= len(sequence) - 3:
        raise ValueError("start_offset must identify a complete codon in the sequence")
    provenance = "Noderer et al. (2014) Table S2 (MSB 10:748)"
    if translation_table != 1:
        return SiteScore(
            model="noderer2014",
            value=None,
            units="relative_reporter_units",
            applicable=False,
            unavailable_reason="nonstandard_translation_table",
            provenance=provenance,
        )
    codon = sequence[start_offset : start_offset + 3]
    if any(b not in "ACGT" for b in codon):
        return SiteScore(
            model="noderer2014",
            value=None,
            units="relative_reporter_units",
            applicable=False,
            unavailable_reason="ambiguous_start_codon",
            provenance=provenance,
        )
    if codon != "ATG":
        return SiteScore(
            model="noderer2014",
            value=None,
            units="relative_reporter_units",
            applicable=False,
            unavailable_reason="non_aug_codon",
            provenance=provenance,
        )
    if start_offset < 6:
        return SiteScore(
            model="noderer2014",
            value=None,
            units="relative_reporter_units",
            applicable=False,
            unavailable_reason="insufficient_upstream_flank",
            window_start=0,
            window_end=min(len(sequence), start_offset + 5),
            provenance=provenance,
        )
    if start_offset + 5 > len(sequence):
        return SiteScore(
            model="noderer2014",
            value=None,
            units="relative_reporter_units",
            applicable=False,
            unavailable_reason="insufficient_downstream_flank",
            window_start=start_offset - 6,
            window_end=len(sequence),
            provenance=provenance,
        )
    window = sequence[start_offset - 6 : start_offset + 5]
    if any(b not in "ACGT" for b in window):
        return SiteScore(
            model="noderer2014",
            value=None,
            units="relative_reporter_units",
            applicable=False,
            unavailable_reason="ambiguous_base_in_window",
            window_start=start_offset - 6,
            window_end=start_offset + 5,
            provenance=provenance,
        )
    pred = predict_initiation_efficiency(sequence, start_offset)
    if pred is None:
        return SiteScore(
            model="noderer2014",
            value=None,
            units="relative_reporter_units",
            applicable=False,
            unavailable_reason="unscored",
            window_start=start_offset - 6,
            window_end=start_offset + 5,
            provenance=provenance,
        )
    return SiteScore(
        model=pred.model,
        value=pred.efficiency,
        units="relative_reporter_units",
        lower_bound=pred.lower_bound,
        upper_bound=pred.upper_bound,
        applicable=True,
        unavailable_reason=None,
        window_start=start_offset - 6,
        window_end=start_offset + 5,
        provenance=provenance,
    )


def score_kozak(
    sequence: str,
    start_offset: int,
    *,
    five_prime_complete: bool | None = None,
) -> KozakSummary:
    """Summarize Kozak flank preferences using :func:`~orfdata.annotate_initiation_context`.

    Parameters
    ----------
    sequence : str
        Normalized DNA-alphabet transcript sequence.
    start_offset : int
        Zero-based offset of the proposed start codon.
    five_prime_complete : bool or None, optional
        Whether the supplied sequence starts at the biological 5' cap.

    Returns
    -------
    KozakSummary
        Observed key-position matches (``-3`` purine and ``+4`` G) and context
        completeness status.
    """
    ctx = annotate_initiation_context(
        sequence, start_offset, five_prime_complete=five_prime_complete
    )
    assessment = ctx.assessment
    by_pos = {item["position"]: item for item in assessment["kozak_positions"]}
    m3 = by_pos.get(-3, {})
    p4 = by_pos.get(4, {})
    return KozakSummary(
        display=assessment["display"],
        minus3_base=m3.get("base"),
        plus4_base=p4.get("base"),
        minus3_purine=m3.get("matches"),
        plus4_g=p4.get("matches"),
        key_positions_observed=assessment["key_positions_observed"],
        key_positions_matching=assessment["key_positions_matching"],
        status=assessment["status"],
        interpretation=assessment["interpretation"],
    )


def scores_numerically_equal(
    value_a: float | int,
    value_b: float | int,
    *,
    rel_tol: float = SCORE_FLOAT_RTOL,
    abs_tol: float = SCORE_FLOAT_ATOL,
) -> bool:
    """Return whether two numeric site scores are equal within float tie tolerance.

    Exact ``int`` pairs (such as Noderer integer reporter units) use exact
    equality; floating-point pairs use :func:`math.isclose` so float32 batch
    roundoff cannot turn identical windows into spurious directional changes or
    break model ties.
    """
    if isinstance(value_a, int) and isinstance(value_b, int):
        return value_a == value_b
    return math.isclose(float(value_a), float(value_b), rel_tol=rel_tol, abs_tol=abs_tol)


def compare_site_scores(
    score_a: SiteScore,
    score_b: SiteScore,
    *,
    codon_a: str | None = None,
    codon_b: str | None = None,
) -> ScoreComparison:
    """Compare two :class:`SiteScore` values from the same model on comparable codons.

    Refuses to compare scores across different models, different units, or
    different codons (unless both are identical, preventing uncalibrated
    cross-codon numeric comparisons).

    Parameters
    ----------
    score_a : SiteScore
        First site's score.
    score_b : SiteScore
        Second site's score.
    codon_a, codon_b : str or None, optional
        Codons of the two sites; if provided and distinct, returns
        ``relation="incomparable"``.

    Returns
    -------
    ScoreComparison
        ``relation`` is one of ``"stronger"``, ``"weaker"``, ``"tie"``, or
        ``"incomparable"``, with ``ci_separated`` indicating non-overlapping
        confidence bounds when bounds are present.
    """
    if score_a.model != score_b.model or score_a.units != score_b.units:
        return ScoreComparison(
            model=score_a.model,
            relation="incomparable",
            delta=None,
            ci_separated=False,
            units=score_a.units,
        )
    if codon_a is not None and codon_b is not None and codon_a != codon_b:
        return ScoreComparison(
            model=score_a.model,
            relation="incomparable",
            delta=None,
            ci_separated=False,
            units=score_a.units,
        )
    if not score_a.is_scored or not score_b.is_scored:
        return ScoreComparison(
            model=score_a.model,
            relation="incomparable",
            delta=None,
            ci_separated=False,
            units=score_a.units,
        )
    assert score_a.value is not None and score_b.value is not None
    ci_separated = False
    if (
        score_a.lower_bound is not None
        and score_a.upper_bound is not None
        and score_b.lower_bound is not None
        and score_b.upper_bound is not None
    ):
        ci_separated = (
            score_a.lower_bound > score_b.upper_bound
            or score_b.lower_bound > score_a.upper_bound
        )
    if scores_numerically_equal(score_a.value, score_b.value):
        delta = 0.0
        relation = "tie"
    else:
        delta = float(score_a.value) - float(score_b.value)
        relation = "stronger" if delta > 0 else "weaker"
    return ScoreComparison(
        model=score_a.model,
        relation=relation,
        delta=delta,
        ci_separated=ci_separated,
        units=score_a.units,
    )


def compare_allele_scores(
    ref_score: SiteScore | None,
    alt_score: SiteScore | None,
    *,
    ref_codon: str | None = None,
    alt_codon: str | None = None,
) -> ScoreDelta:
    """Compute an allele-to-allele delta (``alt - ref``) without imputing zero for missing scores."""
    exemplar = ref_score if ref_score is not None else alt_score
    model = exemplar.model if exemplar is not None else "unknown"
    units = exemplar.units if exemplar is not None else ""
    if ref_score is None or alt_score is None:
        reason = "start_lost" if alt_score is None else "start_gained"
        return ScoreDelta(
            model=model,
            ref_value=None if ref_score is None else ref_score.value,
            alt_value=None if alt_score is None else alt_score.value,
            delta=None,
            direction="unscored",
            ci_separated=False,
            units=units,
            unavailable_reason=reason,
        )
    if ref_codon is not None and alt_codon is not None and ref_codon != alt_codon:
        return ScoreDelta(
            model=model,
            ref_value=ref_score.value,
            alt_value=alt_score.value,
            delta=None,
            direction="incomparable",
            ci_separated=False,
            units=units,
            unavailable_reason="codon_changed",
        )
    if not ref_score.is_scored or not alt_score.is_scored:
        reason = alt_score.unavailable_reason or ref_score.unavailable_reason or "unscored"
        return ScoreDelta(
            model=model,
            ref_value=ref_score.value,
            alt_value=alt_score.value,
            delta=None,
            direction="unscored",
            ci_separated=False,
            units=units,
            unavailable_reason=reason,
        )
    assert ref_score.value is not None and alt_score.value is not None
    ci_separated = False
    if (
        ref_score.lower_bound is not None
        and ref_score.upper_bound is not None
        and alt_score.lower_bound is not None
        and alt_score.upper_bound is not None
    ):
        ci_separated = (
            alt_score.lower_bound > ref_score.upper_bound
            or ref_score.lower_bound > alt_score.upper_bound
        )
    if scores_numerically_equal(ref_score.value, alt_score.value):
        raw_delta: float | int = (
            0
            if isinstance(ref_score.value, int) and isinstance(alt_score.value, int)
            else 0.0
        )
        direction = "unchanged"
    else:
        raw_delta = alt_score.value - ref_score.value
        direction = "increased" if raw_delta > 0 else "decreased"
    return ScoreDelta(
        model=model,
        ref_value=ref_score.value,
        alt_value=alt_score.value,
        delta=raw_delta,
        direction=direction,
        ci_separated=ci_separated,
        units=units,
        unavailable_reason=None,
    )
