"""Scanning, leaky scanning, reinitiation, and internal initiation route analysis."""

from __future__ import annotations

import heapq
from dataclasses import dataclass
from typing import Any, Sequence

from .scoring import NODERER_STRONG_THRESHOLD, NODERER_WEAK_THRESHOLD

# Conventional reinitiation parameters (Kozak 1987/2001, Luukkonen et al. 1995,
# Jackson et al. 2012): efficient reinitiation occurs after short upstream ORFs
# (up to ~35-40 aa, covering HR U2HR 34 aa and BRCA1 c.68_69delAG ter39 38 aa)
# with adequate intercistronic spacing to reload eIF2-GTP-Met-tRNAi.
REINITIATION_MAX_AA = 40
REINITIATION_MIN_SPACING_NT = 50
MAX_REPORTED_BLOCKERS = 5


@dataclass(frozen=True, slots=True)
class UpstreamBlocker:
    """Summary of one upstream competing start affecting scanning access to a candidate."""

    start_offset: int
    stop_offset: int | None
    end_offset: int
    aa_length: int
    codon: str
    relation: str
    intercistronic_distance: int | None
    noderer_efficiency: int | None
    strength_class: str

    def to_dict(self) -> dict[str, Any]:
        """Serialize this upstream competing site to a JSON-compatible dictionary."""
        return {
            "start_offset": self.start_offset,
            "stop_offset": self.stop_offset,
            "end_offset": self.end_offset,
            "aa_length": self.aa_length,
            "codon": self.codon,
            "relation": self.relation,
            "intercistronic_distance": self.intercistronic_distance,
            "noderer_efficiency": self.noderer_efficiency,
            "strength_class": self.strength_class,
        }


@dataclass(frozen=True, slots=True)
class RouteAssessment:
    """Mechanistic ribosome-access routes to one candidate start on a transcript."""

    access_route: str
    reachable_by_scanning: bool
    upstream_aug_count: int
    upstream_spanning_aug_count: int
    upstream_terminating_aug_count: int
    upstream_strong_spanning_aug_count: int
    upstream_strong_terminating_aug_count: int
    nearest_upstream_terminator_aa_length: int | None
    nearest_upstream_intercistronic_nt: int | None
    reinitiation_permissive_upstream: bool
    leaky_scanning_required: bool
    upstream_supported_non_aug_count: int
    internal_initiation_support: tuple[str, ...]
    five_prime_uncertain: bool
    three_prime_uncertain: bool
    upstream_blockers: tuple[UpstreamBlocker, ...]
    reasons: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        """Serialize this route assessment to a JSON-compatible dictionary."""
        return {
            "access_route": self.access_route,
            "reachable_by_scanning": self.reachable_by_scanning,
            "upstream_aug_count": self.upstream_aug_count,
            "upstream_spanning_aug_count": self.upstream_spanning_aug_count,
            "upstream_terminating_aug_count": self.upstream_terminating_aug_count,
            "upstream_strong_spanning_aug_count": self.upstream_strong_spanning_aug_count,
            "upstream_strong_terminating_aug_count": self.upstream_strong_terminating_aug_count,
            "nearest_upstream_terminator_aa_length": self.nearest_upstream_terminator_aa_length,
            "nearest_upstream_intercistronic_nt": self.nearest_upstream_intercistronic_nt,
            "reinitiation_permissive_upstream": self.reinitiation_permissive_upstream,
            "leaky_scanning_required": self.leaky_scanning_required,
            "upstream_supported_non_aug_count": self.upstream_supported_non_aug_count,
            "internal_initiation_support": list(self.internal_initiation_support),
            "five_prime_uncertain": self.five_prime_uncertain,
            "three_prime_uncertain": self.three_prime_uncertain,
            "upstream_blockers": [b.to_dict() for b in self.upstream_blockers],
            "reasons": list(self.reasons),
        }


def classify_aug_strength(noderer_efficiency: int | None, kozak_matches: int) -> str:
    """Classify local AUG capture strength for qualitative scanning route analysis.

    Returns ``"strong"``, ``"moderate"``, ``"weak"``, or ``"unscored"``.
    Unscored sites (for example near a clipped 5' end) are kept distinct so
    missing flanks are never mistaken for strong capture.
    """
    if noderer_efficiency is not None:
        if noderer_efficiency >= NODERER_STRONG_THRESHOLD:
            return "strong"
        if noderer_efficiency < NODERER_WEAK_THRESHOLD:
            return "weak"
        return "moderate"
    if kozak_matches == 0:
        return "weak"
    return "unscored"


def assess_routes(
    candidates: Sequence[Any],
    *,
    five_prime_complete: bool | None,
    three_prime_complete: bool | None,
    reinitiation_max_aa: int = REINITIATION_MAX_AA,
    reinitiation_min_spacing_nt: int = REINITIATION_MIN_SPACING_NT,
) -> tuple[RouteAssessment, ...]:
    """Evaluate ribosome scanning, leaky-scanning, and reinitiation routes in O(K log K) time.

    Uses one 5'-to-3' sweep with a min-heap over active upstream AUGs ordered by
    ``end_offset`` so every candidate knows how many upstream AUGs span past it
    (blocking conventional reinitiation) versus terminate upstream of it
    (permitting reinitiation when the upstream ORF is short and spaced far
    enough before the candidate).

    Parameters
    ----------
    candidates : sequence of CandidateStart
        Candidate start sites sorted in ascending ``start_offset`` order.
    five_prime_complete : bool or None
        Whether the supplied 5' end is verified complete.
    three_prime_complete : bool or None
        Whether the supplied 3' end is verified complete.
    reinitiation_max_aa : int, optional
        Maximum upstream ORF amino-acid length considered permissive for
        conventional reinitiation.
    reinitiation_min_spacing_nt : int, optional
        Minimum intercistronic spacing (nucleotides after the upstream stop
        codon) considered permissive for conventional reinitiation.

    Returns
    -------
    tuple of RouteAssessment
        One :class:`RouteAssessment` per candidate, in the same order as
        ``candidates``.
    """
    five_prime_uncertain = five_prime_complete is not True
    # Heap entries: (end_offset, start_offset, stop_offset, aa_length, codon, eff, strength)
    spanning_heap: list[tuple[int, int, int | None, int, str, int | None, str]] = []
    strong_spanning_count = 0
    terminated_count = 0
    strong_terminated_count = 0
    long_strong_terminated_count = 0
    # Latest terminated AUG by end_offset: (end_offset, start_offset, stop_offset, aa_length, codon, eff, strength)
    latest_terminator: tuple[int, int, int | None, int, str, int | None, str] | None = None
    # Track short terminators for reinitiation (keep most recent short terminator by end_offset)
    latest_short_terminator: tuple[int, int, int | None, int, str, int | None, str] | None = None
    upstream_supported_non_aug = 0
    results: list[RouteAssessment] = []

    for cand in candidates:
        pos = cand.start_offset

        # Move upstream AUGs that ended at or before pos from spanning -> terminated.
        while spanning_heap and spanning_heap[0][0] <= pos:
            item = heapq.heappop(spanning_heap)
            end_off, _st, _stp, aa_len, _cod, _eff, strength = item
            if strength == "strong":
                strong_spanning_count -= 1
                strong_terminated_count += 1
                if aa_len > reinitiation_max_aa:
                    long_strong_terminated_count += 1
            terminated_count += 1
            if latest_terminator is None or end_off >= latest_terminator[0]:
                latest_terminator = item
            if aa_len <= reinitiation_max_aa and (
                latest_short_terminator is None or end_off >= latest_short_terminator[0]
            ):
                latest_short_terminator = item

        spanning_count = len(spanning_heap)
        upstream_aug_count = spanning_count + terminated_count
        internal_support = tuple(
            ev.record_id or ev.source or ev.details or ev.evidence_type
            for ev in cand.support
            if ev.is_internal_initiation
        )
        three_prime_uncertain = (not cand.stop_complete) and (three_prime_complete is not True)

        nearest_term_aa: int | None = None
        nearest_spacing: int | None = None
        if latest_terminator is not None:
            nearest_term_aa = latest_terminator[3]
            nearest_spacing = pos - latest_terminator[0]

        reinit_permissive = False
        if (
            spanning_count == 0
            and terminated_count > 0
            and long_strong_terminated_count == 0
            and latest_short_terminator is not None
        ):
            short_spacing = pos - latest_short_terminator[0]
            if short_spacing >= reinitiation_min_spacing_nt:
                reinit_permissive = True

        # Determine mechanistic access route and reachability.
        reasons: list[str] = []
        if internal_support:
            access_route = "internal_initiation_supported"
            reachable = True
            reasons.append("independent_internal_initiation_support")
        elif upstream_aug_count == 0:
            access_route = "direct_scanning"
            reachable = True
            reasons.append("no_upstream_aug")
        elif spanning_count == 0:
            if reinit_permissive:
                access_route = "reinitiation_or_leaky_scanning"
                reachable = True
                reasons.append(
                    f"reinitiation_after_short_upstream_orf_{latest_short_terminator[3]}aa_"
                    f"{pos - latest_short_terminator[0]}nt_spacing"
                    if latest_short_terminator is not None
                    else "reinitiation_after_short_upstream_orf"
                )
            elif long_strong_terminated_count > 0:
                access_route = "attenuated_by_upstream_overlap"
                reachable = False
                reasons.append("downstream_of_strong_long_upstream_orf")
            elif strong_terminated_count > 0:
                # Short upstream strong ORF with tight intercistronic spacing (e.g. BRCA2 c.323 -> c.370, 8 nt)
                access_route = "reinitiation_or_leaky_scanning"
                reachable = True
                if nearest_spacing is not None and nearest_spacing < reinitiation_min_spacing_nt:
                    reasons.append(
                        f"tight_intercistronic_spacing_{nearest_spacing}nt_limits_reinitiation"
                    )
                reasons.append("leaky_scanning_or_limited_reinitiation_past_strong_uorf")
            else:
                access_route = "reinitiation_or_leaky_scanning"
                reachable = True
                reasons.append("upstream_terminating_aug_bypassable")
        else:
            if strong_spanning_count > 0:
                access_route = "attenuated_by_upstream_overlap"
                reachable = False
                reasons.append(
                    f"attenuated_by_{strong_spanning_count}_strong_upstream_overlapping_aug"
                )
            else:
                access_route = "leaky_scanning"
                reachable = True
                reasons.append(f"leaky_scanning_past_{spanning_count}_weak_or_moderate_overlapping_aug")

        if five_prime_uncertain:
            reasons.append("missing_5prime_flank_upstream_competition_uncertain")
        if three_prime_uncertain:
            reasons.append("incomplete_3prime_orf_boundary")
        if upstream_supported_non_aug > 0:
            reasons.append(f"{upstream_supported_non_aug}_supported_upstream_non_aug")

        # Collect compact list of key blockers (up to MAX_REPORTED_BLOCKERS).
        blockers: list[UpstreamBlocker] = []
        # Prioritize strong spanning blockers, then remaining spanning, then nearest terminator.
        spanning_sorted = sorted(
            spanning_heap,
            key=lambda it: (0 if it[6] == "strong" else 1, it[1]),
        )
        for item in spanning_sorted[:MAX_REPORTED_BLOCKERS]:
            blockers.append(
                UpstreamBlocker(
                    start_offset=item[1],
                    stop_offset=item[2],
                    end_offset=item[0],
                    aa_length=item[3],
                    codon=item[4],
                    relation="spanning",
                    intercistronic_distance=None,
                    noderer_efficiency=item[5],
                    strength_class=item[6],
                )
            )
        if latest_terminator is not None and len(blockers) < MAX_REPORTED_BLOCKERS:
            blockers.append(
                UpstreamBlocker(
                    start_offset=latest_terminator[1],
                    stop_offset=latest_terminator[2],
                    end_offset=latest_terminator[0],
                    aa_length=latest_terminator[3],
                    codon=latest_terminator[4],
                    relation="terminating",
                    intercistronic_distance=pos - latest_terminator[0],
                    noderer_efficiency=latest_terminator[5],
                    strength_class=latest_terminator[6],
                )
            )

        results.append(
            RouteAssessment(
                access_route=access_route,
                reachable_by_scanning=reachable,
                upstream_aug_count=upstream_aug_count,
                upstream_spanning_aug_count=spanning_count,
                upstream_terminating_aug_count=terminated_count,
                upstream_strong_spanning_aug_count=strong_spanning_count,
                upstream_strong_terminating_aug_count=strong_terminated_count,
                nearest_upstream_terminator_aa_length=nearest_term_aa,
                nearest_upstream_intercistronic_nt=nearest_spacing,
                reinitiation_permissive_upstream=reinit_permissive,
                leaky_scanning_required=upstream_aug_count > 0,
                upstream_supported_non_aug_count=upstream_supported_non_aug,
                internal_initiation_support=internal_support,
                five_prime_uncertain=five_prime_uncertain,
                three_prime_uncertain=three_prime_uncertain,
                upstream_blockers=tuple(blockers),
                reasons=tuple(reasons),
            )
        )

        # Register current candidate for downstream sites.
        if cand.codon == "ATG":
            nod = cand.noderer_score
            eff = int(nod.value) if nod is not None and nod.is_scored and nod.value is not None else None
            strength = classify_aug_strength(eff, cand.kozak.key_positions_matching)
            heapq.heappush(
                spanning_heap,
                (
                    cand.end_offset,
                    cand.start_offset,
                    cand.stop_offset,
                    cand.aa_length,
                    cand.codon,
                    eff,
                    strength,
                ),
            )
            if strength == "strong":
                strong_spanning_count += 1
        elif cand.has_start_specific_evidence or cand.is_annotated_start:
            upstream_supported_non_aug += 1

    return tuple(results)
