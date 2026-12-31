"""Single-transcript start ranking, independent output summaries, and tabular formatting."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

from .candidates import ALL_NEAR_COGNATE_CODONS, CandidateStart, enumerate_candidates
from .routes import REINITIATION_MAX_AA, REINITIATION_MIN_SPACING_NT
from .scoring import (
    NODERER_STRONG_THRESHOLD,
    NODERER_WEAK_THRESHOLD,
    SiteScore,
    SiteScorer,
    compare_site_scores,
)
from .transcript import StartEvidence, TranscriptInput, normalize_transcript_input


@dataclass(frozen=True, slots=True)
class RankedCandidate:
    """One ranked candidate start site with explicit tier, reasons, and conflicts."""

    rank: int
    start_offset: int
    codon: str
    orf_class: str
    tier: str
    reasons: tuple[str, ...]
    conflicts: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        """Serialize this ranked entry to a JSON-compatible dictionary."""
        return {
            "rank": self.rank,
            "start_offset": self.start_offset,
            "codon": self.codon,
            "orf_class": self.orf_class,
            "tier": self.tier,
            "reasons": list(self.reasons),
            "conflicts": list(self.conflicts),
        }


@dataclass(frozen=True, slots=True)
class InitiationSelection:
    """Output 1: predicted or evidence-supported translation initiation site (TIS), or unresolved alternatives.

    Distinguishes start-specific experimental support (``"evidence_supported"``)
    from sequence-model predictions (``"provisional_sequence_lead"``) and
    explicit abstentions (``"unresolved_alternatives"``, ``"no_candidate"``).
    """

    status: str
    primary_offset: int | None
    alternative_offsets: tuple[int, ...]
    model_conflicts: tuple[str, ...]
    uncertain_access: bool
    reasons: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        """Serialize this initiation selection to a JSON-compatible dictionary."""
        return {
            "status": self.status,
            "primary_offset": self.primary_offset,
            "alternative_offsets": list(self.alternative_offsets),
            "model_conflicts": list(self.model_conflicts),
            "uncertain_access": self.uncertain_access,
            "reasons": list(self.reasons),
        }


@dataclass(frozen=True, slots=True)
class FramePreservingSelection:
    """Output 2: best reachable candidate translation start retaining the reference reading frame."""

    status: str
    best_offset: int | None
    alternative_offsets: tuple[int, ...]
    residue_delta_n_term: int | None
    residue_delta_c_term: int | None
    proximal_non_aug_offsets: tuple[int, ...]
    reasons: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        """Serialize this frame-preserving selection to a JSON-compatible dictionary."""
        return {
            "status": self.status,
            "best_offset": self.best_offset,
            "alternative_offsets": list(self.alternative_offsets),
            "residue_delta_n_term": self.residue_delta_n_term,
            "residue_delta_c_term": self.residue_delta_c_term,
            "proximal_non_aug_offsets": list(self.proximal_non_aug_offsets),
            "reasons": list(self.reasons),
        }


@dataclass(frozen=True, slots=True)
class OutputDirectionAssessment:
    """Output 3: model-predicted qualitative direction of canonical protein output (fold change unassigned)."""

    direction: str
    fold_change: float | None = None
    mechanisms: tuple[str, ...] = ()
    confidence: str = "uncertain"
    reasons: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        """Serialize this canonical-output assessment to a JSON-compatible dictionary."""
        return {
            "direction": self.direction,
            "fold_change": self.fold_change,
            "mechanisms": list(self.mechanisms),
            "confidence": self.confidence,
            "reasons": list(self.reasons),
        }


@dataclass(frozen=True)
class InitiationAssessment:
    """Complete single-transcript translation initiation site (TIS) assessment with separate outputs.

    Keeps reference annotations, sequence candidates, experimental evidence,
    and model predictions explicitly separate:

    - ``annotation_anchor``: zero-based offset of the reference annotated CDS
      start (if any), unchanged regardless of model ranking tier.
    - ``candidates``: candidate start codons enumerated in the supplied
      transcript sequence, with per-site experimental ``support`` (if supplied)
      and per-model ``scores`` (Noderer relative reporter units, optional TITER).
    - ``leading_initiation``: predicted or start-evidence-supported TIS, or
      ``"unresolved_alternatives"`` when models abstain.
    - ``frame_preserving``: best reachable candidate retaining the reference
      reading frame.
    - ``canonical_output``: model-predicted qualitative direction of canonical
      protein output (``"not_applicable"`` on an unpaired single transcript).
    - ``provisional_main_offsets``: unannotated provisional main ORF start(s).
    """

    transcript: TranscriptInput
    candidates: tuple[CandidateStart, ...]
    ranked_candidates: tuple[RankedCandidate, ...]
    leading_initiation: InitiationSelection
    frame_preserving: FramePreservingSelection
    canonical_output: OutputDirectionAssessment
    annotation_anchor: int | None
    provisional_main_offsets: tuple[int, ...]
    model_versions: tuple[str, ...]

    def candidate_at(self, offset: int) -> CandidateStart | None:
        """Return the :class:`CandidateStart` at ``offset``, or ``None``."""
        for cand in self.candidates:
            if cand.start_offset == offset:
                return cand
        return None

    def aug_candidates(self) -> tuple[CandidateStart, ...]:
        """Return all AUG candidates in 5'-to-3' order."""
        return tuple(c for c in self.candidates if c.is_aug)

    def translate(self, candidate: CandidateStart | int) -> str | None:
        """Lazily materialize the protein sequence for a candidate or offset."""
        cand = self.candidate_at(candidate) if isinstance(candidate, int) else candidate
        if cand is None:
            raise ValueError(f"No candidate start at offset {candidate}")
        return cand.translate(self.transcript.sequence)

    def to_rows(self, *, include_near_cognate: bool = False) -> list[dict[str, Any]]:
        """Return compact per-site dictionaries suitable for TSV or DataFrame export."""
        rank_map = {rc.start_offset: rc for rc in self.ranked_candidates}
        rows: list[dict[str, Any]] = []
        for cand in self.candidates:
            if (
                not include_near_cognate
                and not cand.is_aug
                and not cand.is_annotated_start
                and not cand.has_start_specific_evidence
                and not cand.support
            ):
                continue
            nod = cand.noderer_score
            rc = rank_map.get(cand.start_offset)
            extra = {
                s.model: s.value
                for s in cand.scores
                if s.model != "noderer2014" and s.is_scored
            }
            rows.append(
                {
                    "start_offset": cand.start_offset,
                    "codon": cand.codon,
                    "rna_codon": cand.rna_codon,
                    "code_eligible": cand.code_eligible,
                    "orf_class": cand.orf_class,
                    "aa_length": cand.aa_length,
                    "stop_offset": cand.stop_offset,
                    "stop_complete": cand.stop_complete,
                    "frame_rel_anchor": cand.frame_relative_to_anchor,
                    "kozak_display": cand.kozak.display,
                    "kozak_key_matches": cand.kozak.key_positions_matching,
                    "noderer_efficiency": nod.value if nod and nod.is_scored else None,
                    "noderer_ci_low": nod.lower_bound if nod and nod.is_scored else None,
                    "noderer_ci_high": nod.upper_bound if nod and nod.is_scored else None,
                    "noderer_unavailable": nod.unavailable_reason if nod else None,
                    "extra_scores": extra,
                    "access_route": cand.route.access_route,
                    "upstream_aug_count": cand.route.upstream_aug_count,
                    "upstream_spanning_aug_count": cand.route.upstream_spanning_aug_count,
                    "has_start_specific_evidence": cand.has_start_specific_evidence,
                    "rank": rc.rank if rc else None,
                    "tier": rc.tier if rc else None,
                }
            )
        return rows

    def format_table(
        self,
        *,
        limit: int = 25,
        include_near_cognate: bool = False,
    ) -> str:
        """Format a compact aligned per-site table."""
        return format_candidate_table(
            self, limit=limit, include_near_cognate=include_near_cognate
        )

    def to_dict(self) -> dict[str, Any]:
        """Serialize the complete assessment to a JSON-compatible dictionary."""
        return {
            "transcript": self.transcript.to_dict(),
            "annotation_anchor": self.annotation_anchor,
            "provisional_main_offsets": list(self.provisional_main_offsets),
            "model_versions": list(self.model_versions),
            "leading_initiation": self.leading_initiation.to_dict(),
            "frame_preserving": self.frame_preserving.to_dict(),
            "canonical_output": self.canonical_output.to_dict(),
            "ranked_candidates": [rc.to_dict() for rc in self.ranked_candidates],
            "candidates": [c.to_dict() for c in self.candidates],
        }


def shared_comparable_models(
    cand_a: CandidateStart,
    cand_b: CandidateStart,
    *,
    selection_only: bool = False,
) -> list[tuple[str, SiteScore, SiteScore]]:
    """Return all models that validly score both candidates on identical codons.

    When ``selection_only=True``, excludes reporting-only experimental scores
    (``SiteScore.affects_selection is False``).
    """
    if cand_a.codon != cand_b.codon:
        return []
    scores_b = {s.model: s for s in cand_b.scores if s.is_scored}
    shared: list[tuple[str, SiteScore, SiteScore]] = []
    for sa in cand_a.scores:
        sb = scores_b.get(sa.model)
        if sa.is_scored and sb is not None and sa.units == sb.units:
            if selection_only and not (sa.affects_selection and sb.affects_selection):
                continue
            shared.append((sa.model, sa, sb))
    return shared


def experimental_model_conflicts(
    cand_a: CandidateStart,
    cand_b: CandidateStart,
) -> tuple[str, ...]:
    """Return disagreement flags where reporting-only experimental models oppose selection models (#270).

    Reporting-only scores (``SiteScore.affects_selection is False``) do not
    alter start selection, but directional disagreements with selection-active
    models are still surfaced here for inspection.
    """
    shared = shared_comparable_models(cand_a, cand_b, selection_only=False)
    if not shared:
        return ()
    sel_a_wins: list[str] = []
    sel_b_wins: list[str] = []
    exp_a_wins: list[str] = []
    exp_b_wins: list[str] = []
    for model_name, sa, sb in shared:
        comp = compare_site_scores(sa, sb, codon_a=cand_a.codon, codon_b=cand_b.codon)
        is_selection = sa.affects_selection and sb.affects_selection
        if comp.relation == "stronger":
            (sel_a_wins if is_selection else exp_a_wins).append(model_name)
        elif comp.relation == "weaker":
            (sel_b_wins if is_selection else exp_b_wins).append(model_name)
    if not (exp_a_wins or exp_b_wins):
        return ()
    if (sel_a_wins and exp_b_wins) or (sel_b_wins and exp_a_wins):
        a_names = ",".join(sel_a_wins + exp_a_wins)
        b_names = ",".join(sel_b_wins + exp_b_wins)
        return (
            f"experimental_model_conflict:{a_names}_favors_{cand_a.start_offset}_vs_"
            f"{b_names}_favors_{cand_b.start_offset}",
        )
    return ()


def pairwise_model_consensus(
    cand_a: CandidateStart,
    cand_b: CandidateStart,
) -> tuple[str, tuple[str, ...]]:
    """Evaluate pairwise strength consensus between ``cand_a`` and ``cand_b`` across selection models.

    Only models with ``SiteScore.affects_selection=True`` participate in
    selection consensus and abstention conflicts; reporting-only experimental
    models are inspected separately via :func:`experimental_model_conflicts`.

    Returns
    -------
    tuple of (str, tuple of str)
        ``(consensus, conflicts)`` where ``consensus`` is one of:
        - ``"a_strictly_stronger"``: every shared selection model prefers ``a`` (and CI-separated when CIs exist)
        - ``"a_at_least_as_strong"``: every shared selection model has ``a >= b`` (no model prefers ``b``)
        - ``"b_strictly_stronger"``: every shared selection model prefers ``b`` (and CI-separated when CIs exist)
        - ``"b_stronger"``: every shared selection model has ``b >= a`` with at least one preferring ``b``
        - ``"conflict"``: at least one selection model prefers ``a`` and another prefers ``b``
        - ``"incomparable"``: no shared applicable selection model scores both candidates
    """
    shared = shared_comparable_models(cand_a, cand_b, selection_only=True)
    if not shared:
        return "incomparable", ()
    a_wins: list[str] = []
    b_wins: list[str] = []
    a_strict = True
    b_strict = True
    for model_name, sa, sb in shared:
        comp = compare_site_scores(sa, sb, codon_a=cand_a.codon, codon_b=cand_b.codon)
        has_ci = (
            sa.lower_bound is not None
            and sa.upper_bound is not None
            and sb.lower_bound is not None
            and sb.upper_bound is not None
        )
        if comp.relation == "stronger":
            a_wins.append(model_name)
            b_strict = False
            if has_ci and not comp.ci_separated:
                a_strict = False
        elif comp.relation == "weaker":
            b_wins.append(model_name)
            a_strict = False
            if has_ci and not comp.ci_separated:
                b_strict = False
        else:
            a_strict = False
            b_strict = False
    if a_wins and b_wins:
        conflict_msg = (
            f"model_conflict:{','.join(a_wins)}_favors_{cand_a.start_offset}_vs_"
            f"{','.join(b_wins)}_favors_{cand_b.start_offset}"
        )
        return "conflict", (conflict_msg,)
    if a_wins and a_strict:
        return "a_strictly_stronger", ()
    if not b_wins:
        return "a_at_least_as_strong", ()
    if b_wins and b_strict:
        return "b_strictly_stronger", ()
    return "b_stronger", ()


def is_reinitiation_permissive_pair(
    upstream: CandidateStart,
    downstream: CandidateStart,
    *,
    reinitiation_max_aa: int = REINITIATION_MAX_AA,
    reinitiation_min_spacing_nt: int = REINITIATION_MIN_SPACING_NT,
) -> bool:
    """Return whether ``upstream`` terminates cleanly as a short uORF well before ``downstream``."""
    return (
        upstream.stop_complete
        and upstream.end_offset <= downstream.start_offset
        and upstream.aa_length <= reinitiation_max_aa
        and (downstream.start_offset - upstream.end_offset) >= reinitiation_min_spacing_nt
    )


def build_scanning_frontier(
    augs: Sequence[CandidateStart],
    *,
    strong_threshold: int = NODERER_STRONG_THRESHOLD,
    reinitiation_max_aa: int = REINITIATION_MAX_AA,
    reinitiation_min_spacing_nt: int = REINITIATION_MIN_SPACING_NT,
) -> tuple[CandidateStart, ...]:
    """Collect the 5' scanning frontier up through the first non-reinitiating strong AUG."""
    if not augs:
        return ()
    frontier: list[CandidateStart] = []
    for idx, cand in enumerate(augs):
        frontier.append(cand)
        nod = cand.noderer_score
        eff = nod.value if nod is not None and nod.is_scored else None
        is_strong = eff is not None and eff >= strong_threshold
        if is_strong:
            if idx + 1 >= len(augs):
                break
            next_cand = augs[idx + 1]
            if not is_reinitiation_permissive_pair(
                cand,
                next_cand,
                reinitiation_max_aa=reinitiation_max_aa,
                reinitiation_min_spacing_nt=reinitiation_min_spacing_nt,
            ):
                break
    return tuple(frontier)


def evidence_specificity_key(cand: CandidateStart) -> tuple[int, int, int]:
    """Order start-specific evidence candidates by assay specificity and study replication."""
    priority_map = {
        "initiation_footprint": 4,
        "n_terminal_peptide": 4,
        "reporter_preferred": 3,
        "riboseq_orf": 2,
        "internal_initiation_element": 1,
    }
    supporting = [ev for ev in cand.support if ev.is_start_specific]
    if not supporting:
        return (0, 0, 0)
    best_tier = max(priority_map.get(ev.evidence_type, 0) for ev in supporting)
    max_studies = max((ev.study_count or 1) for ev in supporting)
    return (best_tier, max_studies, len(supporting))


def select_leading_initiation(
    candidates: Sequence[CandidateStart],
    *,
    five_prime_complete: bool | None,
    translation_table: int = 1,
    min_offset: int = 0,
) -> InitiationSelection:
    """Select the best-supported initiation site or report unresolved competing alternatives.

    Prioritizes matching start-specific experimental evidence. In sequence-only
    mode, applies a conservative scanning-frontier rule: an earlier candidate
    takes a provisional lead only when it is not a short reinitiation-permissive
    uORF before the next candidate and is at least as strong across all
    comparable models; alternatively, a downstream frontier candidate takes a
    provisional lead via leaky scanning only when every earlier frontier
    candidate is weak (Noderer < 70) and the downstream candidate is strictly
    stronger across all comparable models. Model disagreements, missing flank
    scores, and non-mutually-exclusive short uORFs abstain explicitly as
    ``"unresolved_alternatives"``.
    """
    pool = tuple(c for c in candidates if c.start_offset >= min_offset)
    uncertain_access = five_prime_complete is not True
    if not pool:
        return InitiationSelection(
            status="no_candidate",
            primary_offset=None,
            alternative_offsets=(),
            model_conflicts=(),
            uncertain_access=uncertain_access,
            reasons=("no_candidate_starts_found",),
        )

    # 1. Start-specific experimental evidence takes priority.
    ev_cands = [c for c in pool if c.has_start_specific_evidence]
    if ev_cands:
        scored_ev = sorted(ev_cands, key=lambda c: (evidence_specificity_key(c), -c.start_offset), reverse=True)
        top_key = evidence_specificity_key(scored_ev[0])
        tied_top = [c for c in scored_ev if evidence_specificity_key(c) == top_key]
        reasons = ["start_specific_experimental_evidence"]
        if uncertain_access:
            reasons.append("missing_5prime_flank_upstream_competition_uncertain")
        if len(tied_top) == 1:
            primary = tied_top[0]
            alts = tuple(c.start_offset for c in scored_ev[1:])
            if primary.has_negative_experiment:
                reasons.append("conflicting_negative_experiment_recorded")
            return InitiationSelection(
                status="evidence_supported",
                primary_offset=primary.start_offset,
                alternative_offsets=alts,
                model_conflicts=(),
                uncertain_access=uncertain_access,
                reasons=tuple(reasons),
            )
        reasons.append("multiple_equally_supported_starts")
        return InitiationSelection(
            status="unresolved_alternatives",
            primary_offset=None,
            alternative_offsets=tuple(c.start_offset for c in scored_ev),
            model_conflicts=(),
            uncertain_access=uncertain_access,
            reasons=tuple(reasons),
        )

    # 2. Sequence-only selection among eligible primary starts.
    if translation_table == 1:
        primary_pool = tuple(c for c in pool if c.is_aug)
    else:
        primary_pool = tuple(c for c in pool if c.code_eligible)

    if not primary_pool:
        near_cands = tuple(c for c in pool if c.codon in ALL_NEAR_COGNATE_CODONS)
        reasons_list = ["no_aug_candidates_only_near_cognate"] if near_cands else ["no_eligible_start_codons"]
        if uncertain_access:
            reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
        return InitiationSelection(
            status="unresolved_alternatives" if near_cands else "no_candidate",
            primary_offset=None,
            alternative_offsets=tuple(c.start_offset for c in near_cands[:10]),
            model_conflicts=(),
            uncertain_access=uncertain_access,
            reasons=tuple(reasons_list),
        )

    if translation_table != 1:
        reasons_list = [f"nonstandard_translation_table_{translation_table}_unscored"]
        if uncertain_access:
            reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
        if len(primary_pool) == 1:
            return InitiationSelection(
                status="provisional_sequence_lead",
                primary_offset=primary_pool[0].start_offset,
                alternative_offsets=(),
                model_conflicts=(),
                uncertain_access=uncertain_access,
                reasons=tuple(reasons_list + ["single_code_eligible_start"]),
            )
        return InitiationSelection(
            status="unresolved_alternatives",
            primary_offset=None,
            alternative_offsets=tuple(c.start_offset for c in primary_pool[:10]),
            model_conflicts=(),
            uncertain_access=uncertain_access,
            reasons=tuple(reasons_list),
        )

    frontier = build_scanning_frontier(primary_pool)
    if len(frontier) == 1:
        other_reachable = [c for c in primary_pool[1:4] if c.route.reachable_by_scanning]
        single_conflicts: list[str] = []
        single_exp_conflicts: list[str] = []
        for alt_cand in other_reachable:
            _consensus, alt_conflicts = pairwise_model_consensus(frontier[0], alt_cand)
            single_conflicts.extend(alt_conflicts)
            single_exp_conflicts.extend(experimental_model_conflicts(frontier[0], alt_cand))
        if single_conflicts:
            reasons_list = ["comparable_models_disagree_on_ordering"]
            if uncertain_access:
                reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
            return InitiationSelection(
                status="unresolved_alternatives",
                primary_offset=None,
                alternative_offsets=tuple(c.start_offset for c in (frontier[0], *other_reachable)),
                model_conflicts=tuple(dict.fromkeys([*single_conflicts, *single_exp_conflicts])),
                uncertain_access=uncertain_access,
                reasons=tuple(reasons_list),
            )
        reasons_list = ["earliest_reachable_strong_or_sole_aug"]
        if single_exp_conflicts:
            reasons_list.append("experimental_model_disagreement_recorded")
        if uncertain_access:
            reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
        other_alts = tuple(c.start_offset for c in other_reachable)
        return InitiationSelection(
            status="provisional_sequence_lead",
            primary_offset=frontier[0].start_offset,
            alternative_offsets=other_alts,
            model_conflicts=tuple(dict.fromkeys(single_exp_conflicts)),
            uncertain_access=uncertain_access,
            reasons=tuple(reasons_list),
        )

    # Check pairwise consensus and model conflicts across the frontier.
    all_conflicts: list[str] = []
    all_exp_conflicts: list[str] = []
    first = frontier[0]
    first_reinit_uorf = is_reinitiation_permissive_pair(first, frontier[1])

    if first_reinit_uorf:
        reasons_list = [
            "short_reinitiation_permissive_uorf_multiple_products_possible",
        ]
        if uncertain_access:
            reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
        return InitiationSelection(
            status="unresolved_alternatives",
            primary_offset=None,
            alternative_offsets=tuple(c.start_offset for c in frontier),
            model_conflicts=(),
            uncertain_access=uncertain_access,
            reasons=tuple(reasons_list),
        )

    # Test 1: Does the earliest frontier candidate dominate or match every later frontier candidate across all models?
    first_dominates = True
    first_missing_score = False
    for other in frontier[1:]:
        consensus, conflicts = pairwise_model_consensus(first, other)
        all_conflicts.extend(conflicts)
        all_exp_conflicts.extend(experimental_model_conflicts(first, other))
        if consensus == "incomparable":
            first_missing_score = True
            first_dominates = False
        elif consensus not in ("a_strictly_stronger", "a_at_least_as_strong"):
            first_dominates = False

    if first_dominates and not all_conflicts:
        reasons_list = ["earliest_reachable_and_at_least_as_strong_across_comparable_models"]
        if all_exp_conflicts:
            reasons_list.append("experimental_model_disagreement_recorded")
        if uncertain_access:
            reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
        return InitiationSelection(
            status="provisional_sequence_lead",
            primary_offset=first.start_offset,
            alternative_offsets=tuple(c.start_offset for c in frontier[1:]),
            model_conflicts=tuple(dict.fromkeys(all_exp_conflicts)),
            uncertain_access=uncertain_access,
            reasons=tuple(reasons_list),
        )

    # Test 2: Leaky scanning past weak earlier frontier candidate(s) to a strictly stronger downstream candidate.
    if not all_conflicts and not first_missing_score:
        # Find candidate with highest Noderer score in frontier (earliest on tie).
        scored_frontier = [
            c for c in frontier if c.noderer_score is not None and c.noderer_score.is_scored
        ]
        if len(scored_frontier) == len(frontier):
            best = max(
                frontier,
                key=lambda c: (
                    c.noderer_score.value if c.noderer_score and c.noderer_score.value is not None else -1,
                    -c.start_offset,
                ),
            )
            earlier = [c for c in frontier if c.start_offset < best.start_offset]
            later = [c for c in frontier if c.start_offset > best.start_offset]
            if earlier:
                earlier_all_weak_and_beaten = True
                for prev in earlier:
                    prev_nod = prev.noderer_score
                    prev_eff = prev_nod.value if prev_nod and prev_nod.is_scored else None
                    consensus, conflicts = pairwise_model_consensus(prev, best)
                    all_conflicts.extend(conflicts)
                    all_exp_conflicts.extend(experimental_model_conflicts(prev, best))
                    if (
                        prev_eff is None
                        or prev_eff >= NODERER_WEAK_THRESHOLD
                        or consensus != "b_strictly_stronger"
                    ):
                        earlier_all_weak_and_beaten = False
                later_not_stronger = True
                for nxt in later:
                    consensus, conflicts = pairwise_model_consensus(best, nxt)
                    all_conflicts.extend(conflicts)
                    all_exp_conflicts.extend(experimental_model_conflicts(best, nxt))
                    if consensus not in ("a_strictly_stronger", "a_at_least_as_strong"):
                        later_not_stronger = False
                if earlier_all_weak_and_beaten and later_not_stronger and not all_conflicts:
                    reasons_list = [
                        "leaky_scanning_past_weak_upstream_aug",
                        "strictly_stronger_across_comparable_models",
                    ]
                    if all_exp_conflicts:
                        reasons_list.append("experimental_model_disagreement_recorded")
                    if uncertain_access:
                        reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
                    alts = tuple(c.start_offset for c in frontier if c.start_offset != best.start_offset)
                    return InitiationSelection(
                        status="provisional_sequence_lead",
                        primary_offset=best.start_offset,
                        alternative_offsets=alts,
                        model_conflicts=tuple(dict.fromkeys(all_exp_conflicts)),
                        uncertain_access=uncertain_access,
                        reasons=tuple(reasons_list),
                    )

    reasons_list = []
    if all_conflicts:
        reasons_list.append("comparable_models_disagree_on_ordering")
    elif first_missing_score:
        reasons_list.append("missing_context_score_on_competing_start")
    else:
        reasons_list.append("no_conservative_dominance_between_position_and_context")
    if uncertain_access:
        reasons_list.append("missing_5prime_flank_upstream_competition_uncertain")
    return InitiationSelection(
        status="unresolved_alternatives",
        primary_offset=None,
        alternative_offsets=tuple(c.start_offset for c in frontier),
        model_conflicts=tuple(dict.fromkeys([*all_conflicts, *all_exp_conflicts])),
        uncertain_access=uncertain_access,
        reasons=tuple(reasons_list),
    )


def select_frame_preserving(
    transcript: TranscriptInput,
    candidates: Sequence[CandidateStart],
) -> FramePreservingSelection:
    """Select the best reachable candidate retaining the annotated/reference reading frame."""
    if transcript.reference_frame_offset is None:
        return FramePreservingSelection(
            status="no_reference_frame",
            best_offset=None,
            alternative_offsets=(),
            residue_delta_n_term=None,
            residue_delta_c_term=None,
            proximal_non_aug_offsets=(),
            reasons=("no_annotated_cds_or_reference_frame",),
        )

    in_frame = [
        c
        for c in candidates
        if c.frame_relative_to_anchor == 0
        and (
            c.shares_anchor_stop is True
            or c.shares_anchor_stop is None
            or c.is_annotated_start
        )
    ]
    if not in_frame:
        return FramePreservingSelection(
            status="no_in_frame_candidate",
            best_offset=None,
            alternative_offsets=(),
            residue_delta_n_term=None,
            residue_delta_c_term=None,
            proximal_non_aug_offsets=(),
            reasons=("no_in_frame_candidates_share_reference_stop",),
        )

    # Check if the annotated start itself is retained and eligible (AUG or annotated code start).
    annotated = next((c for c in in_frame if c.is_annotated_start), None)
    if annotated is not None and (annotated.is_aug or annotated.code_eligible) and annotated.orf_class == "annotated_cds":
        alts = tuple(
            c.start_offset
            for c in in_frame
            if c.start_offset != annotated.start_offset
            and (c.is_aug or c.has_start_specific_evidence)
        )
        return FramePreservingSelection(
            status="canonical_retained",
            best_offset=annotated.start_offset,
            alternative_offsets=alts[:10],
            residue_delta_n_term=0,
            residue_delta_c_term=0,
            proximal_non_aug_offsets=(),
            reasons=("annotated_start_codon_intact",),
        )

    # Otherwise, select among in-frame AUG (or code-eligible in nonstandard table / evidence-supported) candidates.
    in_frame_primary = [
        c
        for c in in_frame
        if c.is_aug
        or c.has_start_specific_evidence
        or (transcript.translation_table != 1 and c.code_eligible)
    ]
    first_primary_offset = in_frame_primary[0].start_offset if in_frame_primary else None
    if transcript.cds_start is not None:
        proximal_non_aug = tuple(
            c.start_offset
            for c in in_frame
            if not c.is_aug
            and c.codon in ALL_NEAR_COGNATE_CODONS
            and transcript.cds_start <= c.start_offset <= transcript.cds_start + 45
            and (first_primary_offset is None or c.start_offset < first_primary_offset)
        )
    else:
        proximal_non_aug = ()

    if not in_frame_primary:
        if proximal_non_aug:
            return FramePreservingSelection(
                status="non_aug_frame_residual",
                best_offset=None,
                alternative_offsets=proximal_non_aug[:10],
                residue_delta_n_term=None,
                residue_delta_c_term=None,
                proximal_non_aug_offsets=proximal_non_aug[:10],
                reasons=("no_in_frame_aug_proximal_near_cognate_residual_possible",),
            )
        return FramePreservingSelection(
            status="no_in_frame_candidate",
            best_offset=None,
            alternative_offsets=(),
            residue_delta_n_term=None,
            residue_delta_c_term=None,
            proximal_non_aug_offsets=(),
            reasons=("no_in_frame_aug_or_supported_candidate",),
        )

    # Order in-frame AUGs: start-specific evidence first, then earliest reachable strong/leaky-scanning leader.
    # For multiple downstream in-frame AUGs (e.g. ELANE Met44=45, Met66=98, Met154=103),
    # prefer reachable candidates and apply scanning-frontier logic among in-frame starts.
    ev_in_frame = [c for c in in_frame_primary if c.has_start_specific_evidence]
    if ev_in_frame:
        ev_in_frame.sort(key=lambda c: (evidence_specificity_key(c), -c.start_offset), reverse=True)
        best = ev_in_frame[0]
        reasons = ["start_specific_evidence_in_reference_frame"]
    else:
        # Among in-frame AUGs, start with the first reachable in-frame AUG; if it is weak (<70)
        # and a subsequent in-frame AUG is strictly stronger, favor the stronger leaky-scanning target
        # while retaining the earlier weak AUG in alternative_offsets!
        reachable = [c for c in in_frame_primary if c.route.reachable_by_scanning] or in_frame_primary
        best = reachable[0]
        reasons = ["earliest_reachable_in_frame_aug"]
        best_nod = best.noderer_score
        if best_nod is not None and best_nod.is_scored and best_nod.value is not None and best_nod.value < NODERER_WEAK_THRESHOLD:
            for nxt in reachable[1:]:
                consensus, conflicts = pairwise_model_consensus(best, nxt)
                if not conflicts and consensus == "b_strictly_stronger":
                    best = nxt
                    reasons = ["leaky_scanning_to_stronger_in_frame_aug"]
                    break
                if nxt.noderer_score and nxt.noderer_score.is_scored and nxt.noderer_score.value is not None and nxt.noderer_score.value >= NODERER_STRONG_THRESHOLD:
                    break

    delta_n = None if transcript.cds_start is None else (transcript.cds_start - best.start_offset) // 3
    status = (
        "in_frame_extension"
        if delta_n is not None and delta_n > 0
        else "in_frame_truncation"
        if delta_n is not None and delta_n < 0
        else "canonical_retained"
        if delta_n == 0
        else "in_frame_truncation"
    )
    alts = tuple(c.start_offset for c in in_frame_primary if c.start_offset != best.start_offset)[:10]
    if proximal_non_aug:
        reasons.append("proximal_in_frame_near_cognates_present")
    return FramePreservingSelection(
        status=status,
        best_offset=best.start_offset,
        alternative_offsets=alts,
        residue_delta_n_term=delta_n,
        residue_delta_c_term=0 if best.shares_anchor_stop else None,
        proximal_non_aug_offsets=proximal_non_aug[:10],
        reasons=tuple(reasons),
    )


def select_provisional_main_orfs(
    transcript: TranscriptInput,
    candidates: Sequence[CandidateStart],
) -> tuple[int, ...]:
    """Identify provisional main ORF candidate(s) when no CDS is annotated."""
    if transcript.cds_start is not None:
        return ()
    pool = [
        c
        for c in candidates
        if c.is_aug or c.has_start_specific_evidence or (transcript.translation_table != 1 and c.code_eligible)
    ]
    if not pool:
        return ()
    reachable = [c for c in pool if c.route.reachable_by_scanning] or pool
    max_aa = max(c.aa_length for c in reachable)
    if max_aa == 0:
        return ()
    # Keep candidates within 90% of the longest reachable ORF length (distinct frames or ties).
    threshold = max(1, int(max_aa * 0.9))
    provisional = [c for c in reachable if c.aa_length >= threshold]
    provisional.sort(key=lambda c: (-c.aa_length, c.start_offset))
    return tuple(c.start_offset for c in provisional[:5])


def rank_candidates(
    candidates: Sequence[CandidateStart],
    leading: InitiationSelection,
    frame_preserving: FramePreservingSelection,
) -> tuple[RankedCandidate, ...]:
    """Assign deterministic ranks and human-readable reasons across all candidates."""
    primary_off = leading.primary_offset
    lead_alts = set(leading.alternative_offsets)
    frame_off = frame_preserving.best_offset

    def sort_key(cand: CandidateStart) -> tuple[Any, ...]:
        is_primary = 0 if cand.start_offset == primary_off else 1
        has_ev = 0 if cand.has_start_specific_evidence else 1
        in_lead_alt = 0 if cand.start_offset in lead_alts else 1
        is_aug = 0 if cand.is_aug else 1
        is_annotated = 0 if cand.is_annotated_start else 1
        is_frame = 0 if cand.start_offset == frame_off else 1
        reachable = 0 if cand.route.reachable_by_scanning else 1
        nod = cand.noderer_score
        neg_nod = -(nod.value if nod and nod.is_scored and nod.value is not None else -1)
        return (
            is_primary,
            has_ev,
            in_lead_alt,
            is_aug,
            reachable,
            is_annotated,
            is_frame,
            cand.start_offset,
            neg_nod,
        )

    ordered = sorted(candidates, key=sort_key)
    ranked: list[RankedCandidate] = []
    for idx, cand in enumerate(ordered, start=1):
        reasons: list[str] = []
        if cand.has_start_specific_evidence:
            tier = "evidence_supported"
            reasons.append("matching_start_specific_evidence")
        elif cand.start_offset == primary_off:
            tier = "provisional_lead"
            reasons.extend(leading.reasons)
        elif cand.start_offset in lead_alts:
            tier = "competing_alternative"
            reasons.append("in_active_scanning_frontier")
        elif cand.is_annotated_start:
            tier = "annotation_anchor"
            reasons.append("annotated_cds_start")
        elif cand.is_aug and cand.route.reachable_by_scanning:
            tier = "reachable_aug"
            reasons.append(cand.route.access_route)
        elif cand.is_aug:
            tier = "attenuated_aug"
            reasons.append(cand.route.access_route)
        else:
            tier = "near_cognate_or_other"
            reasons.append("weak_sequence_only_evidence")
        if cand.start_offset == frame_off:
            reasons.append("best_frame_preserving_candidate")
        if cand.has_negative_experiment:
            reasons.append("negative_experiment_recorded")
        conflicts = (
            leading.model_conflicts
            if cand.start_offset == primary_off or cand.start_offset in lead_alts
            else ()
        )
        ranked.append(
            RankedCandidate(
                rank=idx,
                start_offset=cand.start_offset,
                codon=cand.codon,
                orf_class=cand.orf_class,
                tier=tier,
                reasons=tuple(dict.fromkeys(reasons)),
                conflicts=conflicts,
            )
        )
    return tuple(ranked)


def predict_start_sites(
    transcript: TranscriptInput | str | Any,
    *,
    transcript_id: str | None = None,
    gene_name: str | None = None,
    cds_start: int | None = None,
    cds_end: int | None = None,
    reference_frame_offset: int | None = None,
    five_prime_complete: bool | None = None,
    three_prime_complete: bool | None = None,
    translation_table: int | None = None,
    evidence: Sequence[StartEvidence] | None = None,
    supported_non_aug_offsets: Sequence[int] | None = None,
    junction_offsets: Sequence[int] | None = None,
    provenance: str | None = None,
    include_near_cognate: bool = True,
    near_cognate_codons: Sequence[str] = ("CTG", "GTG", "TTG"),
    extra_scorers: Sequence[SiteScorer] = (),
) -> InitiationAssessment:
    """Assess competing translation initiation sites (TIS) and candidate ORFs on one transcript.

    Enumerates candidate start codons (zero-based offsets in 5'-to-3'
    transcript orientation, distinct from transcription start sites / TSS) on a
    mature transcript or assembled RNA fragment. Runs offline using the bundled
    Noderer 2014 relative reporter model and linear-time per-frame ORF boundary
    discovery, keeping reference annotations (``annotation_anchor``), supplied
    experimental ``evidence``, and model predictions strictly separate.

    Parameters
    ----------
    transcript : TranscriptInput, str, SourceRNA, or PyEnsembl Transcript
        Mature transcript or assembled RNA fragment in 5'-to-3' orientation.
    transcript_id, gene_name, cds_start, cds_end, reference_frame_offset : optional
        Optional metadata and zero-based reference CDS boundary overrides.
    five_prime_complete, three_prime_complete : bool or None, optional
        Caller evidence that offset 0 is a verified transcription start site
        (TSS / 5' cap) and that the 3' end is complete. Missing or ``False``
        5' completeness marks upstream scanning competition uncertain.
    translation_table : int or None, optional
        NCBI genetic code table ID (defaults to transcript's declared table or ``1``).
    evidence : sequence of StartEvidence or None, optional
        Optional experimental, annotation, or negative evidence attached to
        exact zero-based start offsets. Start-specific assays
        (``initiation_footprint``, ``n_terminal_peptide``, ``riboseq_orf``,
        ``reporter_preferred``, ``internal_initiation_element``) identify a
        start site; whole-ORF occupancy, internal shared peptides, and RNA
        junction reads do not select a start site, and reference-ORF evidence
        must not be carried over to mutant start usage.
    supported_non_aug_offsets : sequence of int or None, optional
        Additional zero-based start offsets (such as ``ACG``) to retain.
    junction_offsets : sequence of int or None, optional
        Zero-based splice or fusion junction offsets on the transcript.
    provenance : str or None, optional
        Caller provenance label.
    include_near_cognate : bool, optional
        Whether to enumerate ``CTG``, ``GTG``, and ``TTG`` alongside ``ATG``
        and genetic-code starts (default ``True``).
    near_cognate_codons : sequence of str, optional
        Near-cognate start triplets included when ``include_near_cognate=True``.
    extra_scorers : sequence of callable, optional
        Optional additional site-level prediction models (for example TITER
        context scores or Diaz de Arce non-AUG context tables).

    Returns
    -------
    InitiationAssessment
        Enumerated candidates, scanning routes, per-model scores, rankings,
        reference annotation anchor, and three independent summary outputs.
    """
    normalized = normalize_transcript_input(
        transcript,
        transcript_id=transcript_id,
        gene_name=gene_name,
        cds_start=cds_start,
        cds_end=cds_end,
        reference_frame_offset=reference_frame_offset,
        five_prime_complete=five_prime_complete,
        three_prime_complete=three_prime_complete,
        translation_table=translation_table,
        evidence=evidence,
        supported_non_aug_offsets=supported_non_aug_offsets,
        junction_offsets=junction_offsets,
        provenance=provenance,
    )
    candidates = enumerate_candidates(
        normalized,
        include_near_cognate=include_near_cognate,
        near_cognate_codons=near_cognate_codons,
        extra_scorers=extra_scorers,
    )
    leading = select_leading_initiation(
        candidates,
        five_prime_complete=normalized.five_prime_complete,
        translation_table=normalized.translation_table,
    )
    frame_preserving = select_frame_preserving(normalized, candidates)
    provisional_main = select_provisional_main_orfs(normalized, candidates)
    ranked = rank_candidates(candidates, leading, frame_preserving)
    canonical_output = OutputDirectionAssessment(
        direction="not_applicable",
        fold_change=None,
        mechanisms=(),
        confidence="uncertain",
        reasons=("unpaired_single_transcript_no_baseline_comparison",),
    )
    model_names: list[str] = ["noderer2014", "kozak_prior"]
    for cand in candidates:
        for sc in cand.scores:
            if sc.model not in model_names:
                model_names.append(sc.model)
    return InitiationAssessment(
        transcript=normalized,
        candidates=candidates,
        ranked_candidates=ranked,
        leading_initiation=leading,
        frame_preserving=frame_preserving,
        canonical_output=canonical_output,
        annotation_anchor=normalized.cds_start,
        provisional_main_offsets=provisional_main,
        model_versions=tuple(model_names),
    )


def format_initiation_summary(assessment: InitiationAssessment) -> str:
    """Format a concise summary separating annotation, predicted TIS, and frame choice.

    Parameters
    ----------
    assessment : InitiationAssessment
        Single-transcript translation initiation site (TIS) assessment.

    Returns
    -------
    str
        Three-line human-readable summary naming the reference annotated coding
        start, the predicted (or evidence-supported / unresolved) translation
        start, and the best frame-preserving start separately.
    """
    anchor = assessment.annotation_anchor
    lead = assessment.leading_initiation
    frame = assessment.frame_preserving
    anchor_text = (
        f"offset {anchor} (reference annotation anchor)"
        if anchor is not None
        else "none (unannotated transcript)"
    )
    if lead.status == "evidence_supported":
        lead_detail = (
            f"primary={lead.primary_offset}, alternatives={list(lead.alternative_offsets)}"
        )
    elif lead.primary_offset is not None:
        lead_detail = (
            f"predicted={lead.primary_offset}, alternatives={list(lead.alternative_offsets)}; "
            "model prediction"
        )
    else:
        lead_detail = (
            f"unresolved, alternatives={list(lead.alternative_offsets)}; model prediction"
        )
    if lead.uncertain_access:
        lead_detail += "; 5' access uncertain"
    if lead.model_conflicts:
        lead_detail += f"; conflicts={list(lead.model_conflicts)}"
    frame_text = (
        f"{frame.status} (best={frame.best_offset}, dN={frame.residue_delta_n_term})"
    )
    return "\n".join(
        (
            f"Annotated coding start:      {anchor_text}",
            f"Predicted translation start: {lead.status} ({lead_detail})",
            f"Best frame-preserving start: {frame_text}",
        )
    )


def format_candidate_table(
    assessment: InitiationAssessment,
    *,
    limit: int = 25,
    include_near_cognate: bool = False,
) -> str:
    """Format an :class:`InitiationAssessment` as a compact aligned per-site table."""
    rows = assessment.to_rows(include_near_cognate=include_near_cognate)
    display_rows = rows if limit <= 0 else rows[:limit]
    titer_key = next(
        (
            key
            for key in ("titer_context", "titer_combined")
            if any(key in row["extra_scores"] for row in display_rows)
        ),
        None,
    )
    headers: tuple[str, ...] = (
        ("OFFSET", "CODON", "CLASS", "AA", "STOP", "KOZAK", "NODERER", "TITER", "ROUTE", "TIER")
        if titer_key is not None
        else ("OFFSET", "CODON", "CLASS", "AA", "STOP", "KOZAK", "NODERER", "ROUTE", "TIER")
    )
    formatted: list[tuple[str, ...]] = []
    for row in display_rows:
        nod_val = row["noderer_efficiency"]
        if nod_val is not None:
            nod_str = f"{nod_val} ({row['noderer_ci_low']}-{row['noderer_ci_high']})"
        else:
            nod_str = f"- ({row['noderer_unavailable'] or 'unscored'})"
        stop_str = str(row["stop_offset"]) if row["stop_offset"] is not None else "partial"
        if titer_key is not None:
            t_val = row["extra_scores"].get(titer_key)
            t_str = f"{t_val:.4f}" if isinstance(t_val, (int, float)) else "-"
            formatted.append(
                (
                    str(row["start_offset"]),
                    str(row["codon"]),
                    str(row["orf_class"]),
                    str(row["aa_length"]),
                    stop_str,
                    f"{row['kozak_key_matches']}/2",
                    nod_str,
                    t_str,
                    str(row["access_route"]),
                    str(row["tier"] or "-"),
                )
            )
        else:
            formatted.append(
                (
                    str(row["start_offset"]),
                    str(row["codon"]),
                    str(row["orf_class"]),
                    str(row["aa_length"]),
                    stop_str,
                    f"{row['kozak_key_matches']}/2",
                    nod_str,
                    str(row["access_route"]),
                    str(row["tier"] or "-"),
                )
            )
    if not formatted:
        return "No candidate initiation sites."
    widths = [
        max(len(h), *(len(r[i]) for r in formatted))
        for i, h in enumerate(headers)
    ]
    lines = ["  ".join(h.ljust(widths[i]) for i, h in enumerate(headers))]
    lines.append("  ".join("-" * w for w in widths))
    for r in formatted:
        lines.append("  ".join(r[i].ljust(widths[i]) for i, _ in enumerate(headers)))
    if 0 < limit < len(rows):
        lines.append(f"... showing {limit} of {len(rows)} candidate sites")
    return "\n".join(lines)


# Direct imports from orfdata.models.ranking remain valid through 0.x.
assess_initiation = predict_start_sites
