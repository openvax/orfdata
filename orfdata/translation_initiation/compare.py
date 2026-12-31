"""Paired reference-versus-alternate initiation comparison across base-origin maps."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

from .candidates import ALL_NEAR_COGNATE_CODONS, CandidateStart
from .ranking import (
    FramePreservingSelection,
    InitiationAssessment,
    InitiationSelection,
    OutputDirectionAssessment,
    evidence_specificity_key,
    is_reinitiation_permissive_pair,
    pairwise_model_consensus,
    predict_start_sites,
    select_leading_initiation,
)
from .scoring import (
    NODERER_STRONG_THRESHOLD,
    NODERER_WEAK_THRESHOLD,
    ScoreDelta,
    SiteScorer,
    compare_allele_scores,
)
from .transcript import CoordinateMap, TranscriptInput, normalize_transcript_input


@dataclass(frozen=True, slots=True)
class PairedCandidate:
    """Base-origin pairing of a candidate start between reference and alternate transcripts."""

    status: str
    origin_kind: str
    ref_offset: int | None
    alt_offset: int | None
    ref_codon: str | None
    alt_codon: str | None
    ref_candidate: CandidateStart | None
    alt_candidate: CandidateStart | None
    start_lost: bool
    start_gained: bool
    codon_changed: bool
    stop_changed: bool
    orf_class_changed: bool
    kozak_changed: bool
    coding_flank_changed: bool
    route_changed: bool
    score_deltas: tuple[ScoreDelta, ...]
    preserves_reference_frame: bool | None
    residue_delta_n_term: int | None
    residue_delta_c_term: int | None

    @property
    def noderer_delta(self) -> ScoreDelta | None:
        """Return the Noderer 2014 :class:`ScoreDelta`, if present."""
        for d in self.score_deltas:
            if d.model == "noderer2014":
                return d
        return None

    def to_dict(self) -> dict[str, Any]:
        """Serialize this paired candidate record to a JSON-compatible dictionary."""
        return {
            "status": self.status,
            "origin_kind": self.origin_kind,
            "ref_offset": self.ref_offset,
            "alt_offset": self.alt_offset,
            "ref_codon": self.ref_codon,
            "alt_codon": self.alt_codon,
            "start_lost": self.start_lost,
            "start_gained": self.start_gained,
            "codon_changed": self.codon_changed,
            "stop_changed": self.stop_changed,
            "orf_class_changed": self.orf_class_changed,
            "kozak_changed": self.kozak_changed,
            "coding_flank_changed": self.coding_flank_changed,
            "route_changed": self.route_changed,
            "score_deltas": [d.to_dict() for d in self.score_deltas],
            "preserves_reference_frame": self.preserves_reference_frame,
            "residue_delta_n_term": self.residue_delta_n_term,
            "residue_delta_c_term": self.residue_delta_c_term,
            "ref_orf_class": self.ref_candidate.orf_class if self.ref_candidate else None,
            "alt_orf_class": self.alt_candidate.orf_class if self.alt_candidate else None,
            "ref_aa_length": self.ref_candidate.aa_length if self.ref_candidate else None,
            "alt_aa_length": self.alt_candidate.aa_length if self.alt_candidate else None,
        }


@dataclass(frozen=True)
class InitiationComparison:
    """Paired translation initiation site (TIS) comparison between reference and alternate transcripts.

    Matches candidate start sites by zero-based base origin across
    ``coordinate_map`` and keeps three outputs strictly separate:

    1. ``leading_initiation``: predicted (or start-evidence-supported) TIS, or
       ``"unresolved_alternatives"`` when models abstain.
    2. ``frame_preserving``: best reachable candidate retaining the reference
       reading frame.
    3. ``canonical_output``: model-predicted qualitative direction of canonical
       protein output (``fold_change`` remains ``None`` without calibration).

    Reference-ORF experimental evidence is never carried over to mutant start
    usage.
    """

    reference: InitiationAssessment
    alternate: InitiationAssessment
    coordinate_map: CoordinateMap
    paired_candidates: tuple[PairedCandidate, ...]
    leading_initiation: InitiationSelection
    frame_preserving: FramePreservingSelection
    canonical_output: OutputDirectionAssessment
    lost_annotated_start: PairedCandidate | None

    def gained_candidates(self, *, aug_only: bool = False) -> tuple[PairedCandidate, ...]:
        """Return candidate starts newly created on ``alternate`` (including near-cognate to AUG conversions)."""
        return tuple(
            p
            for p in self.paired_candidates
            if (p.status == "gained" or p.start_gained)
            and (not aug_only or (p.alt_codon == "ATG" and p.ref_codon != "ATG"))
        )

    def lost_candidates(self, *, aug_only: bool = False) -> tuple[PairedCandidate, ...]:
        """Return candidate starts lost by deletion or codon disruption."""
        return tuple(
            p
            for p in self.paired_candidates
            if (p.status == "lost_deleted" or p.start_lost)
            and (not aug_only or p.ref_codon == "ATG")
        )

    def retained_candidates(self, *, aug_only: bool = False) -> tuple[PairedCandidate, ...]:
        """Return candidate starts retained at their mapped base origin."""
        return tuple(
            p
            for p in self.paired_candidates
            if p.status == "retained" and (not aug_only or p.alt_codon == "ATG")
        )

    def pair_for_ref(self, ref_offset: int) -> PairedCandidate | None:
        """Return the :class:`PairedCandidate` originating from ``ref_offset``, or ``None``."""
        for p in self.paired_candidates:
            if p.ref_offset == ref_offset:
                return p
        return None

    def pair_for_alt(self, alt_offset: int) -> PairedCandidate | None:
        """Return the :class:`PairedCandidate` at ``alt_offset`` on alternate, or ``None``."""
        for p in self.paired_candidates:
            if p.alt_offset == alt_offset:
                return p
        return None

    def format_table(self, *, limit: int = 25, include_near_cognate: bool = False) -> str:
        """Format a compact aligned per-site comparison table."""
        return format_comparison_table(
            self, limit=limit, include_near_cognate=include_near_cognate
        )

    def to_dict(self) -> dict[str, Any]:
        """Serialize the paired comparison to a JSON-compatible dictionary."""
        return {
            "reference_transcript": self.reference.transcript.to_dict(),
            "alternate_transcript": self.alternate.transcript.to_dict(),
            "leading_initiation": self.leading_initiation.to_dict(),
            "frame_preserving": self.frame_preserving.to_dict(),
            "canonical_output": self.canonical_output.to_dict(),
            "lost_annotated_start": (
                self.lost_annotated_start.to_dict() if self.lost_annotated_start else None
            ),
            "paired_candidates": [p.to_dict() for p in self.paired_candidates],
        }


def evaluate_reference_frame_retention(
    alt_cand: CandidateStart,
    ref_input: TranscriptInput,
    ref_cds_end: int | None,
    coordinate_map: CoordinateMap,
) -> tuple[bool | None, int | None, int | None]:
    """Check via base origins whether ``alt_cand`` preserves the reference CDS reading frame.

    Works across SNVs, frameshift indels (such as BRCA1 ``c.68_69delAG``),
    out-of-frame exon skipping (such as BRCA2 exon 2 skip), and fusions
    (such as TMPRSS2-ERG).

    Returns
    -------
    tuple of (bool or None, int or None, int or None)
        ``(preserves_frame, residue_delta_n_term, residue_delta_c_term)``.
    """
    ref_cds_start = ref_input.cds_start
    if ref_cds_start is None:
        return None, None, None
    ref_stop_end = ref_cds_end if ref_cds_end is not None else ref_input.length
    alt_to_ref = coordinate_map.alt_to_ref

    # Find bases inside alt_cand's coding interval (before its stop) that map into reference CDS.
    alt_coding_end = alt_cand.stop_offset if alt_cand.stop_offset is not None else alt_cand.start_offset + 3 * alt_cand.aa_length
    first_in_frame_match: tuple[int, int] | None = None
    last_in_frame_match: tuple[int, int] | None = None
    in_frame_codons = 0

    for alt_pos in range(alt_cand.start_offset, alt_coding_end, 3):
        if alt_pos + 2 >= len(alt_to_ref):
            break
        r0 = alt_to_ref[alt_pos]
        if (
            r0 is not None
            and ref_cds_start <= r0 < ref_stop_end
            and (r0 - ref_cds_start) % 3 == 0
            and alt_to_ref[alt_pos + 1] == r0 + 1
            and alt_to_ref[alt_pos + 2] == r0 + 2
        ):
            in_frame_codons += 1
            if first_in_frame_match is None:
                first_in_frame_match = (alt_pos, r0)
            last_in_frame_match = (alt_pos, r0)

    if in_frame_codons == 0 or first_in_frame_match is None or last_in_frame_match is None:
        return False, None, None

    # Check stop alignment: if the reference stop exists and alt stops early (frameshift PTC),
    # distinguish intact downstream frame retention from a truncated frameshift product.
    ref_stop_offset = ref_cds_end - 3 if ref_cds_end is not None else None
    delta_c: int | None = None
    if ref_stop_offset is not None and alt_cand.stop_offset is not None:
        alt_stop_origin, _ = coordinate_map.codon_origin(alt_cand.stop_offset)
        if alt_stop_origin == ref_stop_offset:
            delta_c = 0
        else:
            # Check if alt stopped prematurely well before the reference stop.
            last_alt, last_ref = last_in_frame_match
            remaining_ref_codons = (ref_stop_offset - (last_ref + 3)) // 3
            remaining_alt_codons = (alt_cand.stop_offset - (last_alt + 3)) // 3
            delta_c = remaining_alt_codons - remaining_ref_codons
            # If this is an early frameshift PTC on the canonical start itself (e.g. BRCA1 c.68_69delAG
            # terminating at codon 39 while losing 1,825 C-terminal residues), it does NOT retain the
            # downstream reference frame through the protein body.
            if alt_stop_origin is None or alt_stop_origin < ref_stop_offset:
                # Check if the candidate actually terminates in a frameshifted tail before ref_stop.
                if remaining_ref_codons > 0 and (alt_stop_origin != ref_stop_offset):
                    return False, None, delta_c

    first_alt, first_ref = first_in_frame_match
    leading_alt_codons = (first_alt - alt_cand.start_offset) // 3
    skipped_ref_codons = (first_ref - ref_cds_start) // 3
    delta_n = leading_alt_codons - skipped_ref_codons
    return True, delta_n, delta_c


def check_local_flank_changes(
    ref_seq: str,
    alt_seq: str,
    ref_offset: int,
    alt_offset: int,
) -> tuple[bool, bool]:
    """Return ``(kozak_changed, coding_flank_changed)`` around a retained start site.

    ``kozak_changed`` checks bases ``-6..-1`` and ``+4..+5`` (the canonical Kozak
    and Noderer window). ``coding_flank_changed`` checks coding bases ``+4..+9``
    (codons 2 and 3, capturing coding-base edits such as NCF1 Var 2 and Var 4
    even when ``+6/+7`` lie outside Noderer's window).
    """
    ref_up = ref_seq[max(0, ref_offset - 6) : ref_offset]
    alt_up = alt_seq[max(0, alt_offset - 6) : alt_offset]
    ref_down5 = ref_seq[ref_offset + 3 : min(len(ref_seq), ref_offset + 5)]
    alt_down5 = alt_seq[alt_offset + 3 : min(len(alt_seq), alt_offset + 5)]
    kozak_changed = (ref_up != alt_up) or (ref_down5 != alt_down5)

    ref_down9 = ref_seq[ref_offset + 3 : min(len(ref_seq), ref_offset + 9)]
    alt_down9 = alt_seq[alt_offset + 3 : min(len(alt_seq), alt_offset + 9)]
    coding_flank_changed = ref_down9 != alt_down9
    return kozak_changed, coding_flank_changed


def compute_score_deltas(
    ref_cand: CandidateStart | None,
    alt_cand: CandidateStart | None,
) -> tuple[ScoreDelta, ...]:
    """Compute per-model allele score deltas across all models present on either allele."""
    ref_scores = {s.model: s for s in ref_cand.scores} if ref_cand else {}
    alt_scores = {s.model: s for s in alt_cand.scores} if alt_cand else {}
    models = list(dict.fromkeys((*ref_scores.keys(), *alt_scores.keys())))
    return tuple(
        compare_allele_scores(
            ref_scores.get(m),
            alt_scores.get(m),
            ref_codon=ref_cand.codon if ref_cand else None,
            alt_codon=alt_cand.codon if alt_cand else None,
        )
        for m in models
    )


def project_alternate_boundaries(
    ref_input: TranscriptInput,
    alt_input: TranscriptInput,
    coordinate_map: CoordinateMap,
) -> TranscriptInput:
    """Propagate mapped reference CDS/frame anchors onto ``alternate`` if not already set."""
    if alt_input.cds_start is not None or alt_input.cds_end is not None or alt_input.reference_frame_offset is not None:
        return alt_input
    mapped_cds_start: int | None = None
    mapped_cds_end: int | None = None
    mapped_frame: int | None = None
    if ref_input.cds_start is not None:
        mapped_cds_start = coordinate_map.map_ref_codon_to_alt(ref_input.cds_start)
    if ref_input.cds_end is not None and ref_input.cds_end >= 3:
        mapped_stop = coordinate_map.map_ref_codon_to_alt(ref_input.cds_end - 3)
        if mapped_stop is not None:
            mapped_cds_end = mapped_stop + 3
            mapped_frame = mapped_cds_end
    if mapped_frame is None and mapped_cds_start is not None:
        mapped_frame = mapped_cds_start
    if mapped_cds_start is None and mapped_cds_end is None and mapped_frame is None:
        return alt_input
    return normalize_transcript_input(
        alt_input,
        cds_start=mapped_cds_start,
        cds_end=mapped_cds_end,
        reference_frame_offset=mapped_frame,
    )


def select_paired_frame_preserving(
    ref_assessment: InitiationAssessment,
    alt_assessment: InitiationAssessment,
    paired_candidates: Sequence[PairedCandidate],
) -> FramePreservingSelection:
    """Select the best reachable alternate candidate preserving the reference CDS frame."""
    if ref_assessment.transcript.cds_start is None:
        return alt_assessment.frame_preserving

    in_frame_pairs = [
        p
        for p in paired_candidates
        if p.alt_candidate is not None and p.preserves_reference_frame is True
    ]
    if not in_frame_pairs:
        # Check if proximal near-cognates exist around the disrupted canonical start.
        return FramePreservingSelection(
            status="no_in_frame_candidate",
            best_offset=None,
            alternative_offsets=(),
            residue_delta_n_term=None,
            residue_delta_c_term=None,
            proximal_non_aug_offsets=(),
            reasons=("no_alternate_candidate_preserves_reference_reading_frame",),
        )

    # Check if the reference canonical start itself is retained and preserves the reference frame.
    ref_cds_start = ref_assessment.transcript.cds_start
    canonical_pair = next(
        (
            p
            for p in in_frame_pairs
            if p.ref_offset == ref_cds_start
            and p.status == "retained"
            and p.alt_candidate is not None
        ),
        None,
    )
    if canonical_pair is not None and canonical_pair.alt_candidate is not None:
        alts = tuple(
            p.alt_candidate.start_offset
            for p in in_frame_pairs
            if p.alt_candidate is not None
            and p.alt_candidate.start_offset != canonical_pair.alt_candidate.start_offset
            and (p.alt_candidate.is_aug or p.alt_candidate.has_start_specific_evidence)
        )
        return FramePreservingSelection(
            status="canonical_retained",
            best_offset=canonical_pair.alt_candidate.start_offset,
            alternative_offsets=alts[:10],
            residue_delta_n_term=canonical_pair.residue_delta_n_term,
            residue_delta_c_term=canonical_pair.residue_delta_c_term,
            proximal_non_aug_offsets=(),
            reasons=("canonical_start_and_reading_frame_retained",),
        )

    # Canonical start was disrupted, deleted, or frameshifted: find in-frame AUG / supported alternatives.
    table = alt_assessment.transcript.translation_table
    primary_pairs = [
        p
        for p in in_frame_pairs
        if p.alt_candidate is not None
        and (
            p.alt_candidate.is_aug
            or p.alt_candidate.has_start_specific_evidence
            or (table != 1 and p.alt_candidate.code_eligible)
        )
    ]
    primary_pairs.sort(key=lambda p: p.alt_candidate.start_offset if p.alt_candidate else 0)
    first_primary_off = (
        primary_pairs[0].alt_candidate.start_offset
        if primary_pairs and primary_pairs[0].alt_candidate is not None
        else None
    )
    # Proximal in-frame near-cognates within codons 1..15 (0..45 nt) when the canonical start
    # locus itself is retained in the transcript (not deleted by exon skipping).
    canonical_pair_any = next((p for p in paired_candidates if p.ref_offset == ref_cds_start), None)
    mapped_ref_start = (
        canonical_pair_any.alt_offset
        if canonical_pair_any is not None and canonical_pair_any.status != "lost_deleted"
        else None
    )
    if mapped_ref_start is not None:
        proximal_non_aug = tuple(
            p.alt_candidate.start_offset
            for p in in_frame_pairs
            if p.alt_candidate is not None
            and not p.alt_candidate.is_aug
            and p.alt_candidate.codon in ALL_NEAR_COGNATE_CODONS
            and mapped_ref_start <= p.alt_candidate.start_offset <= mapped_ref_start + 45
            and (first_primary_off is None or p.alt_candidate.start_offset < first_primary_off)
        )
    else:
        proximal_non_aug = ()

    if not primary_pairs:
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

    ev_pairs = [
        (p, p.alt_candidate)
        for p in primary_pairs
        if p.alt_candidate is not None and p.alt_candidate.has_start_specific_evidence
    ]
    if ev_pairs:
        ev_pairs.sort(
            key=lambda item: (evidence_specificity_key(item[1]), -item[1].start_offset),
            reverse=True,
        )
        best_pair = ev_pairs[0][0]
        reasons = ["start_specific_evidence_in_reference_frame"]
    else:
        reachable_pairs = [
            p
            for p in primary_pairs
            if p.alt_candidate is not None and p.alt_candidate.route.reachable_by_scanning
        ] or primary_pairs
        best_pair = reachable_pairs[0]
        reasons = ["earliest_reachable_in_frame_aug"]
        assert best_pair.alt_candidate is not None
        best_nod = best_pair.alt_candidate.noderer_score
        if (
            best_nod is not None
            and best_nod.is_scored
            and best_nod.value is not None
            and best_nod.value < NODERER_WEAK_THRESHOLD
        ):
            for nxt_pair in reachable_pairs[1:]:
                assert nxt_pair.alt_candidate is not None
                consensus, conflicts = pairwise_model_consensus(
                    best_pair.alt_candidate, nxt_pair.alt_candidate
                )
                if not conflicts and consensus == "b_strictly_stronger":
                    best_pair = nxt_pair
                    reasons = ["leaky_scanning_to_stronger_in_frame_aug"]
                    break
                nxt_nod = nxt_pair.alt_candidate.noderer_score
                if (
                    nxt_nod is not None
                    and nxt_nod.is_scored
                    and nxt_nod.value is not None
                    and nxt_nod.value >= NODERER_STRONG_THRESHOLD
                ):
                    break

    assert best_pair.alt_candidate is not None
    delta_n = best_pair.residue_delta_n_term
    status = (
        "in_frame_extension"
        if delta_n is not None and delta_n > 0
        else "in_frame_truncation"
    )
    alts = tuple(
        p.alt_candidate.start_offset
        for p in primary_pairs
        if p.alt_candidate is not None
        and p.alt_candidate.start_offset != best_pair.alt_candidate.start_offset
    )[:10]
    if proximal_non_aug:
        reasons.append("proximal_in_frame_near_cognates_present")
    return FramePreservingSelection(
        status=status,
        best_offset=best_pair.alt_candidate.start_offset,
        alternative_offsets=alts,
        residue_delta_n_term=delta_n,
        residue_delta_c_term=best_pair.residue_delta_c_term,
        proximal_non_aug_offsets=proximal_non_aug[:10],
        reasons=tuple(reasons),
    )


def assess_canonical_output_direction(
    ref_assessment: InitiationAssessment,
    alt_assessment: InitiationAssessment,
    paired_candidates: Sequence[PairedCandidate],
    frame_preserving: FramePreservingSelection,
) -> OutputDirectionAssessment:
    """Assess qualitative direction of canonical protein output (fold change always unassigned)."""
    ref_cds_start = ref_assessment.transcript.cds_start
    if ref_cds_start is None:
        return OutputDirectionAssessment(
            direction="unknown",
            fold_change=None,
            mechanisms=("no_annotated_canonical_cds",),
            confidence="uncertain",
            reasons=("no_reference_cds_anchor_to_assess_canonical_output",),
        )

    mechanisms: list[str] = []
    reasons: list[str] = []
    clipped_5prime = (
        ref_assessment.transcript.five_prime_complete is False
        or alt_assessment.transcript.five_prime_complete is False
    )
    if clipped_5prime:
        mechanisms.append("missing_5prime_flank_uncertain")
        reasons.append("truncated_5prime_leader_may_not_reflect_full_transcript")

    canonical_pair = next((p for p in paired_candidates if p.ref_offset == ref_cds_start), None)
    if canonical_pair is None or canonical_pair.start_lost or canonical_pair.status == "lost_deleted":
        if canonical_pair is not None and canonical_pair.status == "lost_deleted":
            mechanisms.append("canonical_start_deleted_by_splicing_or_deletion")
        else:
            mechanisms.append("canonical_start_lost")
        if frame_preserving.proximal_non_aug_offsets:
            mechanisms.append("residual_non_aug_possible_unresolved")
            reasons.append("proximal_in_frame_near_cognate_starts_allow_residual_expression")
            return OutputDirectionAssessment(
                direction="decreased",
                fold_change=None,
                mechanisms=tuple(mechanisms),
                confidence="moderate" if not clipped_5prime else "low",
                reasons=tuple(reasons),
            )
        if frame_preserving.best_offset is not None:
            mechanisms.append("downstream_in_frame_truncation_available")
            reasons.append("full_length_canonical_start_lost_shorter_in_frame_product_possible")
        else:
            reasons.append("canonical_start_lost_without_in_frame_aug_rescue")
        return OutputDirectionAssessment(
            direction="likely_abolished_or_severely_reduced",
            fold_change=None,
            mechanisms=tuple(mechanisms),
            confidence="high" if not clipped_5prime else "moderate",
            reasons=tuple(reasons),
        )

    # Canonical start codon is retained: check for premature frameshift stop first.
    if canonical_pair.stop_changed and canonical_pair.preserves_reference_frame is False:
        mechanisms.append("canonical_cds_premature_stop")
        if frame_preserving.best_offset is not None:
            mechanisms.append("frameshift_with_reinitiation_opportunity")
            reasons.append("early_frameshift_stop_abolishes_full_length_downstream_reinitiation_possible")
        else:
            reasons.append("canonical_cds_frameshifted_or_prematurely_terminated")
        return OutputDirectionAssessment(
            direction="likely_abolished_or_severely_reduced",
            fold_change=None,
            mechanisms=tuple(mechanisms),
            confidence="high" if not clipped_5prime else "moderate",
            reasons=tuple(reasons),
        )

    # Evaluate upstream AUG structural perturbations (gained, lost, overlap-shortened/extended).
    repressive = 0
    derepressive = 0
    alt_cds_start = canonical_pair.alt_offset
    assert alt_cds_start is not None

    for p in paired_candidates:
        if p.ref_offset == ref_cds_start:
            continue
        # Gained upstream AUG (including near-cognate -> AUG mutations such as GTG -> ATG)
        if (
            (p.status == "gained" or p.start_gained)
            and p.alt_candidate is not None
            and p.alt_candidate.is_aug
            and p.ref_codon != "ATG"
            and p.alt_candidate.start_offset < alt_cds_start
        ):
            cls = p.alt_candidate.orf_class
            if cls == "upstream_overlapping":
                repressive += 1
                mechanisms.append("overlapping_uorf_gained")
            elif cls == "upstream":
                repressive += 1
                mechanisms.append("uorf_gained")
            elif cls == "N_terminal_extension":
                mechanisms.append("in_frame_extension_gained")
                reasons.append("in_frame_extension_does_not_repress_reading_frame")
        # Lost upstream AUG (deleted or codon changed from ATG)
        elif (p.status == "lost_deleted" or p.start_lost) and p.ref_candidate is not None and p.ref_candidate.is_aug and p.ref_candidate.start_offset < ref_cds_start:
            cls = p.ref_candidate.orf_class
            if cls == "upstream_overlapping":
                derepressive += 1
                mechanisms.append("overlapping_uorf_lost")
            elif cls == "upstream":
                derepressive += 1
                mechanisms.append("uorf_lost")
            elif cls == "N_terminal_extension":
                mechanisms.append("in_frame_extension_lost")
        # Retained upstream AUG whose stop/class changed (e.g. HPR overlap -> non-overlapping uORF)
        elif (
            p.status == "retained"
            and p.ref_candidate is not None
            and p.alt_candidate is not None
            and p.ref_candidate.is_aug
            and p.ref_candidate.start_offset < ref_cds_start
        ):
            r_cls = p.ref_candidate.orf_class
            a_cls = p.alt_candidate.orf_class
            if r_cls == "upstream_overlapping" and a_cls == "upstream":
                derepressive += 1
                mechanisms.append("uorf_overlap_resolved")
            elif r_cls == "upstream" and a_cls == "upstream_overlapping":
                repressive += 1
                mechanisms.append("uorf_extended_to_overlap")
            elif p.kozak_changed:
                nod_d = p.noderer_delta
                if nod_d is not None and nod_d.ci_separated and nod_d.direction == "increased":
                    repressive += 1
                    mechanisms.append("uorf_kozak_strengthened")
                elif nod_d is not None and nod_d.ci_separated and nod_d.direction == "decreased":
                    derepressive += 1
                    mechanisms.append("uorf_kozak_weakened")

    # Canonical start Kozak / coding-flank change.
    nod_delta = canonical_pair.noderer_delta
    ref_m3 = canonical_pair.ref_candidate.kozak.minus3_purine if canonical_pair.ref_candidate else None
    alt_m3 = canonical_pair.alt_candidate.kozak.minus3_purine if canonical_pair.alt_candidate else None
    minus3_class_switch = ref_m3 is not None and alt_m3 is not None and ref_m3 != alt_m3

    if canonical_pair.coding_flank_changed:
        mechanisms.append("coding_sequence_altered_near_start")
        reasons.append("coding_bases_near_start_may_affect_protein_independently_of_initiation")
    if canonical_pair.kozak_changed:
        if nod_delta is not None and nod_delta.direction == "increased":
            mechanisms.append("kozak_strengthened")
            if (nod_delta.ci_separated or minus3_class_switch) and not canonical_pair.coding_flank_changed:
                derepressive += 1
        elif nod_delta is not None and nod_delta.direction == "decreased":
            mechanisms.append("kozak_weakened")
            if (nod_delta.ci_separated or minus3_class_switch) and not canonical_pair.coding_flank_changed:
                repressive += 1
        elif nod_delta is not None and nod_delta.direction == "unchanged":
            mechanisms.append("kozak_change_noderer_tied")

    mechanisms = list(dict.fromkeys(mechanisms))
    if repressive > 0 and derepressive > 0:
        mechanisms.append("multiple_conflicting_mechanisms")
        reasons.append("concurrent_repressive_and_derepressive_changes")
        return OutputDirectionAssessment(
            direction="unknown",
            fold_change=None,
            mechanisms=tuple(mechanisms),
            confidence="uncertain",
            reasons=tuple(reasons),
        )
    if repressive > 0:
        conf = "low" if clipped_5prime else ("high" if any(m in mechanisms for m in ("overlapping_uorf_gained", "uorf_extended_to_overlap", "uorf_gained")) else "moderate")
        reasons.append("repressive_initiation_perturbation")
        return OutputDirectionAssessment(
            direction="decreased",
            fold_change=None,
            mechanisms=tuple(mechanisms),
            confidence=conf,
            reasons=tuple(reasons),
        )
    if derepressive > 0:
        conf = "low" if clipped_5prime else ("high" if any(m in mechanisms for m in ("overlapping_uorf_lost", "uorf_overlap_resolved", "uorf_lost")) else "moderate")
        reasons.append("derepressive_initiation_perturbation")
        return OutputDirectionAssessment(
            direction="increased",
            fold_change=None,
            mechanisms=tuple(mechanisms),
            confidence=conf,
            reasons=tuple(reasons),
        )

    if any(
        m in mechanisms
        for m in (
            "in_frame_extension_gained",
            "in_frame_extension_lost",
            "coding_sequence_altered_near_start",
            "kozak_strengthened",
            "kozak_weakened",
            "kozak_change_noderer_tied",
        )
    ):
        if "kozak_strengthened" in mechanisms or "kozak_weakened" in mechanisms:
            reasons.append("small_or_ci_overlapping_kozak_change_or_coding_confounder")
        return OutputDirectionAssessment(
            direction="unknown",
            fold_change=None,
            mechanisms=tuple(mechanisms),
            confidence="uncertain",
            reasons=tuple(reasons),
        )

    if ref_assessment.transcript.sequence == alt_assessment.transcript.sequence:
        return OutputDirectionAssessment(
            direction="unchanged",
            fold_change=None,
            mechanisms=("identical_sequences",),
            confidence="high" if not clipped_5prime else "low",
            reasons=("reference_and_alternate_sequences_identical",),
        )

    return OutputDirectionAssessment(
        direction="unknown",
        fold_change=None,
        mechanisms=tuple(mechanisms) if mechanisms else ("no_canonical_initiation_mechanism_detected",),
        confidence="uncertain",
        reasons=tuple(reasons) if reasons else ("change_does_not_alter_modeled_initiation_determinants",),
    )


def select_paired_leading_initiation(
    ref_assessment: InitiationAssessment,
    alt_assessment: InitiationAssessment,
    paired_candidates: Sequence[PairedCandidate],
    lost_annotated_start: PairedCandidate | None,
) -> InitiationSelection:
    """Determine leading initiation on ``alternate``, focusing on post-loss locus when appropriate."""
    # When the canonical start was lost AND all upstream AUGs before the disrupted locus are
    # unchanged short reinitiation-permissive uORFs (as in MLH1 c.1A>G with its unchanged 2-aa
    # 5' UTR uORF at offset 105), compare the competing starts from the disrupted locus onward
    # so unchanged 5' uORFs do not obscure downstream start competition!
    if lost_annotated_start is not None:
        locus_offset = lost_annotated_start.alt_offset
        if locus_offset is None and ref_assessment.transcript.cds_start is not None:
            ref_cds = ref_assessment.transcript.cds_start
            downstream_alts = [
                p.alt_offset
                for p in paired_candidates
                if p.ref_offset is not None and p.ref_offset > ref_cds and p.alt_offset is not None
            ]
            if downstream_alts:
                locus_offset = min(downstream_alts)
        if locus_offset is not None and locus_offset > 0:
            upstream_augs = [
                c
                for c in alt_assessment.candidates
                if c.is_aug and c.start_offset < locus_offset
            ]
            downstream_augs = [
                c
                for c in alt_assessment.candidates
                if c.is_aug and c.start_offset >= locus_offset
            ]
            if upstream_augs and downstream_augs:
                all_upstream_unchanged_reinit = all(
                    is_reinitiation_permissive_pair(u, downstream_augs[0])
                    and any(
                        p.alt_offset == u.start_offset
                        and p.status == "retained"
                        and not p.stop_changed
                        and not p.kozak_changed
                        for p in paired_candidates
                    )
                    for u in upstream_augs
                )
                if all_upstream_unchanged_reinit:
                    return select_leading_initiation(
                        alt_assessment.candidates,
                        five_prime_complete=alt_assessment.transcript.five_prime_complete,
                        translation_table=alt_assessment.transcript.translation_table,
                        min_offset=locus_offset,
                    )
    return alt_assessment.leading_initiation


def compare_start_sites(
    reference: TranscriptInput | str | Any,
    alternate: TranscriptInput | str | Any,
    coordinate_map: CoordinateMap,
    *,
    include_near_cognate: bool = True,
    near_cognate_codons: Sequence[str] = ("CTG", "GTG", "TTG"),
    extra_scorers: Sequence[SiteScorer] = (),
) -> InitiationComparison:
    """Compare competing translation initiation sites (TIS) between reference and alternate transcripts.

    Reuses :func:`predict_start_sites` identically on both molecules and matches
    candidate start codons by zero-based 5'-to-3' base origin through
    ``coordinate_map`` (supporting substitutions, indels, splice changes, exon
    skipping, and fusions). Reference annotations, candidate codons, model
    predictions, and supplied experimental evidence stay separate; reference-ORF
    experimental evidence is never carried over to mutant start usage.

    Parameters
    ----------
    reference : TranscriptInput, str, SourceRNA, or PyEnsembl Transcript
        Reference (wild-type or germline) mature transcript.
    alternate : TranscriptInput, str, SourceRNA, or PyEnsembl Transcript
        Alternate (mutant, spliced, edited, or fusion) mature transcript.
    coordinate_map : CoordinateMap
        Per-base zero-based origin map from ``alternate`` offsets to
        ``reference`` offsets.
    include_near_cognate : bool, optional
        Whether to enumerate ``CTG``, ``GTG``, and ``TTG`` alongside ``ATG``
        and genetic-code starts (default ``True``).
    near_cognate_codons : sequence of str, optional
        Near-cognate start triplets included when ``include_near_cognate=True``.
    extra_scorers : sequence of callable, optional
        Optional additional site-level prediction models applied to both alleles.

    Returns
    -------
    InitiationComparison
        Paired assessment preserving lost annotated starts, gained starts,
        retained starts with changed stops/contexts/routes, and three
        independent outputs (predicted TIS, frame preservation, and
        model-predicted canonical output direction).

    Raises
    ------
    ValueError
        If ``coordinate_map`` lengths disagree with ``reference`` or ``alternate``.
    """
    if not isinstance(coordinate_map, CoordinateMap):
        raise TypeError("coordinate_map must be a CoordinateMap instance")

    ref_input = normalize_transcript_input(reference)
    alt_input = normalize_transcript_input(alternate)
    if coordinate_map.ref_length != ref_input.length:
        raise ValueError(
            f"coordinate_map.ref_length ({coordinate_map.ref_length}) disagrees with "
            f"reference length ({ref_input.length})"
        )
    if coordinate_map.alt_length != alt_input.length:
        raise ValueError(
            f"coordinate_map.alt_length ({coordinate_map.alt_length}) disagrees with "
            f"alternate length ({alt_input.length})"
        )

    alt_projected = project_alternate_boundaries(ref_input, alt_input, coordinate_map)

    ref_assessment = predict_start_sites(
        ref_input,
        include_near_cognate=include_near_cognate,
        near_cognate_codons=near_cognate_codons,
        extra_scorers=extra_scorers,
    )
    alt_assessment = predict_start_sites(
        alt_projected,
        include_near_cognate=include_near_cognate,
        near_cognate_codons=near_cognate_codons,
        extra_scorers=extra_scorers,
    )

    ref_by_offset = {c.start_offset: c for c in ref_assessment.candidates}
    matched_ref_offsets: set[int] = set()
    ref_cds_end = ref_input.cds_end
    if ref_cds_end is None and ref_input.cds_start is not None:
        ref_cds_cand = ref_by_offset.get(ref_input.cds_start)
        if ref_cds_cand is not None and ref_cds_cand.stop_complete:
            ref_cds_end = ref_cds_cand.end_offset

    paired: list[PairedCandidate] = []
    ref_seq = ref_input.sequence
    alt_seq = alt_projected.sequence

    for alt_cand in alt_assessment.candidates:
        ref_origin, origin_kind = coordinate_map.codon_origin(alt_cand.start_offset)
        preserves_frame, delta_n, delta_c = evaluate_reference_frame_retention(
            alt_cand, ref_input, ref_cds_end, coordinate_map
        )
        if origin_kind == "mapped_contiguous" and ref_origin is not None:
            ref_cand = ref_by_offset.get(ref_origin)
            if ref_cand is not None:
                matched_ref_offsets.add(ref_origin)
                codon_changed = ref_cand.codon != alt_cand.codon
                status = "codon_changed" if codon_changed else "retained"
                start_lost = (
                    (ref_cand.is_aug and not alt_cand.is_aug)
                    or (ref_cand.is_annotated_start and codon_changed)
                )
                start_gained = not ref_cand.is_aug and alt_cand.is_aug
                # Check if stop changed (either completeness, aa_length, or mapped stop origin).
                stop_changed = ref_cand.stop_complete != alt_cand.stop_complete or ref_cand.aa_length != alt_cand.aa_length
                if not stop_changed and ref_cand.stop_offset is not None and alt_cand.stop_offset is not None:
                    alt_stop_origin, _ = coordinate_map.codon_origin(alt_cand.stop_offset)
                    if alt_stop_origin != ref_cand.stop_offset:
                        stop_changed = True
                orf_class_changed = ref_cand.orf_class != alt_cand.orf_class
                kozak_changed, coding_flank_changed = check_local_flank_changes(
                    ref_seq, alt_seq, ref_cand.start_offset, alt_cand.start_offset
                )
                route_changed = (
                    ref_cand.route.access_route != alt_cand.route.access_route
                    or ref_cand.route.upstream_aug_count != alt_cand.route.upstream_aug_count
                    or ref_cand.route.upstream_spanning_aug_count != alt_cand.route.upstream_spanning_aug_count
                    or ref_cand.route.upstream_strong_spanning_aug_count != alt_cand.route.upstream_strong_spanning_aug_count
                    or ref_cand.route.reinitiation_permissive_upstream != alt_cand.route.reinitiation_permissive_upstream
                )
                paired.append(
                    PairedCandidate(
                        status=status,
                        origin_kind=origin_kind,
                        ref_offset=ref_cand.start_offset,
                        alt_offset=alt_cand.start_offset,
                        ref_codon=ref_cand.codon,
                        alt_codon=alt_cand.codon,
                        ref_candidate=ref_cand,
                        alt_candidate=alt_cand,
                        start_lost=start_lost,
                        start_gained=start_gained,
                        codon_changed=codon_changed,
                        stop_changed=stop_changed,
                        orf_class_changed=orf_class_changed,
                        kozak_changed=kozak_changed,
                        coding_flank_changed=coding_flank_changed,
                        route_changed=route_changed,
                        score_deltas=compute_score_deltas(ref_cand, alt_cand),
                        preserves_reference_frame=preserves_frame,
                        residue_delta_n_term=delta_n,
                        residue_delta_c_term=delta_c,
                    )
                )
                continue
            # Mapped contiguous bases, but reference codon was not an enumerated candidate (e.g. AGG -> ATG).
            ref_codon_str = ref_seq[ref_origin : ref_origin + 3]
            paired.append(
                PairedCandidate(
                    status="gained",
                    origin_kind=origin_kind,
                    ref_offset=ref_origin,
                    alt_offset=alt_cand.start_offset,
                    ref_codon=ref_codon_str,
                    alt_codon=alt_cand.codon,
                    ref_candidate=None,
                    alt_candidate=alt_cand,
                    start_lost=False,
                    start_gained=True,
                    codon_changed=(ref_codon_str != alt_cand.codon),
                    stop_changed=True,
                    orf_class_changed=True,
                    kozak_changed=True,
                    coding_flank_changed=False,
                    route_changed=True,
                    score_deltas=compute_score_deltas(None, alt_cand),
                    preserves_reference_frame=preserves_frame,
                    residue_delta_n_term=delta_n,
                    residue_delta_c_term=delta_c,
                )
            )
            continue

        # Gained across a join or inside a novel insertion.
        paired.append(
            PairedCandidate(
                status="gained",
                origin_kind=origin_kind,
                ref_offset=None,
                alt_offset=alt_cand.start_offset,
                ref_codon=None,
                alt_codon=alt_cand.codon,
                ref_candidate=None,
                alt_candidate=alt_cand,
                start_lost=False,
                start_gained=True,
                codon_changed=False,
                stop_changed=True,
                orf_class_changed=True,
                kozak_changed=True,
                coding_flank_changed=False,
                route_changed=True,
                score_deltas=compute_score_deltas(None, alt_cand),
                preserves_reference_frame=preserves_frame,
                residue_delta_n_term=delta_n,
                residue_delta_c_term=delta_c,
            )
        )

    # Preserve every unmatched reference candidate (deleted or mutated to a non-candidate codon).
    for ref_cand in ref_assessment.candidates:
        if ref_cand.start_offset in matched_ref_offsets:
            continue
        mapped_alt = coordinate_map.map_ref_codon_to_alt(ref_cand.start_offset)
        if mapped_alt is not None:
            alt_codon_str = alt_seq[mapped_alt : mapped_alt + 3]
            paired.append(
                PairedCandidate(
                    status="codon_changed",
                    origin_kind="mapped_contiguous",
                    ref_offset=ref_cand.start_offset,
                    alt_offset=mapped_alt,
                    ref_codon=ref_cand.codon,
                    alt_codon=alt_codon_str,
                    ref_candidate=ref_cand,
                    alt_candidate=None,
                    start_lost=True,
                    start_gained=False,
                    codon_changed=True,
                    stop_changed=True,
                    orf_class_changed=True,
                    kozak_changed=False,
                    coding_flank_changed=False,
                    route_changed=True,
                    score_deltas=compute_score_deltas(ref_cand, None),
                    preserves_reference_frame=False,
                    residue_delta_n_term=None,
                    residue_delta_c_term=None,
                )
            )
        else:
            paired.append(
                PairedCandidate(
                    status="lost_deleted",
                    origin_kind="deleted",
                    ref_offset=ref_cand.start_offset,
                    alt_offset=None,
                    ref_codon=ref_cand.codon,
                    alt_codon=None,
                    ref_candidate=ref_cand,
                    alt_candidate=None,
                    start_lost=True,
                    start_gained=False,
                    codon_changed=False,
                    stop_changed=True,
                    orf_class_changed=True,
                    kozak_changed=False,
                    coding_flank_changed=False,
                    route_changed=True,
                    score_deltas=compute_score_deltas(ref_cand, None),
                    preserves_reference_frame=False,
                    residue_delta_n_term=None,
                    residue_delta_c_term=None,
                )
            )

    paired.sort(
        key=lambda p: (
            p.alt_offset if p.alt_offset is not None else 10**9,
            p.ref_offset if p.ref_offset is not None else 10**9,
        )
    )
    paired_tuple = tuple(paired)

    lost_annotated: PairedCandidate | None = None
    if ref_input.cds_start is not None:
        for p in paired_tuple:
            if p.ref_offset == ref_input.cds_start and (p.start_lost or p.status == "lost_deleted"):
                lost_annotated = p
                break

    frame_preserving = select_paired_frame_preserving(
        ref_assessment, alt_assessment, paired_tuple
    )
    leading = select_paired_leading_initiation(
        ref_assessment, alt_assessment, paired_tuple, lost_annotated
    )
    canonical_output = assess_canonical_output_direction(
        ref_assessment, alt_assessment, paired_tuple, frame_preserving
    )
    return InitiationComparison(
        reference=ref_assessment,
        alternate=alt_assessment,
        coordinate_map=coordinate_map,
        paired_candidates=paired_tuple,
        leading_initiation=leading,
        frame_preserving=frame_preserving,
        canonical_output=canonical_output,
        lost_annotated_start=lost_annotated,
    )


def format_comparison_table(
    comparison: InitiationComparison,
    *,
    limit: int = 25,
    include_near_cognate: bool = False,
) -> str:
    """Format an :class:`InitiationComparison` as a compact aligned per-site table."""
    rows = [
        p
        for p in comparison.paired_candidates
        if include_near_cognate
        or p.ref_codon == "ATG"
        or p.alt_codon == "ATG"
        or (p.ref_candidate is not None and p.ref_candidate.is_annotated_start)
        or (p.alt_candidate is not None and p.alt_candidate.is_annotated_start)
        or (p.ref_candidate is not None and p.ref_candidate.has_start_specific_evidence)
        or (p.alt_candidate is not None and p.alt_candidate.has_start_specific_evidence)
    ]
    display = rows if limit <= 0 else rows[:limit]
    headers = ("STATUS", "REF_OFF", "ALT_OFF", "CODONS", "AA_REF->ALT", "NODERER", "FRAME", "FLAGS")
    formatted: list[tuple[str, ...]] = []
    for p in display:
        codons = f"{p.ref_codon or '-'}->{p.alt_codon or '-'}"
        aa_str = f"{p.ref_candidate.aa_length if p.ref_candidate else '-'}->{p.alt_candidate.aa_length if p.alt_candidate else '-'}"
        nd = p.noderer_delta
        if nd is None:
            nod_str = "-"
        elif nd.delta is not None:
            sign = "+" if nd.delta > 0 else ""
            nod_str = f"{nd.ref_value}->{nd.alt_value} ({sign}{nd.delta})"
        else:
            nod_str = f"{nd.ref_value if nd.ref_value is not None else '-'}->{nd.alt_value if nd.alt_value is not None else '-'}"
        frame_str = (
            f"in_frame(dN={p.residue_delta_n_term})"
            if p.preserves_reference_frame
            else "out_of_frame"
            if p.preserves_reference_frame is False
            else "-"
        )
        flags = [
            name
            for name, cond in (
                ("start_lost", p.start_lost),
                ("stop", p.stop_changed),
                ("class", p.orf_class_changed),
                ("kozak", p.kozak_changed),
                ("coding", p.coding_flank_changed),
                ("route", p.route_changed),
            )
            if cond
        ]
        formatted.append(
            (
                p.status,
                "-" if p.ref_offset is None else str(p.ref_offset),
                "-" if p.alt_offset is None else str(p.alt_offset),
                codons,
                aa_str,
                nod_str,
                frame_str,
                ",".join(flags) or "-",
            )
        )
    if not formatted:
        return "No paired candidate initiation sites."
    widths = [max(len(h), *(len(r[i]) for r in formatted)) for i, h in enumerate(headers)]
    lines = ["  ".join(h.ljust(widths[i]) for i, h in enumerate(headers))]
    lines.append("  ".join("-" * w for w in widths))
    for r in formatted:
        lines.append("  ".join(r[i].ljust(widths[i]) for i, _ in enumerate(headers)))
    if 0 < limit < len(rows):
        lines.append(f"... showing {limit} of {len(rows)} paired candidate sites")
    return "\n".join(lines)


# Direct imports from orfdata.models.compare remain valid through 0.x.
compare_initiation = compare_start_sites
