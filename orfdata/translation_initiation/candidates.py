"""Linear-time candidate start enumeration, boundary mapping, and ORF classification."""

from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import product
from typing import Any, Sequence

from ..sequence import GeneticCode, genetic_code
from .routes import RouteAssessment, assess_routes
from .scoring import KozakSummary, SiteScore, SiteScorer, score_kozak, score_noderer
from .transcript import StartEvidence, TranscriptInput

DEFAULT_NEAR_COGNATE_CODONS = frozenset({"CTG", "GTG", "TTG"})
ALL_NEAR_COGNATE_CODONS = frozenset(
    {"CTG", "GTG", "TTG", "ACG", "ATA", "ATT", "ATC", "AAG", "AGG"}
)
IUPAC_EXPANSION = {
    "A": ("A",),
    "C": ("C",),
    "G": ("G",),
    "T": ("T",),
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "B": ("C", "G", "T"),
    "D": ("A", "G", "T"),
    "H": ("A", "C", "T"),
    "V": ("A", "C", "G"),
    "N": ("A", "C", "G", "T"),
}


def codon_matches_stop(codon: str, stop_codons: frozenset[str]) -> bool:
    """Return whether an ambiguous IUPAC triplet can decode as a stop codon."""
    for bases in product(*(IUPAC_EXPANSION[b] for b in codon)):
        if "".join(bases) in stop_codons:
            return True
    return False


def find_stop_offsets_by_frame(
    sequence: str,
    code: GeneticCode,
) -> tuple[list[int | None], list[bool], list[bool]]:
    """Map every transcript offset to its first in-frame stop in one O(L) reverse pass.

    Parameters
    ----------
    sequence : str
        Normalized uppercase DNA-alphabet transcript sequence.
    code : GeneticCode
        NCBI translation table defining stop codons.

    Returns
    -------
    tuple of (list of int or None, list of bool, list of bool)
        Three parallel arrays indexed by zero-based start offset ``i``
        (``0 <= i <= len(sequence) - 3``):
        - ``stop_offsets[i]``: zero-based offset of the first in-frame stop
          codon at or after ``i + 3``, or ``None`` if the ORF runs off the 3' end.
        - ``has_ambiguous[i]``: whether any ambiguous nucleotide occurs in the
          coding region from ``i`` up to its stop (or 3' end).
        - ``stop_ambiguous[i]``: whether any ambiguous triplet strictly after
          ``i`` and before ``stop_offsets[i]`` could decode as a stop codon.
    """
    n = len(sequence)
    if n < 3:
        return [], [], []
    limit = n - 2
    stop_codons = frozenset(codon for codon, aa in code.codons.items() if aa == "*")
    stop_offsets: list[int | None] = [None] * limit
    has_ambiguous: list[bool] = [False] * limit
    stop_ambiguous: list[bool] = [False] * limit

    next_stop: list[int | None] = [None, None, None]
    ambig_ahead: list[bool] = [False, False, False]
    stop_ambig_ahead: list[bool] = [False, False, False]

    for i in range(n - 3, -1, -1):
        frame = i % 3
        codon = sequence[i : i + 3]
        # Record state strictly downstream of position i (starting at i + 3).
        stop_offsets[i] = next_stop[frame]
        codon_ambig = any(b not in "ACGT" for b in codon)
        has_ambiguous[i] = codon_ambig or ambig_ahead[frame]
        stop_ambiguous[i] = stop_ambig_ahead[frame]

        # Now incorporate codon at i into frame state for positions upstream of i.
        if not codon_ambig:
            if codon in stop_codons:
                next_stop[frame] = i
                ambig_ahead[frame] = False
                stop_ambig_ahead[frame] = False
        else:
            ambig_ahead[frame] = True
            if codon_matches_stop(codon, stop_codons):
                stop_ambig_ahead[frame] = True

    return stop_offsets, has_ambiguous, stop_ambiguous


def classify_orf_relation(
    start: int,
    end: int,
    *,
    cds_start: int | None,
    cds_end: int | None,
    frame_anchor: int | None,
) -> str:
    """Classify a candidate ORF relative to an annotated CDS or reference frame.

    Uses the same canonical relation vocabulary as :attr:`~orfdata.TranscriptORF.cds_relation`
    (``"annotated_cds"``, ``"upstream"``, ``"upstream_overlapping"``,
    ``"N_terminal_extension"``, ``"N_terminal_truncation"``,
    ``"C_terminal_truncation"``, ``"C_terminal_extension"``, ``"internal"``,
    ``"downstream_overlapping"``, ``"downstream"``, ``"in_frame_overlapping"``),
    or ``"unannotated_orf"`` when no CDS anchor is supplied.

    Crossing the main start codon (``end > cds_start``, including a stop codon
    whose bases overlap the main start codon) counts as overlap rather than
    upstream termination.
    """
    if cds_start is None and cds_end is None:
        return "unannotated_orf"
    if cds_start is not None and cds_end is not None:
        if (start, end) == (cds_start, cds_end):
            return "annotated_cds"
        if end <= cds_start:
            return "upstream"
        if start >= cds_end:
            return "downstream"
        if frame_anchor is not None and (start - frame_anchor) % 3 == 0:
            if end == cds_end:
                return "N_terminal_extension" if start < cds_start else "N_terminal_truncation"
            if start == cds_start:
                return "C_terminal_extension" if end > cds_end else "C_terminal_truncation"
            return "in_frame_overlapping"
        if start < cds_start:
            return "upstream_overlapping"
        return "internal" if end <= cds_end else "downstream_overlapping"
    if cds_start is not None:
        if start == cds_start:
            return "annotated_cds"
        if end <= cds_start:
            return "upstream"
        in_frame = frame_anchor is not None and (start - frame_anchor) % 3 == 0
        if start < cds_start:
            return "N_terminal_extension" if in_frame else "upstream_overlapping"
        return "N_terminal_truncation" if in_frame else "internal"
    # Only cds_end is known (for example after a 5' exon skip that deleted cds_start).
    assert cds_end is not None
    if start >= cds_end:
        return "downstream"
    if frame_anchor is not None and (start - frame_anchor) % 3 == 0:
        return "N_terminal_truncation" if end == cds_end else "in_frame_overlapping"
    return "internal" if end <= cds_end else "downstream_overlapping"


@dataclass(frozen=True, slots=True)
class CandidateStart:
    """One enumerated candidate translation initiation site and its ORF boundaries.

    Protein sequences are not materialized eagerly; call :meth:`translate` when
    the amino-acid sequence is needed.
    """

    start_offset: int
    codon: str
    codon_class: str
    code_eligible: bool
    translation_table: int
    stop_offset: int | None
    end_offset: int
    stop_complete: bool
    aa_length: int
    nt_length: int
    frame: int
    has_ambiguous_coding_bases: bool
    stop_ambiguous: bool
    is_annotated_start: bool
    orf_class: str
    frame_relative_to_anchor: int | None
    shares_anchor_stop: bool | None
    distance_to_next_aug: int | None
    distance_to_next_candidate: int | None
    kozak: KozakSummary
    scores: tuple[SiteScore, ...]
    support: tuple[StartEvidence, ...]
    route: RouteAssessment

    @property
    def is_aug(self) -> bool:
        """Whether this candidate begins with AUG (DNA ``ATG``)."""
        return self.codon == "ATG"

    @property
    def rna_codon(self) -> str:
        """Start codon in RNA alphabet (``T`` displayed as ``U``)."""
        return self.codon.replace("T", "U")

    @property
    def noderer_score(self) -> SiteScore | None:
        """Return the built-in Noderer 2014 :class:`SiteScore`, if present."""
        return self.score_by_model("noderer2014")

    def score_by_model(self, model_name: str) -> SiteScore | None:
        """Return the :class:`SiteScore` for ``model_name``, or ``None``."""
        for score in self.scores:
            if score.model == model_name:
                return score
        return None

    @property
    def has_start_specific_evidence(self) -> bool:
        """Whether any supporting start-specific experimental evidence matches this site."""
        return any(ev.is_start_specific for ev in self.support)

    @property
    def has_internal_initiation_support(self) -> bool:
        """Whether independent internal initiation (e.g. IRES) evidence matches this site."""
        return any(ev.is_internal_initiation for ev in self.support)

    @property
    def has_negative_experiment(self) -> bool:
        """Whether an explicit negative experiment is recorded at this site."""
        return any(ev.evidence_type == "negative_experiment" for ev in self.support)

    def translate(self, sequence: str) -> str | None:
        """Materialize the translated protein sequence lazily from ``sequence``.

        The initiator codon reads as methionine (``M``). Returns ``None`` if
        ambiguous nucleotides in the coding interval prevent exact translation.

        Parameters
        ----------
        sequence : str
            Normalized (or raw DNA/RNA) transcript sequence.

        Returns
        -------
        str or None
            Translated amino-acid sequence excluding the terminal stop codon,
            or ``None`` when ambiguous bases prevent exact decoding.
        """
        if self.has_ambiguous_coding_bases:
            return None
        seq = sequence.upper().replace("U", "T")
        code = genetic_code(self.translation_table)
        coding_end = self.stop_offset if self.stop_offset is not None else self.start_offset + 3 * self.aa_length
        if coding_end <= self.start_offset:
            return ""
        if code.codons.get(seq[self.start_offset : self.start_offset + 3]) == "*":
            return ""
        residues = ["M"]
        for offset in range(self.start_offset + 3, coding_end, 3):
            codon = seq[offset : offset + 3]
            aa = code.codons.get(codon)
            if aa is None:
                return None
            if aa == "*":
                break
            residues.append(aa)
        return "".join(residues)

    def to_dict(self) -> dict[str, Any]:
        """Serialize this candidate to a JSON-compatible dictionary."""
        return {
            "start_offset": self.start_offset,
            "codon": self.codon,
            "rna_codon": self.rna_codon,
            "codon_class": self.codon_class,
            "code_eligible": self.code_eligible,
            "translation_table": self.translation_table,
            "stop_offset": self.stop_offset,
            "end_offset": self.end_offset,
            "stop_complete": self.stop_complete,
            "aa_length": self.aa_length,
            "nt_length": self.nt_length,
            "frame": self.frame,
            "has_ambiguous_coding_bases": self.has_ambiguous_coding_bases,
            "stop_ambiguous": self.stop_ambiguous,
            "is_annotated_start": self.is_annotated_start,
            "orf_class": self.orf_class,
            "frame_relative_to_anchor": self.frame_relative_to_anchor,
            "shares_anchor_stop": self.shares_anchor_stop,
            "distance_to_next_aug": self.distance_to_next_aug,
            "distance_to_next_candidate": self.distance_to_next_candidate,
            "kozak": self.kozak.to_dict(),
            "scores": [s.to_dict() for s in self.scores],
            "support": [e.to_dict() for e in self.support],
            "route": self.route.to_dict(),
        }


def classify_codon(codon: str, code: GeneticCode) -> str:
    """Classify a candidate start codon independently of genetic-code eligibility."""
    if codon == "ATG":
        return "aug"
    if codon in ALL_NEAR_COGNATE_CODONS:
        return "near_cognate"
    if codon in code.start_codons:
        return "code_start"
    return "other_supported"


def enumerate_candidates(
    transcript: TranscriptInput,
    *,
    include_near_cognate: bool = True,
    near_cognate_codons: Sequence[str] = ("CTG", "GTG", "TTG"),
    extra_scorers: Sequence[SiteScorer] = (),
) -> tuple[CandidateStart, ...]:
    """Enumerate, map boundaries, score, and route-assess all candidate starts on a transcript.

    Parameters
    ----------
    transcript : TranscriptInput
        Validated mature transcript or assembled RNA fragment.
    include_near_cognate : bool, optional
        If ``True`` (default), enumerate ``CTG``, ``GTG``, and ``TTG`` (or
        ``near_cognate_codons``) alongside ``ATG`` and genetic-code starts.
        Annotated and evidence-supported offsets (such as ``ACG``) are always
        retained regardless of this flag.
    near_cognate_codons : sequence of str, optional
        Near-cognate start triplets to include when ``include_near_cognate=True``.
    extra_scorers : sequence of callable, optional
        Optional additional site-level scorers ``(sequence, start_offset, codon,
        translation_table) -> SiteScore | None`` (for example optional TITER
        context scores or Diaz de Arce non-AUG lookups).

    Returns
    -------
    tuple of CandidateStart
        All enumerated candidates in ascending 5'-to-3' ``start_offset`` order.
    """
    seq = transcript.sequence
    n = len(seq)
    if n < 3:
        return ()

    code = genetic_code(transcript.translation_table)
    stop_codons = frozenset(c for c, aa in code.codons.items() if aa == "*")
    stop_offsets, has_ambig, stop_ambig = find_stop_offsets_by_frame(seq, code)

    scan_codons: set[str] = {"ATG"} | set(code.start_codons)
    if include_near_cognate:
        for cod in near_cognate_codons:
            norm = cod.upper().replace("U", "T")
            if len(norm) != 3 or any(b not in "ACGT" for b in norm):
                raise ValueError(f"Invalid near-cognate codon {cod!r}")
            scan_codons.add(norm)

    evidence_by_offset: dict[int, list[StartEvidence]] = {}
    for ev in transcript.evidence:
        evidence_by_offset.setdefault(ev.start_offset, []).append(ev)

    forced_offsets: set[int] = set(evidence_by_offset.keys()) | set(
        transcript.supported_non_aug_offsets
    )
    if transcript.cds_start is not None:
        forced_offsets.add(transcript.cds_start)

    candidate_offsets: list[int] = []
    for i in range(n - 2):
        codon = seq[i : i + 3]
        if codon in scan_codons or i in forced_offsets:
            candidate_offsets.append(i)

    if not candidate_offsets:
        return ()

    # Precompute anchor stop offset when cds_start or cds_end is known.
    anchor_stop_end: int | None = transcript.cds_end
    if anchor_stop_end is None and transcript.cds_start is not None:
        cds_codon = seq[transcript.cds_start : transcript.cds_start + 3]
        cds_stop = (
            transcript.cds_start
            if cds_codon in stop_codons
            else stop_offsets[transcript.cds_start]
        )
        anchor_stop_end = None if cds_stop is None else cds_stop + 3

    # Precompute spacing to next AUG and next candidate in O(K).
    num = len(candidate_offsets)
    dist_next_cand: list[int | None] = [
        candidate_offsets[k + 1] - candidate_offsets[k] if k + 1 < num else None
        for k in range(num)
    ]
    dist_next_aug: list[int | None] = [None] * num
    next_aug_offset: int | None = None
    for k in range(num - 1, -1, -1):
        off = candidate_offsets[k]
        if next_aug_offset is not None:
            dist_next_aug[k] = next_aug_offset - off
        if seq[off : off + 3] == "ATG":
            next_aug_offset = off

    placeholder_route = RouteAssessment(
        access_route="direct_scanning",
        reachable_by_scanning=True,
        upstream_aug_count=0,
        upstream_spanning_aug_count=0,
        upstream_terminating_aug_count=0,
        upstream_strong_spanning_aug_count=0,
        upstream_strong_terminating_aug_count=0,
        nearest_upstream_terminator_aa_length=None,
        nearest_upstream_intercistronic_nt=None,
        reinitiation_permissive_upstream=False,
        leaky_scanning_required=False,
        upstream_supported_non_aug_count=0,
        internal_initiation_support=(),
        five_prime_uncertain=transcript.five_prime_complete is not True,
        three_prime_uncertain=False,
        upstream_blockers=(),
        reasons=(),
    )

    precomputed_extra: list[Sequence[SiteScore | None] | None] = []
    for scorer in extra_scorers:
        batch_fn = getattr(scorer, "score_batch", None)
        if callable(batch_fn):
            batch_result = batch_fn(seq, candidate_offsets, transcript.translation_table)
            if len(batch_result) != len(candidate_offsets):
                raise ValueError(
                    f"Batch scorer {scorer!r} returned {len(batch_result)} scores for "
                    f"{len(candidate_offsets)} candidates"
                )
            precomputed_extra.append(batch_result)
        else:
            precomputed_extra.append(None)

    preliminary: list[CandidateStart] = []
    frame_anchor = transcript.reference_frame_offset
    for idx, off in enumerate(candidate_offsets):
        codon = seq[off : off + 3]
        is_stop_codon = codon in stop_codons
        stp = off if is_stop_codon else stop_offsets[off]
        end_off = stp + 3 if stp is not None else n
        aa_len = (stp - off) // 3 if stp is not None else (n - off) // 3
        nt_len = end_off - off
        rel_frame = None if frame_anchor is None else (off - frame_anchor) % 3
        shares_stop = (
            None
            if anchor_stop_end is None
            else (stp is not None and end_off == anchor_stop_end and rel_frame == 0)
        )
        orf_class = classify_orf_relation(
            off,
            end_off,
            cds_start=transcript.cds_start,
            cds_end=transcript.cds_end,
            frame_anchor=frame_anchor,
        )
        kozak = score_kozak(seq, off, five_prime_complete=transcript.five_prime_complete)
        scores_list: list[SiteScore] = [
            score_noderer(seq, off, translation_table=transcript.translation_table)
        ]
        for scorer, batch_scores in zip(extra_scorers, precomputed_extra, strict=True):
            extra = (
                batch_scores[idx]
                if batch_scores is not None
                else scorer(seq, off, codon, transcript.translation_table)
            )
            if extra is not None:
                scores_list.append(extra)
        support = tuple(evidence_by_offset.get(off, ()))
        preliminary.append(
            CandidateStart(
                start_offset=off,
                codon=codon,
                codon_class=classify_codon(codon, code),
                code_eligible=codon in code.start_codons,
                translation_table=transcript.translation_table,
                stop_offset=stp,
                end_offset=end_off,
                stop_complete=stp is not None,
                aa_length=aa_len,
                nt_length=nt_len,
                frame=off % 3,
                has_ambiguous_coding_bases=False if is_stop_codon else has_ambig[off],
                stop_ambiguous=False if is_stop_codon else stop_ambig[off],
                is_annotated_start=(transcript.cds_start == off),
                orf_class=orf_class,
                frame_relative_to_anchor=rel_frame,
                shares_anchor_stop=shares_stop,
                distance_to_next_aug=dist_next_aug[idx],
                distance_to_next_candidate=dist_next_cand[idx],
                kozak=kozak,
                scores=tuple(scores_list),
                support=support,
                route=placeholder_route,
            )
        )

    routes = assess_routes(
        preliminary,
        five_prime_complete=transcript.five_prime_complete,
        three_prime_complete=transcript.three_prime_complete,
    )
    return tuple(replace(cand, route=route) for cand, route in zip(preliminary, routes, strict=True))
