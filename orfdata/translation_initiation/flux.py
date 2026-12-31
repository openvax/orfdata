"""Exploratory sequential/competing-ORF ribosome scanning-flux prototype (#263).

Integrates local Noderer 2014 AUG context scores across competing and
sequential ORFs on a mature transcript using a two-scalar Markov scanning sweep
(``f_ready`` competent 43S complexes plus ``f_reload`` post-termination 40S
subunits recharging after short upstream ORFs).

Design boundaries
-----------------
- **Explicitly exploratory**: outputs carry ``model="exploratory_scanning_flux"``
  and ``units="relative_scanning_flux"``. They represent uncalibrated relative
  ribosome flux under linear scanning, leaky scanning, and short-uORF
  reinitiation, NOT calibrated in vivo translation probabilities or protein
  fold changes.
- **Non-invasive**: sits cleanly alongside :func:`~orfdata.translation_initiation.predict_start_sites`
  and :func:`~orfdata.translation_initiation.compare_start_sites` without altering their
  conservative abstention or ranking rules.
- **Simple and conserved**: four mechanistic textbook defaults (capture scale,
  maximum reinitiation retention, uORF length decay scale, and eIF2 recharging
  distance scale), zero deep-learning dependencies, and $O(K \\log K)$ runtime.
"""

from __future__ import annotations

import heapq
import math
from dataclasses import dataclass
from typing import Any

from .candidates import CandidateStart
from .ranking import InitiationAssessment, predict_start_sites
from .routes import REINITIATION_MAX_AA
from .transcript import TranscriptInput

EXPLORATORY_FLUX_CAVEAT = (
    "Exploratory mechanistic scanning flux in relative units (not calibrated "
    "in vivo translation probabilities or protein fold changes)."
)


@dataclass(frozen=True, slots=True)
class ScanningFluxParams:
    """Mechanistic parameters for the exploratory two-scalar scanning-flux sweep.

    Parameters
    ----------
    capture_scale : float, optional
        Noderer 2014 reporter efficiency denominator mapping local efficiency
        ``E`` to single-pass capture fraction ``min(max_capture, E / capture_scale)``
        (default ``130.0``).
    max_capture : float, optional
        Upper cap on single-pass AUG capture fraction (default ``0.95``).
    reinit_max : float, optional
        Maximum fraction of initiating ribosomes that remain competent to
        resume scanning after terminating a very short upstream ORF
        (default ``0.55``).
    reinit_length_scale_aa : float, optional
        Exponential decay length scale in amino acids for post-termination
        reinitiation competence ``exp(-aa_length / reinit_length_scale_aa)``
        (default ``20.0``).
    reinit_spacing_scale_nt : float, optional
        Characteristic nucleotide distance over which reloading 40S subunits
        reacquire eIF2-GTP-Met-tRNAi via ``1 - exp(-dx / reinit_spacing_scale_nt)``
        (default ``40.0``).
    reinit_max_aa : int, optional
        Hard amino-acid cutoff above which terminating ORFs contribute zero
        reinitiation flux (default ``40``).
    fallback_kozak_efficiencies : tuple of (float, float, float), optional
        Empirical Noderer medians for ``0``, ``1``, or ``2`` Kozak key-position
        matches used when an AUG lacks complete ``-6..+5`` flanks
        (default ``(63.0, 87.0, 89.0)``).
    """

    capture_scale: float = 130.0
    max_capture: float = 0.95
    reinit_max: float = 0.55
    reinit_length_scale_aa: float = 20.0
    reinit_spacing_scale_nt: float = 40.0
    reinit_max_aa: int = REINITIATION_MAX_AA
    fallback_kozak_efficiencies: tuple[float, float, float] = (63.0, 87.0, 89.0)

    def __post_init__(self) -> None:
        if self.capture_scale <= 0.0:
            raise ValueError("capture_scale must be positive")
        if not (0.0 < self.max_capture <= 1.0):
            raise ValueError("max_capture must lie in (0, 1]")
        if not (0.0 <= self.reinit_max <= 1.0):
            raise ValueError("reinit_max must lie in [0, 1]")
        if self.reinit_length_scale_aa <= 0.0:
            raise ValueError("reinit_length_scale_aa must be positive")
        if self.reinit_spacing_scale_nt <= 0.0:
            raise ValueError("reinit_spacing_scale_nt must be positive")
        if self.reinit_max_aa < 0:
            raise ValueError("reinit_max_aa must be nonnegative")
        if len(self.fallback_kozak_efficiencies) != 3:
            raise ValueError("fallback_kozak_efficiencies must contain 3 values (0, 1, 2 matches)")

    def to_dict(self) -> dict[str, Any]:
        """Serialize parameter settings to a JSON-compatible dictionary."""
        return {
            "capture_scale": self.capture_scale,
            "max_capture": self.max_capture,
            "reinit_max": self.reinit_max,
            "reinit_length_scale_aa": self.reinit_length_scale_aa,
            "reinit_spacing_scale_nt": self.reinit_spacing_scale_nt,
            "reinit_max_aa": self.reinit_max_aa,
            "fallback_kozak_efficiencies": list(self.fallback_kozak_efficiencies),
        }


@dataclass(frozen=True, slots=True)
class SiteFlux:
    """Simulated relative scanning and initiation flux at one AUG candidate."""

    start_offset: int
    codon: str
    orf_class: str
    aa_length: int
    stop_complete: bool
    end_offset: int
    incoming_flux: float
    reloaded_flux: float
    capture_fraction: float
    initiation_flux: float
    leaky_flux: float
    reinitiation_pool_added: float
    used_fallback_capture: bool
    in_reference_frame: bool

    def to_dict(self) -> dict[str, Any]:
        """Serialize this per-site flux record to a JSON-compatible dictionary."""
        return {
            "start_offset": self.start_offset,
            "codon": self.codon,
            "orf_class": self.orf_class,
            "aa_length": self.aa_length,
            "stop_complete": self.stop_complete,
            "end_offset": self.end_offset,
            "incoming_flux": self.incoming_flux,
            "reloaded_flux": self.reloaded_flux,
            "capture_fraction": self.capture_fraction,
            "initiation_flux": self.initiation_flux,
            "leaky_flux": self.leaky_flux,
            "reinitiation_pool_added": self.reinitiation_pool_added,
            "used_fallback_capture": self.used_fallback_capture,
            "in_reference_frame": self.in_reference_frame,
        }


@dataclass(frozen=True)
class ScanningFluxResult:
    """Transcript-wide output of :func:`simulate_scanning_flux`."""

    sites: tuple[SiteFlux, ...]
    params: ScanningFluxParams
    canonical_cds_offset: int | None
    canonical_cds_flux: float | None
    canonical_frame_flux: float | None
    residual_scanning_flux: float
    residual_reloading_flux: float
    five_prime_uncertain: bool
    used_fallback_capture: bool
    model: str = "exploratory_scanning_flux"
    units: str = "relative_scanning_flux"
    caveat: str = EXPLORATORY_FLUX_CAVEAT

    def flux_at(self, start_offset: int) -> SiteFlux | None:
        """Return the :class:`SiteFlux` at ``start_offset``, or ``None``."""
        for site in self.sites:
            if site.start_offset == start_offset:
                return site
        return None

    def top_sites(self, limit: int = 5) -> tuple[SiteFlux, ...]:
        """Return up to ``limit`` AUG sites ordered by descending ``initiation_flux``."""
        ordered = sorted(self.sites, key=lambda s: (-s.initiation_flux, s.start_offset))
        return tuple(ordered[:limit])

    def to_dict(self) -> dict[str, Any]:
        """Serialize this transcript-wide flux simulation to a JSON-compatible dictionary."""
        return {
            "model": self.model,
            "units": self.units,
            "caveat": self.caveat,
            "params": self.params.to_dict(),
            "canonical_cds_offset": self.canonical_cds_offset,
            "canonical_cds_flux": self.canonical_cds_flux,
            "canonical_frame_flux": self.canonical_frame_flux,
            "residual_scanning_flux": self.residual_scanning_flux,
            "residual_reloading_flux": self.residual_reloading_flux,
            "five_prime_uncertain": self.five_prime_uncertain,
            "used_fallback_capture": self.used_fallback_capture,
            "sites": [s.to_dict() for s in self.sites],
        }


@dataclass(frozen=True)
class FluxComparison:
    """Paired reference-versus-alternate exploratory scanning-flux comparison."""

    reference: ScanningFluxResult
    alternate: ScanningFluxResult
    canonical_cds_flux_delta: float | None
    canonical_frame_flux_delta: float | None
    canonical_frame_flux_ratio: float | None

    def to_dict(self) -> dict[str, Any]:
        """Serialize this paired flux comparison to a JSON-compatible dictionary."""
        return {
            "reference": self.reference.to_dict(),
            "alternate": self.alternate.to_dict(),
            "canonical_cds_flux_delta": self.canonical_cds_flux_delta,
            "canonical_frame_flux_delta": self.canonical_frame_flux_delta,
            "canonical_frame_flux_ratio": self.canonical_frame_flux_ratio,
        }


def estimate_capture_fraction(
    cand: CandidateStart,
    params: ScanningFluxParams = ScanningFluxParams(),
) -> tuple[float, bool]:
    """Map one AUG candidate's Noderer score (or Kozak fallback) to single-pass capture fraction.

    Parameters
    ----------
    cand : CandidateStart
        Candidate start site on a transcript.
    params : ScanningFluxParams, optional
        Scanning-flux model parameters.

    Returns
    -------
    tuple of (float, bool)
        ``(capture_fraction, used_fallback)``. ``used_fallback`` is ``True``
        when the Noderer 2014 window was unavailable (for example near a
        clipped 5' end) and the Kozak key-match median was used instead.
    """
    nod = cand.noderer_score
    if nod is not None and nod.is_scored and nod.value is not None:
        eff = float(nod.value)
        used_fallback = False
    else:
        matches = min(2, max(0, int(cand.kozak.key_positions_matching)))
        eff = float(params.fallback_kozak_efficiencies[matches])
        used_fallback = True
    capture = min(params.max_capture, max(0.0, eff / params.capture_scale))
    return capture, used_fallback


def simulate_scanning_flux(
    transcript_or_assessment: InitiationAssessment | TranscriptInput | str | Any,
    *,
    params: ScanningFluxParams = ScanningFluxParams(),
    cds_start: int | None = None,
    cds_end: int | None = None,
    five_prime_complete: bool | None = None,
    three_prime_complete: bool | None = None,
    translation_table: int | None = None,
) -> ScanningFluxResult:
    """Integrate relative ribosome scanning flux across competing and sequential AUG ORFs.

    Walks AUG candidates in 5'-to-3' order with two conserved scalar pools:
    ``f_ready`` (initiating-competent 43S complexes, starting at ``1.0`` at the
    5' end) and ``f_reload`` (post-termination 40S subunits from short upstream
    ORFs reloading eIF2-GTP-Met-tRNAi at rate ``1 / reinit_spacing_scale_nt``
    per nucleotide). Overlapping upstream ORFs (``end_offset > start_offset``)
    and long ORFs (``aa_length > reinit_max_aa``) return zero reinitiation flux
    before downstream starts.

    When an annotated ``cds_start`` is present, ``canonical_frame_flux`` sums
    initiation flux at ``cds_start`` plus any upstream in-frame N-terminal
    extensions sharing the canonical stop codon (while ``canonical_cds_flux``
    reports flux at ``cds_start`` alone).

    Parameters
    ----------
    transcript_or_assessment : InitiationAssessment, TranscriptInput, str, SourceRNA, or PyEnsembl Transcript
        Either a precomputed :class:`~orfdata.translation_initiation.InitiationAssessment` or a
        transcript input assessed on the fly.
    params : ScanningFluxParams, optional
        Model parameters (defaults to uncalibrated textbook constants).
    cds_start, cds_end, five_prime_complete, three_prime_complete, translation_table : optional
        Optional overrides forwarded to :func:`~orfdata.translation_initiation.predict_start_sites`
        when ``transcript_or_assessment`` is not already an
        :class:`~orfdata.translation_initiation.InitiationAssessment`.

    Returns
    -------
    ScanningFluxResult
        Per-site relative initiation flux, canonical CDS/frame totals,
        residual scanning flux, and explicit uncertainty/exploratory metadata.
    """
    if isinstance(transcript_or_assessment, InitiationAssessment):
        assessment = transcript_or_assessment
    else:
        assessment = predict_start_sites(
            transcript_or_assessment,
            cds_start=cds_start,
            cds_end=cds_end,
            five_prime_complete=five_prime_complete,
            three_prime_complete=three_prime_complete,
            translation_table=translation_table,
            include_near_cognate=False,
        )

    f_ready = 1.0
    f_reload = 0.0
    pos = 0
    # Min-heap of short terminating upstream ORFs: (end_offset, added_reloading_flux)
    termination_heap: list[tuple[int, float]] = []

    sites: list[SiteFlux] = []
    any_fallback = False
    anchor_cds = assessment.annotation_anchor
    cds_flux: float | None = None
    frame_flux: float | None = 0.0 if anchor_cds is not None else None

    for cand in assessment.candidates:
        if not cand.is_aug:
            continue
        start = cand.start_offset
        reloaded_since_prev = 0.0

        # Pop short upstream ORFs that terminated at or before this start.
        while termination_heap and termination_heap[0][0] <= start:
            end_pos, added_r = heapq.heappop(termination_heap)
            dx = end_pos - pos
            if dx > 0 and f_reload > 0.0:
                reloaded = f_reload * (1.0 - math.exp(-dx / params.reinit_spacing_scale_nt))
                f_ready += reloaded
                f_reload -= reloaded
                reloaded_since_prev += reloaded
            pos = end_pos
            f_reload += added_r

        # Advance reloading pool over remaining distance to this start.
        dx = start - pos
        if dx > 0 and f_reload > 0.0:
            reloaded = f_reload * (1.0 - math.exp(-dx / params.reinit_spacing_scale_nt))
            f_ready += reloaded
            f_reload -= reloaded
            reloaded_since_prev += reloaded
        pos = start

        incoming = f_ready
        capture, used_fb = estimate_capture_fraction(cand, params)
        any_fallback = any_fallback or used_fb
        init_flux = incoming * capture
        leaky = incoming - init_flux
        f_ready = leaky

        reinit_added = 0.0
        if params.reinit_max > 0.0 and cand.stop_complete and cand.aa_length <= params.reinit_max_aa:
            reinit_added = (
                init_flux * params.reinit_max * math.exp(-cand.aa_length / params.reinit_length_scale_aa)
            )
            if reinit_added > 0.0:
                heapq.heappush(termination_heap, (cand.end_offset, reinit_added))

        in_ref_frame = bool(
            cand.is_annotated_start
            or (
                cand.frame_relative_to_anchor == 0
                and cand.shares_anchor_stop is True
            )
        )
        if anchor_cds is not None:
            if start == anchor_cds:
                cds_flux = init_flux
            if frame_flux is not None and in_ref_frame and start <= anchor_cds:
                frame_flux += init_flux

        sites.append(
            SiteFlux(
                start_offset=start,
                codon=cand.codon,
                orf_class=cand.orf_class,
                aa_length=cand.aa_length,
                stop_complete=cand.stop_complete,
                end_offset=cand.end_offset,
                incoming_flux=incoming,
                reloaded_flux=reloaded_since_prev,
                capture_fraction=capture,
                initiation_flux=init_flux,
                leaky_flux=leaky,
                reinitiation_pool_added=reinit_added,
                used_fallback_capture=used_fb,
                in_reference_frame=in_ref_frame,
            )
        )

    return ScanningFluxResult(
        sites=tuple(sites),
        params=params,
        canonical_cds_offset=anchor_cds,
        canonical_cds_flux=cds_flux,
        canonical_frame_flux=frame_flux,
        residual_scanning_flux=f_ready,
        residual_reloading_flux=f_reload,
        five_prime_uncertain=(assessment.transcript.five_prime_complete is not True),
        used_fallback_capture=any_fallback,
    )


def compare_scanning_flux(
    reference: InitiationAssessment | TranscriptInput | str | Any,
    alternate: InitiationAssessment | TranscriptInput | str | Any,
    *,
    params: ScanningFluxParams = ScanningFluxParams(),
) -> FluxComparison:
    """Compare exploratory scanning flux between paired ``reference`` and ``alternate`` transcripts.

    Parameters
    ----------
    reference, alternate : InitiationAssessment, TranscriptInput, str, SourceRNA, or PyEnsembl Transcript
        Reference and alternate mature transcripts (or precomputed assessments).
    params : ScanningFluxParams, optional
        Model parameters applied identically to both alleles.

    Returns
    -------
    FluxComparison
        Per-allele :class:`ScanningFluxResult` plus canonical CDS/frame flux
        differences and relative ratio when defined.
    """
    ref_res = simulate_scanning_flux(reference, params=params)
    alt_res = simulate_scanning_flux(alternate, params=params)
    cds_delta = (
        alt_res.canonical_cds_flux - ref_res.canonical_cds_flux
        if ref_res.canonical_cds_flux is not None and alt_res.canonical_cds_flux is not None
        else None
    )
    frame_delta = (
        alt_res.canonical_frame_flux - ref_res.canonical_frame_flux
        if ref_res.canonical_frame_flux is not None and alt_res.canonical_frame_flux is not None
        else None
    )
    frame_ratio = (
        alt_res.canonical_frame_flux / ref_res.canonical_frame_flux
        if ref_res.canonical_frame_flux is not None
        and alt_res.canonical_frame_flux is not None
        and ref_res.canonical_frame_flux > 0.0
        else None
    )
    return FluxComparison(
        reference=ref_res,
        alternate=alt_res,
        canonical_cds_flux_delta=cds_delta,
        canonical_frame_flux_delta=frame_delta,
        canonical_frame_flux_ratio=frame_ratio,
    )
