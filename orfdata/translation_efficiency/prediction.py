"""Transcript-level prediction in native model units, separate from measurements."""

from __future__ import annotations

import math
import os
from dataclasses import asdict, dataclass
from functools import lru_cache
from importlib import import_module
from typing import TYPE_CHECKING, Any

import numpy as np

from ..errors import NotInstalledError
from ..reference import canonical_species
from ..sequence import genetic_code
from ..translation_initiation import TranscriptInput
from .features import spliced_transcript
from .ribonn import MAX_LEADER, MAX_SUFFIX, MAX_TRANSCRIPT, RiboNN, ribonn_tissues

if TYPE_CHECKING:
    from .simple import SimpleTranslationEfficiency

NATIVE_MODELS = {
    "homo_sapiens": ("human",),
    "mus_musculus": ("mouse",),
    "canis_lupus_familiaris": ("human", "mouse"),
}
RIBONN_VERSION = "zenodo:17258709"
RIBONN_UNITS = "ln_compositional_regression_residual"
SCORE_FIELDS = {
    RIBONN_UNITS: "mean_ln_translation_efficiency_residual",
    "ln_translation_efficiency": "ln_translation_efficiency",
    "log2_translation_efficiency": "log2_translation_efficiency",
    "linear_translation_rate": "translation_rate",
    "linear_mean_ribosome_load": "linear_mean_ribosome_load",
}


def missing_leader(utr5_len: int | None, species: str) -> bool:
    """Flag unknown/absent leaders, including canine annotations shorter than 15 nt."""
    return utr5_len is None or utr5_len < (15 if canonical_species(species) == "canis_lupus_familiaris" else 1)


def ribonn_exclusion(sequence: str, start: int | None, end: int | None, species: str) -> str | None:
    """Check a normalized spliced transcript before adding it to a RiboNN batch.

    Parameters
    ----------
    sequence : str
        Uppercase transcript-oriented DNA.
    start, end : int or None
        Half-open CDS bounds including the terminal stop, or unknown.
    species : str
        Human, mouse or dog.

    Returns
    -------
    str or None
        Explicit exclusion reason, or None for a supported input.
    """
    if canonical_species(species) not in NATIVE_MODELS:
        raise ValueError(f"Unsupported translation efficiency species {species!r}")
    if start is None or end is None:
        return "incomplete_cds"
    if type(start) is not int or type(end) is not int or not 0 <= start < end <= len(sequence):
        raise ValueError("Invalid CDS boundaries")
    if end - start < 6 or (end - start) % 3:
        return "incomplete_cds"
    if missing_leader(start, species):
        return "missing_5utr"
    if start > MAX_LEADER or len(sequence) - start > MAX_SUFFIX or len(sequence) > MAX_TRANSCRIPT:
        return "length_limit"
    if set(sequence) - set("ACGT"):
        return "ambiguous_sequence"
    code = genetic_code(1).codons
    if sequence[start:start + 3] != "ATG" or code[sequence[end - 3:end]] != "*":
        return "noncanonical_cds"
    if any(code[sequence[i:i + 3]] == "*" for i in range(start + 3, end - 3, 3)):
        return "internal_stop"
    return None


@dataclass(frozen=True, slots=True)
class TranslationPrediction:
    """A prediction for one spliced input with its own units and missingness.

    The native field selected by ``units`` holds the score. RiboNN and the
    simple model return a natural-log residual mean, with tissue scores
    or transfer source means in the same units. Missing scores stay None.
    """

    species: str
    model: str
    model_version: str
    units: str
    transfer: bool
    utr5_len: int
    missing_5utr: bool
    mean_ln_translation_efficiency_residual: float | None = None
    std_ln_translation_efficiency_residual: float | None = None
    tissue_scores: dict[str, float] | None = None
    source_means: dict[str, float] | None = None
    unavailable_reason: str | None = None
    modality: str = "predicted"
    training_revision: str | None = None
    ln_translation_efficiency: float | None = None
    log2_translation_efficiency: float | None = None
    translation_rate: float | None = None
    linear_mean_ribosome_load: float | None = None

    def to_dict(self) -> dict:
        """Export the native score (including nulls) without unrelated score columns."""
        record = asdict(self)
        for units, column in SCORE_FIELDS.items():
            if units != self.units:
                del record[column]
        if self.units != RIBONN_UNITS:
            del record["std_ln_translation_efficiency_residual"]
        return record


@dataclass(frozen=True, slots=True)
class OrthrusTranslationEfficiency:
    """A loaded six-track Orthrus encoder and fitted human/mouse translation efficiency probe.

    Supply a probe with a scikit-learn compatible predict method. Identify
    both encoder and probe in version, and specify the probe's target units.
    """

    encoder: Any
    probe: Any
    version: str
    units: str

    def predict(self, tx: TranscriptInput) -> float:
        """Apply the fitted probe to one mature RNA embedding."""
        torch = import_module("torch")
        assert tx.cds_start is not None and tx.cds_end is not None
        tracks = np.zeros((6, tx.length), dtype=np.float32)
        bases = np.frombuffer(tx.sequence.encode(), dtype=np.uint8)
        for i, base in enumerate(b"ACGT"):
            tracks[i] = bases == base
        tracks[4, tx.cds_start:tx.cds_end:3] = 1
        # Orthrus gk_utils marks each exon's last base, including the final exon.
        tracks[5, [j - 1 for j in (*tx.junction_offsets, tx.length)]] = 1
        device = next(self.encoder.parameters()).device
        with torch.inference_mode():
            embedding = self.encoder.eval().representation(
                torch.from_numpy(tracks[None]).to(device), torch.tensor([tx.length], device=device)
            )
        return float(np.asarray(self.probe.predict(embedding.cpu().numpy())).item())


@dataclass(frozen=True, slots=True)
class UTRLMTranslationEfficiency:
    """Loaded UTR-LM cell-line translation efficiency head with its species, checkpoint and output scale.

    Specify the checkpoint target units. A ribosome load stays on its linear scale.
    """

    head: Any
    species: str
    version: str
    units: str

    def predict(self, tx: TranscriptInput) -> float:
        """Score only the leader using the upstream unmasked AGCT alphabet."""
        torch = import_module("torch")
        bases = ["AGCT".index(b) + 3 for b in tx.sequence[:tx.cds_start]]
        device = next(self.head.parameters()).device
        with torch.inference_mode():
            tokens = torch.tensor([[7, *bases, 1]], device=device)
            output, _ = self.head.eval()(tokens)
        return float(output.item())


@lru_cache(maxsize=2)
def load_ribonn(species: str, weights: str, device: str) -> RiboNN:
    """Reuse the two native ensembles for successive calls with the same archive."""
    return RiboNN(species, weights, device=device)


def predict_translation_efficiency(
    utr5: str, cds: str, utr3: str, *, species: str | None = None,
    model: str | SimpleTranslationEfficiency | OrthrusTranslationEfficiency | UTRLMTranslationEfficiency = "simple",
    weights=None, device: str = "cpu",
    junction_offsets=None, cache_root=None,
) -> TranslationPrediction:
    """Predict relative translation efficiency for one spliced mRNA.

    Parameters
    ----------
    utr5, cds, utr3 : str
        Transcript-oriented DNA or RNA. Include the start and stop in CDS.
    species : str
        Human (default) or mouse. Required for joint prediction.
        Select RiboNN for dog transfer.
    model : str or SimpleTranslationEfficiency or OrthrusTranslationEfficiency or UTRLMTranslationEfficiency
        'simple' (default) for a native fit, 'joint' for the combined fit,
        'ribonn' for the RiboNN ensemble, or a loaded predictor.
    weights : path-like, optional
        RiboNN weights.zip. Defaults to ORFDATA_RIBONN_WEIGHTS. No automatic download.
    device : str
        PyTorch device for RiboNN.
    junction_offsets : iterable of int, optional
        Required for Orthrus. Supply () only for a known single exon.
    cache_root : path-like, optional
        OpenVax cache root for a local simple model.

    Returns
    -------
    TranslationPrediction
        Relative model score or explicit reason for missingness. Tissue spread
        is the population standard deviation across native output channels.
        SimpleTranslationEfficiency reports its independently fitted mean.
    """
    from .simple import (
        MODEL_VERSION,
        SimpleTranslationEfficiency,
        load_simple_translation_efficiency,
    )
    from .simple.data import native_species
    from .simple.features import transcript_features

    if species is None:
        if isinstance(model, SimpleTranslationEfficiency):
            species = model.target_species(None)
        elif isinstance(model, str) and model == "joint":
            raise ValueError("Specify the target species for a joint SimpleTranslationEfficiency fit")
        else:
            species = "human"
    species = canonical_species(species)
    if species not in NATIVE_MODELS:
        raise ValueError(f"Unsupported translation efficiency species {species!r}")
    tx = spliced_transcript(utr5, cds, utr3, junction_offsets=() if junction_offsets is None else junction_offsets)
    start, end = tx.cds_start, tx.cds_end
    assert start is not None and end is not None
    sources = NATIVE_MODELS[species]
    missing = missing_leader(start, species)

    if isinstance(model, SimpleTranslationEfficiency) or (isinstance(model, str) and model in ("simple", "joint")):
        if weights is not None or device != "cpu":
            raise ValueError("weights and device apply only to RiboNN")
        if len(sources) > 1:
            raise ValueError(
                "SimpleTranslationEfficiency supports human and mouse. "
                "Select model='ribonn' for dog transfer"
            )
        native = native_species(species)
        if isinstance(model, SimpleTranslationEfficiency):
            model.target_species(native)
        name = model.name if isinstance(model, SimpleTranslationEfficiency) else model
        metadata = (species, name, MODEL_VERSION, RIBONN_UNITS, False, start, missing)
        reason = ribonn_exclusion(tx.sequence, start, end, species)
        if reason:
            return TranslationPrediction(*metadata, unavailable_reason=reason)
        group = ("human", "mouse") if name == "joint" else native
        fitted = (
            model if isinstance(model, SimpleTranslationEfficiency)
            else load_simple_translation_efficiency(group, cache_root=cache_root)
        )
        features = transcript_features(tx.sequence, start, end, native)
        row = fitted.predict_features(features[None, :], species=native)[0]
        return TranslationPrediction(
            *metadata, float(row[0]), float(row[1:].std()),
            dict(zip(ribonn_tissues(native), row[1:].tolist(), strict=True)),
            training_revision=fitted.training_revision,
        )
    if isinstance(model, str):
        if model != "ribonn":
            raise ValueError("Expected 'simple', 'joint', 'ribonn' or a loaded translation efficiency predictor")
        metadata = (species, model, RIBONN_VERSION, RIBONN_UNITS, len(sources) > 1, start, missing)
        reason = ribonn_exclusion(tx.sequence, start, end, species)
        if reason:
            return TranslationPrediction(*metadata, unavailable_reason=reason)
        path = weights or os.getenv("ORFDATA_RIBONN_WEIGHTS")
        if not path:
            raise NotInstalledError("Supply RiboNN weights.zip or set ORFDATA_RIBONN_WEIGHTS")
        means = {}
        for native in sources:
            scores = load_ribonn(native, os.fspath(path), device).predict([(tx.sequence, start, end)])[0]
            if not np.isfinite(scores).all():
                raise ValueError("Non-finite RiboNN output")
            means[native] = float(scores.mean())
            if len(sources) == 1:
                return TranslationPrediction(
                    *metadata, means[native], float(scores.std()),
                    dict(zip(ribonn_tissues(native), scores.tolist(), strict=True)),
                )
        return TranslationPrediction(*metadata, sum(means.values()) / 2, source_means=means)

    if weights is not None or device != "cpu":
        raise ValueError("weights and device apply only to RiboNN")
    if isinstance(model, UTRLMTranslationEfficiency):
        if species != canonical_species(model.species) or len(sources) != 1:
            raise ValueError("UTR-LM requires a matching human or mouse translation efficiency head")
        name = "utr-lm"
        sequence = tx.sequence[:start]
    elif isinstance(model, OrthrusTranslationEfficiency):
        if junction_offsets is None:
            raise ValueError("Orthrus requires explicit junction_offsets")
        name = "orthrus"
        sequence = tx.sequence
    else:
        raise TypeError("Expected a loaded OrthrusTranslationEfficiency or UTRLMTranslationEfficiency")
    if not model.version.strip() or not model.units.strip():
        raise ValueError("A trained translation efficiency head requires version and units")
    if model.units not in SCORE_FIELDS:
        raise ValueError(f"Unsupported translation units {model.units!r}")
    info = (species, name, model.version, model.units, len(sources) > 1, start, missing)
    if missing or set(sequence) - set("ACGT"):
        return TranslationPrediction(*info, unavailable_reason="missing_5utr" if missing else "ambiguous_sequence")
    score = model.predict(tx)
    if not math.isfinite(score):
        raise ValueError("Non-finite translation efficiency model output")
    if model.units.startswith("linear_") and score < 0:
        raise ValueError(f"Negative {model.units} prediction")
    native_score: dict[str, Any] = {SCORE_FIELDS[model.units]: score}
    return TranslationPrediction(*info, **native_score)
