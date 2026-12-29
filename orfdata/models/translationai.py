"""Optional, reporting-only TranslationAI scores on mature human transcripts.

The five authors' models are loaded from local files. Their non-commercial
weights are not distributed with ORFdata. See the benchmark for provenance.
"""

from __future__ import annotations

import os
from collections.abc import Sequence
from importlib import import_module
from pathlib import Path
from typing import Any

from ..cache import file_sha256
from .scoring import SiteScore

TRANSLATIONAI_REVISION = "920ff069ec8e33bfdb6b5ab1d7d496077b00d769"
# rnasys/TranslationAI, translationai/models/translationAI_2000_l{1..5}.h5
WEIGHT_DIGESTS = (
    "33020719d5cbb67422400fedccc4523f4aae7419216f01d9f7b0dc89bba34200",
    "f9ad38ec8ff9f324cff670f1841e8545330b28fd51daae52b8ead71f34cb4228",
    "477ac3f560231edffe8b77e074d0a2abb9d9b4ce0488b042101628d7f0420b14",
    "61e048125da46828b6ffb2e24b42a052a1dcaea4feb2843cad73ea4ed3c47be3",
    "1ee57f3f18b4dec9da04f4860cf425837643392f4fca145fc54dc25421558486",
)


class TranslationAISiteScorer:
    """Average the published five TranslationAI networks at each requested site.

    Parameters
    ----------
    weights_dir : path-like, optional
        Directory containing the five original HDF5 files. Defaults to
        ``ORFDATA_TRANSLATIONAI_WEIGHTS_DIR``. No network access is needed.
    """

    affects_selection = False

    def __init__(self, weights_dir: str | os.PathLike[str] | None = None):
        directory = weights_dir or os.environ.get("ORFDATA_TRANSLATIONAI_WEIGHTS_DIR")
        if not directory:
            raise FileNotFoundError("Set ORFDATA_TRANSLATIONAI_WEIGHTS_DIR to the local TranslationAI models directory")
        paths = []
        for index, digest in enumerate(WEIGHT_DIGESTS, start=1):
            path = Path(directory).expanduser() / f"translationAI_2000_l{index}.h5"
            if file_sha256(path) != digest:
                raise ValueError(f"TranslationAI weight SHA-256 mismatch: {path}")
            paths.append(path)

        try:
            load_model = import_module("tf_keras.models").load_model
        except ImportError as exc:
            raise ImportError("Install orfdata[translationai] to run TranslationAI") from exc
        self.models: tuple[Any, ...] = tuple(load_model(str(path), compile=False) for path in paths)

    def score_batch(
        self, sequence: str, start_offsets: Sequence[int], translation_table: int
    ) -> tuple[SiteScore, ...]:
        """Score zero-based codon starts in input order with one pass per model.

        Supply a complete DNA-alphabet transcript. Ambiguous transcripts and
        nonstandard genetic codes return explicit missing scores.
        """
        import numpy as np

        if any(type(i) is not int or not 0 <= i <= len(sequence) - 3 for i in start_offsets):
            raise ValueError("Each start offset must point to a full codon in the transcript")
        if not len(start_offsets):
            return ()
        reason = None
        if translation_table != 1:
            reason = "unsupported_translation_table"
        elif set(sequence) - set("ACGT"):
            reason = "ambiguous_transcript"

        values = None
        if reason is None:
            # The 2,000-nt model crops 1,000 bases on each side. Class 2 is
            # initiation, class 1 termination. Keep transcript offsets intact.
            bases = np.frombuffer(sequence.encode("ascii"), dtype="S1")
            encoded = np.zeros((1, len(sequence) + 2000, 4), dtype=np.float32)
            encoded[0, 1000:-1000] = bases[:, None] == np.array([b"A", b"C", b"G", b"T"])
            values = np.zeros(len(sequence), dtype=np.float64)
            for model in self.models:
                output = model(encoded, training=False).numpy()
                if output.shape != (1, len(sequence), 3):
                    raise ValueError("TranslationAI output does not match transcript coordinates")
                scores = output[0, :, 2]
                if not np.all((scores >= 0) & (scores <= 1)):
                    raise ValueError("Invalid TranslationAI initiation score")
                values += scores
            values /= len(self.models)
        return tuple(
            SiteScore(
                model="translationai",
                value=None if values is None else float(values[i]),
                units="translationai_tis_score",
                provenance=f"rnasys/TranslationAI@{TRANSLATIONAI_REVISION}",
                applicable=reason is None,
                unavailable_reason=reason,
                affects_selection=False,
            )
            for i in start_offsets
        )

    def __call__(self, sequence: str, start_offset: int, codon: str, translation_table: int) -> SiteScore:
        """Score one site. Prefer score_batch for multiple positions."""
        if sequence[start_offset:start_offset + 3] != codon:
            raise ValueError("Codon does not match the transcript at the requested offset")
        return self.score_batch(sequence, (start_offset,), translation_table)[0]
