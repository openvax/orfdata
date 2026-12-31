"""Contract checks without network access or TensorFlow."""

import numpy as np
import pytest

from orfdata.translation_initiation import (
    TranscriptInput,
    TranslationAISiteScorer,
    enumerate_candidates,
    get_tis_scorer,
)


def test_model_choice_is_explicit_and_local(monkeypatch, tmp_path):
    monkeypatch.delenv("ORFDATA_TRANSLATIONAI_WEIGHTS_DIR", raising=False)
    with pytest.raises(ValueError, match="Unknown translation initiation scorer"):
        get_tis_scorer("typo")
    with pytest.raises(ValueError, match="local weights"):
        get_tis_scorer("translationai", download=True)
    with pytest.raises(FileNotFoundError, match="ORFDATA_TRANSLATIONAI_WEIGHTS_DIR"):
        get_tis_scorer("translationai")
    monkeypatch.setenv("ORFDATA_TRANSLATIONAI_WEIGHTS_DIR", str(tmp_path))
    (tmp_path / "translationAI_2000_l1.h5").write_bytes(b"truncated")
    with pytest.raises(ValueError, match="SHA-256"):
        get_tis_scorer("translationai")


def test_scorer_uses_the_entire_transcript_once_per_model():
    sequence = "ATGACCGTGTAATGA"
    calls = []

    def model(encoded, *, training):
        calls.append(encoded)
        assert not training
        assert encoded.shape == (1, len(sequence) + 2000, 4)
        assert not encoded[:, :1000].any() and not encoded[:, -1000:].any()
        assert encoded[0, 1000:-1000].argmax(axis=-1).tolist() == ["ACGT".index(b) for b in sequence]
        predictions = np.zeros((1, len(sequence), 3))
        predictions[0, :, 1] = 0.95
        predictions[0, 0, 2] = 0.2
        predictions[0, 6, 2] = 0.1 * len(calls)

        class Output:
            def numpy(self):
                return predictions

        return Output()

    scorer = object.__new__(TranslationAISiteScorer)
    scorer.models = (model,) * 5
    candidates = enumerate_candidates(TranscriptInput(sequence), extra_scorers=(scorer,))
    assert len(calls) == 5
    sites = {c.start_offset: c.score_by_model("translationai") for c in candidates}
    assert sites[0].value == pytest.approx(0.2)
    assert sites[6].value == pytest.approx(0.3)
    assert not sites[6].affects_selection
    assert scorer.score_batch(sequence, [], 1) == ()
    for seq, table in [(sequence, 2), ("ATGN", 1)]:
        score = scorer(seq, 0, "ATG", table)
        assert score.value is None and not score.applicable and score.unavailable_reason
    with pytest.raises(ValueError, match="full codon"):
        scorer.score_batch(sequence, [len(sequence) - 2], 1)
    with pytest.raises(ValueError, match="Codon"):
        scorer(sequence, 0, "GTG", 1)
    assert len(calls) == 5
