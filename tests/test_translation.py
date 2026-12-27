"""Reference release slices, scope integrity and spliced RNA predictions."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from orfdata import NotInstalledError, load_translation_table, predict_translation_efficiency
from orfdata.cache import file_sha256
from orfdata.cli import run
from orfdata.models import TranscriptInput
from orfdata.translation import (
    TranslationTable,
    ribonn_exclusion,
    spliced_transcript,
    translation_features,
    translation_path,
)

DATA = Path(__file__).parent / "data"
MOUSE = dict(species="mouse", assembly="GRCm39", ensembl_release=115)
DOG = dict(species="dog", assembly="ROS_Cfam_1.0", ensembl_release=115)


def release_slice(species="mouse"):
    rows = json.loads((DATA / "translation" / f"{species}.json").read_text())
    frame = pd.DataFrame(rows)
    for col in ("mean_predicted_te", "std_predicted_te"):
        frame[col] = frame[col].astype("Float32")
    return frame


def test_distinct_mouse_isoforms_and_exact_versioned_lookup(tmp_path):
    path = tmp_path / "mouse.parquet"
    release_slice().to_parquet(path)
    table = load_translation_table(**MOUSE, path=path)
    primary = table.canonical("ENSMUSG00000095041")
    other = table.lookup("ENSMUST00000179505.8")
    assert other == table.lookup("ENSMUST00000179505")
    assert primary["transcript_id"] == "ENSMUST00000178343"
    assert primary["cds_len"] == other["cds_len"] == 441
    assert (primary["utr5_len"], other["utr5_len"]) == (1074, 295)
    assert primary["mean_predicted_te"] == pytest.approx(0.318157, abs=1e-6)
    assert other["mean_predicted_te"] == pytest.approx(0.707576, abs=1e-6)
    assert primary["modality"] == "predicted" and not primary["transfer"]
    with pytest.raises(ValueError, match="version mismatch"):
        table.lookup("ENSMUST00000179505.7")
    with pytest.raises(KeyError):
        table.lookup("ENSMUST00000000000")
    with pytest.raises(KeyError):
        table.canonical("ENSMUSG00000000000")
    for overrides in (dict(species="human"), dict(assembly="GRCm38"), dict(ensembl_release=114)):
        with pytest.raises(ValueError, match="mismatch"):
            load_translation_table(path=path, **(MOUSE | overrides))


@pytest.mark.parametrize("field,bad_value", [
    ("ensembl_release", 114), ("modality", "measured"), ("transfer", True),
    ("mean_predicted_te", np.inf), ("std_predicted_te", -1), ("missing_5utr", True),
    ("is_canonical", True), ("transcript_id", "ENSMUST00000178343"),
])
def test_reject_invalid_or_mixed_rows(field, bad_value):
    frame = release_slice()
    frame.loc[0, field] = bad_value
    with pytest.raises(ValueError):
        TranslationTable(frame, **MOUSE)


def test_datacache_scoped_offline_and_verified_install(tmp_path, monkeypatch):
    from orfdata import data_info, data_path, fetch_data
    from orfdata.translation import table

    path = tmp_path / "verified.parquet"
    release_slice().to_parquet(path)
    pin = dict(url=path.as_uri(), sha256=file_sha256(path), size=path.stat().st_size)
    release = dict(MOUSE, species="mus_musculus", version="1", assets=dict(summary=pin))
    monkeypatch.setattr(table, "translation_releases", lambda: [release])
    with pytest.raises(NotInstalledError):
        translation_path(**MOUSE, cache_root=tmp_path)
    with pytest.raises(ValueError, match="Ensembl release"):
        translation_path(**(MOUSE | dict(ensembl_release=114)), cache_root=tmp_path, download=True)
    installed = translation_path(**MOUSE, cache_root=tmp_path, download=True)
    name = "ribonn-mouse-GRCm39-115-summary"
    assert data_path(name, cache_root=tmp_path) == installed
    assert file_sha256(installed) == pin["sha256"]
    assert len(load_translation_table(**MOUSE, cache_root=tmp_path).frame) == 2
    installed.write_bytes(b"damaged")
    from datacache import FileValidationError
    with pytest.raises(FileValidationError):
        translation_path(**MOUSE, cache_root=tmp_path)
    assert data_info(name, cache_root=tmp_path, verify_files=True)["status"] == "damaged"
    assert fetch_data(name, cache_root=tmp_path)["acquired"] == "repaired"
    assert file_sha256(translation_path(**MOUSE, cache_root=tmp_path)) == pin["sha256"]


def test_features_use_spliced_boundaries_and_keep_missingness():
    # First upstream AUG terminates within the leader, the second overlaps the CDS.
    tx = spliced_transcript("auguaaaugccc", "auggcuuag", "cca", junction_offsets=(2, 13))
    f = translation_features(tx)
    assert (f.utr5_len, f.cds_len, f.utr3_len) == (12, 9, 3)
    assert (f.n_uaug, f.n_uorf, f.kozak_matches) == (2, 1, 1)
    assert f.cap60_mfe is f.aug_mfe is None
    assert tx.sequence[tx.cds_start:tx.cds_end] == "ATGGCTTAG"
    for leader in ("", "NCC"):
        partial = translation_features(spliced_transcript(leader, "ATGGCCTAG", ""))
        assert partial.n_uaug is partial.n_uorf is partial.kozak_matches is None
    with pytest.raises(ValueError, match="boundaries"):
        translation_features(TranscriptInput("CCCATGGCCTAG"))
    with pytest.raises(ValueError, match="Invalid nucleotide"):
        spliced_transcript("AAA", "ATG*AA", "")


def test_real_human_spliced_features():
    data = json.loads((DATA / "initiation/curated_controls.json").read_text())
    ref = data["transcripts"]["IFNGR2"]
    seq, start, end = ref["sequence"], ref["cds_start"], ref["cds_end"]
    tx = spliced_transcript(seq[:start], seq[start:end], seq[end:])
    f = translation_features(tx)
    assert (f.n_uaug, f.n_uorf, f.kozak_matches) == (1, 1, 1)
    assert (f.utr5_len, f.cds_len, f.utr3_len) == (131, 1014, 554)


def test_viennarna_complete_windows_only():
    pytest.importorskip("RNA")
    data = json.loads((DATA / "initiation/curated_controls.json").read_text())
    ref = data["transcripts"]["IFNGR2"]
    seq, start, end = ref["sequence"], ref["cds_start"], ref["cds_end"]
    tx = spliced_transcript(seq[:start], seq[start:end], seq[end:])
    folded = translation_features(tx, fold=True)
    assert folded.cap60_mfe == pytest.approx(-27.3, abs=0.1)
    assert folded.aug_mfe == pytest.approx(-21.5, abs=0.1)
    short = translation_features(spliced_transcript("CCA", "ATGGACTGA", ""), fold=True)
    assert short.cap60_mfe is short.aug_mfe is None


def test_ribonn_exclusions_are_explicit_before_loading_any_weights():
    for leader, coding, trailer, why in (
        ("", "ATGTAA", "", "missing_5utr"),
        ("A", "ATGGTAA", "", "incomplete_cds"),
        ("A", "ATGAAC", "", "noncanonical_cds"),
        ("A", "ATGTAGTAA", "", "internal_stop"),
        ("N", "ATGTAA", "", "ambiguous_sequence"),
        ("A" * 1382, "ATGTAA", "", "length_limit"),
        ("A" * 1300, "ATGTAA", "C" * 11000, "length_limit"),
        ("A", "ATGTAA", "C" * 11932, "length_limit"),
    ):
        p = predict_translation_efficiency(leader, coding, trailer, model="ribonn")
        assert p.unavailable_reason == why and p.mean_predicted_te is None
    with pytest.raises(ValueError, match="Unsupported"):
        predict_translation_efficiency("A", "ATGTAA", "", species="yeast")
    with pytest.raises(ValueError, match="loaded"):
        predict_translation_efficiency("A", "ATGTAA", "", model="orthrus")


def test_canine_guard_covers_empty_and_short_leaders():
    for n in (0, 1, 14):
        p = predict_translation_efficiency("A" * n, "ATGTAA", "", species="canis_familiaris", model="ribonn")
        assert p.missing_5utr and p.utr5_len == n and p.transfer
        assert p.mean_predicted_te is None and p.unavailable_reason == "missing_5utr"
    assert ribonn_exclusion("A" * 15 + "ATGTAA", 15, 21, "dog") is None


def test_local_reference_cli_preserves_nulls(tmp_path, capsys):
    path = tmp_path / "mouse.parquet"
    release_slice().to_parquet(path)
    run(["translation-efficiency", "query", "--species", "mouse", "--release", "115", "--assembly", "GRCm39",
         "--canonical", "ENSMUSG00000095041", "--path", str(path), "--json"])
    result = json.loads(capsys.readouterr().out)
    assert result["unavailable_reason"] is None
    assert result["transcript_id"] == "ENSMUST00000178343"


@pytest.mark.skipif(not os.getenv("ORFDATA_RIBONN_WEIGHTS"), reason="requires authorized local RiboNN archive")
def test_live_ribonn_matches_ensembl115_reference_predictions():
    controls = json.loads((DATA / "initiation/curated_controls.json").read_text())
    table = TranslationTable(release_slice("human"), species="human", assembly="GRCh38", ensembl_release=115)
    for gene in ("IFNGR2", "ELANE"):
        ref = controls["transcripts"][gene]
        seq, a, b = ref["sequence"], ref["cds_start"], ref["cds_end"]
        p = predict_translation_efficiency(seq[:a], seq[a:b], seq[b:], model="ribonn")
        row = table.lookup(ref["transcript_id"])
        assert len(p.tissue_scores) == 78
        assert p.mean_predicted_te == pytest.approx(row["mean_predicted_te"], abs=1e-5)
        assert p.std_predicted_te == pytest.approx(row["std_predicted_te"], abs=1e-5)


def test_orthrus_and_utrlm_require_metadata_and_observed_inputs():
    from orfdata.translation import UTRLMTE, OrthrusTE

    args = ("CCA", "ATGTAA", "GT")
    with pytest.raises(ValueError, match="junction_offsets"):
        predict_translation_efficiency(*args, model=OrthrusTE(None, None, "probe-1", "TE"))
    with pytest.raises(ValueError, match="matching"):
        predict_translation_efficiency(*args, model=UTRLMTE(None, "mouse", "head-1", "TE"))
    head = UTRLMTE(None, "human", "head-1", "TE")
    empty = predict_translation_efficiency("", "ATGTAA", "GT", model=head)
    assert empty.unavailable_reason == "missing_5utr"
    assert empty.mean_predicted_te is None


def test_model_adapters_route_the_correct_spliced_input():
    from orfdata.translation import UTRLMTE, OrthrusTE

    torch = pytest.importorskip("torch")

    class Encoder(torch.nn.Linear):
        def representation(self, x, lengths):
            assert lengths.tolist() == [11]
            assert x.shape == (1, 6, 11)
            assert x[0, :4].argmax(dim=0).tolist() == [1, 1, 0, 0, 3, 2, 3, 0, 0, 2, 3]
            assert x[0, 4].nonzero().flatten().tolist() == [3, 6]
            assert x[0, 5].nonzero().flatten().tolist() == [3, 10]
            return x[:, 4].sum(dim=1, keepdim=True)

    class Probe:
        def predict(self, embedding):
            return embedding[:, 0] * 0.25

    class Head(torch.nn.Linear):
        def forward(self, tokens):
            assert tokens.tolist() == [[7, 5, 5, 3, 1]]
            return torch.tensor([[-0.25]]), ()

    args = ("cca", "auguaa", "gu")
    orth = OrthrusTE(Encoder(1, 1), Probe(), "test-probe", "TE")
    assert predict_translation_efficiency(*args, model=orth, junction_offsets=[4]).mean_predicted_te == 0.5
    head = UTRLMTE(Head(1, 1), "human", "test-head", "scaled_TE")
    result = predict_translation_efficiency(*args, model=head)
    assert result.units == "scaled_TE" and result.mean_predicted_te == -0.25


def test_canine_reference_preserves_missingness_and_native_source_means(tmp_path):
    path = tmp_path / "dog.parquet"
    frame = release_slice("dog")
    frame.to_parquet(path)
    table = load_translation_table(**DOG, path=path)
    for tid, length in [("ENSCAFT00845000002", 0), ("ENSCAFT00845001724", 14)]:
        row = table.lookup(tid)
        assert row["missing_5utr"] and row["utr5_len"] == length
        assert row["mean_predicted_te"] is None and row["unavailable_reason"] == "missing_5utr"
    scored = table.lookup("ENSCAFT00845000657.1")
    assert scored["transfer"] and scored["utr5_len"] == 15 and not scored["missing_5utr"]
    assert scored["mean_predicted_te"] == pytest.approx(
        (scored["human_mean_predicted_te"] + scored["mouse_mean_predicted_te"]) / 2
    )
    assert scored["std_predicted_te"] is None
    frame.loc[frame.utr5_len == 15, "mean_predicted_te"] += 0.25
    with pytest.raises(ValueError, match="consensus"):
        TranslationTable(frame, **DOG)
