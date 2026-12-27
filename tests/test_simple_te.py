"""Regression and cache lifecycle checks on the measured human companion table."""

import json

import numpy as np
import pandas as pd
import pytest
from datacache import FileValidationError

from orfdata import (
    NotInstalledError,
    SimpleTE,
    download_te_training_data,
    load_simple_te,
    load_te_training_data,
    predict_translation_efficiency,
    simple_te_path,
    train_simple_te,
)
from orfdata.cli import run
from orfdata.translation import ribonn_tissues
from orfdata.translation.simple.data import read_training_data
from orfdata.translation.simple.features import feature_matrix


def test_verified_model_without_training_cache(simple_te_sources, tmp_path):
    with pytest.raises(NotInstalledError, match="download-training"):
        load_te_training_data("human")
    with pytest.raises(NotInstalledError, match="translation train"):
        load_simple_te("human")
    directory = download_te_training_data("Homo sapiens")
    frame = load_te_training_data("human")
    assert len(frame) == 12 and frame.SYMBOL.iloc[0] == "ATP5ME"
    assert frame[list(ribonn_tissues("human"))].isna().sum().sum() == 63
    model = train_simple_te("human")
    path = simple_te_path("homo_sapiens")
    scores = model.predict(frame)
    assert scores.shape == (12, 79)
    assert scores.index.tolist() == frame.transcript_id.tolist()
    assert np.isfinite(scores.to_numpy()).all()
    assert scores.mean_te.corr(frame.set_index("transcript_id").mean_te) > 0.99
    # A fitted model is independent of the bulky sources once published.
    directory.rename(tmp_path / "offline")
    pd.testing.assert_frame_equal(train_simple_te("human").predict(frame), scores)
    assert simple_te_path("human") == path
    with pytest.raises(NotInstalledError):
        load_simple_te("human", cache_root=tmp_path / "other")
    with pytest.raises(NotInstalledError):
        load_simple_te("mouse")
    with pytest.raises(ValueError, match="only human and mouse"):
        train_simple_te("dog")
    path.write_bytes(b"corrupt")
    with pytest.raises(FileValidationError):
        train_simple_te("human")


def test_train_force_and_cli_prediction(simple_te_sources, tmp_path, capsys):
    args = ["--species", "human", "--cache-root", str(tmp_path), "--json"]
    run(["translation", "train", *args])
    initial = json.loads(capsys.readouterr().out)
    assert initial["tissues"] == 78
    run(["translation", "train", "--force", *args])
    assert json.loads(capsys.readouterr().out)["path"] != initial["path"]
    frame = load_te_training_data("human", cache_root=tmp_path)
    model = load_simple_te("human", cache_root=tmp_path)
    r = frame.iloc[0]
    a, b = r.utr5_size, r.utr5_size + r.cds_size
    s = r.tx_sequence.replace("T", "U")
    regions = [s[:a], s[a:b], s[b:]]
    run(["translation", "predict", "--model", "simple", *regions, *args])
    output = json.loads(capsys.readouterr().out)
    assert output["model"] == "simple" and output["modality"] == "predicted"
    expected = model.predict(frame).iloc[0]
    assert output["mean_predicted_te"] == pytest.approx(expected.mean_te)
    assert output["tissue_scores"] == pytest.approx(expected.iloc[1:].to_dict())
    assert output["std_predicted_te"] == pytest.approx(expected.iloc[1:].std(ddof=0))
    assert predict_translation_efficiency(*regions, model=model).mean_predicted_te == pytest.approx(
        expected.mean_te
    )
    with pytest.raises(ValueError, match="species"):
        predict_translation_efficiency(*regions, species="mouse", model=model)


def test_missing_labels_are_omitted_per_cell(simple_te_sources):
    data = load_te_training_data("human", download=True)
    cells = list(ribonn_tissues("human"))
    k = data[cells].isna().sum().idxmax()
    y = data[k] - data[cells].mean(axis=1)
    x = feature_matrix(data, "human")
    sd = x.std(axis=0)
    z = (x - x.mean(axis=0)) / np.where(sd > 1e-9, sd, 1.0)
    observed = y.notna()
    a = np.column_stack([np.ones(len(data)), z])
    train = a[observed]
    reference = np.linalg.solve(
        train.T @ train + np.diag([0.0] + [100.0] * x.shape[1]), train.T @ y[observed].to_numpy()
    )
    scores = SimpleTE.fit("human", data).predict(data)
    np.testing.assert_allclose(scores[k] - scores.mean_te, a @ reference, atol=1e-10)
    data[k] = np.nan
    with pytest.raises(ValueError, match="missing all measurements"):
        SimpleTE.fit("human", data)


def test_invalid_inputs_and_fold_mismatch(simple_te_sources):
    measurements, folds = simple_te_sources
    t = load_te_training_data("human", download=True)
    with pytest.raises(ValueError, match="duplicate"):
        feature_matrix(pd.concat([t, t]), "human")
    t.loc[0, "cds_size"] += 1
    with pytest.raises(ValueError, match="ENST00000304312.5.*incomplete_cds"):
        feature_matrix(t, "human")
    f = pd.read_csv(folds, sep="\t")
    f.loc[0, "fold"] = (f.loc[0, "fold"] + 1) % 10
    f.to_csv(folds, index=False, sep="\t")
    with pytest.raises(ValueError, match="fold assignment"):
        read_training_data("human", measurements, folds)
    p = predict_translation_efficiency("", "ATGTAA", "", model="simple")
    assert p.unavailable_reason == "missing_5utr" and p.mean_predicted_te is None
    with pytest.raises(ValueError, match="only to RiboNN"):
        predict_translation_efficiency("A", "ATGTAA", "", model="simple", weights="weights.zip")
