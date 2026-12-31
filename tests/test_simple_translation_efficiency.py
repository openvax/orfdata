"""Regression and cache lifecycle checks on the measured human companion table."""

import json

import numpy as np
import pandas as pd
import pytest
from datacache import FileValidationError

from orfdata import NotInstalledError
from orfdata.cache import file_sha256
from orfdata.cli import run
from orfdata.data_resources import data_info, data_path, fetch_data
from orfdata.downloads import list_data
from orfdata.translation_efficiency import (
    SimpleTranslationEfficiency,
    download_translation_efficiency_training_data,
    load_simple_translation_efficiency,
    load_translation_efficiency_training_data,
    predict_translation_efficiency,
    ribonn_tissues,
    simple_translation_efficiency_path,
    train_simple_translation_efficiency,
)
from orfdata.translation_efficiency.simple.data import REVISION, WEIGHTS, read_training_data
from orfdata.translation_efficiency.simple.features import feature_matrix


def test_upstream_aug_count_appears_once_in_v3(simple_translation_efficiency_sources):
    frame = load_translation_efficiency_training_data("mouse", download=True)
    counts = np.array(
        [
            seq[:length].count("ATG")
            for seq, length in zip(frame.tx_sequence, frame.utr5_size, strict=True)
        ]
    )
    assert counts.max() > 0 and counts.min() == 0
    matrix = feature_matrix(frame, "mouse")
    assert matrix.shape == (len(frame), 331)
    matches = np.all(matrix == np.log1p(counts)[:, None], axis=0)
    assert np.flatnonzero(matches).tolist() == [3]
    np.testing.assert_array_equal(matrix[:, 116], counts > 0)


@pytest.mark.parametrize("group", [("human",), ("mouse",), ("human", "mouse")])
def test_published_weights_without_training_data(
    simple_translation_efficiency_sources, tmp_path, monkeypatch, group, capsys
):
    key = "-".join(group)
    expected = train_simple_translation_efficiency(group)
    source = simple_translation_efficiency_path(group)
    root = tmp_path / "consumer"
    resource = f"simple-translation-efficiency-weights-{key}"
    pin = dict(url=source.as_uri(), size=source.stat().st_size, sha256=file_sha256(source))
    monkeypatch.setitem(WEIGHTS, key, {"weights.npz": pin})
    assert data_info(resource, cache_root=root)["download_size"] == source.stat().st_size
    model = load_simple_translation_efficiency(group, cache_root=root, download=True)
    assert model.training_revision == REVISION and model.model_version == "3"
    installed = simple_translation_efficiency_path(group, cache_root=root)
    assert installed == data_path(resource, cache_root=root)
    assert fetch_data(resource, cache_root=root)["acquired"] == "already installed"
    offline = load_simple_translation_efficiency(group, cache_root=root)
    for sp in group:
        with pytest.raises(NotInstalledError):
            load_translation_efficiency_training_data(sp, cache_root=root)
        rows = load_translation_efficiency_training_data(sp)
        pd.testing.assert_frame_equal(
            offline.predict(rows, species=sp), expected.predict(rows, species=sp)
        )
        r = rows.iloc[0]
        a, b = r.utr5_size, r.utr5_size + r.cds_size
        run(
            [
                "translation-efficiency",
                "predict",
                "--cache-root",
                str(root),
                "--model",
                model.name,
                "--species",
                sp,
                "--download-weights",
                "--json",
                r.tx_sequence[:a],
                r.tx_sequence[a:b],
                r.tx_sequence[b:],
            ]
        )
        result = json.loads(capsys.readouterr().out)
        assert result["model_version"] == model.model_version
        assert result["training_revision"] == REVISION
        assert result["mean_ln_translation_efficiency_residual"] == pytest.approx(
            model.predict(rows.head(1), species=sp).iloc[0].mean_ln_translation_efficiency_residual
        )
    # A request to train must still create a local fit. The two stores coexist.
    train_simple_translation_efficiency(group, cache_root=root)
    assert simple_translation_efficiency_path(group, cache_root=root) != installed
    assert simple_translation_efficiency_path(group, cache_root=root, download=True) == installed
    installed.write_bytes(b"damaged")
    with pytest.raises(FileValidationError):
        load_simple_translation_efficiency(group, cache_root=root, download=True)


def test_archive_rejects_v2_and_preserves_custom_fit_provenance(
    simple_translation_efficiency_sources, tmp_path, monkeypatch
):
    rows = load_translation_efficiency_training_data("human", download=True)
    custom = SimpleTranslationEfficiency.fit("human", rows)
    path = tmp_path / "custom.npz"
    custom.save(path)
    assert SimpleTranslationEfficiency.load(path, "human").training_revision is None
    # A valid custom archive cannot masquerade as a fit on the pinned data.
    pin = dict(url=path.as_uri(), size=path.stat().st_size, sha256=file_sha256(path))
    monkeypatch.setitem(WEIGHTS, "human", {"weights.npz": pin})
    with pytest.raises(ValueError, match="training revision"):
        load_simple_translation_efficiency("human", cache_root=tmp_path / "consumer", download=True)
    with np.load(path, allow_pickle=False) as params:
        old = dict(params)
    old.pop("training_revision")
    old["version"] = "2"
    np.savez(path, **old)
    with pytest.raises(ValueError, match="version"):
        SimpleTranslationEfficiency.load(path, "human")


def test_verified_model_without_training_cache(simple_translation_efficiency_sources, tmp_path):
    with pytest.raises(NotInstalledError, match="download-training"):
        load_translation_efficiency_training_data("human")
    with pytest.raises(NotInstalledError, match="translation-efficiency train"):
        load_simple_translation_efficiency("human")
    directory = download_translation_efficiency_training_data("Homo sapiens")
    frame = load_translation_efficiency_training_data("human")
    assert len(frame) == 12 and frame.SYMBOL.iloc[0] == "ATP5ME"
    assert frame[list(ribonn_tissues("human"))].isna().sum().sum() == 63
    model = train_simple_translation_efficiency("human")
    path = simple_translation_efficiency_path("homo_sapiens")
    scores = model.predict(frame)
    assert scores.shape == (12, 79)
    assert scores.attrs["units"] == frame.attrs["units"] == "ln_compositional_regression_residual"
    assert scores.index.tolist() == frame.transcript_id.tolist()
    assert np.isfinite(scores.to_numpy()).all()
    assert (
        scores.mean_ln_translation_efficiency_residual.corr(
            frame.set_index("transcript_id").mean_ln_translation_efficiency_residual
        )
        > 0.99
    )
    # A fitted model is independent of the bulky sources once published.
    directory.rename(tmp_path / "offline")
    pd.testing.assert_frame_equal(
        train_simple_translation_efficiency("human").predict(frame), scores
    )
    assert simple_translation_efficiency_path("human") == path
    with pytest.raises(NotInstalledError):
        load_simple_translation_efficiency("human", cache_root=tmp_path / "other")
    with pytest.raises(NotInstalledError):
        load_simple_translation_efficiency("mouse")
    with pytest.raises(ValueError, match="only human and mouse"):
        train_simple_translation_efficiency("dog")
    path.write_bytes(b"corrupt")
    with pytest.raises(FileValidationError):
        train_simple_translation_efficiency("human")


def test_train_force_and_cli_prediction(simple_translation_efficiency_sources, tmp_path, capsys):
    args = ["--species", "human", "--cache-root", str(tmp_path), "--json"]
    run(["translation-efficiency", "train", *args])
    initial = json.loads(capsys.readouterr().out)
    assert initial["tissues"] == 78
    run(["translation-efficiency", "train", "--force", *args])
    assert json.loads(capsys.readouterr().out)["path"] != initial["path"]
    frame = load_translation_efficiency_training_data("human", cache_root=tmp_path)
    model = load_simple_translation_efficiency("human", cache_root=tmp_path)
    r = frame.iloc[0]
    a, b = r.utr5_size, r.utr5_size + r.cds_size
    s = r.tx_sequence.replace("T", "U")
    regions = [s[:a], s[a:b], s[b:]]
    run(["translation-efficiency", "predict", *regions, *args])
    output = json.loads(capsys.readouterr().out)
    assert output["model"] == "simple" and output["modality"] == "predicted"
    assert output["units"] == "ln_compositional_regression_residual"
    assert "mean_predicted_te" not in output and "translation_rate" not in output
    expected = model.predict(frame).iloc[0]
    default = predict_translation_efficiency(*regions, cache_root=tmp_path)
    assert default.model == "simple"
    assert default.mean_ln_translation_efficiency_residual == pytest.approx(
        expected.mean_ln_translation_efficiency_residual
    )
    assert output["mean_ln_translation_efficiency_residual"] == pytest.approx(
        expected.mean_ln_translation_efficiency_residual
    )
    assert output["tissue_scores"] == pytest.approx(expected.iloc[1:].to_dict())
    assert output["std_ln_translation_efficiency_residual"] == pytest.approx(
        expected.iloc[1:].std(ddof=0)
    )
    assert predict_translation_efficiency(
        *regions, model=model
    ).mean_ln_translation_efficiency_residual == pytest.approx(
        expected.mean_ln_translation_efficiency_residual
    )
    with pytest.raises(ValueError, match="species"):
        predict_translation_efficiency(*regions, species="mouse", model=model)


def test_missing_labels_are_omitted_per_cell(simple_translation_efficiency_sources):
    data = load_translation_efficiency_training_data("human", download=True)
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
    scores = SimpleTranslationEfficiency.fit("human", data).predict(data)
    np.testing.assert_allclose(
        scores[k] - scores.mean_ln_translation_efficiency_residual, a @ reference, atol=1e-10
    )
    fit = SimpleTranslationEfficiency.fit_features("human", x, data[cells].to_numpy(float))
    np.testing.assert_allclose(fit.predict_features(x), scores.to_numpy())
    data[k] = np.nan
    with pytest.raises(ValueError, match="missing all measurements"):
        SimpleTranslationEfficiency.fit("human", data)


def test_invalid_inputs_and_fold_mismatch(simple_translation_efficiency_sources):
    measurements, folds = simple_translation_efficiency_sources
    t = load_translation_efficiency_training_data("human", download=True)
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
    assert (
        p.unavailable_reason == "missing_5utr" and p.mean_ln_translation_efficiency_residual is None
    )
    with pytest.raises(ValueError, match="only to RiboNN"):
        predict_translation_efficiency("A", "ATGTAA", "", model="simple", weights="weights.zip")


def test_joint_training_and_species_specific_panels(
    simple_translation_efficiency_sources, tmp_path, capsys
):
    args = ["--cache-root", str(tmp_path), "--json"]
    run(
        [
            "translation-efficiency",
            "--cache-root",
            str(tmp_path),
            "train",
            "--species",
            "mouse",
            "human",
            "--json",
        ]
    )
    trained = json.loads(capsys.readouterr().out)
    assert trained["species"] == ["human", "mouse"] and trained["tissues"] == 146
    assert trained["model"] == "joint"
    group = ("human", "mouse")
    model = load_simple_translation_efficiency(group, cache_root=tmp_path)
    assert (
        str(simple_translation_efficiency_path(["mouse", "human"], cache_root=tmp_path))
        == trained["path"]
    )
    assert model.center[-1] == 0.5
    for sp in group:
        data = load_translation_efficiency_training_data(sp, cache_root=tmp_path)
        batch = model.predict(data, species=sp)
        assert batch.columns.tolist() == [
            "mean_ln_translation_efficiency_residual",
            *ribonn_tissues(sp),
        ]
        assert (
            batch.mean_ln_translation_efficiency_residual.corr(
                data.set_index("transcript_id").mean_ln_translation_efficiency_residual
            )
            > 0.99
        )
        r = data.iloc[0]
        a, b = r.utr5_size, r.utr5_size + r.cds_size
        regions = [r.tx_sequence[:a], r.tx_sequence[a:b], r.tx_sequence[b:]]
        run(
            [
                "translation-efficiency",
                "predict",
                "--species",
                sp,
                "--model",
                "joint",
                *regions,
                *args,
            ]
        )
        output = json.loads(capsys.readouterr().out)
        assert output["model"] == "joint"
        assert output["tissue_scores"] == pytest.approx(batch.iloc[0, 1:].to_dict())
        score = predict_translation_efficiency(*regions, species=sp, model=model)
        assert score.mean_ln_translation_efficiency_residual == pytest.approx(
            batch.iloc[0].mean_ln_translation_efficiency_residual
        )
        with pytest.raises(NotInstalledError):
            load_simple_translation_efficiency(sp, cache_root=tmp_path)
    with pytest.raises(ValueError, match="target species"):
        model.predict(data)
    for predictor in ("joint", model):
        with pytest.raises(ValueError, match="target species"):
            predict_translation_efficiency(*regions, model=predictor)
    with pytest.raises(ValueError, match="once"):
        train_simple_translation_efficiency(["mouse", "Mus musculus"], cache_root=tmp_path)
    with pytest.raises(ValueError, match="dog"):
        predict_translation_efficiency(*regions, species="dog", model="joint")


def test_unified_inventory_reuses_training_and_derived_caches(
    simple_translation_efficiency_sources, tmp_path, monkeypatch
):
    root = tmp_path / "separate"
    opts = dict(cache_root=root, kind="translation-efficiency")
    names = {r.name for r in list_data(**opts, species="mouse")}
    assert {
        "translation-efficiency-training-mouse",
        "simple-translation-efficiency-mouse",
        "simple-translation-efficiency-human-mouse",
    } <= names
    assert "simple-translation-efficiency-human" not in names and not root.exists()
    inputs = "translation-efficiency-training-human"
    model = "simple-translation-efficiency-human"
    assert fetch_data(inputs, **opts)["acquired"] == "downloaded"
    directory = download_translation_efficiency_training_data("human", cache_root=root)
    assert data_path(inputs, cache_root=root) == directory
    assert fetch_data(model, **opts)["acquired"] == "built"
    path = simple_translation_efficiency_path("human", cache_root=root)
    assert data_path(model, cache_root=root) == path
    info = data_info(model, **opts, verify_files=True)
    assert info["installed_size"] == path.stat().st_size
    assert (
        info["sources"]["human-folds.tsv"]["sha256"]
        == data_info(inputs, **opts)["sources"]["folds.tsv"]["sha256"]
    )
    path.write_bytes(b"damaged")
    assert data_info(model, **opts, verify_files=True)["status"] == "damaged"
    assert fetch_data(model, **opts)["acquired"] == "repaired"
    directory.rename(tmp_path / "offline")
    monkeypatch.setenv("OPENVAX_OFFLINE", "1")
    assert [r.name for r in list_data(**opts, installed=True, verify_files=True)] == [model]
    assert fetch_data(model, **opts)["acquired"] == "already installed"
    assert data_path(model, **opts) == simple_translation_efficiency_path("human", cache_root=root)


def test_residual_tree_archive_matches_sklearn_on_unseen_rows():
    from sklearn.ensemble import HistGradientBoostingRegressor

    from orfdata.translation_efficiency.simple.trees import ResidualTrees

    rng = np.random.default_rng(1729)
    x = rng.normal(size=(300, 5))
    target = x[:, 0] ** 2 + np.sign(x[:, 1])
    reg = HistGradientBoostingRegressor(
        max_iter=125, max_depth=3, min_samples_leaf=10, early_stopping=False, random_state=0
    ).fit(x, target)
    trees = ResidualTrees.from_regressor(reg)
    other = rng.normal(size=(40, 5))
    other[0, trees.features[0, 0]] = trees.thresholds[0, 0]
    np.testing.assert_allclose(trees.predict(other), reg.predict(other), atol=1e-12)
    trees.features[0, 0] = 5
    with pytest.raises(ValueError, match="residual trees"):
        trees.validate(5)
