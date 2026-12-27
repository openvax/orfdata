"""Learn a species-specific mean and cell-specific deviations from measured TE."""

from dataclasses import dataclass
from importlib import import_module
from typing import Any

import numpy as np
import pandas as pd

from ..ribonn import ribonn_tissues
from .data import native_species
from .features import N_FEATURES, feature_matrix

MODEL_VERSION = "1"


def xgboost():
    """Keep the optional dependency out of ordinary orfdata imports and downloads."""
    try:
        return import_module("xgboost")
    except ImportError as exc:
        raise ImportError("Simple TE requires pip install 'orfdata[simple-te]'") from exc


@dataclass(frozen=True, slots=True)
class SimpleTE:
    """Mean TE regression with shallow residual trees and one ridge correction per cell."""

    species: str
    center: np.ndarray
    scale: np.ndarray
    coefficients: np.ndarray
    intercepts: np.ndarray
    trees: Any

    @classmethod
    def fit(cls, species: str, data: pd.DataFrame) -> "SimpleTE":
        """Fit a model in memory, leaving the standard cached fit untouched.

        Parameters
        ----------
        species : str
            Human or mouse.
        data : pandas.DataFrame
            Transcript rows and measured cell columns from load_te_training_data.
            Each row and each cell must have at least one measurement.

        Returns
        -------
        SimpleTE
            Model fitted on just the supplied rows.
        """
        native = native_species(species)
        tasks = list(ribonn_tissues(native))
        if not set(tasks).issubset(data):
            raise ValueError(f"Missing measured {native} cell columns")
        return cls.fit_features(native, feature_matrix(data, native), data[tasks].to_numpy(float))

    @classmethod
    def fit_features(cls, species, x, y):
        """Fit to aligned feature rows and observations in native cell order."""
        xgb = xgboost()
        if (
            y.ndim != 2
            or x.shape != (len(y), N_FEATURES)
            or y.shape[1] != len(ribonn_tissues(species))
            or not np.isfinite(x).all()
            or np.isinf(y).any()
            or np.isnan(y).all(axis=0).any()
            or np.isnan(y).all(axis=1).any()
        ):
            raise ValueError(
                "Invalid TE feature matrix or missing all measurements for a gene or cell"
            )
        center = x.mean(axis=0)
        std = x.std(axis=0)
        scale = np.where(std > 1e-9, std, 1.0)
        z = (x - center) / scale
        mean = np.nanmean(y, axis=1)
        coef = np.empty((N_FEATURES, y.shape[1] + 1))
        bias = np.empty(y.shape[1] + 1)
        identity = np.eye(N_FEATURES)
        bias[0] = mean.mean()
        coef[:, 0] = np.linalg.solve(z.T @ z + 10 * identity, z.T @ (mean - bias[0]))
        residual = mean - bias[0] - z @ coef[:, 0]
        trees = xgb.train(
            dict(
                max_depth=3,
                learning_rate=0.07,
                reg_lambda=5,
                min_child_weight=50,
                objective="reg:squarederror",
                seed=0,
                tree_method="hist",
                nthread=3,
            ),
            xgb.QuantileDMatrix(x, label=residual, nthread=3),
            num_boost_round=125,
        )
        for j, deviation in enumerate((y - mean[:, None]).T, 1):
            seen = np.isfinite(deviation)
            local = z[seen]
            avg = local.mean(axis=0)
            a = local - avg
            target = deviation[seen]
            coef[:, j] = np.linalg.solve(a.T @ a + 100 * identity, a.T @ (target - target.mean()))
            bias[j] = target.mean() - avg @ coef[:, j]
        return cls(species, center, scale, coef, bias, trees)

    def predict_features(self, x):
        """Return the direct mean followed by the native cell estimates."""
        scores = (x - self.center) / self.scale @ self.coefficients + self.intercepts
        scores[:, 0] += self.trees.inplace_predict(x)
        scores[:, 1:] += scores[:, :1]
        if not np.isfinite(scores).all():
            raise ValueError("Non-finite simple TE prediction")
        return scores

    def predict(self, transcripts: pd.DataFrame) -> pd.DataFrame:
        """Score a batch of spliced mRNAs in the supplied order.

        Parameters
        ----------
        transcripts : pandas.DataFrame
            Unique transcript_id, tx_sequence, utr5_size and cds_size columns.
            Use DNA or RNA and include the terminal stop in the CDS length.

        Returns
        -------
        pandas.DataFrame
            The direct mean_te estimate and native cell scores by transcript ID.
        """
        scores = self.predict_features(feature_matrix(transcripts, self.species))
        return pd.DataFrame(
            scores,
            index=transcripts.transcript_id,
            columns=["mean_te", *ribonn_tissues(self.species)],
        )

    def save(self, path):
        """Write numeric arrays and the UBJSON booster in one pickle-free archive."""
        with open(path, "wb") as handle:
            np.savez_compressed(
                handle,
                species=self.species,
                version=MODEL_VERSION,
                tissues=ribonn_tissues(self.species),
                center=self.center,
                scale=self.scale,
                coefficients=self.coefficients,
                intercepts=self.intercepts,
                trees=np.frombuffer(self.trees.save_raw(raw_format="ubj"), dtype=np.uint8),
            )

    @classmethod
    def load(cls, path, species):
        """Read an archive and verify its model version, species, tasks and dimensions."""
        native = native_species(species)
        tasks = ribonn_tissues(native)
        with np.load(path, allow_pickle=False) as params:
            if (
                params["species"].item() != native
                or params["version"].item() != MODEL_VERSION
                or tuple(params["tissues"]) != tasks
            ):
                raise ValueError("Incompatible simple TE model version, species or cell order")
            arrays = [params[k] for k in ("center", "scale", "coefficients", "intercepts")]
            n = len(tasks) + 1
            if (
                [a.shape for a in arrays] != [(N_FEATURES,), (N_FEATURES,), (N_FEATURES, n), (n,)]
                or not all(np.isfinite(a).all() for a in arrays)
                or (arrays[1] <= 0).any()
            ):
                raise ValueError("Invalid simple TE regression parameters")
            trees = xgboost().Booster(params={"nthread": 3}, model_file=bytearray(params["trees"]))
            if trees.num_features() != N_FEATURES:
                raise ValueError("Incompatible simple TE tree features")
            return cls(native, *arrays, trees)
