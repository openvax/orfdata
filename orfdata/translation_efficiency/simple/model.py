"""Shared mean translation efficiency regression and native cell-specific corrections."""

from dataclasses import dataclass
from typing import ClassVar

import numpy as np
import pandas as pd

from ..prediction import RIBONN_UNITS
from ..ribonn import ribonn_tissues
from .data import native_species, training_species
from .features import N_FEATURES, feature_matrix
from .trees import ResidualTrees

MODEL_VERSION = "3"


@dataclass(frozen=True, slots=True)
class SimpleTranslationEfficiency:
    """One mean regressor and one correction per observed species and cell type."""

    model_version: ClassVar[str] = MODEL_VERSION
    units: ClassVar[str] = RIBONN_UNITS
    training_species: tuple[str, ...]
    center: np.ndarray
    scale: np.ndarray
    coefficients: np.ndarray
    intercepts: np.ndarray
    trees: ResidualTrees
    training_revision: str | None = None

    @property
    def species(self):
        """Native species name for a single fit, or both names for a joint fit."""
        return (
            self.training_species[0] if len(self.training_species) == 1 else self.training_species
        )

    @property
    def name(self):
        """Predictor name for the CLI and prediction provenance."""
        return "simple" if len(self.training_species) == 1 else "joint"

    @classmethod
    def fit(cls, species: str, data: pd.DataFrame) -> "SimpleTranslationEfficiency":
        """Fit one species in memory without changing the cached model.

        Parameters
        ----------
        species : str
            Human or mouse.
        data : pandas.DataFrame
            Transcript rows and measured cell columns from load_translation_efficiency_training_data.

        Returns
        -------
        SimpleTranslationEfficiency
            Model fitted on just the supplied rows.
        """
        return cls.fit_tables({native_species(species): data})

    @classmethod
    def fit_tables(cls, tables: dict[str, pd.DataFrame]) -> "SimpleTranslationEfficiency":
        """Fit one or both species with a shared mean and separate tissue panels.

        Parameters
        ----------
        tables : dict of str to pandas.DataFrame
            Training rows keyed by 'human' and/or 'mouse'. Each row and each
            native cell must have at least one measurement.

        Returns
        -------
        SimpleTranslationEfficiency
            In-memory fit. A joint fit uses a mouse indicator in the mean model.
        """
        group = training_species(tuple(tables))
        tables = {native_species(sp): frame for sp, frame in tables.items()}
        matrices, measurements = [], []
        for sp in group:
            tasks = list(ribonn_tissues(sp))
            if not set(tasks).issubset(tables[sp]):
                raise ValueError(f"Missing measured {sp} cell columns")
            matrices.append(feature_matrix(tables[sp], sp))
            measurements.append(tables[sp][tasks].to_numpy(float))
        return cls.fit_features(group, matrices, measurements)

    @classmethod
    def fit_features(cls, species, x, y) -> "SimpleTranslationEfficiency":
        """Train from aligned arrays without repeating sequence feature extraction.

        Parameters
        ----------
        species : str or sequence of str
            One native species, or a sequence identifying the input matrices.
        x, y : numpy.ndarray or sequence of numpy.ndarray
            Feature rows and measured cells in native order. For a sequence
            of species, supply one matrix of each kind per species.

        Returns
        -------
        SimpleTranslationEfficiency
            In-memory fit for the supplied rows.
        """
        group = training_species(species)
        if isinstance(species, str):
            pairs = {group[0]: (x, y)}
        else:
            pairs = {native_species(sp): (a, b) for sp, a, b in zip(species, x, y, strict=True)}
        matrices, measurements = [], []
        for sp in group:
            features, labels = pairs[sp]
            if (
                labels.ndim != 2
                or features.shape != (len(labels), N_FEATURES)
                or labels.shape[1] != len(ribonn_tissues(sp))
                or not np.isfinite(features).all()
                or np.isinf(labels).any()
                or np.isnan(labels).all(axis=0).any()
                or np.isnan(labels).all(axis=1).any()
            ):
                raise ValueError(
                    "Invalid translation efficiency feature matrix or missing all measurements for a gene or cell"
                )
            if len(group) > 1:
                features = np.c_[features, np.full(len(features), sp == "mouse")]
            matrices.append(features)
            measurements.append(labels)
        x = np.vstack(matrices)
        center = x.mean(axis=0)
        std = x.std(axis=0)
        scale = np.where(std > 1e-9, std, 1.0)
        z = (x - center) / scale
        mean = np.concatenate([np.nanmean(y, axis=1) for y in measurements])
        identity = np.eye(x.shape[1])
        bias = [mean.mean()]
        coef = [np.linalg.solve(z.T @ z + 10 * identity, z.T @ (mean - bias[0]))]
        trees = ResidualTrees.fit(x, mean - bias[0] - z @ coef[0])

        # Never mix labels across species, even when two cell names coincide.
        offset = 0
        for y in measurements:
            rows = slice(offset, offset + len(y))
            for deviation in (y - mean[rows, None]).T:
                seen = np.isfinite(deviation)
                local = z[rows][seen]
                avg = local.mean(axis=0)
                a = local - avg
                target = deviation[seen]
                coef.append(
                    np.linalg.solve(a.T @ a + 100 * identity, a.T @ (target - target.mean()))
                )
                bias.append(target.mean() - avg @ coef[-1])
            offset += len(y)
        return cls(group, center, scale, np.column_stack(coef), np.asarray(bias), trees)

    def target_species(self, species):
        """Require an explicit target for joint scoring and reject unsupported transfers."""
        if species is None:
            if len(self.training_species) != 1:
                raise ValueError(
                    "Specify the target species for a joint SimpleTranslationEfficiency fit"
                )
            return self.training_species[0]
        native = native_species(species)
        if native not in self.training_species:
            raise ValueError("SimpleTranslationEfficiency species does not match the transcript")
        return native

    def predict_features(self, x, *, species=None):
        """Return mean translation efficiency followed by the requested species' cell estimates."""
        native = self.target_species(species)
        if x.ndim != 2 or x.shape[1] != N_FEATURES or not np.isfinite(x).all():
            raise ValueError("Invalid SimpleTranslationEfficiency feature matrix")
        if len(self.training_species) > 1:
            x = np.c_[x, np.full(len(x), native == "mouse")]
        start = 1
        for sp in self.training_species:
            if sp == native:
                break
            start += len(ribonn_tissues(sp))
        columns = np.r_[0, start : start + len(ribonn_tissues(native))]
        scores = (x - self.center) / self.scale @ self.coefficients[:, columns] + self.intercepts[
            columns
        ]
        scores[:, 0] += self.trees.predict(x)
        scores[:, 1:] += scores[:, :1]
        if not np.isfinite(scores).all():
            raise ValueError("Non-finite simple translation efficiency prediction")
        return scores

    def predict(self, transcripts: pd.DataFrame, *, species: str | None = None) -> pd.DataFrame:
        """Score a batch of spliced mRNAs in the supplied order.

        Parameters
        ----------
        transcripts : pandas.DataFrame
            Unique transcript_id, tx_sequence, utr5_size and cds_size columns.
            Use DNA or RNA and include the terminal stop in the CDS length.
        species : str, optional
            Required for a joint fit. Selects the species indicator and native cells.

        Returns
        -------
        pandas.DataFrame
            The direct mean_ln_translation_efficiency_residual estimate and native cell scores by transcript ID.
        """
        native = self.target_species(species)
        scores = self.predict_features(feature_matrix(transcripts, native), species=native)
        predictions = pd.DataFrame(
            scores,
            index=transcripts.transcript_id,
            columns=["mean_ln_translation_efficiency_residual", *ribonn_tissues(native)],
        )
        predictions.attrs["units"] = self.units
        return predictions

    def save(self, path):
        """Write the linear coefficients and tree arrays in one pickle-free archive."""
        with open(path, "wb") as handle:
            np.savez_compressed(
                handle,
                species=self.training_species,
                version=MODEL_VERSION,
                training_revision=self.training_revision or "",
                tissues=[cell for sp in self.training_species for cell in ribonn_tissues(sp)],
                center=self.center,
                scale=self.scale,
                coefficients=self.coefficients,
                intercepts=self.intercepts,
                features=self.trees.features,
                thresholds=self.trees.thresholds,
                leaves=self.trees.leaves,
                baseline=self.trees.baseline,
            )

    @classmethod
    def load(cls, path, species):
        """Validate the model version, species, tasks and dimensions before scoring."""
        group = training_species(species)
        tasks = tuple(cell for sp in group for cell in ribonn_tissues(sp))
        with np.load(path, allow_pickle=False) as params:
            if (
                params["version"].item() != MODEL_VERSION
                or tuple(params["species"]) != group
                or tuple(params["tissues"]) != tasks
            ):
                raise ValueError(
                    "Incompatible simple translation efficiency model version, species or cell order"
                )
            arrays = [params[k] for k in ("center", "scale", "coefficients", "intercepts")]
            n, d = len(tasks) + 1, N_FEATURES + len(group) - 1
            if (
                [a.shape for a in arrays] != [(d,), (d,), (d, n), (n,)]
                or not all(np.isfinite(a).all() for a in arrays)
                or (arrays[1] <= 0).any()
            ):
                raise ValueError("Invalid simple translation efficiency regression parameters")
            trees = ResidualTrees(
                params["features"],
                params["thresholds"],
                params["leaves"],
                params["baseline"].item(),
            )
            trees.validate(d)
            revision = params["training_revision"].item()
            if not isinstance(revision, str):
                raise ValueError("Invalid SimpleTranslationEfficiency training revision")
            return cls(group, *arrays, trees, training_revision=revision or None)
