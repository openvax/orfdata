"""Depth-three regression trees for the SimpleTranslationEfficiency residual, stored as numeric arrays."""

from dataclasses import dataclass

import numpy as np

N_TREES = 125


@dataclass(frozen=True, slots=True)
class ResidualTrees:
    """Complete binary trees with seven splits and eight leaves per tree."""

    features: np.ndarray
    thresholds: np.ndarray
    leaves: np.ndarray
    baseline: float

    @classmethod
    def fit(cls, x, residual):
        """Fit the histogram regressor and verify its portable representation."""
        from sklearn.ensemble import HistGradientBoostingRegressor
        from threadpoolctl import threadpool_limits

        regressor = HistGradientBoostingRegressor(
            max_iter=N_TREES,
            max_depth=3,
            learning_rate=0.07,
            l2_regularization=5,
            min_samples_leaf=50,
            early_stopping=False,
            random_state=0,
        )
        with threadpool_limits(limits=3, user_api="openmp"):
            regressor.fit(x, residual)
            trees = cls.from_regressor(regressor)
            if not np.allclose(trees.predict(x), regressor.predict(x), rtol=1e-12, atol=1e-12):
                raise ValueError("SimpleTranslationEfficiency tree export disagrees with scikit-learn")
        return trees

    @classmethod
    def from_regressor(cls, regressor):
        """Export finite numeric splits. Check sklearn's internal layout only at fit time."""
        features = np.zeros((N_TREES, 7), dtype=np.int32)
        thresholds = np.zeros((N_TREES, 7))
        leaves = np.empty((N_TREES, 8))
        for i, (tree,) in zip(range(N_TREES), regressor._predictors, strict=True):
            # Scikit-learn includes the learning rate in each terminal value.
            # Repeat shallow leaves down both branches of the remaining levels.
            level = np.zeros(1, dtype=int)
            for depth in range(3):
                nodes = tree.nodes[level]
                split = nodes["is_leaf"] == 0
                columns = np.arange(2**depth - 1, 2 ** (depth + 1) - 1)[split]
                features[i, columns] = nodes["feature_idx"][split]
                thresholds[i, columns] = nodes["num_threshold"][split]
                children = np.repeat(level, 2).reshape(-1, 2)
                children[split, 0] = nodes["left"][split]
                children[split, 1] = nodes["right"][split]
                level = children.ravel()
            if not tree.nodes["is_leaf"][level].all():
                raise ValueError("Expected SimpleTranslationEfficiency trees of depth at most three")
            leaves[i] = tree.nodes["value"][level]
        return cls(features, thresholds, leaves, float(regressor._baseline_prediction.item()))

    def validate(self, n_features):
        """Reject malformed archives before using indices to access a feature matrix."""
        if (
            self.features.shape != (N_TREES, 7)
            or self.features.dtype.kind not in "iu"
            or (self.features < 0).any()
            or (self.features >= n_features).any()
            or self.thresholds.shape != (N_TREES, 7)
            or self.leaves.shape != (N_TREES, 8)
            or not np.isfinite(self.thresholds).all()
            or not np.isfinite(self.leaves).all()
            or not np.isfinite(self.baseline)
        ):
            raise ValueError("Invalid SimpleTranslationEfficiency residual trees")

    def predict(self, x):
        """Evaluate the ensemble on finite features without importing scikit-learn."""
        result = np.full(len(x), self.baseline)
        rows = np.arange(len(x))
        for features, thresholds, values in zip(
            self.features, self.thresholds, self.leaves, strict=True
        ):
            node = np.zeros(len(x), dtype=int)
            for _ in range(3):
                right = x[rows, features[node]] > thresholds[node]
                node = 2 * node + 1 + right
            result += values[node - 7]
        return result
