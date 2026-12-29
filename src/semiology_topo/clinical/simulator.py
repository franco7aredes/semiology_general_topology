"""
Reproducible sampling of the continuous pathophysiological state space X.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from semiology_topo.clinical.features import ALL_FEATURES, FEATURE_INDEX, FEATURE_SPECS
from semiology_topo.clinical.pathologies import PATHOLOGIES, RiskGroup


@dataclass(frozen=True)
class ClinicalDataset:
    """
    Sampled points from the state space X with raw and normalized coordinates.
    """

    X_raw: np.ndarray  # shape: (n_samples, n_features)
    X_norm: np.ndarray  # shape: (n_samples, n_features), scaled to [0, 1]
    pathology_idx: np.ndarray  # shape: (n_samples,), index into PATHOLOGIES
    is_red_flag: np.ndarray  # shape: (n_samples,), bool (True = Set B, False = Set A)
    feature_names: tuple[str, ...] = ALL_FEATURES

    def project(self, features: list[str], normalized: bool = True) -> np.ndarray:
        """
        Evaluate the product map e_F: X -> prod_{f in F} Y_f.
        """
        cols = [FEATURE_INDEX[name] for name in features]
        data = self.X_norm if normalized else self.X_raw
        return data[:, cols]


def simulate_population(n_samples: int = 5000, seed: int = 42) -> ClinicalDataset:
    """
    Generate a reproducible sample of patients across all 7 chest-pain pathologies.
    """
    rng = np.random.default_rng(seed)

    prevalences = np.array([p.prevalence for p in PATHOLOGIES], dtype=float)
    prevalences /= prevalences.sum()
    counts = rng.multinomial(n_samples, prevalences)

    n_features = len(FEATURE_SPECS)
    X_raw = np.empty((n_samples, n_features), dtype=float)
    pathology_idx = np.empty(n_samples, dtype=int)
    is_red_flag = np.empty(n_samples, dtype=bool)

    cursor = 0
    for p_idx, (pathology, count) in enumerate(zip(PATHOLOGIES, counts, strict=True)):
        if count == 0:
            continue
        end = cursor + count
        pathology_idx[cursor:end] = p_idx
        is_red_flag[cursor:end] = pathology.risk_group == RiskGroup.RED_FLAG

        for f_idx, spec in enumerate(FEATURE_SPECS):
            dist = pathology.distributions[spec.name]
            if spec.kind == "binary":
                values = rng.binomial(1, dist.mean, size=count).astype(float)
            else:
                values = rng.normal(dist.mean, dist.std, size=count)
                values = np.clip(values, spec.low, spec.high)
            X_raw[cursor:end, f_idx] = values

        cursor = end

    # Normalize each feature to [0, 1] so the product metric treats coordinates uniformly
    lows = np.array([spec.low for spec in FEATURE_SPECS], dtype=float)
    highs = np.array([spec.high for spec in FEATURE_SPECS], dtype=float)
    X_norm = (X_raw - lows) / (highs - lows)

    # Shuffle rows reproducibly
    perm = rng.permutation(n_samples)
    return ClinicalDataset(
        X_raw=X_raw[perm],
        X_norm=X_norm[perm],
        pathology_idx=pathology_idx[perm],
        is_red_flag=is_red_flag[perm],
    )
