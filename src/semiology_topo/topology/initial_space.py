"""Initial topology induced by a family of clinical functions F = {f_1, ..., f_k}."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from semiology_topo.clinical.simulator import ClinicalDataset


@dataclass(frozen=True)
class EvaluationMap:
    """
    Product evaluation map e_F: X -> prod_{f in F} Y_f.

    The coarsest topology on X making every f in F continuous is the pullback
    of the product topology along e_F. On the normalized product [0, 1]^k,
    the Euclidean metric (or L_inf metric) induces the product topology.
    """

    features: tuple[str, ...]
    coords: np.ndarray  # shape: (n_samples, len(features))
    metric: str = "euclidean"  # "euclidean" (p=2) or "chebyshev" (p=inf)

    @property
    def p_norm(self) -> float:
        return np.inf if self.metric == "chebyshev" else 2.0

    @property
    def dim(self) -> int:
        return len(self.features)

    @classmethod
    def from_dataset(
        cls,
        dataset: ClinicalDataset,
        features: list[str],
        metric: str = "euclidean",
    ) -> EvaluationMap:
        if not features:
            raise ValueError("Feature family F must be non-empty.")
        coords = dataset.project(features, normalized=True)
        return cls(features=tuple(features), coords=coords, metric=metric)
