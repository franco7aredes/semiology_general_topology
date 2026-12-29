"""
Constructive Urysohn separating function g: X -> [0, 1] for clinical triage.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from semiology_topo.topology.initial_space import EvaluationMap


@dataclass(frozen=True)
class UrysohnFunction:
    r"""
    Continuous triage score g(x) = d(x, A) / (d(x, A) + d(x, B)).

    Properties:
    - g(x) = 0 for all x in cl(A) \ cl(B)  (Benign)
    - g(x) = 1 for all x in cl(B) \ cl(A)  (Red-Flag)
    - g(x) in [0, 1] and continuous on X \ (cl(A) ∩ cl(B))
    """

    features: tuple[str, ...]
    p_norm: float
    tree_A: cKDTree
    tree_B: cKDTree

    def evaluate(self, coords: np.ndarray) -> np.ndarray:
        """
        Evaluate g(x) on an array of normalized feature coordinates.
        """
        d_A, _ = self.tree_A.query(coords, k=1, p=self.p_norm)
        d_B, _ = self.tree_B.query(coords, k=1, p=self.p_norm)

        denom = d_A + d_B
        scores = np.full_like(denom, 0.5, dtype=float)
        nonzero = denom > 0.0
        scores[nonzero] = d_A[nonzero] / denom[nonzero]
        return scores


def build_urysohn_score(
    eval_map: EvaluationMap,
    is_red_flag: np.ndarray,
    exclude_overlap_eps: float | None = None,
) -> UrysohnFunction:
    """
    Build the Urysohn separating function from sampled sets A (benign) and B (red-flag).

    Parameters
    ----------
    eval_map:
        Evaluation map e_F inducing the initial topology.
    is_red_flag:
        Boolean mask where False = Set A (benign) and True = Set B (red-flag).
    exclude_overlap_eps:
        Optional tolerance. If provided, points in the empirical intersection
        cl_eps(A) ∩ cl_eps(B) are excluded from the reference closed sets so that
        the constructed A_core and B_core are strictly disjoint.
    """
    coords = eval_map.coords
    p = eval_map.p_norm

    A = coords[~is_red_flag]
    B = coords[is_red_flag]

    tree_A_full = cKDTree(A)
    tree_B_full = cKDTree(B)

    if exclude_overlap_eps is not None and exclude_overlap_eps > 0:
        scale = np.sqrt(eval_map.dim) if eval_map.metric == "euclidean" else 1.0
        d_A_to_B, _ = tree_B_full.query(A, k=1, p=p)
        d_B_to_A, _ = tree_A_full.query(B, k=1, p=p)

        A_core = A[(d_A_to_B / scale) > exclude_overlap_eps]
        B_core = B[(d_B_to_A / scale) > exclude_overlap_eps]

        if len(A_core) > 0 and len(B_core) > 0:
            tree_A_full = cKDTree(A_core)
            tree_B_full = cKDTree(B_core)

    return UrysohnFunction(
        features=eval_map.features,
        p_norm=p,
        tree_A=tree_A_full,
        tree_B=tree_B_full,
    )

