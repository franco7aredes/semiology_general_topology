"""
Closure overlap and Hausdorff (T_2) / normality separation diagnostics.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from semiology_topo.clinical.pathologies import PATHOLOGIES
from semiology_topo.topology.initial_space import EvaluationMap


@dataclass(frozen=True)
class SeparationReport:
    """
    Empirical separation metrics between benign set A and red-flag set B.
    """

    features: tuple[str, ...]
    epsilon: float
    benign_in_red_closure_rate: float  # P(x in A : d(x, B) <= eps)
    red_in_benign_closure_rate: float  # P(x in B : d(x, A) <= eps)
    total_overlap_rate: float  # Fraction of X in cl_eps(A) ∩ cl_eps(B)
    median_separation_distance: float  # Median of min(d(x, opposite_set))


def analyze_separation(
    eval_map: EvaluationMap,
    is_red_flag: np.ndarray,
    epsilon: float = 0.08,
) -> SeparationReport:
    """
    Measure empirical intersection of closures cl(A) and cl(B) under e_F.

    In the induced pseudometric space, a point x in A with d(x, B) <= epsilon
    cannot be separated from B by disjoint open balls of radius epsilon / 2.
    """
    coords = eval_map.coords
    p = eval_map.p_norm

    A = coords[~is_red_flag]
    B = coords[is_red_flag]

    tree_A = cKDTree(A)
    tree_B = cKDTree(B)

    dist_A_to_B, _ = tree_B.query(A, k=1, p=p)
    dist_B_to_A, _ = tree_A.query(B, k=1, p=p)

    # Normalize distance by sqrt(dim) for Euclidean so epsilon is scale-comparable across stages
    scale = np.sqrt(eval_map.dim) if eval_map.metric == "euclidean" else 1.0
    norm_A_to_B = dist_A_to_B / scale
    norm_B_to_A = dist_B_to_A / scale

    a_overlap = float(np.mean(norm_A_to_B <= epsilon))
    b_overlap = float(np.mean(norm_B_to_A <= epsilon))
    total_overlap = float(
        (np.sum(norm_A_to_B <= epsilon) + np.sum(norm_B_to_A <= epsilon)) / len(coords)
    )
    median_sep = float(np.median(np.concatenate([norm_A_to_B, norm_B_to_A])))

    return SeparationReport(
        features=eval_map.features,
        epsilon=epsilon,
        benign_in_red_closure_rate=a_overlap,
        red_in_benign_closure_rate=b_overlap,
        total_overlap_rate=total_overlap,
        median_separation_distance=median_sep,
    )


def pairwise_pathology_overlap(
    eval_map: EvaluationMap,
    pathology_idx: np.ndarray,
    epsilon: float = 0.08,
) -> np.ndarray:
    """
    Compute an (M x M) matrix where entry (i, j) is the fraction of pathology i
    lying within scaled distance <= epsilon of pathology j.
    """
    n_pathologies = len(PATHOLOGIES)
    coords = eval_map.coords
    p = eval_map.p_norm
    scale = np.sqrt(eval_map.dim) if eval_map.metric == "euclidean" else 1.0

    groups = [coords[pathology_idx == i] for i in range(n_pathologies)]
    trees = [cKDTree(g) if len(g) > 0 else None for g in groups]

    matrix = np.zeros((n_pathologies, n_pathologies), dtype=float)
    for i in range(n_pathologies):
        if len(groups[i]) == 0:
            continue
        for j in range(n_pathologies):
            if i == j:
                matrix[i, j] = 1.0
                continue
            if trees[j] is None:
                continue
            dists, _ = trees[j].query(groups[i], k=1, p=p)
            matrix[i, j] = float(np.mean((dists / scale) <= epsilon))

    return matrix
