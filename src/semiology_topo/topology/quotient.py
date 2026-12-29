"""Quotient space X / ~_F representing distinguishable clinical syndromes."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from semiology_topo.topology.initial_space import EvaluationMap


@dataclass(frozen=True)
class QuotientReport:
    """
    Summary of the quotient space X / ~_F at clinical resolution epsilon.
    """

    features: tuple[str, ...]
    epsilon: float
    n_classes: int
    n_ambiguous_classes: int
    ambiguous_sample_rate: float


def analyze_quotient(
    eval_map: EvaluationMap,
    is_red_flag: np.ndarray,
    epsilon: float = 0.05,
) -> QuotientReport:
    """
    Partition X into equivalence classes modulo clinical resolution epsilon.

    Two states x, y are identified (x ~_F y) if their quantized coordinates
    under e_F coincide at resolution `epsilon`. A quotient class is ambiguous
    if it contains both benign (Set A) and red-flag (Set B) states, directly
    witnessing the failure of T_0/T_2 separation between A and B.
    """
    if epsilon <= 0:
        raise ValueError("Resolution epsilon must be strictly positive.")

    quantized = np.floor(eval_map.coords / epsilon).astype(np.int64)
    _, inverse, counts = np.unique(quantized, axis=0, return_inverse=True, return_counts=True)

    n_classes = len(counts)
    red_per_class = np.bincount(inverse, weights=is_red_flag.astype(int), minlength=n_classes)
    benign_per_class = counts - red_per_class

    ambiguous_mask = (red_per_class > 0) & (benign_per_class > 0)
    n_ambiguous_classes = int(np.sum(ambiguous_mask))
    ambiguous_samples = int(np.sum(counts[ambiguous_mask]))
    ambiguous_rate = ambiguous_samples / len(is_red_flag)

    return QuotientReport(
        features=eval_map.features,
        epsilon=epsilon,
        n_classes=n_classes,
        n_ambiguous_classes=n_ambiguous_classes,
        ambiguous_sample_rate=ambiguous_rate,
    )
