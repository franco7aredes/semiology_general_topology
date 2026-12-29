"""
Greedy search for a minimal family of clinical functions separating A and B.
"""

from __future__ import annotations

from dataclasses import dataclass

from semiology_topo.clinical.features import ALL_FEATURES
from semiology_topo.clinical.simulator import ClinicalDataset
from semiology_topo.topology.initial_space import EvaluationMap
from semiology_topo.topology.separation import analyze_separation


@dataclass(frozen=True)
class SelectionStep:
    """
    Single step in the greedy refinement of the initial topology.
    """

    step: int
    added_feature: str
    selected_features: tuple[str, ...]
    total_overlap_rate: float
    median_separation_distance: float


def greedy_separating_family(
    dataset: ClinicalDataset,
    candidate_features: list[str] | None = None,
    epsilon: float = 0.08,
    target_overlap: float = 0.01,
    metric: str = "euclidean",
) -> list[SelectionStep]:
    """
    Iteratively add the clinical function f_i that maximally reduces cl(A) ∩ cl(B).

    Stops when total_overlap_rate <= target_overlap or all candidates are used.
    """
    remaining = list(candidate_features if candidate_features is not None else ALL_FEATURES)
    selected: list[str] = []
    history: list[SelectionStep] = []

    step_idx = 1
    while remaining:
        best_feature: str | None = None
        best_overlap = float("inf")
        best_median_sep = -1.0

        for feat in remaining:
            trial_features = selected + [feat]
            eval_map = EvaluationMap.from_dataset(dataset, trial_features, metric=metric)
            report = analyze_separation(eval_map, dataset.is_red_flag, epsilon=epsilon)

            # Minimize overlap; break ties by maximizing median separation distance
            if (report.total_overlap_rate < best_overlap) or (
                report.total_overlap_rate == best_overlap
                and report.median_separation_distance > best_median_sep
            ):
                best_feature = feat
                best_overlap = report.total_overlap_rate
                best_median_sep = report.median_separation_distance

        assert best_feature is not None
        selected.append(best_feature)
        remaining.remove(best_feature)

        history.append(
            SelectionStep(
                step=step_idx,
                added_feature=best_feature,
                selected_features=tuple(selected),
                total_overlap_rate=best_overlap,
                median_separation_distance=best_median_sep,
            )
        )

        if best_overlap <= target_overlap:
            break
        step_idx += 1

    return history
