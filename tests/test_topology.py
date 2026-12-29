"""Unit tests for initial topology, separation diagnostics, and Urysohn function."""

import numpy as np

from semiology_topo.clinical import Stage, features_up_to_stage, simulate_population
from semiology_topo.topology import (
    EvaluationMap,
    analyze_quotient,
    analyze_separation,
    build_urysohn_score,
)


def test_refinement_reduces_closure_overlap() -> None:
    dataset = simulate_population(n_samples=1500, seed=42)

    overlaps = []
    for stage in Stage:
        feats = features_up_to_stage(stage)
        eval_map = EvaluationMap.from_dataset(dataset, feats)
        rep = analyze_separation(eval_map, dataset.is_red_flag, epsilon=0.08)
        overlaps.append(rep.total_overlap_rate)

    # Refining tau_1 -> tau_2 -> tau_3 must strictly improve separation
    assert overlaps[0] > overlaps[1] > overlaps[2]


def test_quotient_ambiguity_decreases_with_refinement() -> None:
    dataset = simulate_population(n_samples=1500, seed=42)

    e1 = EvaluationMap.from_dataset(dataset, features_up_to_stage(Stage.ANAMNESIS))
    e3 = EvaluationMap.from_dataset(dataset, features_up_to_stage(Stage.COMPLEMENTARY))

    q1 = analyze_quotient(e1, dataset.is_red_flag, epsilon=0.05)
    q3 = analyze_quotient(e3, dataset.is_red_flag, epsilon=0.05)

    assert q1.ambiguous_sample_rate > q3.ambiguous_sample_rate


def test_urysohn_function_range_and_separation() -> None:
    dataset = simulate_population(n_samples=1500, seed=42)
    feats = features_up_to_stage(Stage.COMPLEMENTARY)
    eval_map = EvaluationMap.from_dataset(dataset, feats)

    urysohn = build_urysohn_score(eval_map, dataset.is_red_flag, exclude_overlap_eps=0.05)
    scores = urysohn.evaluate(eval_map.coords)

    assert np.all(scores >= 0.0)
    assert np.all(scores <= 1.0)
    assert scores[~dataset.is_red_flag].mean() < 0.25
    assert scores[dataset.is_red_flag].mean() > 0.75

