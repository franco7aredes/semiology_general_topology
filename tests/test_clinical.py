"""Unit tests for clinical model definitions and population simulator."""

import numpy as np

from semiology_topo.clinical import (
    ALL_FEATURES,
    FEATURE_SPECS,
    PATHOLOGIES,
    Stage,
    features_up_to_stage,
    simulate_population,
)


def test_pathologies_cover_all_features() -> None:
    for pathology in PATHOLOGIES:
        assert set(pathology.distributions.keys()) == set(ALL_FEATURES)


def test_stage_features_are_strictly_increasing() -> None:
    f1 = set(features_up_to_stage(Stage.ANAMNESIS))
    f2 = set(features_up_to_stage(Stage.PHYSICAL_EXAM))
    f3 = set(features_up_to_stage(Stage.COMPLEMENTARY))
    assert f1 < f2 < f3
    assert f3 == set(ALL_FEATURES)


def test_simulation_reproducibility_and_bounds() -> None:
    d1 = simulate_population(n_samples=500, seed=123)
    d2 = simulate_population(n_samples=500, seed=123)

    np.testing.assert_array_equal(d1.X_raw, d2.X_raw)
    np.testing.assert_array_equal(d1.pathology_idx, d2.pathology_idx)

    assert d1.X_norm.min() >= 0.0
    assert d1.X_norm.max() <= 1.0
    assert d1.X_raw.shape == (500, len(FEATURE_SPECS))
