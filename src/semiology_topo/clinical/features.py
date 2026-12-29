"""Clinical functions f_i: X -> Y_i grouped by diagnostic stage."""

from __future__ import annotations

from dataclasses import dataclass
from enum import IntEnum


class Stage(IntEnum):
    """
    Sequential diagnostic stages inducing comparable topologies tau_1 <= tau_2 <= tau_3.
    """

    ANAMNESIS = 1
    PHYSICAL_EXAM = 2
    COMPLEMENTARY = 3


@dataclass(frozen=True)
class FeatureSpec:
    """
    Metadata for a clinical observable f_i: X -> Y_i.
    """

    name: str
    stage: Stage
    kind: str  # "continuous" or "binary"
    low: float
    high: float
    unit: str = ""


FEATURE_SPECS: tuple[FeatureSpec, ...] = (
    # Stage 1: Anamnesis (tau_1)
    FeatureSpec("pain_intensity", Stage.ANAMNESIS, "continuous", 0.0, 10.0, "NRS"),
    FeatureSpec("onset_abruptness", Stage.ANAMNESIS, "continuous", 0.0, 1.0, "index"),
    FeatureSpec("exertional", Stage.ANAMNESIS, "binary", 0.0, 1.0),
    FeatureSpec("pleuritic", Stage.ANAMNESIS, "binary", 0.0, 1.0),
    # Stage 2: Physical Exam (tau_2)
    FeatureSpec("chest_wall_tenderness", Stage.PHYSICAL_EXAM, "binary", 0.0, 1.0),
    FeatureSpec("heart_rate", Stage.PHYSICAL_EXAM, "continuous", 40.0, 180.0, "bpm"),
    FeatureSpec("spo2", Stage.PHYSICAL_EXAM, "continuous", 70.0, 100.0, "%"),
    FeatureSpec("sbp_diff", Stage.PHYSICAL_EXAM, "continuous", 0.0, 60.0, "mmHg"),
    FeatureSpec("unilateral_breath_sounds", Stage.PHYSICAL_EXAM, "binary", 0.0, 1.0),
    # Stage 3: Complementary Tests (tau_3)
    FeatureSpec("troponin_log", Stage.COMPLEMENTARY, "continuous", 0.0, 4.0, "log10(ng/L+1)"),
    FeatureSpec("d_dimer_log", Stage.COMPLEMENTARY, "continuous", 1.5, 4.0, "log10(ng/mL+1)"),
    FeatureSpec("st_deviation", Stage.COMPLEMENTARY, "binary", 0.0, 1.0),
)

ALL_FEATURES: tuple[str, ...] = tuple(spec.name for spec in FEATURE_SPECS)
FEATURE_INDEX: dict[str, int] = {name: i for i, name in enumerate(ALL_FEATURES)}


def features_up_to_stage(stage: Stage) -> list[str]:
    """
    Return all feature names available up to and including the given stage.
    """
    return [spec.name for spec in FEATURE_SPECS if spec.stage <= stage]

