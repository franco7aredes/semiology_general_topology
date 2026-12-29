"""Pathology definitions and physiological parameter distributions in state space X."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class RiskGroup(str, Enum):
    BENIGN = "benign"
    RED_FLAG = "red_flag"


@dataclass(frozen=True)
class FeatureDist:
    """
    Parametric distribution for a single feature within a pathology.

    For continuous features: Normal(mean, std) clipped to [low, high].
    For binary features: Bernoulli(p=mean).
    """

    mean: float
    std: float = 0.0


@dataclass(frozen=True)
class Pathology:
    name: str
    label: str
    risk_group: RiskGroup
    prevalence: float
    distributions: dict[str, FeatureDist]


PATHOLOGIES: tuple[Pathology, ...] = (
    # --- BENIGN (Set A) ---
    Pathology(
        name="costochondritis",
        label="Costochondritis",
        risk_group=RiskGroup.BENIGN,
        prevalence=0.22,
        distributions={
            "pain_intensity": FeatureDist(5.0, 1.4),
            "onset_abruptness": FeatureDist(0.35, 0.18),
            "exertional": FeatureDist(0.15),
            "pleuritic": FeatureDist(0.75),
            "chest_wall_tenderness": FeatureDist(0.92),
            "heart_rate": FeatureDist(78.0, 10.0),
            "spo2": FeatureDist(98.5, 0.8),
            "sbp_diff": FeatureDist(4.0, 2.5),
            "unilateral_breath_sounds": FeatureDist(0.01),
            "troponin_log": FeatureDist(0.7, 0.2),
            "d_dimer_log": FeatureDist(2.2, 0.2),
            "st_deviation": FeatureDist(0.02),
        },
    ),
    Pathology(
        name="gerd",
        label="GERD",
        risk_group=RiskGroup.BENIGN,
        prevalence=0.20,
        distributions={
            "pain_intensity": FeatureDist(5.5, 1.5),
            "onset_abruptness": FeatureDist(0.40, 0.20),
            "exertional": FeatureDist(0.20),
            "pleuritic": FeatureDist(0.10),
            "chest_wall_tenderness": FeatureDist(0.08),
            "heart_rate": FeatureDist(76.0, 9.0),
            "spo2": FeatureDist(98.5, 0.8),
            "sbp_diff": FeatureDist(4.5, 2.5),
            "unilateral_breath_sounds": FeatureDist(0.01),
            "troponin_log": FeatureDist(0.7, 0.2),
            "d_dimer_log": FeatureDist(2.2, 0.2),
            "st_deviation": FeatureDist(0.02),
        },
    ),
    Pathology(
        name="anxiety",
        label="Anxiety / Panic",
        risk_group=RiskGroup.BENIGN,
        prevalence=0.18,
        distributions={
            "pain_intensity": FeatureDist(6.0, 1.6),
            "onset_abruptness": FeatureDist(0.75, 0.15),
            "exertional": FeatureDist(0.10),
            "pleuritic": FeatureDist(0.45),
            "chest_wall_tenderness": FeatureDist(0.12),
            "heart_rate": FeatureDist(112.0, 14.0),
            "spo2": FeatureDist(99.0, 0.7),
            "sbp_diff": FeatureDist(5.0, 3.0),
            "unilateral_breath_sounds": FeatureDist(0.01),
            "troponin_log": FeatureDist(0.7, 0.2),
            "d_dimer_log": FeatureDist(2.25, 0.2),
            "st_deviation": FeatureDist(0.03),
        },
    ),
    # --- RED-FLAG (Set B) ---
    Pathology(
        name="acs",
        label="Acute Coronary Syndrome",
        risk_group=RiskGroup.RED_FLAG,
        prevalence=0.16,
        distributions={
            "pain_intensity": FeatureDist(7.5, 1.4),
            "onset_abruptness": FeatureDist(0.60, 0.18),
            "exertional": FeatureDist(0.80),
            "pleuritic": FeatureDist(0.08),
            "chest_wall_tenderness": FeatureDist(0.05),
            "heart_rate": FeatureDist(92.0, 16.0),
            "spo2": FeatureDist(96.0, 1.8),
            "sbp_diff": FeatureDist(6.0, 3.0),
            "unilateral_breath_sounds": FeatureDist(0.02),
            "troponin_log": FeatureDist(2.7, 0.45),
            "d_dimer_log": FeatureDist(2.4, 0.25),
            "st_deviation": FeatureDist(0.78),
        },
    ),
    Pathology(
        name="pe",
        label="Pulmonary Embolism",
        risk_group=RiskGroup.RED_FLAG,
        prevalence=0.11,
        distributions={
            "pain_intensity": FeatureDist(6.8, 1.5),
            "onset_abruptness": FeatureDist(0.80, 0.14),
            "exertional": FeatureDist(0.35),
            "pleuritic": FeatureDist(0.82),
            "chest_wall_tenderness": FeatureDist(0.06),
            "heart_rate": FeatureDist(116.0, 14.0),
            "spo2": FeatureDist(89.5, 3.5),
            "sbp_diff": FeatureDist(5.5, 3.0),
            "unilateral_breath_sounds": FeatureDist(0.04),
            "troponin_log": FeatureDist(1.4, 0.35),
            "d_dimer_log": FeatureDist(3.35, 0.25),
            "st_deviation": FeatureDist(0.10),
        },
    ),
    Pathology(
        name="aortic_dissection",
        label="Aortic Dissection",
        risk_group=RiskGroup.RED_FLAG,
        prevalence=0.07,
        distributions={
            "pain_intensity": FeatureDist(9.2, 0.8),
            "onset_abruptness": FeatureDist(0.95, 0.05),
            "exertional": FeatureDist(0.15),
            "pleuritic": FeatureDist(0.10),
            "chest_wall_tenderness": FeatureDist(0.03),
            "heart_rate": FeatureDist(104.0, 15.0),
            "spo2": FeatureDist(96.5, 1.5),
            "sbp_diff": FeatureDist(28.0, 7.0),
            "unilateral_breath_sounds": FeatureDist(0.02),
            "troponin_log": FeatureDist(1.3, 0.35),
            "d_dimer_log": FeatureDist(3.45, 0.25),
            "st_deviation": FeatureDist(0.15),
        },
    ),
    Pathology(
        name="tension_pneumothorax",
        label="Tension Pneumothorax",
        risk_group=RiskGroup.RED_FLAG,
        prevalence=0.06,
        distributions={
            "pain_intensity": FeatureDist(8.2, 1.1),
            "onset_abruptness": FeatureDist(0.92, 0.07),
            "exertional": FeatureDist(0.10),
            "pleuritic": FeatureDist(0.88),
            "chest_wall_tenderness": FeatureDist(0.05),
            "heart_rate": FeatureDist(128.0, 14.0),
            "spo2": FeatureDist(84.0, 4.5),
            "sbp_diff": FeatureDist(6.0, 3.0),
            "unilateral_breath_sounds": FeatureDist(0.95),
            "troponin_log": FeatureDist(0.8, 0.2),
            "d_dimer_log": FeatureDist(2.3, 0.25),
            "st_deviation": FeatureDist(0.05),
        },
    ),
)
