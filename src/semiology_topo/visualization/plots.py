"""
Headless plotting utilities for terminal-based experiments.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # Non-interactive backend for CLI execution

import matplotlib.pyplot as plt
import numpy as np

from semiology_topo.clinical.pathologies import PATHOLOGIES
from semiology_topo.optimization.feature_selector import SelectionStep


def _ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def plot_stage_refinement(
    stage_labels: list[str],
    overlap_rates: list[float],
    ambiguous_rates: list[float],
    output_path: Path,
) -> None:
    """
    Plot closure overlap and quotient ambiguity across tau_1 -> tau_2 -> tau_3.
    """
    _ensure_parent(output_path)
    x = np.arange(len(stage_labels))
    width = 0.35

    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.bar(x - width / 2, overlap_rates, width, label="Closure overlap $cl(A) \\cap cl(B)$")
    ax.bar(x + width / 2, ambiguous_rates, width, label="Ambiguous quotient classes $X/\\sim_k$")

    ax.set_ylabel("Fraction of state space $X$")
    ax.set_title("Topological Refinement Across Clinical Stages")
    ax.set_xticks(x)
    ax.set_xticklabels(stage_labels)
    ax.set_ylim(0.0, 1.05)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.legend()

    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def plot_pairwise_overlap(
    matrix: np.ndarray,
    title: str,
    output_path: Path,
) -> None:
    """
    Save a heatmap of the pairwise pathology closure-overlap matrix.
    """
    _ensure_parent(output_path)
    labels = [p.label for p in PATHOLOGIES]

    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    im = ax.imshow(matrix, cmap="YlOrRd", vmin=0.0, vmax=1.0)
    fig.colorbar(im, ax=ax, label="Fraction within $\\varepsilon$-closure")

    ax.set_xticks(np.arange(len(labels)))
    ax.set_yticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, rotation=40, ha="right")
    ax.set_yticklabels(labels)
    ax.set_title(title)

    # Annotate cells
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            val = matrix[i, j]
            color = "white" if val > 0.55 else "black"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", color=color, fontsize=8)

    # Divider between Benign (0..2) and Red-Flag (3..6)
    ax.axhline(2.5, color="black", linewidth=1.8)
    ax.axvline(2.5, color="black", linewidth=1.8)

    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def plot_greedy_selection(
    steps: list[SelectionStep],
    output_path: Path,
) -> None:
    """
    Plot overlap reduction as clinical features are added greedily.
    """
    _ensure_parent(output_path)
    xs = [s.step for s in steps]
    ys = [s.total_overlap_rate for s in steps]
    labels = [s.added_feature for s in steps]

    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.plot(xs, ys, marker="o", linewidth=2)
    for x, y, lbl in zip(xs, ys, labels, strict=True):
        ax.annotate(lbl, (x, y), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8)

    ax.set_xlabel("Number of clinical functions $|\\mathcal{F}|$")
    ax.set_ylabel("Closure overlap rate")
    ax.set_title("Minimal Separating Family Search (Greedy Refinement)")
    ax.set_ylim(-0.02, max(ys) + 0.12)
    ax.grid(True, linestyle="--", alpha=0.4)

    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def plot_urysohn_distribution(
    scores_benign: np.ndarray,
    scores_red_flag: np.ndarray,
    title: str,
    output_path: Path,
) -> None:
    """
    Plot the distribution of Urysohn triage scores g(x) in [0, 1] for A vs B.
    """
    _ensure_parent(output_path)
    bins = np.linspace(0.0, 1.0, 31)

    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.hist(scores_benign, bins=bins, alpha=0.65, density=True, label="Benign (Set $A$)")
    ax.hist(scores_red_flag, bins=bins, alpha=0.65, density=True, label="Red-Flag (Set $B$)")
    ax.axvline(0.5, color="black", linestyle="--", linewidth=1.2, label="Threshold $g(x)=0.5$")

    ax.set_xlabel("Urysohn score $g(x) = \\frac{d(x, A)}{d(x, A) + d(x, B)}$")
    ax.set_ylabel("Density")
    ax.set_title(title)
    ax.legend()
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)
