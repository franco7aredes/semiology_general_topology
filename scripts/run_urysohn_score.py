"""CLI script: construct and evaluate the Urysohn triage score g: X -> [0, 1]."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from semiology_topo.clinical import Stage, features_up_to_stage, simulate_population
from semiology_topo.topology import EvaluationMap, build_urysohn_score
from semiology_topo.visualization import plot_urysohn_distribution


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build and evaluate Urysohn triage score.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed.")
    parser.add_argument("--n-samples", type=int, default=5000, help="Total simulated states.")
    parser.add_argument(
        "--stage",
        type=int,
        choices=(1, 2, 3),
        default=3,
        help="Clinical stage (1=Anamnesis, 2=Physical Exam, 3=Complementary).",
    )
    parser.add_argument(
        "--exclude-overlap-eps",
        type=float,
        default=0.05,
        help="Tolerance to form strictly disjoint closed cores A_core, B_core.",
    )
    parser.add_argument(
        "--save-plots",
        type=Path,
        default=Path("outputs/figures"),
        help="Directory to save Urysohn distribution plot.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    stage = Stage(args.stage)
    feats = features_up_to_stage(stage)

    # Generate reference set (to define closed sets A, B) and independent test set
    ref_data = simulate_population(n_samples=args.n_samples, seed=args.seed)
    test_data = simulate_population(n_samples=args.n_samples // 2, seed=args.seed + 1000)

    ref_map = EvaluationMap.from_dataset(ref_data, feats)
    test_map = EvaluationMap.from_dataset(test_data, feats)

    urysohn = build_urysohn_score(
        ref_map,
        ref_data.is_red_flag,
        exclude_overlap_eps=args.exclude_overlap_eps,
    )

    scores = urysohn.evaluate(test_map.coords)
    scores_benign = scores[~test_data.is_red_flag]
    scores_red = scores[test_data.is_red_flag]

    # Triage performance at natural midpoint g(x) >= 0.5
    preds = scores >= 0.5
    tp = int(np.sum(preds & test_data.is_red_flag))
    fn = int(np.sum(~preds & test_data.is_red_flag))
    tn = int(np.sum(~preds & ~test_data.is_red_flag))
    fp = int(np.sum(preds & ~test_data.is_red_flag))

    sensitivity = tp / max(tp + fn, 1)
    specificity = tn / max(tn + fp, 1)

    print(f"=== Urysohn Triage Score — Stage {stage.value} ({stage.name}) ===")
    print(f"Features ({len(feats)}): {', '.join(feats)}")
    print(f"Benign (Set A)   mean g(x) = {scores_benign.mean():.3f} (median {np.median(scores_benign):.3f})")
    print(f"Red-Flag (Set B) mean g(x) = {scores_red.mean():.3f} (median {np.median(scores_red):.3f})")
    print(f"At threshold 0.5 -> Sensitivity: {sensitivity:.3f} | Specificity: {specificity:.3f}")

    out_path = args.save_plots / f"urysohn_stage_{stage.value}.png"
    plot_urysohn_distribution(
        scores_benign,
        scores_red,
        title=f"Urysohn Triage Score $g(x)$ — Stage {stage.value} ($\\tau_{stage.value}$)",
        output_path=out_path,
    )
    print(f"Figure saved to: {out_path}")


if __name__ == "__main__":
    main()

