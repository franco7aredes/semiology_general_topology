"""CLI script: evaluate topological refinement across clinical stages (tau_1 -> tau_2 -> tau_3)."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from semiology_topo.clinical import Stage, features_up_to_stage, simulate_population
from semiology_topo.optimization import greedy_separating_family
from semiology_topo.topology import (
    EvaluationMap,
    analyze_quotient,
    analyze_separation,
    pairwise_pathology_overlap,
)
from semiology_topo.visualization import (
    plot_greedy_selection,
    plot_pairwise_overlap,
    plot_stage_refinement,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run topological refinement analysis across clinical stages."
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed.")
    parser.add_argument("--n-samples", type=int, default=5000, help="Number of simulated states.")
    parser.add_argument("--epsilon", type=float, default=0.08, help="Closure overlap tolerance.")
    parser.add_argument("--quotient-eps", type=float, default=0.05, help="Quotient resolution.")
    parser.add_argument(
        "--metric",
        choices=("euclidean", "chebyshev"),
        default="euclidean",
        help="Product metric on [0, 1]^k.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("outputs/reports/refinement.json"),
        help="Path to save JSON report.",
    )
    parser.add_argument(
        "--save-plots",
        type=Path,
        default=Path("outputs/figures"),
        help="Directory to save generated figures.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    dataset = simulate_population(n_samples=args.n_samples, seed=args.seed)

    stage_labels: list[str] = []
    overlap_rates: list[float] = []
    ambiguous_rates: list[float] = []
    stage_results: list[dict] = []

    print(f"=== Topological Refinement (n={args.n_samples}, eps={args.epsilon}) ===")
    for stage in Stage:
        feats = features_up_to_stage(stage)
        eval_map = EvaluationMap.from_dataset(dataset, feats, metric=args.metric)

        sep = analyze_separation(eval_map, dataset.is_red_flag, epsilon=args.epsilon)
        quot = analyze_quotient(eval_map, dataset.is_red_flag, epsilon=args.quotient_eps)
        matrix = pairwise_pathology_overlap(eval_map, dataset.pathology_idx, epsilon=args.epsilon)

        label = f"Stage {stage.value}: {stage.name.title().replace('_', ' ')} (tau_{stage.value})"
        stage_labels.append(f"tau_{stage.value}\n({len(feats)} vars)")
        overlap_rates.append(sep.total_overlap_rate)
        ambiguous_rates.append(quot.ambiguous_sample_rate)

        print(
            f"[{label}] |F|={len(feats):2d} | "
            f"cl(A)∩cl(B)={sep.total_overlap_rate:.3f} | "
            f"Quotient ambiguous={quot.ambiguous_sample_rate:.3f} | "
            f"Median sep={sep.median_separation_distance:.3f}"
        )

        plot_pairwise_overlap(
            matrix,
            title=f"Pairwise Pathology Overlap — {label}",
            output_path=args.save_plots / f"overlap_stage_{stage.value}.png",
        )

        stage_results.append(
            {
                "stage": int(stage.value),
                "name": stage.name,
                "separation": asdict(sep),
                "quotient": asdict(quot),
            }
        )

    plot_stage_refinement(
        stage_labels,
        overlap_rates,
        ambiguous_rates,
        output_path=args.save_plots / "stage_refinement.png",
    )

    print("\n=== Greedy Minimal Separating Family ===")
    greedy_steps = greedy_separating_family(
        dataset,
        epsilon=args.epsilon,
        target_overlap=0.01,
        metric=args.metric,
    )
    for step in greedy_steps:
        print(
            f"  Step {step.step:2d}: +{step.added_feature:<25s} -> "
            f"overlap={step.total_overlap_rate:.4f} (median_sep={step.median_separation_distance:.3f})"
        )

    plot_greedy_selection(
        greedy_steps,
        output_path=args.save_plots / "greedy_selection.png",
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    report = {
        "config": {
            "seed": args.seed,
            "n_samples": args.n_samples,
            "epsilon": args.epsilon,
            "quotient_eps": args.quotient_eps,
            "metric": args.metric,
        },
        "stages": stage_results,
        "greedy_selection": [asdict(s) for s in greedy_steps],
    }
    args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nReport saved to: {args.output}")
    print(f"Figures saved to: {args.save_plots}")


if __name__ == "__main__":
    main()

