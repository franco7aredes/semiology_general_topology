"""CLI script: run the complete Topological Semiology experimental pipeline."""

from __future__ import annotations

import argparse
import subprocess
import sys


def main() -> None:
    parser = argparse.ArgumentParser(description="Run full experimental pipeline.")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--n-samples", type=int, default=5000)
    args = parser.parse_args()

    commands = [
        [
            sys.executable,
            "scripts/run_refinement.py",
            "--seed",
            str(args.seed),
            "--n-samples",
            str(args.n_samples),
        ],
        *[
            [
                sys.executable,
                "scripts/run_urysohn_score.py",
                "--seed",
                str(args.seed),
                "--n-samples",
                str(args.n_samples),
                "--stage",
                str(stage),
            ]
            for stage in (1, 2, 3)
        ],
    ]

    for cmd in commands:
        print(f"\n>>> Running: {' '.join(cmd)}")
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
