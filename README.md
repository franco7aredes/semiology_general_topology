## Topological Semiology: A Point-Set Topology Framework for Differential Diagnosis of Acute Chest Pain

A mathematical and computational framework modeling clinical semiology and differential diagnosis using **General Topology**. Developed as an applied project aligned with the *Topología General* syllabus (FAMAF, Universidad Nacional de Córdoba).

[![View on Overleaf](https://img.shields.io/badge/Overleaf-Read%20Paper-47A141?logo=overleaf&logoColor=white)](https://www.overleaf.com/project/6b330808286293f5d5984a69/share#2f120c66fcabbc728eb4bfc0d1ae7b62da4d908bba929325)

## Overview

In clinical practice, distinguishing benign causes of chest pain (e.g., costochondritis, GERD, anxiety) from life-threatening "red-flag" conditions (e.g., acute coronary syndrome, pulmonary embolism, aortic dissection, tension pneumothorax) is an iterative process of gathering information.

This project formalizes that process strictly within point-set topology:

- **Initial Topology:** Each clinical variable (history, physical exam, lab tests) is modeled as a function $f_i: X \to Y_i$ over a continuous space $X$ of pathophysiological states. The available clinical data at stage $k$ induces the coarsest topology $\tau_k$ making all $f_i$ continuous.
- **Comparable Topologies & Refinement:** Moving from anamnesis ($\tau_1$) to physical examination ($\tau_2$) and complementary tests ($\tau_3$) yields a chain of strictly finer topologies $\tau_1 \subseteq \tau_2 \subseteq \tau_3$.
- **Separation Axioms & Quotient Spaces:** Early diagnostic stages fail to be Hausdorff ($T_2$): distinct pathologies share open neighborhoods and are topologically indistinguishable. The quotient space $X / \sim_k$ formalizes the distinguishable syndromes at stage $k$.
- **Point-Separating Families:** Feature selection is framed as finding a minimal family of clinical functions that separates points (or separates benign from red-flag closed sets).
- **Urysohn's Lemma:** Once separation is achieved, a continuous triage risk score $g: X \to [0, 1]$ separating disjoint closed sets $A$ (benign) and $B$ (red-flag) is explicitly constructed.

## Documentation

The formal mathematical framework—including proofs of diagnostic refinement, quotient space ambiguity, the greedy separating-family algorithm, and the Urysohn triage score—is available to read and compile directly on Overleaf:

[![View on Overleaf](https://img.shields.io/badge/Overleaf-Read%20Paper-47A141?logo=overleaf&logoColor=white)](https://www.overleaf.com/project/6b330808286293f5d5984a69/share#2f120c66fcabbc728eb4bfc0d1ae7b62da4d908bba929325)

## Repository Structure

```text
topological-semiology/
├── docs/                   # Formal mathematical notes (LaTeX) and clinical model specs
├── src/semiology_topo/     # Core Python package
│   ├── clinical/           # Pathologies, clinical functions f_i, and continuous simulator
│   ├── topology/           # Initial topology, quotients, closure overlap, Urysohn score
│   ├── optimization/       # Minimal separating family search
│   └── visualization/      # Headless matplotlib figure exporters
├── scripts/                # CLI entry points for running experiments
├── tests/                  # Unit tests (pytest)
└── outputs/                # Generated figures and JSON/CSV reports (gitignored)
```

## Setup

Create a virtual environment and install the package in editable mode:

```bash
python -m venv .venv
source .venv/bin/activate  # On Windows: .venv\Scripts\activate
pip install -e ".[dev]"
```

## Usage

All experiments are run from the command line:

```bash
# Run diagnostic refinement across clinical stages (tau_1 -> tau_2 -> tau_3)
python scripts/run_refinement.py --seed 42 --n-samples 5000

# Build the Urysohn triage score and export plots
python scripts/run_urysohn_score.py --stage 3 --save-plots outputs/figures/

# Run the full pipeline
python scripts/run_all.py --seed 42
```

Run the test suite and linter:

```bash
pytest
ruff check src scripts tests
```
