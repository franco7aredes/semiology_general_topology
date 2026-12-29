# Clinical Model: Differential Diagnosis of Acute Chest Pain

This document specifies the 7 pathologies and 12 clinical functions ($f_i: X \to Y_i$) partitioned into three diagnostic stages.

## Pathologies

The continuous state space $X$ is partitioned into two clinically critical disjoint sets:
- **Benign set ($A$):**
  1. `costochondritis` — Musculoskeletal chest wall pain
  2. `gerd` — Gastroesophageal reflux disease
  3. `anxiety` — Panic attack / anxiety-related chest pain
- **Red-Flag set ($B$):**
  4. `acs` — Acute Coronary Syndrome
  5. `pe` — Pulmonary Embolism
  6. `aortic_dissection` — Acute Aortic Dissection
  7. `tension_pneumothorax` — Tension Pneumothorax

## Diagnostic Stages and Clinical Functions

| Stage | Topology | Feature (`f_i`) | Codomain (`Y_i`) | Clinical Meaning |
| :--- | :--- | :--- | :--- | :--- |
| **1. Anamnesis** | $\tau_1$ | `pain_intensity` | $[0, 10]$ | Numeric pain rating scale |
| **1. Anamnesis** | $\tau_1$ | `onset_abruptness` | $[0, 1]$ | $0=$ gradual, $1=$ sudden/maximal at onset |
| **1. Anamnesis** | $\tau_1$ | `exertional` | $\{0, 1\}$ | Triggered or worsened by exertion |
| **1. Anamnesis** | $\tau_1$ | `pleuritic` | $\{0, 1\}$ | Worsened by inspiration or cough |
| **2. Physical Exam** | $\tau_2$ | `chest_wall_tenderness` | $\{0, 1\}$ | Pain reproduced by palpation |
| **2. Physical Exam** | $\tau_2$ | `heart_rate` | $[40, 180]$ | Heart rate (bpm) |
| **2. Physical Exam** | $\tau_2$ | `spo2` | $[70, 100]$ | Peripheral oxygen saturation (%) |
| **2. Physical Exam** | $\tau_2$ | `sbp_diff` | $[0, 60]$ | Inter-arm systolic BP difference (mmHg) |
| **2. Physical Exam** | $\tau_2$ | `unilateral_breath_sounds` | $\{0, 1\}$ | Diminished/absent unilateral breath sounds |
| **3. Complementary** | $\tau_3$ | `troponin_log` | $[0, 4]$ | $\log_{10}(\text{hs-Troponin in ng/L} + 1)$ |
| **3. Complementary** | $\tau_3$ | `d_dimer_log` | $[1.5, 4.0]$ | $\log_{10}(\text{D-dimer in ng/mL} + 1)$ |
| **3. Complementary** | $\tau_3$ | `st_deviation` | $\{0, 1\}$ | Binary clinical report of ST-segment deviation |

## Expected Topological Behavior

- **Stage 1 ($\tau_1$):** Severe overlap between $A$ and $B$ (e.g., ACS vs. GERD; PE vs. Costochondritis/Anxiety). Closures intersect heavily.
- **Stage 2 ($\tau_2$):** Tension pneumothorax and most aortic dissections separate cleanly; costochondritis separates via chest wall tenderness. ACS vs. GERD and mild PE vs. anxiety remain partially overlapping.
- **Stage 3 ($\tau_3$):** Biomarkers and categorical ECG report separate the remaining overlapping clusters, allowing the construction of a continuous Urysohn triage score $g: X \to [0, 1]$.

