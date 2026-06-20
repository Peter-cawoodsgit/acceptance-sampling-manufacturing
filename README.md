# Acceptance Sampling Analysis on Manufacturing Production Lots

Statistical Quality Control project applying single sampling plan
theory to a real manufacturing dataset, built in R.

## Overview

Acceptance sampling is used when 100% inspection of a production lot
is too costly, too slow, or destructive. Instead, a sample of size
**n** is drawn from each lot, and the lot is accepted if the number
of defectives found is at most the acceptance number **c**.

This project:

1. **Designs a single sampling plan** (n, c) against stated quality
   targets — AQL = 1.5% (producer's risk α = 5%) and LQL = 6.5%
   (consumer's risk β = 10%) — using the binomial distribution.
2. **Derives the theoretical Operating Characteristic (OC) curve**
   for the resulting plan.
3. **Applies the plan to 3,240 real production lots**, drawing an
   actual inspection sample from each lot using its true defect
   rate, and recording the accept/reject decision.
4. **Validates the plan** by comparing the empirical acceptance
   rate (binned by true defect rate) against the theoretical OC
   curve.
5. **Quantifies consequences** — Average Outgoing Quality (AOQ) and
   the financial impact of rejected lots.

## Dataset

[Predicting Manufacturing Defects Dataset](https://www.kaggle.com/datasets/rabieelkharoua/predicting-manufacturing-defects-dataset)
(Kaggle, synthetic). Each row represents one production lot:

| Field | Used as |
|---|---|
| `ProductionVolume` | Lot size, N |
| `DefectRate` | True percentage of nonconforming units in the lot |
| `ProductionCost` | Used for the financial impact snapshot |

## The Sampling Plan

Searching for the smallest n that satisfies both risk constraints
simultaneously gives:

**n = 121, c = 4**

| | AQL (1.5%) | LQL (6.5%) |
|---|---|---|
| P(accept) | 0.9637 (target ≥ 0.95) | 0.0998 (target ≤ 0.10) |

A lot is **accepted** if 4 or fewer defectives are found in a sample
of 121 units; otherwise it is **rejected**. Lots smaller than 121
units (91 of 3,240) are sampled at their full lot size instead.

## Results

- **2,331 lots accepted, 909 rejected** (71.9% empirical acceptance
  rate across the dataset)
- The empirical acceptance rate tracks the theoretical OC curve
  closely across the observed defect-rate range — see
  `output/oc_curve_empirical_vs_theoretical.png`
- **Mean AOQ ≈ 1.15%** defective in the outgoing (accepted) stream
- Indifference quality level (Pa = 0.50): **≈ 3.85%** defective

## Repository Structure

```
.
├── acceptance_sampling.R       # Full analysis script (base R only)
├── data/
│   └── manufacturing_defect_dataset.csv
├── output/
│   ├── oc_curve_theoretical.png
│   ├── oc_curve_empirical_vs_theoretical.png
│   ├── defect_rate_distribution.png
│   ├── decisions_scatter.png
│   ├── summary_table.csv
│   └── lots_with_decisions.csv
└── README.md
```

## Running the Project

Requires only base R (no external packages):

```bash
Rscript acceptance_sampling.R
```

All plots and tables are written to `output/`.

## Author

Peter Tadiwanashe Kawudzu — BSc Honours Applied Statistics,
University of Zimbabwe.
