# Protocol A — Lingual FFAR4 (GPR120) / CD36, Salivary pH 6.8

Standalone validation-hardening pipeline for the companion lingual study
(`manuscript/manuscript.qmd`), kept separate from the hepatic
`protocol_b_hepatic_cd36_dpp4/` pipeline and from the original shared
`scripts/` utilities. Nothing in this folder modifies or overwrites the
published Protocol A or Protocol B outputs; the archived
`exhaustiveness = 6` benchmark stays in place as the superseded record.

## Why

The archived Protocol A retrospective benchmark
(`results/roc_validation_ffar4_chembl5339.csv`, `results/roc_summary_all.json`)
was produced at AutoDock Vina `exhaustiveness = 6`, while every primary
Protocol A prospective docking result in the manuscript was produced at
`exhaustiveness = 8`. It also reported a single point ROC-AUC with no
confidence interval, no scaffold-redundancy control and no seed-stability
control — all three of which the hepatic Protocol B benchmark does report.
This pipeline closes those four gaps and carries the empirical CD36 negative
control into Protocol A explicitly.

## Scripts

| Script | What it does |
| :--- | :--- |
| `01_roc_hardening_protocol_a.py` | Re-docks the size-matched ChEMBL5339 pool (15 actives, pChEMBL ≥ 6.5; 15 inactives, > 10,000 nM) into altLoc-clean FFAR4 `8G59` Chain R at `exhaustiveness = 8` across seeds 42/43/44; computes ROC-AUC for raw Vina ΔG and Ligand Efficiency with 20,000-resample stratified bootstrap 95% CIs, Mann-Whitney U, EF20%, Bemis-Murcko scaffold-collapsed AUC, MW/heavy-atom/rotatable-bond balance tests, score-vs-size Spearman coupling, seed dispersion, and exhaustiveness 6-vs-8 agreement; emits the CD36 negative-control disclosure. |
| `02_write_hardening_report.py` | Renders `HARDENING_REPORT.md` from the audit JSON. Offline, no docking engine needed. |

ROC-AUC is computed in-script as the rank-based (mid-rank, tie-correct)
Mann-Whitney U statistic, so the pipeline has no scikit-learn dependency.

## Running

```bash
export VINA_EXE=/path/to/vina        # AutoDock Vina v1.2.7
python protocol_a_lingual_ffar4_cd36/01_roc_hardening_protocol_a.py   # ~12 min, 90 dockings
python protocol_a_lingual_ffar4_cd36/02_write_hardening_report.py
```

Needs `numpy`, `pandas`, `scipy`, `matplotlib`, `rdkit` (see
`../requirements.txt`) and the Vina binary. **No OpenBabel and no network
access are required**: the ChEMBL5339 pool
(`results/network/ffar4_chembl_benchmark_pool.json`) and the published
salivary pH 6.8 ligand PDBQT inputs (`results/benchmark_poses/FFAR_*_pH6.8.pdbqt`)
are reused unchanged, so search effort is the only variable altered relative
to the archived benchmark.

## Outputs

| Path | Contents |
| :--- | :--- |
| `HARDENING_REPORT.md` | Narrative report, with the manuscript-ready disclosure text |
| `results/roc_ffar4_chembl5339_exh8_perligand.csv` | Per-ligand ΔG across all 3 seeds, LE, MW, heavy atoms, RotB, Murcko scaffolds |
| `results/roc_ffar4_chembl5339_exh8_seed_matrix.csv` | Seed-by-seed top-pose ΔG with per-ligand SD and range |
| `results/roc_ffar4_chembl5339_exh8_audit.json` | Every statistic, machine-readable |
| `results/cd36_negative_control_disclosure.json` | The CD36 null benchmark and required manuscript statement |
| `results/poses_exh8/` | All 90 re-docked pose PDBQT files |
| `figures/fig_roc_ffar4_exh8_hardened.png` | 300 dpi ROC / separation / seed-stability figure |

## Current findings

| Result | Value |
| :--- | :--- |
| FFAR4 ROC-AUC, raw Vina ΔG, exh 8, seed 42 | **0.742** (95% CI 0.551–0.898; *p* = 0.0126; EF20% = 1.67×) |
| FFAR4 ROC-AUC, Ligand Efficiency, exh 8, seed 42 | **0.756** (95% CI 0.560–0.920; *p* = 0.0090) |
| Archived exh-6 vs new exh-8 | ΔG AUC 0.733 → 0.742; LE AUC 0.756 → 0.756; Pearson *r* = 0.9996 |
| Seed reproducibility (42/43/44) | median per-ligand ΔG SD 0.011 kcal/mol; worst range 0.398 kcal/mol; 0/30 ligands > 0.5 kcal/mol |
| Bemis-Murcko scaffold-collapsed AUC | ΔG **0.597** (95% CI 0.306–0.861), LE **0.681** — CI spans 0.5 |
| Size balance | MW *p* = 0.941, heavy atoms *p* = 0.707, RotB *p* = 0.900 |
| Residual size coupling | Spearman ρ(−ΔG, heavy atoms) = 0.618, *p* = 0.0003 |
| Empirical CD36 (5LGD, PubChem AID 590162, n = 26) | AUC 0.614 raw / 0.657 LE, 95% CI spans 0.5, *p* > 0.15 → **null** |

The exhaustiveness objection is therefore answered at essentially no cost to
the headline numbers. The two findings that do require manuscript changes are
the scaffold-collapsed AUC, which shows part of the discrimination is carried
by congeneric series rather than independent chemotypes, and the residual
Vina size bias, which is why LE outperforms raw ΔG. The CD36 arm must be
presented as unvalidated relative ranking, not as validated discrimination.

## Scope

This folder is a validation pipeline only. It makes no change to the Protocol A
ligand library, pose set, network pharmacology or ADMET gating, and it does not
touch the hepatic CD36/DPP-4 manuscript already submitted to
*In Silico Pharmacology*.
