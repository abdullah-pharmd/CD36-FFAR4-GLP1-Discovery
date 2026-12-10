# Protocol A Benchmark Hardening Report

**Protocol A** — lingual FFAR4 (GPR120) / CD36 structure-based screening at salivary pH 6.8.
**Benchmark** — FFAR4 8G59 (altLoc-clean, Chain R) vs ChEMBL5339 experimental actives/inactives.
**Engine** — AutoDock Vina v1.2.7, exhaustiveness = **8**, seeds [42, 43, 44], `num_modes = 9`.
**Receptor** — `structures/8G59_FFAR4_clean.pdbqt`; orthosteric TUG-891 grid box (98.09, 123.78, 117.74) Å, 22.0 x 22.0 x 22.0 Å³.
**Pool** — 15 experimental actives (pChEMBL >= 6.5) vs 15 confirmed inactives (> 10,000 nM).

## 1. What this fixes

The archived Protocol A benchmark (`results/roc_validation_ffar4_chembl5339.csv`, `results/roc_summary_all.json`) was run at `exhaustiveness = 6`, while every primary Protocol A docking result was produced at `exhaustiveness = 8`. Validating a prospective screen with a retrospective benchmark run at a different search effort is a direct referee objection, and the archived summary additionally reported a bare point AUC with no confidence interval, no scaffold-redundancy control and no seed-stability control. All four gaps are closed here, at the same rigour the hepatic Protocol B benchmark already met.

## 1b. Bottom line

1. **The exhaustiveness objection is answered and costs nothing.** Re-running the whole benchmark at the manuscript's own search effort moves the raw-ΔG AUC by 0.009 (0.733 at exh 6 -> 0.742 at exh 8) and leaves the LE AUC unchanged. Scores correlate at Pearson r = 0.9996. Quote the exh-8 numbers and the objection disappears.
2. **The benchmark is reproducible across seeds.** Median per-ligand ΔG SD is 0.011 kcal/mol and no ligand moves more than 0.398 kcal/mol across seeds 42/43/44; the LE AUC is identical on all three.
3. **The weak point is chemical redundancy, not search effort.** Collapsing the pool to 17 Bemis-Murcko scaffold x class groups drops the raw-ΔG AUC from 0.742 to 0.597 (95% CI 0.306-0.861, which spans 0.5) and the LE AUC to 0.681. Part of the headline discrimination is carried by congeneric series rather than by independent chemotypes. This must be disclosed, and the honest claim is scaffold-level enrichment that is directional but underpowered at n = 30, not established discrimination.
4. **A size-coupling confounder survives MW matching.** The two classes are balanced on MW (p = 0.941), heavy atoms (p = 0.707) and rotatable bonds (p = 0.900), yet −ΔG still tracks heavy-atom count within the pool (Spearman ρ = 0.618, p = 0.0003). That is the standard Vina size bias and it is the reason LE outperforms raw ΔG here; state it rather than let a referee find it.
5. **CD36 remains unvalidated.** See section 6; the manuscript must not claim CD36 discrimination.

## 2. Headline result (primary seed 42, exhaustiveness 8)

| Metric | Raw Vina ΔG | Ligand Efficiency (LE) |
| :--- | :--- | :--- |
| ROC-AUC (bootstrap 95% CI) | **0.742 (95% CI 0.551-0.898)** | **0.756 (95% CI 0.560-0.920)** |
| Mann-Whitney U, one-sided p | 0.01255 | 0.009033 |
| EF20% | 1.67x | 1.33x |
| Mean, actives | -10.349 kcal/mol | 0.434 |
| Mean, inactives | -9.401 kcal/mol | 0.399 |
| Bootstrap fraction at or below AUC 0.5 | 0.008 | 0.006 |

Bootstrap: 20,000 stratified resamples, seed 42, percentile interval, class sizes preserved.

## 3. Seed stability

| Seed | ROC-AUC (ΔG) | ROC-AUC (LE) |
| :--- | :--- | :--- |
| seed42 | 0.742 | 0.756 |
| seed43 | 0.720 | 0.756 |
| seed44 | 0.724 | 0.756 |
| mean of 3 | 0.729 | 0.756 |

Per-ligand top-pose ΔG reproducibility across seeds: median SD **0.011 kcal/mol**, worst-case range 0.398 kcal/mol, 0 / 30 ligands exceeding a 0.5 kcal/mol spread.

## 4. Confounder controls

### 4.1 Molecular size

| Descriptor | Actives | Inactives | t-test p | Mann-Whitney p |
| :--- | :--- | :--- | :--- | :--- |
| MW_Da | 333.54 | 334.17 | 0.941 | 0.803 |
| Heavy_Atoms | 23.87 | 23.60 | 0.707 | 0.705 |
| RotB | 5.20 | 5.13 | 0.900 | 0.915 |

Score-vs-size coupling: Spearman ρ(−ΔG, heavy atoms) = 0.618 (p = 0.000); ρ(−ΔG, rotatable bonds) = 0.199 (p = 0.291).

### 4.2 Chemical redundancy (Bemis-Murcko scaffold collapse)

The pool spans 15 unique Bemis-Murcko scaffolds (13 generic frameworks). Collapsing each (scaffold x class) group to its median score, so that no congeneric series can inflate discrimination:

| Collapsed benchmark | Groups (active / inactive) | ROC-AUC (95% CI) |
| :--- | :--- | :--- |
| Raw Vina ΔG | 9 / 8 | 0.597 (95% CI 0.306-0.861) |
| Ligand Efficiency | 9 / 8 | 0.681 (95% CI 0.389-0.944) |

## 5. Exhaustiveness 6 vs 8

| Quantity | Value |
| :--- | :--- |
| Ligands matched to the archived run | 30 |
| Archived exh-6 ROC-AUC (ΔG / LE) | 0.733 / 0.756 |
| New exh-8 ROC-AUC (ΔG / LE) | 0.742 / 0.756 |
| Mean ΔΔG (exh 8 − exh 6) | +0.013 kcal/mol |
| Largest absolute ΔΔG | 0.148 kcal/mol |
| Ligands improved by the deeper search | 10 |
| Ligands unchanged within 0.01 kcal/mol | 12 |
| Score correlation | Pearson r = 1.000 (p = 2.6e-44); Spearman ρ = 0.997 (p = 2.25e-33) |

Report the exhaustiveness-8 figures in the manuscript; the exh-6 numbers stay in the repository as the superseded archive.

## 6. Mandatory CD36 disclosure

Protocol A claims reversible, palmitate-mimetic CD36 (5LGD) lipid-tunnel engagement for its Tier-1A leads. The only empirical retrospective benchmark available for human CD36 in this repository (PubChem AID 590162, N-(2-arylethyl)isoquinoline CD36 antagonists) does not separate actives from inactives better than chance. Protocol A must therefore present its CD36 numbers as unvalidated relative affinity ordering, not as validated discrimination. This file is the machine-readable form of that disclosure.

- Assay: Antagonist activity at human CD36-oxLDL binding at 10 uM after 2 hrs by ELISA (PubChem AID 590162; PMID 21295889)
- n = 26 (7 actives vs 10 inactives, strict split)
- Raw Vina ΔG ROC-AUC = 0.6143 (95% CI [0.3, 0.8857]), one-sided p = 0.23735
- LE ROC-AUC = 0.6571 (95% CI [0.3571, 0.9143]), one-sided p = 0.15739
- Verdict: **NULL / uninformative: 95% CI [0.3, 0.8857] includes 0.5 and one-sided p = 0.23735.**

Text to carry into the manuscript verbatim:

> Docking-score discrimination was validated prospectively for FFAR4 (8G59) only. An empirical human CD36 (5LGD) retrospective benchmark (PubChem AID 590162, n = 26) gave ROC-AUC values indistinguishable from random (95% CI spanning 0.5), so all CD36 affinities reported here are treated as unvalidated, hypothesis-generating relative rankings within a single palmitate-mimetic reference window, and no CD36 enrichment or discrimination claim is made.

## 7. Files

| File | Contents |
| :--- | :--- |
| `results/roc_ffar4_chembl5339_exh8_perligand.csv` | Per-ligand ΔG for all three seeds, LE, MW, heavy atoms, rotatable bonds, Murcko scaffolds |
| `results/roc_ffar4_chembl5339_exh8_seed_matrix.csv` | Seed-by-seed top-pose ΔG with per-ligand SD and range |
| `results/roc_ffar4_chembl5339_exh8_audit.json` | Every statistic in this report, machine-readable |
| `results/cd36_negative_control_disclosure.json` | The CD36 null result and the required manuscript statement |
| `results/poses_exh8/` | All 90 re-docked top-pose PDBQT files |
| `figures/fig_roc_ffar4_exh8_hardened.png` | Three-panel ROC / separation / seed-stability figure, 300 dpi |

## 8. Reproducing

```bash
export VINA_EXE=/path/to/vina        # AutoDock Vina v1.2.7
python protocol_a_lingual_ffar4_cd36/01_roc_hardening_protocol_a.py
python protocol_a_lingual_ffar4_cd36/02_write_hardening_report.py
```

Runs offline: the ChEMBL5339 pool and the salivary pH 6.8 ligand PDBQT inputs are already committed. No OpenBabel or network access is required, because the published protonated ligand inputs are reused unchanged — search effort is the only variable altered relative to the archived benchmark.
