#!/usr/bin/env python3
"""
02_write_hardening_report.py
============================
Renders `HARDENING_REPORT.md` for Protocol A from the machine-readable audit
outputs written by `01_roc_hardening_protocol_a.py`. Runs offline in under a
second and needs no docking engine, so the prose can be regenerated whenever
the audit JSON changes.

Usage:
    python protocol_a_lingual_ffar4_cd36/02_write_hardening_report.py
"""

from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(HERE)
RESULTS_DIR = os.path.join(HERE, "results")
AUDIT = os.path.join(RESULTS_DIR, "roc_ffar4_chembl5339_exh8_audit.json")
DISCLOSURE = os.path.join(RESULTS_DIR, "cd36_negative_control_disclosure.json")
OUT_MD = os.path.join(HERE, "HARDENING_REPORT.md")


def ci(block: dict) -> str:
    lo, hi = block["bootstrap_95CI"]
    return f"{block['point']:.3f} (95% CI {lo:.3f}-{hi:.3f})"


def main() -> None:
    for path in (AUDIT, DISCLOSURE):
        if not os.path.exists(path):
            sys.exit(f"Missing {os.path.relpath(path, BASE_DIR)}. "
                     "Run 01_roc_hardening_protocol_a.py first.")
    with open(AUDIT) as fh:
        a = json.load(fh)
    with open(DISCLOSURE) as fh:
        d = json.load(fh)

    dock = a["docking"]
    p42 = a["primary_seed42"]
    cons = a["seed_consensus_mean_of_3"]
    scaf = a["scaffold_redundancy_controls"]
    size = a["size_confounder_controls"]
    agree = a["exhaustiveness_6_vs_8_agreement"]
    stab = a["seed_stability"]

    dg, le = p42["vina_dG"], p42["ligand_efficiency"]
    sc_dg = scaf["murcko_collapsed_vina_dG"]
    sc_le = scaf["murcko_collapsed_LE"]

    lines: list[str] = []
    w = lines.append

    w("# Protocol A Benchmark Hardening Report")
    w("")
    w("**Protocol A** — lingual FFAR4 (GPR120) / CD36 structure-based screening at "
      "salivary pH 6.8.")
    w(f"**Benchmark** — {a['benchmark']}.")
    w(f"**Engine** — {dock['engine']}, exhaustiveness = **{dock['exhaustiveness']}**, "
      f"seeds {dock['seeds']}, `num_modes = {dock['num_modes']}`.")
    w(f"**Receptor** — `{a['receptor_pdbqt']}`; orthosteric TUG-891 grid box "
      f"({a['grid_box']['center_x']}, {a['grid_box']['center_y']}, {a['grid_box']['center_z']}) Å, "
      f"{a['grid_box']['size_x']} x {a['grid_box']['size_y']} x {a['grid_box']['size_z']} Å³.")
    w(f"**Pool** — {a['n_actives']} experimental actives ({a['active_threshold']}) vs "
      f"{a['n_inactives']} confirmed inactives ({a['inactive_threshold']}).")
    w("")
    w("## 1. What this fixes")
    w("")
    w("The archived Protocol A benchmark (`results/roc_validation_ffar4_chembl5339.csv`, "
      "`results/roc_summary_all.json`) was run at `exhaustiveness = 6`, while every "
      "primary Protocol A docking result was produced at `exhaustiveness = 8`. "
      "Validating a prospective screen with a retrospective benchmark run at a different "
      "search effort is a direct referee objection, and the archived summary additionally "
      "reported a bare point AUC with no confidence interval, no scaffold-redundancy "
      "control and no seed-stability control. All four gaps are closed here, at the "
      "same rigour the hepatic Protocol B benchmark already met.")
    w("")
    w("## 1b. Bottom line")
    w("")
    moved = abs(agree.get("new_exh8_auc_vina_dG", dg["point"]) - agree.get("archived_exh6_auc_vina_dG", dg["point"]))
    w(f"1. **The exhaustiveness objection is answered and costs nothing.** Re-running the "
      f"whole benchmark at the manuscript's own search effort moves the raw-ΔG AUC by "
      f"{moved:.3f} ({agree.get('archived_exh6_auc_vina_dG', float('nan')):.3f} at exh 6 -> "
      f"{agree.get('new_exh8_auc_vina_dG', float('nan')):.3f} at exh 8) and leaves the LE AUC "
      f"unchanged. Scores correlate at Pearson r = {agree.get('pearson_r', float('nan')):.4f}. "
      "Quote the exh-8 numbers and the objection disappears.")
    w(f"2. **The benchmark is reproducible across seeds.** Median per-ligand ΔG SD is "
      f"{stab['median_per_ligand_dG_sd_kcal_mol']:.3f} kcal/mol and no ligand moves more than "
      f"{stab['max_per_ligand_dG_range_kcal_mol']:.3f} kcal/mol across seeds 42/43/44; the LE AUC "
      "is identical on all three.")
    sc_lo, sc_hi = sc_dg["bootstrap_95CI"]
    w(f"3. **The weak point is chemical redundancy, not search effort.** Collapsing the pool to "
      f"{sc_dg['n_groups']} Bemis-Murcko scaffold x class groups drops the raw-ΔG AUC from "
      f"{dg['point']:.3f} to {sc_dg['point']:.3f} (95% CI {sc_lo:.3f}-{sc_hi:.3f}, which spans "
      f"0.5) and the LE AUC to {sc_le['point']:.3f}. Part of the headline discrimination is "
      "carried by congeneric series rather than by independent chemotypes. This must be "
      "disclosed, and the honest claim is scaffold-level enrichment that is directional but "
      "underpowered at n = 30, not established discrimination.")
    sp = size["spearman_negdG_vs_heavy_atoms"]
    w(f"4. **A size-coupling confounder survives MW matching.** The two classes are balanced on "
      f"MW (p = {size['MW_Da']['ttest_p']:.3f}), heavy atoms (p = "
      f"{size['Heavy_Atoms']['ttest_p']:.3f}) and rotatable bonds (p = "
      f"{size['RotB']['ttest_p']:.3f}), yet −ΔG still tracks heavy-atom count within the pool "
      f"(Spearman ρ = {sp['rho']:.3f}, p = {sp['p']:.4f}). That is the standard Vina size bias "
      "and it is the reason LE outperforms raw ΔG here; state it rather than let a referee "
      "find it.")
    w("5. **CD36 remains unvalidated.** See section 6; the manuscript must not claim CD36 "
      "discrimination.")
    w("")
    w("## 2. Headline result (primary seed 42, exhaustiveness 8)")
    w("")
    w("| Metric | Raw Vina ΔG | Ligand Efficiency (LE) |")
    w("| :--- | :--- | :--- |")
    w(f"| ROC-AUC (bootstrap 95% CI) | **{ci(dg)}** | **{ci(le)}** |")
    w(f"| Mann-Whitney U, one-sided p | {dg['mannwhitney_p_one_sided']:.4g} | "
      f"{le['mannwhitney_p_one_sided']:.4g} |")
    w(f"| EF20% | {dg['EF20pct']:.2f}x | {le['EF20pct']:.2f}x |")
    w(f"| Mean, actives | {dg['mean_active']:.3f} kcal/mol | {le['mean_active']:.3f} |")
    w(f"| Mean, inactives | {dg['mean_inactive']:.3f} kcal/mol | {le['mean_inactive']:.3f} |")
    w(f"| Bootstrap fraction at or below AUC 0.5 | {dg['bootstrap_frac_le_0.5']:.3f} | "
      f"{le['bootstrap_frac_le_0.5']:.3f} |")
    w("")
    w(f"Bootstrap: {dg['n_resamples']:,} stratified resamples, seed {dg['seed']}, "
      "percentile interval, class sizes preserved.")
    w("")
    w("## 3. Seed stability")
    w("")
    w("| Seed | ROC-AUC (ΔG) | ROC-AUC (LE) |")
    w("| :--- | :--- | :--- |")
    for key, val in a["per_seed_auc_vina_dG"].items():
        w(f"| {key} | {val:.3f} | {a['per_seed_auc_LE'][key]:.3f} |")
    w(f"| mean of 3 | {cons['vina_dG']['point']:.3f} | {cons['ligand_efficiency']['point']:.3f} |")
    w("")
    w(f"Per-ligand top-pose ΔG reproducibility across seeds: median SD "
      f"**{stab['median_per_ligand_dG_sd_kcal_mol']:.3f} kcal/mol**, worst-case range "
      f"{stab['max_per_ligand_dG_range_kcal_mol']:.3f} kcal/mol, "
      f"{stab['n_ligands_with_range_gt_0.5']} / {a['n_actives'] + a['n_inactives']} ligands "
      "exceeding a 0.5 kcal/mol spread.")
    w("")
    w("## 4. Confounder controls")
    w("")
    w("### 4.1 Molecular size")
    w("")
    w("| Descriptor | Actives | Inactives | t-test p | Mann-Whitney p |")
    w("| :--- | :--- | :--- | :--- | :--- |")
    for name in ("MW_Da", "Heavy_Atoms", "RotB"):
        b = size[name]
        w(f"| {name} | {b['active_mean']:.2f} | {b['inactive_mean']:.2f} | "
          f"{b['ttest_p']:.3f} | {b['mannwhitney_p_two_sided']:.3f} |")
    w("")
    sp_ha = size["spearman_negdG_vs_heavy_atoms"]
    sp_rb = size["spearman_negdG_vs_rotb"]
    w(f"Score-vs-size coupling: Spearman ρ(−ΔG, heavy atoms) = {sp_ha['rho']:.3f} "
      f"(p = {sp_ha['p']:.4f}); ρ(−ΔG, rotatable bonds) = {sp_rb['rho']:.3f} "
      f"(p = {sp_rb['p']:.4f}).")
    w("")
    w("### 4.2 Chemical redundancy (Bemis-Murcko scaffold collapse)")
    w("")
    w(f"The pool spans {scaf['n_unique_murcko_scaffolds']} unique Bemis-Murcko scaffolds "
      f"({scaf['n_unique_generic_scaffolds']} generic frameworks). Collapsing each "
      "(scaffold x class) group to its median score, so that no congeneric series can "
      "inflate discrimination:")
    w("")
    w("| Collapsed benchmark | Groups (active / inactive) | ROC-AUC (95% CI) |")
    w("| :--- | :--- | :--- |")
    for label, blk in (("Raw Vina ΔG", sc_dg), ("Ligand Efficiency", sc_le)):
        if "point" in blk:
            w(f"| {label} | {blk['n_active_groups']} / {blk['n_inactive_groups']} | "
              f"{ci(blk)} |")
        else:
            w(f"| {label} | {blk['n_active_groups']} / {blk['n_inactive_groups']} | "
              "not computable (single-class collapse) |")
    w("")
    w("## 5. Exhaustiveness 6 vs 8")
    w("")
    if agree.get("n_matched"):
        w(f"| Quantity | Value |")
        w(f"| :--- | :--- |")
        w(f"| Ligands matched to the archived run | {agree['n_matched']} |")
        w(f"| Archived exh-6 ROC-AUC (ΔG / LE) | {agree['archived_exh6_auc_vina_dG']:.3f} / "
          f"{agree['archived_exh6_auc_LE']:.3f} |")
        w(f"| New exh-8 ROC-AUC (ΔG / LE) | {agree['new_exh8_auc_vina_dG']:.3f} / "
          f"{agree['new_exh8_auc_LE']:.3f} |")
        w(f"| Mean ΔΔG (exh 8 − exh 6) | {agree['mean_delta_dG_exh8_minus_exh6']:+.3f} kcal/mol |")
        w(f"| Largest absolute ΔΔG | {agree['max_abs_delta_dG']:.3f} kcal/mol |")
        w(f"| Ligands improved by the deeper search | {agree['n_ligands_improved_by_exh8']} |")
        w(f"| Ligands unchanged within 0.01 kcal/mol | {agree['n_ligands_unchanged_within_0.01']} |")
        w(f"| Score correlation | Pearson r = {agree['pearson_r']:.3f} "
          f"(p = {agree['pearson_p']:.3g}); Spearman ρ = {agree['spearman_rho']:.3f} "
          f"(p = {agree['spearman_p']:.3g}) |")
        w("")
        w("Report the exhaustiveness-8 figures in the manuscript; the exh-6 numbers "
          "stay in the repository as the superseded archive.")
    else:
        w(f"Comparison unavailable: {agree.get('status')}")
    w("")
    w("## 6. Mandatory CD36 disclosure")
    w("")
    w(f"{d['why_this_is_here']}")
    w("")
    if "empirical_cd36_benchmark" in d:
        b = d["empirical_cd36_benchmark"]
        s = b["strict_split"]
        w(f"- Assay: {b['assay']}")
        w(f"- n = {b['n_total']} ({s['n_actives']} actives vs {s['n_inactives']} inactives, "
          "strict split)")
        w(f"- Raw Vina ΔG ROC-AUC = {s['vina_dG_auc']} (95% CI {s['vina_dG_95CI']}), "
          f"one-sided p = {s['vina_dG_p']}")
        w(f"- LE ROC-AUC = {s['LE_auc']} (95% CI {s['LE_95CI']}), one-sided p = {s['LE_p']}")
        w(f"- Verdict: **{d['verdict']}**")
        w("")
    w("Text to carry into the manuscript verbatim:")
    w("")
    w(f"> {d['required_manuscript_statement']}")
    w("")
    w("## 7. Files")
    w("")
    w("| File | Contents |")
    w("| :--- | :--- |")
    w("| `results/roc_ffar4_chembl5339_exh8_perligand.csv` | Per-ligand ΔG for all three "
      "seeds, LE, MW, heavy atoms, rotatable bonds, Murcko scaffolds |")
    w("| `results/roc_ffar4_chembl5339_exh8_seed_matrix.csv` | Seed-by-seed top-pose ΔG with "
      "per-ligand SD and range |")
    w("| `results/roc_ffar4_chembl5339_exh8_audit.json` | Every statistic in this report, "
      "machine-readable |")
    w("| `results/cd36_negative_control_disclosure.json` | The CD36 null result and the "
      "required manuscript statement |")
    w("| `results/poses_exh8/` | All 90 re-docked top-pose PDBQT files |")
    w("| `figures/fig_roc_ffar4_exh8_hardened.png` | Three-panel ROC / separation / "
      "seed-stability figure, 300 dpi |")
    w("")
    w("## 8. Reproducing")
    w("")
    w("```bash")
    w("export VINA_EXE=/path/to/vina        # AutoDock Vina v1.2.7")
    w("python protocol_a_lingual_ffar4_cd36/01_roc_hardening_protocol_a.py")
    w("python protocol_a_lingual_ffar4_cd36/02_write_hardening_report.py")
    w("```")
    w("")
    w("Runs offline: the ChEMBL5339 pool and the salivary pH 6.8 ligand PDBQT inputs are "
      "already committed. No OpenBabel or network access is required, because the "
      "published protonated ligand inputs are reused unchanged — search effort is the "
      "only variable altered relative to the archived benchmark.")
    w("")

    with open(OUT_MD, "w") as fh:
        fh.write("\n".join(lines))
    print(f"Wrote {os.path.relpath(OUT_MD, BASE_DIR)} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
