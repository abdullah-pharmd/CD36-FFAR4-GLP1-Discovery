#!/usr/bin/env python3
"""
01_roc_hardening_protocol_a.py
==============================
Protocol A (lingual FFAR4 / CD36, salivary pH 6.8) -- standalone retrospective
benchmark hardening pipeline.

This pipeline is deliberately separate from `scripts/06_roc_auc_validation.py`
and from the hepatic `protocol_b_hepatic_cd36_dpp4/` pipeline. It does not
modify, overwrite, or re-read their outputs for anything other than the
explicit CD36 negative-control disclosure (Step 5).

Why this exists
---------------
The archived Protocol A benchmark (`results/roc_validation_ffar4_chembl5339.csv`,
`results/roc_summary_all.json`) reports the ChEMBL5339 FFAR4 active-vs-inactive
ROC-AUC from AutoDock Vina runs at `exhaustiveness = 6`, while every primary
Protocol A docking result in the manuscript was produced at
`exhaustiveness = 8`. A retrospective benchmark run at a *different* search
effort than the prospective screen it is meant to validate is a legitimate
referee objection. It also reported a single point AUC with no confidence
interval, no scaffold-redundancy control, and no seed-stability control -- all
three of which the hepatic Protocol B benchmark does report.

What it does
------------
1. Re-docks the full size-matched ChEMBL5339 pool (15 experimental actives,
   pChEMBL >= 6.5; 15 confirmed inactives, > 10,000 nM) into altLoc-clean
   human FFAR4 (`PDB: 8G59`, Chain R) at the *manuscript* search effort
   `exhaustiveness = 8`, using the already-published salivary pH 6.8 ligand
   PDBQT inputs so the only variable changed is search effort.
2. Repeats the whole benchmark across three independent Vina seeds
   (42 / 43 / 44) and reports per-ligand seed dispersion, so that the AUC is
   shown not to be an artefact of one stochastic search.
3. Computes ROC-AUC for raw Vina dG and for Ligand Efficiency (LE), each with
   a 20,000-resample stratified bootstrap 95% CI and a one-sided
   Mann-Whitney U p-value, plus EF20%.
4. Controls for the two standard confounders: molecular size (MW, heavy-atom
   count, rotatable bonds between the two classes) and chemical redundancy
   (Bemis-Murcko scaffold-collapsed AUC).
5. Carries the CD36 negative result into Protocol A explicitly: the empirical
   human CD36 (5LGD) retrospective benchmark (PubChem AID 590162, n = 26) is
   statistically indistinguishable from random, and Protocol A claims CD36
   engagement. That disclosure is emitted here as a first-class output rather
   than left in the hepatic protocol's folder.
6. Cross-checks exhaustiveness 6 vs 8 agreement against the archived CSV.

Outputs (all under `protocol_a_lingual_ffar4_cd36/`)
---------------------------------------------------
  results/roc_ffar4_chembl5339_exh8_perligand.csv
  results/roc_ffar4_chembl5339_exh8_seed_matrix.csv
  results/roc_ffar4_chembl5339_exh8_audit.json
  results/cd36_negative_control_disclosure.json
  figures/fig_roc_ffar4_exh8_hardened.png
  HARDENING_REPORT.md   (written by 02_write_hardening_report.py)

Requirements
------------
  numpy, pandas, scipy, matplotlib, rdkit
  AutoDock Vina v1.2.7 -- resolved from $VINA_EXE, then `scripts/vina.exe`,
  then `vina` on PATH.

No network access is required: the ChEMBL5339 pool and the prepared pH 6.8
ligand PDBQT files are already committed in this repository.

Author: Muhammad Abdullah Khan (ORCID 0009-0009-8867-6526)
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(HERE)
RESULTS_DIR = os.path.join(HERE, "results")
FIGURES_DIR = os.path.join(HERE, "figures")

# Published Protocol A inputs (read-only).
POOL_JSON = os.path.join(BASE_DIR, "results", "network", "ffar4_chembl_benchmark_pool.json")
RECEPTOR_PDBQT = os.path.join(BASE_DIR, "structures", "8G59_FFAR4_clean.pdbqt")
LIGAND_DIR = os.path.join(BASE_DIR, "results", "benchmark_poses")
ARCHIVED_EXH6_CSV = os.path.join(BASE_DIR, "results", "roc_validation_ffar4_chembl5339.csv")
CD36_AUDIT_JSON = os.path.join(
    BASE_DIR, "protocol_b_hepatic_cd36_dpp4", "results", "roc_cd36_pubchem590162_audit.json"
)

# Orthosteric TUG-891 grid box (structures/grid_box_parameters.json, 8G59).
BOX = {
    "center_x": 98.09, "center_y": 123.78, "center_z": 117.74,
    "size_x": 22.0, "size_y": 22.0, "size_z": 22.0,
}

PRIMARY_EXHAUSTIVENESS = 8          # matches the Protocol A prospective screen
SEEDS = (42, 43, 44)                # 42 is the published primary seed
PRIMARY_SEED = 42
NUM_MODES = 9
BOOTSTRAP_RESAMPLES = 20_000
BOOTSTRAP_SEED = 42
ACTIVE_LABEL = "pChEMBL >= 6.5"
INACTIVE_LABEL = "> 10,000 nM"


# --------------------------------------------------------------------------
# Tool resolution
# --------------------------------------------------------------------------
def resolve_vina() -> str:
    """Locate AutoDock Vina: $VINA_EXE, then scripts/vina.exe, then PATH."""
    env = os.environ.get("VINA_EXE")
    if env and os.path.exists(env):
        return env
    bundled = os.path.join(BASE_DIR, "scripts", "vina.exe")
    if os.path.exists(bundled):
        return bundled
    on_path = shutil.which("vina")
    if on_path:
        return on_path
    sys.exit(
        "AutoDock Vina v1.2.7 not found. Set $VINA_EXE, place the binary at "
        "scripts/vina.exe, or put `vina` on PATH."
    )


# --------------------------------------------------------------------------
# Statistics (self-contained: no scikit-learn dependency)
# --------------------------------------------------------------------------
def roc_auc(y: np.ndarray, score: np.ndarray) -> float:
    """Rank-based ROC-AUC with correct mid-rank handling of tied scores.

    Equivalent to the normalised Mann-Whitney U statistic, so tied docking
    scores (common with Vina's 3-decimal output) contribute exactly 0.5.
    """
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    n_pos = int((y == 1).sum())
    n_neg = int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(score, kind="mergesort")
    ranks = np.empty(len(score), dtype=float)
    sorted_scores = score[order]
    i = 0
    while i < len(sorted_scores):
        j = i
        while j + 1 < len(sorted_scores) and sorted_scores[j + 1] == sorted_scores[i]:
            j += 1
        mid = (i + j) / 2.0 + 1.0           # 1-based mid-rank
        ranks[order[i:j + 1]] = mid
        i = j + 1
    sum_pos_ranks = ranks[y == 1].sum()
    u = sum_pos_ranks - n_pos * (n_pos + 1) / 2.0
    return float(u / (n_pos * n_neg))


def roc_curve_points(y: np.ndarray, score: np.ndarray):
    """FPR/TPR points for plotting, descending score thresholds."""
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    order = np.argsort(-score, kind="mergesort")
    y_sorted = y[order]
    tps = np.cumsum(y_sorted)
    fps = np.cumsum(1 - y_sorted)
    tpr = np.concatenate([[0.0], tps / max(tps[-1], 1)])
    fpr = np.concatenate([[0.0], fps / max(fps[-1], 1)])
    return fpr, tpr


def bootstrap_auc_ci(
    y: np.ndarray, score: np.ndarray,
    n_resamples: int = BOOTSTRAP_RESAMPLES, seed: int = BOOTSTRAP_SEED,
) -> dict:
    """Stratified (class-size-preserving) bootstrap percentile CI for AUC."""
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    idx_pos = np.flatnonzero(y == 1)
    idx_neg = np.flatnonzero(y == 0)
    rng = np.random.default_rng(seed)
    aucs = np.empty(n_resamples, dtype=float)
    for k in range(n_resamples):
        p = rng.choice(idx_pos, size=idx_pos.size, replace=True)
        n = rng.choice(idx_neg, size=idx_neg.size, replace=True)
        sel = np.concatenate([p, n])
        aucs[k] = roc_auc(y[sel], score[sel])
    lo, hi = np.percentile(aucs, [2.5, 97.5])
    return {
        "point": round(roc_auc(y, score), 4),
        "bootstrap_95CI": [round(float(lo), 4), round(float(hi), 4)],
        "bootstrap_median": round(float(np.median(aucs)), 4),
        "bootstrap_frac_le_0.5": round(float((aucs <= 0.5).mean()), 4),
        "n_resamples": n_resamples,
        "seed": seed,
    }


def enrichment_factor(y: np.ndarray, score: np.ndarray, frac: float = 0.20) -> float:
    """EF at the top `frac` of the ranked list (higher score = better)."""
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    n_top = max(1, int(round(frac * len(y))))
    order = np.argsort(-score, kind="mergesort")
    hit_rate_top = y[order][:n_top].mean()
    return float(hit_rate_top / y.mean())


# --------------------------------------------------------------------------
# Docking
# --------------------------------------------------------------------------
@dataclass
class DockResult:
    affinity: float
    n_modes: int


def dock_one(vina_exe: str, ligand_pdbqt: str, out_pdbqt: str, seed: int, exhaustiveness: int,
             cpu: int = 4) -> DockResult:
    """Run one Vina docking and return the top-mode affinity."""
    cmd = [
        vina_exe,
        "--receptor", RECEPTOR_PDBQT,
        "--ligand", ligand_pdbqt,
        "--center_x", str(BOX["center_x"]),
        "--center_y", str(BOX["center_y"]),
        "--center_z", str(BOX["center_z"]),
        "--size_x", str(BOX["size_x"]),
        "--size_y", str(BOX["size_y"]),
        "--size_z", str(BOX["size_z"]),
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(NUM_MODES),
        "--seed", str(seed),
        "--cpu", str(cpu),
        "--out", out_pdbqt,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Vina failed on {os.path.basename(ligand_pdbqt)}:\n{proc.stderr[-800:]}")
    affinities = []
    with open(out_pdbqt, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if "REMARK VINA RESULT:" in line:
                affinities.append(float(line.split()[3]))
    if not affinities:
        raise RuntimeError(f"No VINA RESULT parsed from {out_pdbqt}")
    return DockResult(affinity=min(affinities), n_modes=len(affinities))


# --------------------------------------------------------------------------
# Pool loading / chemistry
# --------------------------------------------------------------------------
def load_pool() -> list[dict]:
    with open(POOL_JSON) as fh:
        pool = json.load(fh)
    rows = []
    for label, key in ((1, "actives"), (0, "inactives")):
        for item in pool[key]:
            rows.append({**item, "True_Active": label})
    return rows


def chem_descriptors(smiles: str) -> dict:
    """Heavy-atom count, rotatable bonds and Bemis-Murcko scaffold."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    from rdkit.Chem.Scaffolds import MurckoScaffold

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"heavy_atoms": np.nan, "rotb": np.nan, "murcko_scaffold": ""}
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    generic = MurckoScaffold.MakeScaffoldGeneric(scaffold) if scaffold.GetNumAtoms() else scaffold
    return {
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "rotb": int(Descriptors.NumRotatableBonds(mol)),
        "murcko_scaffold": Chem.MolToSmiles(scaffold),
        "murcko_generic": Chem.MolToSmiles(generic),
    }


def ligand_pdbqt_path(chembl_id: str) -> str:
    """Published salivary pH 6.8 ligand PDBQT (prefix `FFAR`, per Protocol A)."""
    return os.path.join(LIGAND_DIR, f"FFAR_{chembl_id}_pH6.8.pdbqt")


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main() -> None:
    os.makedirs(RESULTS_DIR, exist_ok=True)
    os.makedirs(FIGURES_DIR, exist_ok=True)
    pose_dir = os.path.join(RESULTS_DIR, "poses_exh8")
    os.makedirs(pose_dir, exist_ok=True)

    vina_exe = resolve_vina()
    pool = load_pool()
    print(f"[Protocol A] Vina: {vina_exe}")
    print(f"[Protocol A] Receptor: {os.path.relpath(RECEPTOR_PDBQT, BASE_DIR)}")
    print(f"[Protocol A] Pool: {len(pool)} ligands "
          f"({sum(r['True_Active'] for r in pool)} active / "
          f"{sum(1 - r['True_Active'] for r in pool)} inactive)")
    print(f"[Protocol A] Re-docking at exhaustiveness = {PRIMARY_EXHAUSTIVENESS}, "
          f"seeds {SEEDS} (manuscript search effort)\n")

    missing = [r["chembl_id"] for r in pool if not os.path.exists(ligand_pdbqt_path(r["chembl_id"]))]
    if missing:
        sys.exit(
            "Missing published pH 6.8 ligand PDBQT inputs for: "
            + ", ".join(missing)
            + "\nRegenerate them with scripts/06_roc_auc_validation.py (needs OpenBabel) "
              "before running this hardening pipeline."
        )

    records = []
    for i, row in enumerate(pool, 1):
        cid = row["chembl_id"]
        desc = chem_descriptors(row["smiles"])
        lig = ligand_pdbqt_path(cid)
        per_seed = {}
        for seed in SEEDS:
            out_pdbqt = os.path.join(pose_dir, f"FFAR_{cid}_exh8_seed{seed}.pdbqt")
            res = dock_one(vina_exe, lig, out_pdbqt, seed=seed,
                           exhaustiveness=PRIMARY_EXHAUSTIVENESS)
            per_seed[seed] = res.affinity
        dgs = np.array([per_seed[s] for s in SEEDS], dtype=float)
        n_heavy = desc["heavy_atoms"]
        rec = {
            "Target": "FFAR4_8G59_CHEMBL5339_EXH8",
            "ChEMBL_ID": cid,
            "True_Active": row["True_Active"],
            "Experimental_Val": row["val"],
            "MW_Da": row["mw"],
            "Heavy_Atoms": n_heavy,
            "RotB": desc["rotb"],
            "Murcko_Scaffold": desc["murcko_scaffold"],
            "Murcko_Generic": desc["murcko_generic"],
            "Vina_dG_seed42": per_seed[42],
            "Vina_dG_seed43": per_seed[43],
            "Vina_dG_seed44": per_seed[44],
            "Vina_dG_mean": round(float(dgs.mean()), 3),
            "Vina_dG_sd": round(float(dgs.std(ddof=1)), 3),
            "Vina_dG_range": round(float(dgs.max() - dgs.min()), 3),
            "LE_seed42": round(-per_seed[PRIMARY_SEED] / n_heavy, 4),
            "LE_mean": round(-float(dgs.mean()) / n_heavy, 4),
        }
        records.append(rec)
        print(f"  [{i:02d}/{len(pool)}] {cid} "
              f"({'ACTIVE' if row['True_Active'] else 'INACT '}, MW={row['mw']:.1f}, "
              f"HA={n_heavy}): dG(seed42)={per_seed[42]:.3f} | "
              f"mean={dgs.mean():.3f} +/- {dgs.std(ddof=1):.3f} | "
              f"LE={rec['LE_seed42']:.3f}", flush=True)

    df = pd.DataFrame(records)
    per_ligand_csv = os.path.join(RESULTS_DIR, "roc_ffar4_chembl5339_exh8_perligand.csv")
    df.to_csv(per_ligand_csv, index=False)

    seed_matrix = df[["ChEMBL_ID", "True_Active", "Vina_dG_seed42", "Vina_dG_seed43",
                      "Vina_dG_seed44", "Vina_dG_mean", "Vina_dG_sd", "Vina_dG_range"]]
    seed_csv = os.path.join(RESULTS_DIR, "roc_ffar4_chembl5339_exh8_seed_matrix.csv")
    seed_matrix.to_csv(seed_csv, index=False)

    audit = build_audit(df)
    audit_path = os.path.join(RESULTS_DIR, "roc_ffar4_chembl5339_exh8_audit.json")
    with open(audit_path, "w") as fh:
        json.dump(audit, fh, indent=2)

    disclosure = cd36_disclosure()
    disc_path = os.path.join(RESULTS_DIR, "cd36_negative_control_disclosure.json")
    with open(disc_path, "w") as fh:
        json.dump(disclosure, fh, indent=2)

    make_figure(df, audit)

    print("\n[Protocol A HARDENED BENCHMARK SUMMARY]")
    print(json.dumps(audit["primary_seed42"], indent=2))
    print(f"\nWrote:\n  {os.path.relpath(per_ligand_csv, BASE_DIR)}"
          f"\n  {os.path.relpath(seed_csv, BASE_DIR)}"
          f"\n  {os.path.relpath(audit_path, BASE_DIR)}"
          f"\n  {os.path.relpath(disc_path, BASE_DIR)}"
          f"\n  {os.path.relpath(os.path.join(FIGURES_DIR, 'fig_roc_ffar4_exh8_hardened.png'), BASE_DIR)}")


def _auc_block(df: pd.DataFrame, score_col: str, higher_is_better: bool) -> dict:
    y = df["True_Active"].values
    raw = df[score_col].values.astype(float)
    score = raw if higher_is_better else -raw
    from scipy.stats import mannwhitneyu
    act = raw[y == 1]
    inact = raw[y == 0]
    alt = "greater" if higher_is_better else "less"
    _, p = mannwhitneyu(act, inact, alternative=alt)
    block = bootstrap_auc_ci(y, score)
    block.update({
        "score_column": score_col,
        "mannwhitney_p_one_sided": float(f"{p:.5g}"),
        "EF20pct": round(enrichment_factor(y, score), 3),
        "mean_active": round(float(act.mean()), 3),
        "mean_inactive": round(float(inact.mean()), 3),
    })
    return block


def _scaffold_collapsed(df: pd.DataFrame, score_col: str, higher_is_better: bool,
                        scaffold_col: str) -> dict:
    """Collapse chemically redundant series to one row per scaffold x class.

    Each (scaffold, class) group contributes its median score, so an
    over-represented congeneric series cannot inflate the AUC.
    """
    grp = (df.groupby([scaffold_col, "True_Active"], dropna=False)[score_col]
             .median().reset_index())
    y = grp["True_Active"].values
    raw = grp[score_col].values.astype(float)
    score = raw if higher_is_better else -raw
    out = {
        "n_groups": int(len(grp)),
        "n_active_groups": int((y == 1).sum()),
        "n_inactive_groups": int((y == 0).sum()),
        "scaffold_column": scaffold_col,
    }
    if (y == 1).any() and (y == 0).any():
        out.update(bootstrap_auc_ci(y, score))
    return out


def build_audit(df: pd.DataFrame) -> dict:
    from scipy.stats import mannwhitneyu, spearmanr, ttest_ind

    y = df["True_Active"].values
    act, inact = df[y == 1], df[y == 0]

    def balance(col: str) -> dict:
        _, p_t = ttest_ind(act[col], inact[col])
        _, p_u = mannwhitneyu(act[col], inact[col], alternative="two-sided")
        return {
            "active_mean": round(float(act[col].mean()), 3),
            "inactive_mean": round(float(inact[col].mean()), 3),
            "ttest_p": round(float(p_t), 4),
            "mannwhitney_p_two_sided": round(float(p_u), 4),
        }

    rho_ha, p_ha = spearmanr(-df["Vina_dG_seed42"], df["Heavy_Atoms"])
    rho_rb, p_rb = spearmanr(-df["Vina_dG_seed42"], df["RotB"])

    audit = {
        "benchmark": "FFAR4 8G59 (altLoc-clean, Chain R) vs ChEMBL5339 experimental actives/inactives",
        "protocol": "Protocol A -- lingual FFAR4 / CD36, salivary pH 6.8",
        "receptor_pdbqt": os.path.relpath(RECEPTOR_PDBQT, BASE_DIR),
        "grid_box": BOX,
        "active_threshold": ACTIVE_LABEL,
        "inactive_threshold": INACTIVE_LABEL,
        "n_actives": int((y == 1).sum()),
        "n_inactives": int((y == 0).sum()),
        "docking": {
            "engine": "AutoDock Vina v1.2.7",
            "exhaustiveness": PRIMARY_EXHAUSTIVENESS,
            "rationale": (
                "Matches the exhaustiveness = 8 search effort used for every primary "
                "Protocol A prospective docking result, replacing the archived "
                "exhaustiveness = 6 benchmark."
            ),
            "seeds": list(SEEDS),
            "num_modes": NUM_MODES,
            "ligand_inputs": "published salivary pH 6.8 PDBQT (results/benchmark_poses/FFAR_*_pH6.8.pdbqt)",
        },
        "primary_seed42": {
            "vina_dG": _auc_block(df, "Vina_dG_seed42", higher_is_better=False),
            "ligand_efficiency": _auc_block(df, "LE_seed42", higher_is_better=True),
        },
        "seed_consensus_mean_of_3": {
            "vina_dG": _auc_block(df, "Vina_dG_mean", higher_is_better=False),
            "ligand_efficiency": _auc_block(df, "LE_mean", higher_is_better=True),
        },
        "per_seed_auc_vina_dG": {
            f"seed{s}": round(roc_auc(y, -df[f"Vina_dG_seed{s}"].values.astype(float)), 4)
            for s in SEEDS
        },
        "per_seed_auc_LE": {
            f"seed{s}": round(
                roc_auc(y, (-df[f"Vina_dG_seed{s}"].values.astype(float)
                            / df["Heavy_Atoms"].values.astype(float))), 4)
            for s in SEEDS
        },
        "seed_stability": {
            "max_per_ligand_dG_range_kcal_mol": round(float(df["Vina_dG_range"].max()), 3),
            "median_per_ligand_dG_sd_kcal_mol": round(float(df["Vina_dG_sd"].median()), 3),
            "n_ligands_with_range_gt_0.5": int((df["Vina_dG_range"] > 0.5).sum()),
        },
        "size_confounder_controls": {
            "MW_Da": balance("MW_Da"),
            "Heavy_Atoms": balance("Heavy_Atoms"),
            "RotB": balance("RotB"),
            "spearman_negdG_vs_heavy_atoms": {
                "rho": round(float(rho_ha), 4), "p": round(float(p_ha), 4)},
            "spearman_negdG_vs_rotb": {
                "rho": round(float(rho_rb), 4), "p": round(float(p_rb), 4)},
        },
        "scaffold_redundancy_controls": {
            "murcko_collapsed_vina_dG": _scaffold_collapsed(
                df, "Vina_dG_seed42", False, "Murcko_Scaffold"),
            "murcko_collapsed_LE": _scaffold_collapsed(
                df, "LE_seed42", True, "Murcko_Scaffold"),
            "generic_murcko_collapsed_vina_dG": _scaffold_collapsed(
                df, "Vina_dG_seed42", False, "Murcko_Generic"),
            "n_unique_murcko_scaffolds": int(df["Murcko_Scaffold"].nunique()),
            "n_unique_generic_scaffolds": int(df["Murcko_Generic"].nunique()),
        },
        "exhaustiveness_6_vs_8_agreement": exh6_vs_exh8(df),
    }
    return audit


def exh6_vs_exh8(df: pd.DataFrame) -> dict:
    """Compare the new exhaustiveness-8 run against the archived exh-6 CSV."""
    if not os.path.exists(ARCHIVED_EXH6_CSV):
        return {"status": "archived exhaustiveness-6 CSV not found"}
    from scipy.stats import pearsonr, spearmanr

    old = pd.read_csv(ARCHIVED_EXH6_CSV)
    merged = df.merge(
        old[["ChEMBL_ID", "Vina_Affinity_kcal_mol", "Ligand_Efficiency"]],
        on="ChEMBL_ID", how="inner",
    )
    if merged.empty:
        return {"status": "no overlapping ChEMBL IDs"}
    delta = merged["Vina_dG_seed42"] - merged["Vina_Affinity_kcal_mol"]
    r, p_r = pearsonr(merged["Vina_dG_seed42"], merged["Vina_Affinity_kcal_mol"])
    rho, p_rho = spearmanr(merged["Vina_dG_seed42"], merged["Vina_Affinity_kcal_mol"])
    y = merged["True_Active"].values
    return {
        "n_matched": int(len(merged)),
        "archived_exh6_auc_vina_dG": round(
            roc_auc(y, -merged["Vina_Affinity_kcal_mol"].values.astype(float)), 4),
        "archived_exh6_auc_LE": round(
            roc_auc(y, merged["Ligand_Efficiency"].values.astype(float)), 4),
        "new_exh8_auc_vina_dG": round(
            roc_auc(y, -merged["Vina_dG_seed42"].values.astype(float)), 4),
        "new_exh8_auc_LE": round(
            roc_auc(y, merged["LE_seed42"].values.astype(float)), 4),
        "mean_delta_dG_exh8_minus_exh6": round(float(delta.mean()), 3),
        "max_abs_delta_dG": round(float(delta.abs().max()), 3),
        "n_ligands_improved_by_exh8": int((delta < -0.001).sum()),
        "n_ligands_unchanged_within_0.01": int((delta.abs() <= 0.01).sum()),
        "pearson_r": round(float(r), 4), "pearson_p": float(f"{p_r:.3g}"),
        "spearman_rho": round(float(rho), 4), "spearman_p": float(f"{p_rho:.3g}"),
    }


def cd36_disclosure() -> dict:
    """Carry the empirical CD36 negative control into Protocol A explicitly."""
    base = {
        "why_this_is_here": (
            "Protocol A claims reversible, palmitate-mimetic CD36 (5LGD) lipid-tunnel "
            "engagement for its Tier-1A leads. The only empirical retrospective "
            "benchmark available for human CD36 in this repository (PubChem AID 590162, "
            "N-(2-arylethyl)isoquinoline CD36 antagonists) does not separate actives "
            "from inactives better than chance. Protocol A must therefore present its "
            "CD36 numbers as unvalidated relative affinity ordering, not as validated "
            "discrimination. This file is the machine-readable form of that disclosure."
        ),
        "required_manuscript_statement": (
            "Docking-score discrimination was validated prospectively for FFAR4 (8G59) "
            "only. An empirical human CD36 (5LGD) retrospective benchmark (PubChem AID "
            "590162, n = 26) gave ROC-AUC values indistinguishable from random "
            "(95% CI spanning 0.5), so all CD36 affinities reported here are treated as "
            "unvalidated, hypothesis-generating relative rankings within a single "
            "palmitate-mimetic reference window, and no CD36 enrichment or "
            "discrimination claim is made."
        ),
        "source": os.path.relpath(CD36_AUDIT_JSON, BASE_DIR),
    }
    if not os.path.exists(CD36_AUDIT_JSON):
        base["status"] = "source audit JSON not found; statement still applies"
        return base
    with open(CD36_AUDIT_JSON) as fh:
        src = json.load(fh)
    strict = src.get("Split_Strict_ge40_vs_le15", {})
    broad = src.get("Split_Broad_ge30_vs_lt25", {})
    base["empirical_cd36_benchmark"] = {
        "assay": src.get("Assay_Description"),
        "n_total": src.get("N_Total"),
        "strict_split": {
            "n_actives": strict.get("N_Actives"),
            "n_inactives": strict.get("N_Inactives"),
            "vina_dG_auc": strict.get("Vina_dG", {}).get("ROC_AUC"),
            "vina_dG_95CI": strict.get("Vina_dG", {}).get("Bootstrap_95CI"),
            "vina_dG_p": strict.get("Vina_dG", {}).get("MannWhitney_p_one_sided"),
            "LE_auc": strict.get("LE", {}).get("ROC_AUC"),
            "LE_95CI": strict.get("LE", {}).get("Bootstrap_95CI"),
            "LE_p": strict.get("LE", {}).get("MannWhitney_p_one_sided"),
        },
        "broad_split": {
            "vina_dG_auc": broad.get("Vina_dG", {}).get("ROC_AUC"),
            "vina_dG_95CI": broad.get("Vina_dG", {}).get("Bootstrap_95CI"),
            "vina_dG_p": broad.get("Vina_dG", {}).get("MannWhitney_p_one_sided"),
        },
        "spearman_all": src.get("Spearman_All_26"),
        "citation": src.get("CrossRef_Citation"),
    }
    ci = strict.get("Vina_dG", {}).get("Bootstrap_95CI") or [0, 1]
    base["verdict"] = (
        "NULL / uninformative: 95% CI "
        f"[{ci[0]}, {ci[1]}] includes 0.5 and one-sided p = "
        f"{strict.get('Vina_dG', {}).get('MannWhitney_p_one_sided')}."
    )
    return base


def make_figure(df: pd.DataFrame, audit: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    y = df["True_Active"].values
    dg = df["Vina_dG_seed42"].values.astype(float)
    le = df["LE_seed42"].values.astype(float)

    b_dg = audit["primary_seed42"]["vina_dG"]
    b_le = audit["primary_seed42"]["ligand_efficiency"]

    fpr_a, tpr_a = roc_curve_points(y, -dg)
    fpr_l, tpr_l = roc_curve_points(y, le)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=300)

    ax1.plot(fpr_a, tpr_a, color="#0B3C5D", lw=2.3,
             label=(f"Vina $\\Delta$G (AUC = {b_dg['point']:.3f}, "
                    f"95% CI {b_dg['bootstrap_95CI'][0]:.2f}-{b_dg['bootstrap_95CI'][1]:.2f})"))
    ax1.plot(fpr_l, tpr_l, color="#16A34A", lw=2.3, linestyle="-.",
             label=(f"Ligand Efficiency (AUC = {b_le['point']:.3f}, "
                    f"95% CI {b_le['bootstrap_95CI'][0]:.2f}-{b_le['bootstrap_95CI'][1]:.2f})"))
    ax1.plot([0, 1], [0, 1], "k--", lw=1.2, alpha=0.6, label="Random baseline (AUC = 0.500)")
    ax1.set_xlabel("False positive rate (1 - specificity)", fontweight="bold")
    ax1.set_ylabel("True positive rate (sensitivity)", fontweight="bold")
    ax1.set_title(f"A. Hardened ROC, exhaustiveness = {PRIMARY_EXHAUSTIVENESS}\n"
                  f"(FFAR4 8G59 / ChEMBL5339; N = {len(df)}; "
                  f"{BOOTSTRAP_RESAMPLES:,}-resample bootstrap)",
                  fontweight="bold", fontsize=10.5)
    ax1.legend(loc="lower right", fontsize=8.0, framealpha=0.94)
    ax1.grid(True, linestyle=":", alpha=0.5)

    labels = [f"ChEMBL actives\n({ACTIVE_LABEL})", f"ChEMBL inactives\n({INACTIVE_LABEL})"]
    bp = ax2.boxplot([dg[y == 1], dg[y == 0]], tick_labels=labels, patch_artist=True, widths=0.5)
    bp["boxes"][0].set_facecolor("#BBF7D0")
    bp["boxes"][1].set_facecolor("#FECACA")
    rng = np.random.default_rng(42)
    for i, grp in enumerate([dg[y == 1], dg[y == 0]], 1):
        ax2.scatter(rng.normal(i, 0.05, size=len(grp)), grp, color="#1E293B", s=26, alpha=0.82, zorder=3)
    ax2.set_ylabel("AutoDock Vina $\\Delta$G (kcal/mol)", fontweight="bold")
    ax2.set_title(f"B. Raw binding energy separation\n"
                  f"(EF20% = {b_dg['EF20pct']:.2f}x, Mann-Whitney p = {b_dg['mannwhitney_p_one_sided']:.3g})",
                  fontweight="bold", fontsize=10.5)
    ax2.grid(axis="y", linestyle=":", alpha=0.5)

    rngs = df["Vina_dG_range"].values.astype(float)
    colors = ["#16A34A" if lab else "#DC2626" for lab in y]
    ax3.bar(np.arange(len(df)), rngs, color=colors, alpha=0.85)
    ax3.axhline(0.5, color="#0B3C5D", lw=1.3, linestyle="--",
                label="0.5 kcal/mol tolerance")
    ax3.set_xlabel("Ligand (actives green, inactives red)", fontweight="bold")
    ax3.set_ylabel("Top-pose $\\Delta$G range across seeds 42/43/44 (kcal/mol)", fontweight="bold")
    ax3.set_title(f"C. Seed stability at exhaustiveness = {PRIMARY_EXHAUSTIVENESS}\n"
                  f"(median per-ligand SD = "
                  f"{audit['seed_stability']['median_per_ligand_dG_sd_kcal_mol']:.3f} kcal/mol)",
                  fontweight="bold", fontsize=10.5)
    ax3.legend(fontsize=8.5)
    ax3.grid(axis="y", linestyle=":", alpha=0.5)

    plt.tight_layout(w_pad=2.4)
    out = os.path.join(FIGURES_DIR, "fig_roc_ffar4_exh8_hardened.png")
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    main()
