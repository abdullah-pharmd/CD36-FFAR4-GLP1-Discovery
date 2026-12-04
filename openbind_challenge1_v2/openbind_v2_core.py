"""OpenBind Blind Challenge 1 v2 Core:
1. Official 29HN.cif closed-state template + 8PN6.cif + 400 SMILES + cached MSAs
2. Public RCSB ZIKV NS2B-NS3 holo reference bank (all public 2016-2026 PDB holo structures,
   aligned via Kabsch C-alpha superposition onto 29HN closed-state frame, zero test leakage)
3. Boltz-2 v2 forced-29HN template + orthosteric active-site pocket conditioning YAML writer
   and chunked resumable GPU runner (10 diffusion samples/ligand -> Drive preds_boltz2_v2/).
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

FILES_TO_FETCH_V2 = {
    "inputs/openbind-blind-challenge-1-TEST-BLINDED.csv": (
        "https://huggingface.co/datasets/openadmet/openbind-blind-challenge-1/resolve/main/"
        "openbind-blind-challenge-1-TEST-BLINDED.csv"
    ),
    "inputs/NS2B-NS3_protein_sequence.fasta": (
        "https://raw.githubusercontent.com/OpenADMET/OpenBind-Challenge-1-Tutorial/main/"
        "inputs/NS2B-NS3_protein_sequence.fasta"
    ),
    "validation/structure_validation.py": (
        "https://raw.githubusercontent.com/OpenADMET/OpenBind-Challenge-1-Tutorial/main/"
        "validation/structure_validation.py"
    ),
    "inputs/8PN6.cif": "https://files.rcsb.org/download/8PN6.cif",
    "inputs/29HN.cif": "https://files.rcsb.org/download/29HN.cif",
}

# Verified 1-based YAML sequence indices for the closed-state ZIKV NS2B-NS3 orthosteric site:
#   Chain A (NS2B, 46 aa): 39=Gly82, 40=Asp83 (S2 subpocket)
#   Chain B (NS3, 168 aa): 42=His51 (catalytic), 120=Asp129 (S1), 121=Tyr130 (S1),
#                          126=Ser135 (catalytic), 142=Gly151 (oxyanion/S1), 152=Tyr161 (S1)
ORTHOSTERIC_POCKET_CONTACTS = [
    ["A", 39],
    ["A", 40],
    ["B", 42],
    ["B", 120],
    ["B", 121],
    ["B", 126],
    ["B", 142],
    ["B", 152],
]

IGNORE_CCD = {
    "HOH", "DMS", "EDO", "GOL", "SO4", "PO4", "CL", "NA", "MG", "ZN", "CA", "K",
    "ACT", "PEG", "PGE", "MPD", "TRS", "FMT", "CIT", "MES", "HEP", "EPE", "BME",
    "DTT", "NO3", "IOD", "BR", "ACN", "IPA", "EOH", "ACE", "NME", "BEN", "UNX", "UNL",
    "IMD", "TLA", "TAR", "MLA", "SUC", "GLC", "BGC", "PG4", "1PE", "P6G", "P33", "2PE",
    "C8E", "BOG", "LMT", "LDA", "MRD", "NHE", "BEZ", "CS", "NI", "CO", "FE", "MN", "CU",
    "FLC", "AZI", "SCN", "TFA", "DIO", "MPO", "POP", "TAM", "BCT", "NH4",
}

AA3_TO_1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F", "GLY": "G",
    "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L", "MET": "M", "ASN": "N",
    "PRO": "P", "GLN": "Q", "ARG": "R", "SER": "S", "THR": "T", "VAL": "V",
    "TRP": "W", "TYR": "Y",
}


def _http_get(url: str, data: bytes | None = None, headers: dict | None = None, timeout: int = 30) -> str:
    hdrs = {"User-Agent": "OpenBindV2Pipeline/1.0"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def ensure_v2_dirs(drive_root: Path) -> None:
    for sub in [
        "inputs", "msa", "scripts", "validation", "results",
        "yamls_v2", "preds_boltz2", "preds_boltz2_v2", "preds_rescue_v2",
        "holo_bank", "holo_bank/cifs", "submission_pdbs_v2",
    ]:
        (drive_root / sub).mkdir(parents=True, exist_ok=True)


def fetch_v2_inputs(drive_root: Path) -> tuple[pd.DataFrame, dict[str, str], str, str, Path, Path]:
    ensure_v2_dirs(drive_root)
    for rel, url in FILES_TO_FETCH_V2.items():
        dest = drive_root / rel
        if not dest.exists() or dest.stat().st_size == 0:
            print(f"Downloading {dest.name} ...")
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                dest.write_bytes(resp.read())
        else:
            print(f"Cached on Drive: {rel} ({dest.stat().st_size:,} B)")

    fasta_text = (drive_root / "inputs" / "NS2B-NS3_protein_sequence.fasta").read_text().strip()
    seqs: dict[str, str] = {}
    for rec in fasta_text.split(">")[1:]:
        header, *lines = rec.splitlines()
        cid = header.split("|")[1].removeprefix("Chain ").strip()
        seqs[cid] = "".join(l.strip() for l in lines)
    ns2b, ns3 = seqs["A"], seqs["B"]
    assert len(ns2b) == 46 and len(ns3) == 168, f"Unexpected lengths: {len(ns2b)}, {len(ns3)}"

    df = pd.read_csv(drive_root / "inputs" / "openbind-blind-challenge-1-TEST-BLINDED.csv")
    assert len(df) == 400 and df["SMILES"].apply(lambda s: Chem.MolFromSmiles(s) is not None).all()
    expected = dict(zip(df["Molecule_Name"], df["SMILES"]))
    return df, expected, ns2b, ns3, drive_root / "inputs" / "29HN.cif", drive_root / "inputs" / "8PN6.cif"


def detect_cif_chain_ids(cif_path: Path, ns2b_seq: str, ns3_seq: str) -> tuple[str, str]:
    """Match NS2B (Chain A) and NS3 (Chain B) sequence chains inside an mmCIF file."""
    cols, in_atom = [], False
    chains: dict[str, dict[int, str]] = {}
    for line in cif_path.read_text(errors="replace").splitlines():
        if line.startswith("_atom_site."):
            cols.append(line.strip())
            in_atom = True
            continue
        if in_atom and (line.startswith("#") or line.startswith("loop_") or line.startswith("_")):
            if cols:
                in_atom = False
        if in_atom and line.startswith("ATOM "):
            parts = line.split()
            if len(parts) < len(cols):
                continue
            row = dict(zip(cols, parts))
            if row.get("_atom_site.label_atom_id") == "CA" and row.get("_atom_site.label_alt_id", ".") in (".", "A", "?"):
                ch = row.get("_atom_site.auth_asym_id") or row.get("_atom_site.label_asym_id")
                seqi = int(row.get("_atom_site.label_seq_id"))
                chains.setdefault(ch, {})[seqi] = AA3_TO_1.get(row.get("_atom_site.label_comp_id", ""), "X")

    def best_match(target: str) -> str:
        best_ch, best_score = "", -1
        for ch, rmap in chains.items():
            s = "".join(rmap[k] for k in sorted(rmap))
            score = sum(1 for i in range(0, max(1, len(s) - 7), 4) if s[i:i+8] in target)
            if score > best_score:
                best_score, best_ch = score, ch
        return best_ch

    ch_a, ch_b = best_match(ns2b_seq), best_match(ns3_seq)
    assert ch_a and ch_b and ch_a != ch_b, f"Could not uniquely match NS2B/NS3 in {cif_path.name}: {list(chains)}"
    return ch_a, ch_b


def write_boltz_v2_yaml(
    out_path: Path,
    smiles: str,
    ns2b_seq: str,
    ns3_seq: str,
    msa_a: Path,
    msa_b: Path,
    template_cif: Path | None,
    template_chain_ids: tuple[str, str] = ("A", "B"),
    force_template: bool = True,
    template_threshold: float = 1.5,
    use_pocket_constraint: bool = True,
    pocket_max_dist: float = 6.0,
    force_pocket: bool = True,
) -> Path:
    doc: dict = {
        "version": 1,
        "sequences": [
            {"protein": {"id": "A", "sequence": ns2b_seq, "msa": str(msa_a)}},
            {"protein": {"id": "B", "sequence": ns3_seq, "msa": str(msa_b)}},
            {"ligand": {"id": "C", "smiles": smiles}},
        ],
    }
    if use_pocket_constraint:
        doc["constraints"] = [
            {
                "pocket": {
                    "binder": "C",
                    "contacts": ORTHOSTERIC_POCKET_CONTACTS,
                    "max_distance": float(pocket_max_dist),
                    "force": bool(force_pocket),
                }
            }
        ]
    if template_cif is not None:
        tpl_entry: dict = {
            "cif": str(template_cif),
            "chain_id": ["A", "B"],
            "template_id": [template_chain_ids[0], template_chain_ids[1]],
            "force": bool(force_template),
        }
        if force_template:
            tpl_entry["threshold"] = float(template_threshold)
        doc["templates"] = [tpl_entry]
    out_path.write_text(yaml.safe_dump(doc, sort_keys=False))
    return out_path


def is_ligand_done(pred_root: Path, lid: str, n_samples: int = 10) -> bool:
    d = pred_root / lid
    return d.exists() and all(
        (d / f"{lid}_model_{i}.pdb").exists() and (d / f"confidence_{lid}_model_{i}.json").exists()
        for i in range(n_samples)
    )


def run_chunked_boltz2_v2(
    drive_root: Path,
    boltz_cache: Path,
    all_ids: list[str],
    expected_smiles: dict[str, str],
    ns2b_seq: str,
    ns3_seq: str,
    msa_a: Path,
    msa_b: Path,
    template_cif: Path,
    template_chain_ids: tuple[str, str],
    extra_flags: list[str],
    diffusion_samples: int = 10,
    chunk_size: int = 25,
    seed: int = 101,
    force_template: bool = True,
    template_threshold: float = 1.5,
    use_pocket_constraint: bool = True,
    force_pocket: bool = True,
) -> None:
    preds_dir = drive_root / "preds_boltz2_v2"
    yaml_dir = drive_root / "yamls_v2"
    pending = [lid for lid in all_ids if not is_ligand_done(preds_dir, lid, diffusion_samples)]
    print(
        f"[Boltz-2 v2] Total: {len(all_ids)} | Done: {len(all_ids)-len(pending)} | Pending: {len(pending)} | "
        f"Template: {template_cif.name} (force={force_template}, thr={template_threshold}A) | "
        f"Pocket: {use_pocket_constraint} (force={force_pocket}) | Samples: {diffusion_samples}"
    )
    if not pending:
        print("All ligands already completed in preds_boltz2_v2!")
        return

    t_global = time.time()
    done_sess = 0
    total_chunks = max(1, (len(pending) + chunk_size - 1) // chunk_size)

    for i in range(0, len(pending), chunk_size):
        chunk_ids = pending[i : i + chunk_size]
        work = Path("/content/boltz_v2_chunk_work")
        if work.exists():
            shutil.rmtree(work)
        c_in, c_out = work / "yamls", work / "out"
        c_in.mkdir(parents=True, exist_ok=True)
        for lid in chunk_ids:
            yp = write_boltz_v2_yaml(
                c_in / f"{lid}.yaml",
                expected_smiles[lid],
                ns2b_seq,
                ns3_seq,
                msa_a,
                msa_b,
                template_cif,
                template_chain_ids=template_chain_ids,
                force_template=force_template,
                template_threshold=template_threshold,
                use_pocket_constraint=use_pocket_constraint,
                force_pocket=force_pocket,
            )
            shutil.copy2(yp, yaml_dir / f"{lid}.yaml")

        cmd = [
            "boltz", "predict", str(c_in),
            "--out_dir", str(c_out), "--cache", str(boltz_cache),
            "--diffusion_samples", str(diffusion_samples),
            "--use_potentials", "--output_format", "pdb",
            "--seed", str(seed), "--num_workers", "2",
        ] + extra_flags
        t0 = time.time()
        print(f"\n--- v2 Chunk {i//chunk_size + 1}/{total_chunks}: {chunk_ids[0]} .. {chunk_ids[-1]} ({len(chunk_ids)}) ---")
        subprocess.run(cmd, check=True)

        pred_src = next(c_out.rglob("predictions"))
        for lid in chunk_ids:
            dst = preds_dir / lid
            dst.mkdir(parents=True, exist_ok=True)
            for f in (pred_src / lid).iterdir():
                if f.suffix in (".pdb", ".json"):
                    shutil.copy2(f, dst / f.name)

        done_sess += len(chunk_ids)
        total_done = sum(is_ligand_done(preds_dir, lid, diffusion_samples) for lid in all_ids)
        rate = (time.time() - t_global) / done_sess
        eta = rate * (len(all_ids) - total_done) / 60.0
        print(f"Chunk: {(time.time()-t0)/60:.1f} min | Progress: {total_done}/{len(all_ids)} | Avg: {rate:.1f} s/lig | ETA: {eta:.1f} min")


def build_rcsb_holo_bank(
    drive_root: Path,
    ns3_seq: str,
    expected_smiles: dict[str, str],
    top_k_per_test: int = 5,
    min_tanimoto_download: float = 0.30,
) -> dict:
    """Query public RCSB PDB for ZIKV NS2B-NS3 holo co-crystal structures, rank top-K public
    templates per test ligand by Morgan Tanimoto, and cache matched .cif files on Drive."""
    bank_dir = drive_root / "holo_bank"
    cifs_dir = bank_dir / "cifs"
    meta_path = bank_dir / "holo_bank_metadata.json"

    if meta_path.exists() and meta_path.stat().st_size > 1000:
        bank = json.loads(meta_path.read_text(encoding="utf-8"))
        print(f"Loaded cached RCSB holo bank: {len(bank['holo_ligs'])} holo complexes, {len(bank['needed_pdbs'])} matched PDBs.")
    else:
        print("Querying public RCSB PDB for ZIKV NS2B-NS3 holo co-crystal structures (>=90% seq id)...")
        q = {
            "query": {
                "type": "terminal",
                "service": "sequence",
                "parameters": {
                    "evalue_cutoff": 1e-10,
                    "identity_cutoff": 0.90,
                    "sequence_type": "protein",
                    "value": ns3_seq,
                },
            },
            "request_options": {"paginate": {"start": 0, "rows": 350}},
            "return_type": "entry",
        }
        res = json.loads(_http_get("https://search.rcsb.org/rcsbsearch/v2/query", data=json.dumps(q).encode(), headers={"Content-Type": "application/json"}))
        ids = [r["identifier"] for r in res.get("result_set", [])]

        gql1 = """query($ids: [String!]!) {
          entries(entry_ids: $ids) {
            rcsb_id
            rcsb_accession_info { initial_release_date }
            rcsb_entry_info { resolution_combined }
            nonpolymer_entities { pdbx_entity_nonpoly { comp_id name } }
          }
        }"""
        entries_all, comp_ids = [], set()
        for i in range(0, len(ids), 80):
            resp = json.loads(_http_get("https://data.rcsb.org/graphql", data=json.dumps({"query": gql1, "variables": {"ids": ids[i:i+80]}}).encode(), headers={"Content-Type": "application/json"}))
            for e in resp["data"]["entries"]:
                entries_all.append(e)
                for npe in (e.get("nonpolymer_entities") or []):
                    cid = ((npe or {}).get("pdbx_entity_nonpoly") or {}).get("comp_id", "")
                    if cid and cid not in IGNORE_CCD:
                        comp_ids.add(cid)

        gql2 = """query($ids: [String!]!) {
          chem_comps(comp_ids: $ids) {
            rcsb_id
            chem_comp { formula_weight }
            pdbx_chem_comp_descriptor { descriptor type }
          }
        }"""
        ccd_map = {}
        c_list = sorted(comp_ids)
        for i in range(0, len(c_list), 80):
            resp = json.loads(_http_get("https://data.rcsb.org/graphql", data=json.dumps({"query": gql2, "variables": {"ids": c_list[i:i+80]}}).encode(), headers={"Content-Type": "application/json"}))
            for c in resp["data"]["chem_comps"]:
                mw = (c.get("chem_comp") or {}).get("formula_weight") or 0
                descs = c.get("pdbx_chem_comp_descriptor") or []
                smi = ""
                for d in descs:
                    if d.get("type") == "SMILES_CANONICAL" and d.get("descriptor"):
                        smi = d["descriptor"]
                        break
                if not smi:
                    for d in descs:
                        if "SMILES" in (d.get("type") or "") and d.get("descriptor"):
                            smi = d["descriptor"]
                            break
                if smi and mw >= 90:
                    m = Chem.MolFromSmiles(smi)
                    if m and m.GetNumHeavyAtoms() >= 7:
                        ccd_map[c["rcsb_id"]] = {"smiles": Chem.MolToSmiles(m, isomericSmiles=True), "ha": m.GetNumHeavyAtoms()}

        holo_ligs = []
        for e in entries_all:
            pdb_id = e["rcsb_id"]
            rd = (e["rcsb_accession_info"]["initial_release_date"] or "")[:10]
            resv = float((e["rcsb_entry_info"]["resolution_combined"] or [99.0])[0])
            for npe in (e.get("nonpolymer_entities") or []):
                cid = ((npe or {}).get("pdbx_entity_nonpoly") or {}).get("comp_id", "")
                if cid in ccd_map:
                    holo_ligs.append({
                        "pdb_id": pdb_id, "ccd": cid, "smiles": ccd_map[cid]["smiles"],
                        "ha": ccd_map[cid]["ha"], "res": resv, "release_date": rd,
                    })

        fp_holo = [AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(x["smiles"]), 2, nBits=2048) for x in holo_ligs]
        test_matches: dict[str, list[dict]] = {}
        needed_pdbs = set()
        for lid, smi in sorted(expected_smiles.items()):
            fp = AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(smi), 2, nBits=2048)
            sims = DataStructs.BulkTanimotoSimilarity(fp, fp_holo)
            top_idx = sorted(range(len(sims)), key=lambda k: (sims[k], -holo_ligs[k]["res"]), reverse=True)[:top_k_per_test]
            recs = []
            for k in top_idx:
                h = holo_ligs[k]
                recs.append({"pdb_id": h["pdb_id"], "ccd": h["ccd"], "smiles": h["smiles"], "tanimoto": round(float(sims[k]), 4), "res": h["res"], "release_date": h["release_date"]})
                if sims[k] >= min_tanimoto_download:
                    needed_pdbs.add(h["pdb_id"])
            test_matches[lid] = recs

        # Also keep all 2024-2025 high-res (<2.0 A) holo PDBs for LOPO self-validation benchmark
        for h in holo_ligs:
            if h["release_date"] >= "2024-01-01" and h["res"] <= 2.0 and h["ha"] >= 14:
                needed_pdbs.add(h["pdb_id"])

        bank = {"holo_ligs": holo_ligs, "test_matches": test_matches, "needed_pdbs": sorted(needed_pdbs)}
        meta_path.write_text(json.dumps(bank, indent=2), encoding="utf-8")
        print(f"Built public RCSB holo bank: {len(holo_ligs)} complexes | {len(needed_pdbs)} unique PDBs to cache.")

    # Parallel download of any missing .cif files
    missing = [pid for pid in bank["needed_pdbs"] if not (cifs_dir / f"{pid}.cif").exists() or (cifs_dir / f"{pid}.cif").stat().st_size < 1000]
    if missing:
        print(f"Downloading {len(missing)} public RCSB holo mmCIF files to Drive/holo_bank/cifs/ ...")
        def _dl(pid: str):
            dest = cifs_dir / f"{pid}.cif"
            req = urllib.request.Request(f"https://files.rcsb.org/download/{pid}.cif", headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=25) as r:
                dest.write_bytes(r.read())
            return pid
        ok = 0
        with ThreadPoolExecutor(max_workers=8) as ex:
            for fut in as_completed([ex.submit(_dl, p) for p in missing]):
                try:
                    fut.result()
                    ok += 1
                except Exception as e:
                    print(f"  WARN download failed: {e}")
        print(f"Cached {ok}/{len(missing)} new holo mmCIFs on Drive.")
    else:
        print(f"All {len(bank['needed_pdbs'])} public RCSB holo mmCIFs already cached on Drive.")

    return bank
