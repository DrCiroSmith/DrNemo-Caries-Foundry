#!/usr/bin/env python3
"""
Real Biophysical Campaign Runner — 100% Empirical 28Å Physics across AutoDock Vina v1.2.7,
Vinardo, OpenMM Amber14/GBn2 energy minimisation (no dynamics), and Karl Popper Falsification Controls.
Author: Dr. Roi Castrellon, DDS (DrNemo Caries Foundry)

Rules:
- ZERO synthetic / mock formulas, ZERO random surrogate mocks.
- Uncompressed 28.0 x 28.0 x 28.0 A grid on 3AIC and 1SMD.
- Explicit box passed to both Vina and Vinardo (--score_only).
- Every single pose saved to data/poses/*.pdbqt and hashed (SHA-256).
- SQLite Contender Vault and CSV Ledger synchronized.
"""

import os
import sys
import math
import json
import time
import shutil
import hashlib
import random
import tempfile
from pathlib import Path
from typing import Dict, Any, List, Tuple
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
from scipy.optimize import linear_sum_assignment

REPO_ROOT = Path(__file__).parent.parent.resolve()
sys.path.insert(0, str(REPO_ROOT))

from biophysics_engine import (
    build_macrocycle_3d,
    compute_symmetry_corrected_rmsd,
    run_docking_vina_and_vinardo,
    relax_with_openmm,
    TARGET_COORDS,
    RECEPTOR_3AIC_PDBQT,
    RECEPTOR_1SMD_PDBQT
)
from solubility_shield import (
    calc_net_charge_at_ph,
    calc_stephan_switch,
    count_protease_cleavage_sites,
    MAX_DONNAN_CHARGE_PH6
)
from vault import ContenderVault, classify_contender

POSES_DIR = REPO_ROOT / "data" / "poses"
POSES_DIR.mkdir(parents=True, exist_ok=True)


def parse_heavy_atoms_pdbqt(pdbqt_path: str):
    atoms = []
    with open(pdbqt_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atom_type = line[76:79].strip().upper() if len(line) >= 77 else line[12:14].strip().upper()
                name = line[12:16].strip().upper()
                if name.startswith("H") or atom_type in ("H", "HD", "HS"):
                    continue
                # Meeko glue pseudo-atoms close an opened macrocycle and are not
                # atoms; keeping them inflates any distance computed from a
                # macrocyclic ligand.
                if atom_type in ("G", "G0", "G1", "G2", "G3"):
                    continue
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                element = atom_type if atom_type else name[0]
                atoms.append((element, np.array([x, y, z])))
            elif line.startswith("ENDMDL"):
                break
    return atoms


def compute_hungarian_rmsd(ref_path: str, pose_path: str) -> Tuple[float, float]:
    ref_atoms = parse_heavy_atoms_pdbqt(ref_path)
    pose_atoms = parse_heavy_atoms_pdbqt(pose_path)
    if not ref_atoms or not pose_atoms:
        return 0.0, 0.0
    ref_coords = np.array([a[1] for a in ref_atoms], dtype=float)
    pose_coords = np.array([a[1] for a in pose_atoms], dtype=float)
    rmsd = compute_symmetry_corrected_rmsd(
        ref_coords, pose_coords, [a[0] for a in ref_atoms], [a[0] for a in pose_atoms], align_kabsch=False
    )
    cent_dist = float(np.linalg.norm(ref_coords.mean(axis=0) - pose_coords.mean(axis=0)))
    return round(rmsd, 2), round(cent_dist, 2)


# ==============================================================================
# WORKER FUNCTIONS (Must be top-level for ProcessPoolExecutor)
# ==============================================================================

def worker_dock_calibration(dummy: int = 0) -> Dict[str, Any]:
    """Runs 3AIC native acarbose redocking calibration at exhaustiveness=16."""
    native_ligand = str(REPO_ROOT / "demo_data" / "receptors" / "3AIC_native_ligand.pdbqt")
    out_pose = str(POSES_DIR / "3AIC_native_acarbose_docked.pdbqt")
    
    dock_res = run_docking_vina_and_vinardo(
        ligand_pdbqt=native_ligand,
        target="3AIC",
        exhaustiveness=16,
        cpu=3,
        out_pdbqt=out_pose
    )
    rmsd, cent_dist = compute_hungarian_rmsd(native_ligand, out_pose)
    with open(out_pose, "rb") as f:
        pose_sha = hashlib.sha256(f.read()).hexdigest()

    return {
        "target": "RCSB 3AIC (S. mutans GTF-SI catalytic domain)",
        "native_ligand": "Acarbose pseudo-tetrasaccharide (GLC-GLC-AC1)",
        "vina_3aic_kcal": dock_res["vina_kcal"],
        "vinardo_3aic_kcal": dock_res["vinardo_kcal"],
        "redocking_rmsd_angstrom": rmsd,
        "centroid_displacement_angstrom": cent_dist,
        "pose_sha256": pose_sha,
        # One redocking standard for the whole repository: 2.0 A, the convention
        # falsification_engine.py already applies. The 5.0 A that stood here would
        # have passed the recorded 4.51 A drift, so the repository held two
        # standards and reported whichever one passed.
        "passed_calibration": rmsd < 2.0 and dock_res["vina_kcal"] < -7.0
    }


def worker_dock_linear_control(dummy: int = 0) -> Dict[str, Any]:
    """Evaluates linearized control SPHWRPWHS at exhaustiveness=16."""
    seq = "SPHWRPWHS"
    out_pose = str(POSES_DIR / "control_linear_SPHWRPWHS_3aic.pdbqt")
    with tempfile.TemporaryDirectory(prefix="drnemo_linear_") as td:
        work_dir = Path(td)
        ligand_pdbqt = str(work_dir / "control_linear_SPHWRPWHS.pdbqt")
        ligand_pdb = str(work_dir / "control_linear_SPHWRPWHS.pdb")

        heavy_atoms = build_macrocycle_3d(seq, ligand_pdbqt, out_pdb=ligand_pdb)
        dock_res = run_docking_vina_and_vinardo(
            ligand_pdbqt=ligand_pdbqt,
            target="3AIC",
            exhaustiveness=16,
            cpu=3,
            out_pdbqt=out_pose
        )
    with open(out_pose, "rb") as f:
        pose_sha = hashlib.sha256(f.read()).hexdigest()

    return {
        "sequence": seq,
        "heavy_atoms": heavy_atoms,
        "vina_3aic_kcal": dock_res["vina_kcal"],
        "vinardo_3aic_kcal": dock_res["vinardo_kcal"],
        "pose_sha256": pose_sha
    }


def worker_dock_contender(item: Dict[str, Any]) -> Dict[str, Any]:
    """
    Evaluates a candidate cyclic peptide on 3AIC and 1SMD,
    computes the OpenMM minimised potential energy of the isolated ligand, S-S bond distance,
    charges, and falsification status.
    """
    seq = item["sequence"]
    gen = item["generation"]
    cid = item["contender_id"]
    exh = item.get("exhaustiveness", 8)

    docked_3aic = str(POSES_DIR / f"{cid}_3aic.pdbqt")
    docked_1smd = str(POSES_DIR / f"{cid}_1smd.pdbqt")

    with tempfile.TemporaryDirectory(prefix="drnemo_real_") as td:
        work_dir = Path(td)
        ligand_pdbqt = str(work_dir / f"{cid}.pdbqt")
        ligand_pdb = str(work_dir / f"{cid}.pdb")

        heavy_atoms = build_macrocycle_3d(seq, ligand_pdbqt, out_pdb=ligand_pdb)

        # 1. 3AIC Docking
        dock_3aic = run_docking_vina_and_vinardo(
            ligand_pdbqt=ligand_pdbqt,
            target="3AIC",
            exhaustiveness=exh,
            cpu=3,
            out_pdbqt=docked_3aic
        )
        vina_3aic = dock_3aic["vina_kcal"]
        vinardo_3aic = dock_3aic["vinardo_kcal"]
        ss_dist = dock_3aic["ss_bond_angstrom"]
        with open(docked_3aic, "rb") as f:
            pose_sha = hashlib.sha256(f.read()).hexdigest()

        # 2. 1SMD Amylase Counter-Screen
        dock_1smd = run_docking_vina_and_vinardo(
            ligand_pdbqt=ligand_pdbqt,
            target="1SMD",
            exhaustiveness=exh,
            cpu=3,
            out_pdbqt=docked_1smd
        )
        vina_1smd = dock_1smd["vina_kcal"]
        selectivity_ddg = round(vina_3aic - vina_1smd, 2)

        # 3. OpenMM Amber14/GBn2 implicit-solvent energy minimisation of the isolated ligand.
        #    temp_k only parameterises the integrator object; no integrator step is ever taken,
        #    so no temperature is sampled and this is not molecular dynamics.
        try:
            openmm_kj = relax_with_openmm(ligand_pdb, temp_k=310.15)
        except Exception:
            openmm_kj = None

    # 4. Physical Chemistry & Oral Barriers
    q72 = calc_net_charge_at_ph(seq, 7.2)
    q60 = calc_net_charge_at_ph(seq, 6.0)
    q52 = calc_net_charge_at_ph(seq, 5.2)
    stephan = calc_stephan_switch(seq)
    delta_q = stephan["delta_q_stephan"]
    protease = count_protease_cleavage_sites(seq)
    p_sites = protease["cleavage_site_count"]

    le = round(-vina_3aic / heavy_atoms, 3)

    status, rank = classify_contender(
        vina_3aic_kcal=vina_3aic,
        selectivity_ddg=selectivity_ddg,
        ss_bond_angstrom=ss_dist,
        q_ph60=q60,
        delta_q_stephan=delta_q,
        protease_sites=p_sites,
        donnan_max_charge=MAX_DONNAN_CHARGE_PH6,
    )
    ss_val = ss_dist if ss_dist is not None else 0.0

    return {
        "contender_id": cid,
        "sequence": seq,
        "generation": gen,
        "heavy_atoms": heavy_atoms,
        "vina_3aic_kcal": vina_3aic,
        "vinardo_3aic_kcal": vinardo_3aic,
        "ligand_efficiency": le,
        "vina_1smd_kcal": vina_1smd,
        "selectivity_ddg": selectivity_ddg,
        "openmm_relaxed_kj": openmm_kj,
        "ss_bond_angstrom": ss_val,
        "q_ph72": q72,
        "q_ph60": q60,
        "q_ph52": q52,
        "delta_q_stephan": delta_q,
        "protease_sites": p_sites,
        "pareto_rank": rank,
        "falsification_status": status,
        "pose_sha256": pose_sha
    }


def worker_dock_scrambled(item: Tuple[int, str]) -> Dict[str, Any]:
    """Docks a single charge-matched scrambled cyclic peptide on 3AIC at exhaustiveness=4."""
    idx, seq = item
    cid = f"scrambled_{idx:02d}_{seq}"
    out_pose = str(POSES_DIR / f"{cid}_3aic.pdbqt")

    with tempfile.TemporaryDirectory(prefix="drnemo_scram_") as td:
        ligand_pdbqt = str(Path(td) / f"{cid}.pdbqt")
        build_macrocycle_3d(seq, ligand_pdbqt)
        dock_res = run_docking_vina_and_vinardo(
            ligand_pdbqt=ligand_pdbqt,
            target="3AIC",
            exhaustiveness=8,
            cpu=3,
            out_pdbqt=out_pose
        )
    with open(out_pose, "rb") as f:
        pose_sha = hashlib.sha256(f.read()).hexdigest()

    return {
        "index": idx,
        "sequence": seq,
        "vina_3aic_kcal": dock_res["vina_kcal"],
        "vinardo_3aic_kcal": dock_res["vinardo_kcal"],
        "pose_sha256": pose_sha
    }


# ==============================================================================
# MAIN CAMPAIGN ORCHESTRATION
# ==============================================================================

def main():
    vault = ContenderVault()
    start_total = time.time()

    priority_items = [
        {"contender_id": "contender_g01_CPHWRPWHC", "sequence": "CPHWRPWHC", "generation": 1, "exhaustiveness": 16},
        {"contender_id": "contender_g01_CRRRWWRRRRC", "sequence": "CRRRWWRRRRC", "generation": 1, "exhaustiveness": 16},
        *[
            {"contender_id": f"contender_mutant_{role}_{seq}", "sequence": seq, "generation": 1, "exhaustiveness": 16, "mut_role": role}
            for role, seq in (
                ("P2A", "CAHWRPWHC"), ("H3A", "CPAWRPWHC"), ("W4A", "CPHARPWHC"),
                ("R5A", "CPHWAPWHC"), ("P6A", "CPHWRAWHC"), ("W7A", "CPHWRPAHC"), ("H8A", "CPHWRPWAC"),
            )
        ],
        *[
            {"contender_id": f"contender_g01_{seq}", "sequence": seq, "generation": 1, "exhaustiveness": 8}
            for seq in ("CPWPRPWHC", "CPHWRPWPC", "CPRWRPWHC")
        ],
    ]

    motifs = ["PHWR", "HWRP", "WRPW", "RPWH", "HPWH", "PWRP", "PRHW", "HWPY", "PHWP", "RWPH", "HPRW", "PRWH"]
    rng = random.Random(42)
    pool = {c["sequence"] for c in priority_items}
    evolutionary_items = []
    while len(evolutionary_items) < 22:
        seq = f"C{(rng.choice(motifs)[:3] + rng.choice(motifs)[:4])[:7]}C"
        if seq not in pool and len(seq) == 9:
            pool.add(seq)
            evolutionary_items.append({"contender_id": f"contender_g02_{seq}", "sequence": seq, "generation": 2, "exhaustiveness": 4})
    while len(priority_items) + len(evolutionary_items) < 54:
        core = list(rng.choice(list(pool))[1:-1])
        core[rng.randint(0, len(core) - 1)] = rng.choice("ACFGHMNPQRSTVWY")
        seq = f"C{''.join(core)}C"
        if seq not in pool and 9 <= len(seq) <= 11:
            pool.add(seq)
            evolutionary_items.append({"contender_id": f"contender_g03_{seq}", "sequence": seq, "generation": 3, "exhaustiveness": 4})

    all_contenders_to_dock = priority_items + evolutionary_items
    scrambled_items, scrambled_pool, core_list = [], set(), list("PHWRPWH")
    while len(scrambled_pool) < 39:
        shuffled = core_list.copy()
        rng.shuffle(shuffled)
        cand = f"C{''.join(shuffled)}C"
        if cand != "CPHWRPWHC" and cand not in scrambled_pool:
            scrambled_pool.add(cand)
            scrambled_items.append((len(scrambled_pool), cand))

    with ProcessPoolExecutor(max_workers=2) as executor:
        calib_res = executor.submit(worker_dock_calibration, 0).result()
        linear_res = executor.submit(worker_dock_linear_control, 0).result()

    contender_records = {}
    with ProcessPoolExecutor(max_workers=8) as executor:
        for f in as_completed([executor.submit(worker_dock_contender, item) for item in all_contenders_to_dock]):
            rec = f.result()
            vault.add_contender(rec)
            contender_records[rec["sequence"]] = rec

    scrambled_results = []
    with ProcessPoolExecutor(max_workers=8) as executor:
        for f in as_completed([executor.submit(worker_dock_scrambled, item) for item in scrambled_items]):
            scrambled_results.append(f.result())
    scrambled_results.sort(key=lambda x: x["index"])

    wt_rec = contender_records["CPHWRPWHC"]
    wt_vina = wt_rec["vina_3aic_kcal"]
    sc_scores = [s["vina_3aic_kcal"] for s in scrambled_results]
    null_mean = round(float(np.mean(sc_scores)), 3)
    null_std = round(float(np.std(sc_scores, ddof=1)), 3)
    b_count = sum(1 for v in sc_scores if v <= wt_vina)
    ala_scan_dict = {}
    for pos_label, seq, role in (
        ("P2A", "CAHWRPWHC", "Conformational Hinge"), ("H3A", "CPAWRPWHC", "Acid-Switch Residue"),
        ("W4A", "CPHARPWHC", "Pi-Stacking Platform"), ("R5A", "CPHWAPWHC", "Electrostatic Salt-Bridge"),
        ("P6A", "CPHWRAWHC", "Macrocycle Turn Lock"), ("W7A", "CPHWRPAHC", "Lipophilic Cleft Wall"),
        ("H8A", "CPHWRPWAC", "Second acid-switch histidine"),
    ):
        m_rec = contender_records.get(seq)
        if m_rec:
            m_ddg = round(m_rec["vina_3aic_kcal"] - wt_vina, 3)
            ala_scan_dict[pos_label] = {
                "sequence": seq, "role": role, "vina_3aic_kcal": m_rec["vina_3aic_kcal"],
                "vinardo_3aic_kcal": m_rec["vinardo_3aic_kcal"], "vina_1smd_kcal": m_rec["vina_1smd_kcal"],
                "delta_binding_affinity_kcal": m_ddg, "delta_delta_g_penalty": m_ddg,
                "is_hotspot": m_ddg >= 0.70,
            }

    pareto_rec = contender_records.get("CAHWRPWHC", wt_rec)
    # The key name is stale and is kept because consumers look this record up
    # by it. Without this annotation a regeneration of
    # falsification_benchmark.json silently drops the disclosure the committed
    # file carries, which is how the file came to read as though the wild type
    # were the campaign lead.
    LEAD_CHAMPION_ANNOTATION = {
        "role": "the wild type parent, not the candidate this campaign pursued",
        "note": (
            "The key name is kept because consumers look this record up by it. "
            "It holds the wild type CPHWRPWHC, which scripts/run_real_campaign.py "
            "builds this record from, and which "
            "notebooks/SOP_01_Biophysical_Falsification_Protocol.ipynb plots as WT. "
            "The candidate this campaign pursued is the P2A mutant CAHWRPWHC, under "
            "pareto_champion. Reading this record as the campaign lead inverts the "
            "comparison: its -8.062 kcal/mol on 3AIC is the baseline the pursued "
            "candidate is measured against, not the result."
        ),
    }
    champ_fields = ("sequence", "vina_3aic_kcal", "vinardo_3aic_kcal", "ligand_efficiency", "vina_1smd_kcal", "selectivity_ddg", "openmm_relaxed_kj", "ss_bond_angstrom", "pose_sha256")
    benchmark_data = {
        "benchmark_version": "3.0 (100% Real Empirical Physics)",
        "author": "Dr. Roi Castrellon, DDS (DrNemo Oral Biophysics Research)",
        "target_3aic_grid": {"center": list(TARGET_COORDS["3AIC"]["center"]), "size": [28.0, 28.0, 28.0]},
        "target_1smd_grid": {"center": list(TARGET_COORDS["1SMD"]["center"]), "size": [28.0, 28.0, 28.0]},
        "lead_champion": {**{k: wt_rec[k] for k in champ_fields}, **LEAD_CHAMPION_ANNOTATION},
        "pareto_champion": {k: pareto_rec[k] for k in champ_fields},
        "co_crystal_control": calib_res,
        "linear_control": {"sequence": linear_res["sequence"], "vina_3aic_kcal": linear_res["vina_3aic_kcal"], "vinardo_3aic_kcal": linear_res["vinardo_3aic_kcal"], "cyclization_delta_kcal": round(linear_res["vina_3aic_kcal"] - wt_vina, 3), "pose_sha256": linear_res["pose_sha256"]},
        "scrambled_null_test": {"n_isomers": len(sc_scores), "mean_kcal": null_mean, "std_kcal": null_std, "z_score": round(float((wt_vina - null_mean) / null_std), 2), "p_value": round(float((b_count + 1) / (len(sc_scores) + 1)), 4), "b_count": b_count, "permutations": scrambled_results},
        "alanine_scan": ala_scan_dict,
        "alanine_scan_meta": {
            "parent_sequence": "CPHWRPWHC",
            "parent_vina_3aic_kcal": wt_vina,
            "largest_affinity_loss_kcal": max((v["delta_binding_affinity_kcal"] for v in ala_scan_dict.values()), default=None),
            "hotspot_cutoff_kcal": 0.70,
        },
        "solubility_and_formulation": {k: wt_rec[k] for k in ("q_ph72", "q_ph60", "q_ph52", "delta_q_stephan")} | {"protease_cleavage_sites": wt_rec["protease_sites"], "donnan_compatible": wt_rec["q_ph60"] <= MAX_DONNAN_CHARGE_PH6},
    }
    benchmark_out = REPO_ROOT / "demo_data" / "results" / "falsification_benchmark.json"
    benchmark_out.parent.mkdir(parents=True, exist_ok=True)
    benchmark_out.write_text(json.dumps(benchmark_data, indent=2), encoding="utf-8")
    shutil.copyfile(vault.ledger_csv, REPO_ROOT / "demo_data" / "results" / "master_scores.csv")
    print(f"Campaign finished in {time.time() - start_total:.1f}s; vault={vault.get_count()}")


if __name__ == "__main__":
    main()
