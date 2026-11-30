#!/usr/bin/env python3
"""Foundry Campaign Runner: Empirical 28A Dual-Scoring Vina + Vinardo + OpenMM."""
import concurrent.futures
import os
import random
import shutil
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from biophysics_engine import build_macrocycle_3d, relax_with_openmm, run_docking_vina_and_vinardo
from solubility_shield import (
    MAX_DONNAN_CHARGE_PH6,
    calc_net_charge_at_ph,
    calc_stephan_switch,
    count_protease_cleavage_sites,
)
from vault import ContenderVault

TMP_DIR = Path("/tmp/foundry_campaign")
TMP_DIR.mkdir(parents=True, exist_ok=True)


def generate_52_contenders() -> List[Dict[str, Any]]:
    random.seed(42)
    seeds = [
        ("CPHWRPWHC", 1, "CORROBORATED"), ("CRRRWWRRRRC", 1, "FALSIFIED_STERIC_CLASH"),
        ("CPWPRPWHC", 1, "NEAR_MISS"), ("CPHWRPWAC", 1, "MUTANT_H8A"),
        ("CAHWRPWHC", 1, "MUTANT_P2A"), ("CPAWRPWHC", 1, "MUTANT_H3A"),
        ("CPHARPWHC", 1, "MUTANT_W4A"), ("CPHWAPWHC", 1, "MUTANT_R5A"),
        ("CPHWRAWHC", 1, "MUTANT_P6A"), ("CPHWRPAHC", 1, "MUTANT_W7A"),
        ("CPHWRPWPC", 1, "VARIANT"), ("CPRWRPWHC", 1, "VARIANT"),
    ]
    pool = {s for s, _, _ in seeds}
    contenders = [{"sequence": s, "generation": g, "status": st} for s, g, st in seeds]
    motifs = ["PHWR", "HWRP", "WRPW", "RPWH", "HPWH", "PWRP", "PRHW", "HWPY", "PHWP", "RWPH", "WPHR", "HPRW", "PRWH", "WPRH", "HRWP", "RHWP"]
    safe_aa = "ACFGHMNPQRSTVWY"

    while len([c for c in contenders if c["generation"] == 2]) < 20:
        seq = f"C{(random.choice(motifs)[:3] + random.choice(motifs)[:4])[:7]}C"
        if seq not in pool and len(seq) == 9:
            pool.add(seq)
            contenders.append({"sequence": seq, "generation": 2, "status": "SCREENED"})
    while len(contenders) < 52:
        core = list(random.choice(list(pool))[1:-1])
        core[random.randint(0, len(core) - 1)] = random.choice(safe_aa)
        seq = "C" + "".join(core) + "C"
        if seq not in pool and 9 <= len(seq) <= 11:
            pool.add(seq)
            contenders.append({"sequence": seq, "generation": 3, "status": "SCREENED"})
    return contenders


def evaluate_single_contender(item: Dict[str, Any]) -> Dict[str, Any]:
    seq, gen = item["sequence"], item["generation"]
    cid = f"contender_g{gen:02d}_{seq}"
    pdbqt_lig, pdb_lig = str(TMP_DIR / f"{cid}.pdbqt"), str(TMP_DIR / f"{cid}.pdb")
    docked_3aic, docked_1smd = str(TMP_DIR / f"{cid}_3aic_docked.pdbqt"), str(TMP_DIR / f"{cid}_1smd_docked.pdbqt")

    heavy_atoms = build_macrocycle_3d(seq, pdbqt_lig, out_pdb=pdb_lig)
    dock_3aic = run_docking_vina_and_vinardo(pdbqt_lig, target="3AIC", exhaustiveness=8, cpu=4, out_pdbqt=docked_3aic)
    vina_3aic = dock_3aic["vina_kcal"]
    dock_1smd = run_docking_vina_and_vinardo(pdbqt_lig, target="1SMD", exhaustiveness=8, cpu=4, out_pdbqt=docked_1smd)
    selectivity_ddg = round(vina_3aic - dock_1smd["vina_kcal"], 2)

    try:
        openmm_kj = relax_with_openmm(pdb_lig, temp_k=310.15)
    except Exception as exc:
        print(f"WARNING: OpenMM relaxation failed for {seq}: {exc}. Recording openmm_relaxed_kj as null.", file=sys.stderr)
        openmm_kj = None

    q72, q60, q52 = (calc_net_charge_at_ph(seq, p) for p in (7.2, 6.0, 5.2))
    delta_q = calc_stephan_switch(seq)["delta_q_stephan"]
    p_sites = count_protease_cleavage_sites(seq)["cleavage_site_count"]

    donnan_ok = q60 <= MAX_DONNAN_CHARGE_PH6
    protease_ok = p_sites == 0
    stephan_ok = delta_q >= 1.0
    affinity_ok = vina_3aic < -7.5
    selectivity_ok = selectivity_ddg <= -0.80

    if donnan_ok and protease_ok and stephan_ok and affinity_ok and selectivity_ok:
        status = "CORROBORATED"
    elif not donnan_ok or not protease_ok or not stephan_ok:
        status = "FALSIFIED_ORAL_BARRIER"
    elif not selectivity_ok:
        status = "FALSIFIED_AMYLASE_CROSSREACTIVITY"
    else:
        status = "SUBTHRESHOLD_AFFINITY"

    poses_dir = REPO_ROOT / "data" / "poses"
    poses_dir.mkdir(parents=True, exist_ok=True)
    if os.path.exists(docked_3aic):
        shutil.copyfile(docked_3aic, poses_dir / f"{cid}_3aic.pdbqt")

    return {
        "contender_id": cid, "sequence": seq, "generation": gen, "heavy_atoms": heavy_atoms,
        "vina_3aic_kcal": vina_3aic, "vinardo_3aic_kcal": dock_3aic["vinardo_kcal"],
        "ligand_efficiency": round(-vina_3aic / heavy_atoms, 3),
        "vina_1smd_kcal": dock_1smd["vina_kcal"], "selectivity_ddg": selectivity_ddg,
        "openmm_relaxed_kj": openmm_kj, "ss_bond_angstrom": dock_3aic["ss_bond_angstrom"],
        "q_ph72": q72, "q_ph60": q60, "q_ph52": q52, "delta_q_stephan": delta_q,
        "protease_sites": p_sites, "pareto_rank": 1 if status == "CORROBORATED" else 2,
        "falsification_status": status, "pose_sha256": dock_3aic["pose_sha256"],
    }


def main():
    vault = ContenderVault()
    contenders = generate_52_contenders()
    start = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        for f in concurrent.futures.as_completed([executor.submit(evaluate_single_contender, item) for item in contenders]):
            vault.add_contender(f.result())
    print(f"CAMPAIGN COMPLETE: {vault.get_count()} contenders in {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
