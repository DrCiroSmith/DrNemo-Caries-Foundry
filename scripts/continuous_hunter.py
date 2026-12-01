#!/usr/bin/env python3
"""DrNemo Caries Foundry: Continuous Contender Hunter Daemon."""
import argparse
import logging
import os
import random
import shutil
import signal
import sys
import time
from pathlib import Path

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

LOG_DIR = REPO_ROOT / "data" / "logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.FileHandler(LOG_DIR / "continuous_hunter.log", encoding="utf-8"), logging.StreamHandler(sys.stdout)],
)
logger = logging.getLogger("continuous_hunter")
TMP_DIR = Path("/tmp/foundry_hunter")
TMP_DIR.mkdir(parents=True, exist_ok=True)
RUNNING = True


def signal_handler(signum, frame):
    global RUNNING
    RUNNING = False


signal.signal(signal.SIGINT, signal_handler)
signal.signal(signal.SIGTERM, signal_handler)

SAFE_AA = "ACFGHMNPQRSTVWY"
MOTIFS = ["PHWR", "HWRP", "WRPW", "RPWH", "HPWH", "PWRP", "PRHW", "HWPY", "PHWP", "RWPH", "WPHR", "HPRW", "PRWH", "WPRH", "HRWP", "RHWP"]


def generate_candidate(vault: ContenderVault) -> tuple[str, int]:
    top_candidates = vault.get_top_contenders(limit=10)
    for _ in range(100):
        mode = random.random()
        if top_candidates and mode < 0.40:
            p = random.choice(top_candidates)
            core = list(p["sequence"][1:-1])
            if core:
                core[random.randint(0, len(core) - 1)] = random.choice(SAFE_AA)
                cand, gen = "C" + "".join(core) + "C", p["generation"] + 1
                if not vault.has_sequence(cand) and 6 <= len(cand) <= 18:
                    return cand, gen
        elif top_candidates and mode < 0.65:
            p = random.choice(top_candidates)
            core = list(p["sequence"][1:-1])
            if len(core) > 4 and random.random() < 0.5:
                core.pop(random.randint(0, len(core) - 1))
            elif len(core) < 16:
                core.insert(random.randint(0, len(core)), random.choice(SAFE_AA))
            cand, gen = "C" + "".join(core) + "C", p["generation"] + 1
            if not vault.has_sequence(cand) and 6 <= len(cand) <= 18:
                return cand, gen
        elif mode < 0.85:
            mid = ((random.choice(MOTIFS) + random.choice(MOTIFS)) * 2)[: random.randint(4, 16)]
            cand = f"C{mid}C"
            if not vault.has_sequence(cand) and 6 <= len(cand) <= 18:
                return cand, 4
        else:
            cand = f"C{''.join(random.choice(SAFE_AA) for _ in range(random.randint(4, 16)))}C"
            if not vault.has_sequence(cand) and 6 <= len(cand) <= 18:
                return cand, 4
    return f"CPHWRPW{random.choice(SAFE_AA)}C", 5


def evaluate_candidate(seq: str, gen: int, vault: ContenderVault, priority_id: int = None):
    cid = f"contender_g{gen:02d}_{seq}_{int(time.time())}"
    pdbqt_lig, pdb_lig = str(TMP_DIR / f"{cid}.pdbqt"), str(TMP_DIR / f"{cid}.pdb")
    docked_3aic, docked_1smd = str(TMP_DIR / f"{cid}_3aic_docked.pdbqt"), str(TMP_DIR / f"{cid}_1smd_docked.pdbqt")
    if priority_id:
        vault.update_priority_status(priority_id, "DOCKING_3AIC")
    try:
        heavy_atoms = build_macrocycle_3d(seq, pdbqt_lig, out_pdb=pdb_lig)
        dock_3aic = run_docking_vina_and_vinardo(pdbqt_lig, target="3AIC", exhaustiveness=8, cpu=4, out_pdbqt=docked_3aic)
        vina_3aic, vinardo_3aic = dock_3aic["vina_kcal"], dock_3aic["vinardo_kcal"]
        ss_dist = dock_3aic["ss_bond_angstrom"]
        if priority_id:
            vault.update_priority_status(priority_id, "DOCKING_1SMD")
        dock_1smd = run_docking_vina_and_vinardo(pdbqt_lig, target="1SMD", exhaustiveness=8, cpu=4, out_pdbqt=docked_1smd)
        vina_1smd = dock_1smd["vina_kcal"]
        selectivity_ddg = round(vina_3aic - vina_1smd, 2)
        try:
            openmm_kj = relax_with_openmm(pdb_lig, temp_k=310.15)
        except Exception as e:
            logger.warning(f"OpenMM failed for {seq}: {e}")
            openmm_kj = None

        q72, q60, q52 = (calc_net_charge_at_ph(seq, p) for p in (7.2, 6.0, 5.2))
        delta_q = calc_stephan_switch(seq)["delta_q_stephan"]
        p_sites = count_protease_cleavage_sites(seq)["cleavage_site_count"]

        # build sanity check (spans 2.050-2.070 A across vault, non-discriminating).
        ss_ok = (ss_dist is not None and 1.95 <= ss_dist <= 2.25)
        donnan_ok = q60 <= MAX_DONNAN_CHARGE_PH6
        protease_ok = p_sites == 0
        stephan_ok = delta_q >= 1.0
        affinity_ok = vina_3aic < -7.5
        selectivity_ok = selectivity_ddg <= -0.80

        if not ss_ok:
            status = "FALSIFIED_BROKEN_DISULFIDE"
        elif donnan_ok and protease_ok and stephan_ok and affinity_ok and selectivity_ok:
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

        record = {
            "contender_id": cid, "sequence": seq, "generation": gen, "heavy_atoms": heavy_atoms,
            "vina_3aic_kcal": vina_3aic, "vinardo_3aic_kcal": vinardo_3aic,
            "ligand_efficiency": round(-vina_3aic / heavy_atoms, 3),
            "vina_1smd_kcal": vina_1smd, "selectivity_ddg": selectivity_ddg, "openmm_relaxed_kj": openmm_kj,
            "ss_bond_angstrom": ss_dist, "q_ph72": q72, "q_ph60": q60, "q_ph52": q52,
            "delta_q_stephan": delta_q, "protease_sites": p_sites,
            "pareto_rank": 1 if status == "CORROBORATED" else (3 if "FALSIFIED" in status else 2),
            "falsification_status": status, "pose_sha256": dock_3aic["pose_sha256"],
        }
        vault.add_contender(record)
        if priority_id:
            vault.update_priority_status(priority_id, "COMPLETED", result_vina=vina_3aic, result_status=status)
        return record
    except Exception as e:
        if priority_id:
            vault.update_priority_status(priority_id, "FAILED", error=str(e))
        raise


def run_discovery_cycle(vault: ContenderVault):
    item = vault.get_next_priority_item()
    if item:
        return evaluate_candidate(item["sequence"], item.get("generation", 4), vault, priority_id=item["id"])
    seq, gen = generate_candidate(vault)
    return evaluate_candidate(seq, gen, vault)


def main():
    parser = argparse.ArgumentParser(description="DrNemo Continuous Contender Hunter")
    parser.add_argument("--single-cycle", action="store_true")
    args = parser.parse_args()
    vault = ContenderVault()
    if args.single_cycle:
        run_discovery_cycle(vault)
        return
    while RUNNING:
        try:
            run_discovery_cycle(vault)
        except Exception as e:
            logger.error(f"Cycle error: {e}")
        time.sleep(10)


if __name__ == "__main__":
    main()
