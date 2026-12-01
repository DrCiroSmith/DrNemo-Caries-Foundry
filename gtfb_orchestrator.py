#!/usr/bin/env python3
"""GTF-SI Deterministic Biophysical Screening and Falsification Pipeline."""

import argparse
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, TypedDict

REPO_ROOT = Path(__file__).resolve().parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from solubility_shield import (
    MAX_DONNAN_CHARGE_PH6,
    calc_net_charge_at_ph,
    calc_stephan_switch,
    count_protease_cleavage_sites,
    is_viable,
)
from biophysics_engine import (
    build_macrocycle_3d,
    relax_with_openmm,
    run_docking_vina_and_vinardo,
)
from vault import ContenderVault, STATUS_SURVIVED, SURVIVED_STATUSES

try:
    from langgraph.graph import END, StateGraph
    HAS_LANGGRAPH = True
except ImportError:
    HAS_LANGGRAPH = False
    END = "__END__"

    class StateGraph:
        def __init__(self, state_schema):
            self.nodes, self.edges, self.entry_point = {}, [], None

        def add_node(self, name: str, func): self.nodes[name] = func
        def set_entry_point(self, name: str): self.entry_point = name
        def add_edge(self, src: str, dst: str): self.edges.append((src, dst))
        def compile(self): return self

        def invoke(self, state: dict) -> dict:
            curr, cur_state = self.entry_point, dict(state)
            while curr != END and curr in self.nodes:
                updates = self.nodes[curr](cur_state)
                if updates:
                    cur_state.update(updates)
                curr = next((dst for src, dst in self.edges if src == curr), END)
            return cur_state


class GtfBEvolutionState(TypedDict):
    generation: int
    contenders: List[Dict[str, Any]]
    candidates: List[str]
    target: str
    counter_target: str
    winning_candidate: Optional[Dict[str, Any]]
    audit_results: List[Dict[str, Any]]


def _is_finite(val: Any) -> bool:
    if val is None:
        return False
    try:
        return math.isfinite(float(val))
    except (TypeError, ValueError):
        return False


def cycle_designer_node(state: dict) -> Dict[str, Any]:
    base_pool = [
        "CAHWRPWHC", "CPHWRPWHC", "CRRRWWRRRRC", "CHPWPHWAC", "CHPWPHWPC",
        "CAHNRPWHC", "CWRPHPWHC", "CQHHPPMPC", "CPHWRPQHC", "CQHHPPAHC",
        "CPHNRPQHC", "CQHNPPAHC", "CQHHPPMHC", "CPHHRPAHC", "CHHYPHWPC",
        "CQHHRPAHC", "CPHWRPAHC", "CPHTRPQHC", "CANWRPWHC", "CAEWRPWHC",
    ]
    combined = list(state.get("candidates", [])) or list(base_pool)
    return {
        "candidates": combined,
        "contenders": [{"sequence": s, "generation": state.get("generation", 1)} for s in combined],
    }


def generate_candidate_node(state: GtfBEvolutionState) -> Dict[str, Any]:
    return cycle_designer_node(state)


def evaluate_solubility_node(state: GtfBEvolutionState) -> Dict[str, Any]:
    updated = []
    for cand in state["contenders"]:
        seq = cand["sequence"]
        viable_res = is_viable(seq)
        viable = viable_res[0] if isinstance(viable_res, tuple) else bool(viable_res)
        cand_data = dict(cand)
        if not viable and isinstance(viable_res, tuple) and viable_res[1].get("error") == "invalid_characters":
            cand_data.update({
                "is_viable": False,
                "falsification_status": "EVALUATION_ERROR",
                "pareto_rank": 3,
                "evaluation_error": "invalid_characters",
            })
            updated.append(cand_data)
            continue
        stephan = calc_stephan_switch(seq)
        protease = count_protease_cleavage_sites(seq)
        cand_data.update({
            "is_viable": viable,
            "q_ph72": calc_net_charge_at_ph(seq, 7.2),
            "q_ph60": calc_net_charge_at_ph(seq, 6.0),
            "q_ph52": calc_net_charge_at_ph(seq, 5.2),
            "delta_q_stephan": stephan["delta_q_stephan"] if isinstance(stephan, dict) else float(stephan),
            "protease_sites": len(protease.get("trypsin_cleavage_sites", [])) if isinstance(protease, dict) else 0,
            "chymotrypsin_sites": protease.get("chymotrypsin_site_count", 0) if isinstance(protease, dict) else 0,
        })
        updated.append(cand_data)
    return {"contenders": updated}


def evaluate_biophysics_node(state: GtfBEvolutionState) -> Dict[str, Any]:
    poses_dir = REPO_ROOT / "data" / "poses"
    poses_dir.mkdir(parents=True, exist_ok=True)
    vault = ContenderVault()
    updated = []
    for cand in state["contenders"]:
        seq = cand["sequence"]
        cand_data = dict(cand)
        existing = vault.get_contender(seq) or vault.get_contender_by_sequence(seq)
        if existing:
            cand_data.update(existing)
            updated.append(cand_data)
            continue

        ligand_pdbqt = str(poses_dir / f"live_{seq}.pdbqt")
        ligand_pdb = str(poses_dir / f"live_{seq}.pdb")
        try:
            heavy_atoms = build_macrocycle_3d(seq, ligand_pdbqt, out_pdb=ligand_pdb)
            dock_3aic = run_docking_vina_and_vinardo(ligand_pdbqt, target="3AIC", exhaustiveness=8)
            dock_1smd = run_docking_vina_and_vinardo(ligand_pdbqt, target="1SMD", exhaustiveness=8)
            cand_data.update({
                "heavy_atoms": heavy_atoms,
                "vina_3aic_kcal": dock_3aic["vina_kcal"],
                "vinardo_3aic_kcal": dock_3aic["vinardo_kcal"],
                "ss_bond_angstrom": dock_3aic["ss_bond_angstrom"],
                "pose_sha256": dock_3aic["pose_sha256"],
                "ligand_efficiency": round(-dock_3aic["vina_kcal"] / heavy_atoms, 3) if heavy_atoms > 0 else 0.0,
                "vina_1smd_kcal": dock_1smd["vina_kcal"],
                "selectivity_ddg": round(dock_3aic["vina_kcal"] - dock_1smd["vina_kcal"], 3),
                "openmm_relaxed_kj": relax_with_openmm(ligand_pdb),
            })
        except Exception as e:
            cand_data.update({
                "biophysics_error": str(e), "vina_3aic_kcal": None, "vina_1smd_kcal": None,
                "selectivity_ddg": None, "openmm_relaxed_kj": None, "ss_bond_angstrom": None,
                "falsification_status": "EVALUATION_ERROR", "pareto_rank": 3,
            })
        updated.append(cand_data)
    return {"contenders": updated}


def falsify_and_rank_node(state: GtfBEvolutionState) -> Dict[str, Any]:
    """Assign terminal falsification status; rejects NaN/missing metrics rather than corroborating."""
    ranked, winning = [], None
    for cand in state["contenders"]:
        cd = dict(cand)
        if cd.get("falsification_status") == "EVALUATION_ERROR":
            ranked.append(cd)
            continue

        vina_3aic = cd.get("vina_3aic_kcal")
        sel_ddg = cd.get("selectivity_ddg")
        ss_dist = cd.get("ss_bond_angstrom")
        q60 = cd.get("q_ph60")
        delta_q = cd.get("delta_q_stephan")
        if isinstance(delta_q, dict):
            delta_q = delta_q.get("delta_q_stephan")
        protease = cd.get("protease_sites")

        # Disulfide geometry: build sanity check only (2.050-2.070 A across all 260 rows, non-discriminating).
        if not _is_finite(ss_dist) or not (1.95 <= float(ss_dist) <= 2.25):
            cd["falsification_status"], cd["pareto_rank"] = "FALSIFIED_BROKEN_DISULFIDE", 3
        elif (not _is_finite(q60) or float(q60) > MAX_DONNAN_CHARGE_PH6
              or not _is_finite(delta_q) or float(delta_q) < 1.0
              or isinstance(protease, bool) or not _is_finite(protease) or int(protease) != 0):
            cd["falsification_status"], cd["pareto_rank"] = "FALSIFIED_ORAL_BARRIER", 2
        elif not _is_finite(sel_ddg) or float(sel_ddg) > -0.80:
            cd["falsification_status"], cd["pareto_rank"] = "FALSIFIED_AMYLASE_CROSSREACTIVITY", 2
        elif not _is_finite(vina_3aic) or float(vina_3aic) > -7.50:
            cd["falsification_status"], cd["pareto_rank"] = "SUBTHRESHOLD_AFFINITY", 2
        else:
            cd["falsification_status"], cd["pareto_rank"] = STATUS_SURVIVED, 1
            if winning is None or float(vina_3aic) < float(winning.get("vina_3aic_kcal", 0.0)):
                winning = cd
        ranked.append(cd)
    return {"contenders": ranked, "winning_candidate": winning}


def build_gtfb_orchestrator():
    workflow = StateGraph(GtfBEvolutionState)
    for name, fn in (
        ("generate", generate_candidate_node),
        ("solubility", evaluate_solubility_node),
        ("biophysics", evaluate_biophysics_node),
        ("falsify", falsify_and_rank_node),
    ):
        workflow.add_node(name, fn)
    workflow.set_entry_point("generate")
    workflow.add_edge("generate", "solubility")
    workflow.add_edge("solubility", "biophysics")
    workflow.add_edge("biophysics", "falsify")
    workflow.add_edge("falsify", END)
    return workflow.compile()


def verify_vault():
    vault = ContenderVault()
    all_contenders = vault.get_all_contenders()
    champ = vault.get_pareto_champion()
    status_counts, rank_counts = {}, {}
    broken_disulfide = 0
    for c in all_contenders:
        st, rk = c.get("falsification_status", "UNKNOWN"), c.get("pareto_rank", 0)
        status_counts[st] = status_counts.get(st, 0) + 1
        rank_counts[rk] = rank_counts.get(rk, 0) + 1
        ss = c.get("ss_bond_angstrom")
        if ss is not None and not (1.95 <= ss <= 2.25) and st in SURVIVED_STATUSES:
            broken_disulfide += 1
    print(f"Vault records: {len(all_contenders)}, broken disulfides in survived set: {broken_disulfide}")
    for st, count in sorted(status_counts.items()):
        print(f"  {st:<36}: {count}")
    if champ:
        print(f"Reference scaffold: {champ['sequence']} | 3AIC={champ['vina_3aic_kcal']} | 1SMD={champ['vina_1smd_kcal']}")
    return len(all_contenders)


def run_demo():
    init_state: GtfBEvolutionState = {
        "generation": 1,
        "candidates": ["CRRRWWRRRRC", "CPHWRPWHC", "CAHWRPWHC"],
        "contenders": [{"sequence": s, "generation": 1} for s in ("CRRRWWRRRRC", "CPHWRPWHC", "CAHWRPWHC")],
        "target": "3AIC", "counter_target": "1SMD", "winning_candidate": None, "audit_results": [],
    }
    res = build_gtfb_orchestrator().invoke(init_state)
    print("PIPELINE EXECUTION SUMMARY & VERDICTS:")
    for c in res["contenders"]:
        print(f"  {c['sequence']:<14} | Rank: {c.get('pareto_rank')} | Status: {c.get('falsification_status')}")
    return res


def main():
    parser = argparse.ArgumentParser(description="GTF-SI Biophysical Orchestrator")
    parser.add_argument("--verify-vault", action="store_true")
    parser.add_argument("--demo", action="store_true")
    parser.add_argument("--dock-sequence", type=str, default=None)
    args = parser.parse_args()
    if args.demo:
        run_demo()
    elif args.dock_sequence:
        cleaned = args.dock_sequence.strip().upper()
        init_state: GtfBEvolutionState = {
            "generation": 1, "candidates": [cleaned],
            "contenders": [{"sequence": cleaned, "generation": 1}],
            "target": "3AIC", "counter_target": "1SMD", "winning_candidate": None, "audit_results": [],
        }
        print(f"Executing live biophysical pipeline for sequence: {cleaned}...")
        res = build_gtfb_orchestrator().invoke(init_state)
        for c in res["contenders"]:
            print(f"  Seq: {c['sequence']} | Vina: {c.get('vina_3aic_kcal')} | Status: {c.get('falsification_status')}")
    else:
        verify_vault()


if __name__ == "__main__":
    main()
