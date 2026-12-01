#!/usr/bin/env python3
"""Build and execute the educational SOP notebook curriculum (SOP_00..SOP_05)."""

import hashlib
import json
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
NOTEBOOKS_DIR = REPO_ROOT / "notebooks"
NOTEBOOKS_DIR.mkdir(parents=True, exist_ok=True)


def make_cell(cell_type: str, source: str) -> dict:
    cid = hashlib.md5(source.encode("utf-8")).hexdigest()[:8]
    cell = {
        "cell_type": cell_type,
        "id": f"cell_{cid}",
        "metadata": {},
        "source": source.splitlines(keepends=True),
    }
    if cell_type == "code":
        cell["execution_count"] = None
        cell["outputs"] = []
    return cell


def save_notebook(filename: str, cells: list) -> str:
    path = NOTEBOOKS_DIR / filename
    nb = {
        "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3 (.venv)", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.12.0"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    path.write_text(json.dumps(nb, indent=2), encoding="utf-8")
    subprocess.run(
        ["jupyter", "nbconvert", "--to", "notebook", "--execute", "--inplace", str(path)],
        cwd=str(NOTEBOOKS_DIR),
        check=True,
    )
    return str(path)


_SETUP = """import json, sqlite3
import pandas as pd
from pathlib import Path
REPO = Path("..").resolve()
conn = sqlite3.connect(REPO / "data" / "foundry_contenders.sqlite")
df = pd.read_sql_query("SELECT * FROM contenders ORDER BY vina_3aic_kcal ASC", conn)
conn.close()
bench = json.loads((REPO / "demo_data" / "results" / "falsification_benchmark.json").read_text())
report = json.loads((REPO / "data" / "exhaustive_disproof_report.json").read_text())
"""

_SOPS = [
    (
        "SOP_00_Interactive_Page_and_Platform_Tour.ipynb",
        "SOP 00: Interactive 3D Studio & Platform Tour",
        "Walks through the 5 docked 3AIC complexes, the 12-angle disproof matrix, and the SQLite vault.",
        _SETUP + """print("Contenders in SQLite:", len(df))
print(df[["sequence", "vina_3aic_kcal", "vina_1smd_kcal", "selectivity_ddg", "falsification_status"]].head(5).to_string(index=False))""",
    ),
    (
        "SOP_01_Guide_What_Is_Karl_Popper_Falsification.ipynb",
        "SOP 01: Karl Popper Falsification Protocol",
        "Explains why 0 of 12 disproof angles pass for CAHWRPWHC and why four independent seeds disagree on pose (9.11 A RMSD).",
        _SETUP + """for a in report["angles"]:
    print(f"Angle {a['angle']:2d}: {a['classification']:28s} | {a['name']}")""",
    ),
    (
        "SOP_02_Molecular_Docking_and_Amylase_Selectivity.ipynb",
        "SOP 02: GTF-SI (3AIC) Docking & 1SMD Amylase Counter-Screen",
        "Quantifies 3AIC target binding vs 1SMD host off-target counter-screening across all 260 rows.",
        _SETUP + """lead = df[df["sequence"] == "CAHWRPWHC"].iloc[0]
wt = df[df["sequence"] == "CPHWRPWHC"].iloc[0]
print("CAHWRPWHC 3AIC:", lead["vina_3aic_kcal"], "1SMD:", lead["vina_1smd_kcal"], "ddG:", lead["selectivity_ddg"])
print("CPHWRPWHC 3AIC:", wt["vina_3aic_kcal"], "1SMD:", wt["vina_1smd_kcal"], "ddG:", wt["selectivity_ddg"])""",
    ),
    (
        "SOP_03_Scrambled_Null_Trap_and_Alanine_Scan.ipynb",
        "SOP 03: Scrambled Null Trap (N=39, p=0.600) & Alanine Scan",
        "Shows why CAHWRPWHC (-8.191) sits inside the 39 scrambled parent permutations (mean -8.343, Z=+0.32, p=0.600) with no alanine hotspot above +0.70 kcal/mol.",
        _SETUP + """nulls = df[df["falsification_status"] == "SCRAMBLED_NULL_CONTROL"]
lead_s = float(df[df["sequence"] == "CAHWRPWHC"]["vina_3aic_kcal"].iloc[0])
k = int((nulls["vina_3aic_kcal"] <= lead_s).sum())
n = len(nulls)
print(f"Nulls <= lead: {k}/{n}, permutation p = (k+1)/(n+1) = {(k+1)/(n+1):.3f}")""",
    ),
    (
        "SOP_04_Saliva_Survival_Stephan_pH_Switch_and_Proteases.ipynb",
        "SOP 04: Oral Chemistry, Donnan Equilibrium & Protease Vulnerability",
        "Evaluates Henderson-Hasselbalch charge, trypsin RP shielding, and chymotrypsin Trp vulnerability via solubility_shield.",
        """import sys
from pathlib import Path
sys.path.insert(0, str(Path("..").resolve()))
from solubility_shield import calc_net_charge_at_ph, calc_stephan_switch, count_protease_cleavage_sites
for seq in ("CAHWRPWHC", "CPHWRAWHC", "CRRRWWRRRRC"):
    print(seq, "Q(6.0)=", calc_net_charge_at_ph(seq, 6.0), "Stephan=", calc_stephan_switch(seq)["delta_q_stephan"], "Trypsin=", count_protease_cleavage_sites(seq)["cleavage_site_count"])""",
    ),
    (
        "SOP_05_In_Silico_Limitations_and_Wet_Lab_Falsification_Roadmap.ipynb",
        "SOP 05: Negative Result Boundaries & Wet-Lab Roadmap",
        "Summarizes why zero in silico gates corroborate enzymatic inhibition without physical synthesis and plaque biofilm kinetics.",
        _SETUP + """print("Classification summary:", report.get("classification_summary", {}))""",
    ),
]


def _build_sop(idx: int) -> str:
    fname, title, summary, code = _SOPS[idx]
    cells = [
        make_cell("markdown", f"# {title}\n\n{summary}\n\nTarget: *S. mutans* GTF-SI (`3AIC`, 3.11 A) vs human salivary alpha-amylase (`1SMD`). Disulfide window: 1.95 to 2.25 A. All energy minimisations are static isolated-ligand checks."),
        make_cell("code", code),
    ]
    return save_notebook(fname, cells)


def build_sop_00(): return _build_sop(0)
def build_sop_01(): return _build_sop(1)
def build_sop_02(): return _build_sop(2)
def build_sop_03(): return _build_sop(3)
def build_sop_04(): return _build_sop(4)
def build_sop_05(): return _build_sop(5)


def build_readme() -> str:
    rows = "\n".join(f"| **SOP-0{i}** | [`{f}`](./{f}) | {t} |" for i, (f, t, _, _) in enumerate(_SOPS))
    content = (
        "# DrNemo Educational SOP Curriculum\n\n"
        "*S. mutans* GTF-SI (`3AIC`, 3.11 A) vs human salivary alpha-amylase (`1SMD`) computational falsification curriculum.\n\n"
        "| SOP | Notebook | Focus |\n|---|---|---|\n" + rows + "\n"
    )
    out = NOTEBOOKS_DIR / "README.md"
    out.write_text(content, encoding="utf-8")
    return str(out)


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.parse_args()
    for idx in range(len(_SOPS)):
        print("Built:", _build_sop(idx))
    print("Built:", build_readme())


if __name__ == "__main__":
    main()
