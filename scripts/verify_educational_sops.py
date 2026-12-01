#!/usr/bin/env python3
"""Verify educational SOP notebooks execute cleanly and carry zero em-dashes or plural pronouns."""
import re
import sys
from pathlib import Path
import nbformat

REPO_ROOT = Path(__file__).resolve().parent.parent
NOTEBOOKS_DIR = REPO_ROOT / "notebooks"
NB_FILES = [
    "SOP_00_Interactive_Page_and_Platform_Tour.ipynb",
    "SOP_01_Guide_What_Is_Karl_Popper_Falsification.ipynb",
    "SOP_02_Molecular_Docking_and_Amylase_Selectivity.ipynb",
    "SOP_03_Scrambled_Null_Trap_and_Alanine_Scan.ipynb",
    "SOP_04_Saliva_Survival_Stephan_pH_Switch_and_Proteases.ipynb",
    "SOP_05_In_Silico_Limitations_and_Wet_Lab_Falsification_Roadmap.ipynb",
]


def audit() -> int:
    ok = True
    for fn in NB_FILES:
        nb_path = NOTEBOOKS_DIR / fn
        if not nb_path.exists():
            print(f"[FAIL] Missing notebook: {fn}")
            ok = False
            continue
        nb = nbformat.read(nb_path, as_version=4)
        for i, c in enumerate(nb.cells):
            if c.cell_type == "code":
                outs = c.get("outputs", [])
                if not outs or any(o.get("output_type") == "error" for o in outs):
                    print(f"[FAIL] {fn} cell {i} execution error/missing output")
                    ok = False
            elif c.cell_type == "markdown":
                for line in "".join(c.get("source", [])).splitlines():
                    s = line.strip()
                    if s.startswith("---") or s.startswith("|") or s.startswith("```"):
                        continue
                    clean = re.sub(r"--[a-zA-Z0-9_-]+", "", s)
                    if "\u2014" in line or "--" in clean:
                        print(f"[FAIL] {fn} dash: {line[:60]}")
                        ok = False
                    if re.findall(r"\b(we|our|us)\b", s, re.IGNORECASE):
                        print(f"[FAIL] {fn} pronoun: {line[:60]}")
                        ok = False
    readme_path = NOTEBOOKS_DIR / "README.md"
    if not readme_path.exists():
        print("[FAIL] Missing notebooks/README.md")
        ok = False
    print("OK" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(audit())
