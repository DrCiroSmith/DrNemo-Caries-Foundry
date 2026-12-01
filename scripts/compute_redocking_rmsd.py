#!/usr/bin/env python3
"""Recompute the Angle 1 co-crystal redocking control from committed coordinates."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import List, Tuple

import numpy as np
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

REFERENCE = ROOT / "demo_data" / "receptors" / "3AIC_native_ligand.pdb"
REDOCKED = ROOT / "data" / "poses" / "3AIC_native_acarbose_docked_split_1.pdbqt"


def _element(line: str) -> str:
    tail = line[76:79].strip() or line[12:16].strip()
    sym = tail[0].upper()
    return "C" if sym == "A" else sym


def read_atoms(path: Path) -> Tuple[np.ndarray, List[str]]:
    coords: List[List[float]] = []
    elements: List[str] = []
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        el = _element(line)
        if el == "H":
            continue
        if line[76:79].strip().upper() in ("G", "G0", "G1", "G2", "G3"):
            continue
        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        elements.append(el)
    if not coords:
        raise SystemExit(f"no heavy atoms parsed from {path}")
    return np.asarray(coords, dtype=float), elements


def ordered_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    n = min(len(a), len(b))
    d = a[:n] - b[:n]
    return float(np.sqrt((d * d).sum() / n))


def assignment_rmsd(a: np.ndarray, ea: List[str], b: np.ndarray, eb: List[str]) -> Tuple[float, int]:
    """Optimal pairing within each element.

    This is not a symmetry-corrected RMSD. The pairings a graph-symmetry correction
    admits are a subset of the element-preserving pairings minimised over here, so the
    value returned is a lower bound on the symmetry-corrected RMSD.
    """
    total = 0.0
    paired = 0
    for el in sorted(set(ea) | set(eb)):
        ia = [i for i, e in enumerate(ea) if e == el]
        ib = [i for i, e in enumerate(eb) if e == el]
        if not ia or not ib:
            continue
        cost = np.sum((a[ia][:, None, :] - b[ib][None, :, :]) ** 2, axis=2)
        rows, cols = linear_sum_assignment(cost)
        total += float(cost[rows, cols].sum())
        paired += len(rows)
    return float(math.sqrt(total / paired)), paired


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", action="store_true", help="emit a JSON object")
    args = ap.parse_args()

    ref, eref = read_atoms(REFERENCE)
    dock, edock = read_atoms(REDOCKED)
    a_rmsd, paired = assignment_rmsd(ref, eref, dock, edock)
    o_rmsd = ordered_rmsd(ref, dock)
    centroid = float(np.linalg.norm(ref.mean(axis=0) - dock.mean(axis=0)))

    result = {
        "reference_file": str(REFERENCE.relative_to(ROOT)),
        "redocked_file": str(REDOCKED.relative_to(ROOT)),
        "reference_heavy_atoms": len(ref),
        "redocked_heavy_atoms": len(dock),
        "atoms_paired": paired,
        "assignment_rmsd_angstrom": round(a_rmsd, 3),
        "ordered_rmsd_angstrom": round(o_rmsd, 3),
        "centroid_displacement_angstrom": round(centroid, 3),
        "passes_2A_redocking_standard": bool(a_rmsd <= 2.0),
    }
    if args.json:
        print(json.dumps(result, indent=2))
        return 0
    print(f"reference        {result['reference_file']}  ({len(ref)} heavy atoms)")
    print(f"redocked         {result['redocked_file']}  ({len(dock)} heavy atoms)")
    print(f"atoms paired     {paired}")
    print(f"assignment RMSD  {a_rmsd:.3f} A   (element-matched; lower bound on symmetry corrected)")
    print(f"ordered RMSD     {o_rmsd:.3f} A   (file-order pairing)")
    print(f"centroid shift   {centroid:.3f} A")
    print(f"2.0 A redocking standard: {'PASS' if a_rmsd <= 2.0 else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())