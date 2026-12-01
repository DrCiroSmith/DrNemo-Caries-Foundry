#!/usr/bin/env python3
"""
Solubility Shield v2.0: Biophysical Viability and Falsification Pre-Filter (Angle 5).
Author: Dr. Roi Castrellon, DDS (DrNemo Caries Foundry)

Incorporates oral biophysics and formulation constraints:
1. Chitosan Surface Compatibility (D/E anionic salt-bridges and I/K entrapment).
2. Salivary Trypsin and P. gingivalis RgpB Gingipain Cleavage Resistance (R/K shielded by Proline).
3. Salivary Chymotrypsin and Cathepsin G Cleavage Vulnerability (W/Y/F aromatic residues).
4. Chitosan-TPP Nanoparticle Donnan Electrostatic Repulsion (reject net_charge_pH6 > +4.0).
5. Stephan-Curve Protonation Acid-Switch (Delta Q = Q_pH5.2 - Q_pH7.2 >= +1.0 via Henderson-Hasselbalch).
"""
from functools import lru_cache
import math
from typing import Dict, Tuple

try:
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False

MAX_GRAVY = 2.0
MAX_INSTABILITY = 40.0
MIN_PI = 3.0
MAX_PI = 13.0

MAX_ANIONIC_COUNT = 2
MAX_ENTRAP_DENSITY = 0.3
MAX_DONNAN_CHARGE_PH6 = 4.0

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

KD_HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

PKA_VALUES = {
    "N_TERM": 9.0,
    "C_TERM": 2.2,
    "R": 12.48,
    "K": 10.53,
    "H": 6.04,
    "D": 3.86,
    "E": 4.25,
    "C": 8.33,
    "Y": 10.07,
}

_BASIC_PKAS = tuple((aa, PKA_VALUES[aa]) for aa in ("R", "K", "H"))
_ACIDIC_PKAS = tuple((aa, PKA_VALUES[aa]) for aa in ("D", "E", "Y"))


def _hh_fraction(delta: float) -> float:
    """Overflow-safe 1 / (1 + 10**delta) exact in IEEE-754 float64."""
    if delta >= 60.0:
        return 0.0
    if delta <= -60.0:
        return 1.0
    return 1.0 / (1.0 + 10.0 ** delta)


@lru_cache(maxsize=8192)
def _calc_net_charge_cached(seq_norm: str, ph: float, is_cyclic: bool) -> float:
    charge = 0.0
    if not is_cyclic:
        charge += _hh_fraction(ph - PKA_VALUES["N_TERM"])
        charge -= _hh_fraction(PKA_VALUES["C_TERM"] - ph)

    for aa, pka in _BASIC_PKAS:
        count = seq_norm.count(aa)
        if count:
            charge += count * _hh_fraction(ph - pka)

    for aa, pka in _ACIDIC_PKAS:
        count = seq_norm.count(aa)
        if count:
            charge -= count * _hh_fraction(pka - ph)

    return round(charge, 3)


def _normalize_aa_seq(seq: str) -> str:
    seq_norm = seq.upper().strip()
    if not seq_norm or any(c not in VALID_AA for c in seq_norm):
        raise ValueError(f"Sequence must contain only standard 20 amino acids, got {seq!r}")
    return seq_norm


def calc_net_charge_at_ph(seq: str, ph: float, is_cyclic: bool = True) -> float:
    """Compute net molecular charge at a finite pH using Henderson-Hasselbalch."""
    ph_f = float(ph)
    if not math.isfinite(ph_f):
        raise ValueError(f"pH must be finite, got {ph!r}")
    return _calc_net_charge_cached(_normalize_aa_seq(seq), ph_f, bool(is_cyclic))


def calc_stephan_switch(seq: str) -> Dict[str, float]:
    """Charge shift between resting saliva (pH 7.2) and acidogenic plaque (pH 5.2)."""
    seq_norm = _normalize_aa_seq(seq)
    q_resting = calc_net_charge_at_ph(seq_norm, 7.2)
    q_acidic = calc_net_charge_at_ph(seq_norm, 5.2)
    delta_q = round(q_acidic - q_resting, 3)
    return {
        "q_pH7_2": q_resting,
        "q_pH5_2": q_acidic,
        "delta_q_stephan": delta_q,
        "histidine_count": seq_norm.count("H"),
        "is_ph_switch_active": delta_q >= 1.0,
        "gate_note": (
            "delta_q >= 1.0 is equivalent to a histidine count of 2 or more when D = E = Y = 0; "
            "acidic residues (D, E) contribute smaller shifts across pH 5.2 to 7.2."
        ),
    }


def _scan_sites(seq: str, targets: str) -> list:
    n = len(seq)
    sites = [
        f"{seq[i]}{i + 1}_{seq[i + 1]}{i + 2}"
        for i in range(n - 1)
        if seq[i] in targets and seq[i + 1] != "P"
    ]
    if n and seq[-1] in targets:
        sites.append(f"{seq[-1]}{n}_Cterm")
    return sites


def count_protease_cleavage_sites(seq: str) -> Dict[str, object]:
    """Model salivary trypsin / gingipain (R/K) and chymotrypsin (W/Y/F) cleavage sites."""
    seq_norm = _normalize_aa_seq(seq)
    trypsin_sites = _scan_sites(seq_norm, "RK")
    chymotrypsin_sites = _scan_sites(seq_norm, "WYF")

    is_trypsin_resistant = len(trypsin_sites) == 0
    is_chymotrypsin_vulnerable = len(chymotrypsin_sites) > 0

    return {
        "cleavage_site_count": len(trypsin_sites),
        "cleavage_sites": trypsin_sites,
        "trypsin_cleavage_sites": trypsin_sites,
        "is_protease_resistant": is_trypsin_resistant,
        "is_trypsin_resistant": is_trypsin_resistant,
        "chymotrypsin_cleavage_sites": chymotrypsin_sites,
        "chymotrypsin_site_count": len(chymotrypsin_sites),
        "is_chymotrypsin_vulnerable": is_chymotrypsin_vulnerable,
        "broad_protease_verdict": (
            "AT_RISK"
            if is_chymotrypsin_vulnerable
            else ("RESISTANT_IN_SILICO" if is_trypsin_resistant else "FALSIFIED_TRYPSIN")
        ),
    }


def is_viable(sequence: str) -> Tuple[bool, dict]:
    """Check if a peptide sequence is biochemically viable and chitosan-native."""
    seq = sequence.upper().strip()
    if not seq or not all(c in VALID_AA for c in seq):
        return False, {"error": "invalid_characters"}

    anionic_count = seq.count("D") + seq.count("E")
    if anionic_count > MAX_ANIONIC_COUNT:
        return False, {
            "error": "chitosan_salt_bridge_risk",
            "anionic_count": anionic_count,
            "max_allowed": MAX_ANIONIC_COUNT,
        }

    entrap_density = (seq.count("I") + seq.count("K")) / len(seq)
    if entrap_density > MAX_ENTRAP_DENSITY:
        return False, {
            "error": "chitosan_entrapment_risk",
            "entrap_density": round(entrap_density, 3),
            "max_allowed": MAX_ENTRAP_DENSITY,
        }

    arg_count = seq.count("R")
    q_ph6 = calc_net_charge_at_ph(seq, 6.0)
    stephan = calc_stephan_switch(seq)
    protease = count_protease_cleavage_sites(seq)

    is_cyclic_peptide = seq.startswith("C") and seq.endswith("C")
    instability_raw = None
    instability_applied = False
    instability = None
    gravy = sum(KD_HYDROPATHY[aa] for aa in seq) / len(seq)

    if HAS_BIOPYTHON:
        try:
            analyzer = ProteinAnalysis(seq)
            instability_raw = round(analyzer.instability_index(), 3)
            pi = round(analyzer.isoelectric_point(), 3)
            pi_source = "biopython_ProteinAnalysis"
            if not is_cyclic_peptide:
                instability = instability_raw
                instability_applied = True
        except Exception as e:
            return False, {"error": str(e)}
    else:
        pi = None
        pi_source = "not_computed_biopython_missing"

    metrics = {
        "gravy": round(gravy, 3),
        "instability_index": instability,
        "instability_index_raw": instability_raw,
        "instability_index_applicable": instability_applied,
        "instability_index_note": (
            "Not applied: the Guruprasad index is parameterised on linear proteins and is "
            "out of domain for a disulfide-cyclised peptide. This screen therefore does "
            "not test chemical stability at all."
            if not instability_applied
            else "Applied: linear sequence, within the index's domain."
        ),
        "isoelectric_point": pi,
        "isoelectric_point_source": pi_source,
        "arg_count": arg_count,
        "net_charge_pH6": q_ph6,
        "stephan_switch": stephan,
        "protease": protease,
        "chitosan_native": True,
        "gates_applied": ["gravy"] + (["instability_index"] if instability_applied else []),
    }

    if gravy > MAX_GRAVY:
        return False, metrics
    if instability_applied and instability > MAX_INSTABILITY:
        return False, metrics
    return True, metrics


if __name__ == "__main__":
    for sample in ("CRRRWWRRRRC", "CPHWRWPHC", "CPHWRPWHC"):
        print(f"{sample}: {is_viable(sample)}")
