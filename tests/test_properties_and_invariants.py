"""Property-based regression tests (Hypothesis) and formal Z3 invariant proofs."""

from __future__ import annotations

import ast
import math
import random
from pathlib import Path
from typing import List

import numpy as np
import pytest
import z3
from hypothesis import assume, example, given, settings, strategies as st

import biophysics_engine as be
import falsification_engine as fe
import gtfb_orchestrator as go
import provenance as prov
import solubility_shield as ss
from vault import ContenderVault, STATUS_SURVIVED

REPO_ROOT = Path(__file__).resolve().parent.parent

VALID_AA_STR = "ACDEFGHIKLMNPQRSTVWY"
SEQ_ST = st.text(alphabet=VALID_AA_STR, min_size=1, max_size=24)
CYCLIC_SEQ_ST = st.text(alphabet=VALID_AA_STR, min_size=3, max_size=18).map(lambda s: f"C{s}C")
FINITE_COORD_ST = st.floats(min_value=-500.0, max_value=500.0, allow_nan=False, allow_infinity=False)


def _load_top_fn(rel: str, name: str):
    src = (REPO_ROOT / rel).read_text(encoding="utf-8")
    tree = ast.parse(src)
    ns = {"np": np, "numpy": np, "Path": Path, "Tuple": tuple, "List": list, "Dict": dict, "Any": object, "Optional": object}
    for node in tree.body:
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            try:
                exec(ast.unparse(node), ns)
            except Exception:
                pass
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            exec(ast.unparse(node), ns)
            return ns[name]
        if isinstance(node, ast.FunctionDef) and node.name.startswith("_"):
            try:
                exec(ast.unparse(node), ns)
            except Exception:
                pass
    raise AssertionError(f"Could not load {rel}:{name}")


# 1. Meeko glue pseudo-atom exclusion across all coordinate readers
@settings(max_examples=500, deadline=None)
@given(
    n_real=st.integers(min_value=1, max_value=8),
    glue_type=st.sampled_from(["G", "G0", "G1", "G2", "G3"]),
    hyd_type=st.sampled_from(["H", "HD", "HS"]),
    coords=st.lists(
        st.tuples(
            st.floats(-200.0, 200.0, allow_nan=False, allow_infinity=False),
            st.floats(-200.0, 200.0, allow_nan=False, allow_infinity=False),
            st.floats(-200.0, 200.0, allow_nan=False, allow_infinity=False),
        ),
        min_size=1,
        max_size=8,
    ),
)
@example(n_real=2, glue_type="G1", hyd_type="HS", coords=[(1.0, 2.0, 3.0), (4.0, 5.0, 6.0)])
def test_prop_glue_atom_exclusion(tmp_path_factory, n_real, glue_type, hyd_type, coords):
    d = tmp_path_factory.mktemp("glue")
    p = d / "ligand.pdbqt"
    lines = ["MODEL        1"]
    used_coords = coords[:n_real]
    serial = 1
    expected = []
    for i, (x, y, z) in enumerate(used_coords):
        aname = "CG0" if i == 0 else "CA"
        lines.append(
            f"ATOM  {serial:5d}  {aname:<4s}CYS A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 C "
        )
        expected.append((round(x, 3), round(y, 3), round(z, 3)))
        serial += 1
    lines.append(
        f"ATOM  {serial:5d}  {hyd_type:<4s}CYS A   1     800.000 800.000 800.000  1.00  0.00     0.000 {hyd_type:<2s}"
    )
    serial += 1
    lines.append(
        f"ATOM  {serial:5d}  CG0 CYS A   1     900.000 900.000 900.000  1.00  0.00     0.000 {glue_type:<2s}"
    )
    lines.append("ENDMDL")
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")

    be_coords, _ = be.parse_pdbqt_heavy_atoms(p)
    assert len(be_coords) == len(expected)
    assert not np.any(np.isclose(be_coords, 900.0))
    assert not np.any(np.isclose(be_coords, 800.0))

    cpn_fn = _load_top_fn("scripts/compute_paper_numbers.py", "pdbqt_best_mode")
    cpn_out = cpn_fn(p)
    assert len(cpn_out) == len(expected)
    assert all(pt[0] in ("CG0", "CA") for pt in cpn_out)

    cpn_mode_fn = _load_top_fn("scripts/compute_paper_numbers.py", "pdbqt_mode")
    cpn_mode_out = cpn_mode_fn(p, 1)
    assert len(cpn_mode_out) == len(expected)
    assert all(pt[0] in ("CG0", "CA") for pt in cpn_mode_out)


# 2. Permutation p-value identity: (k + 1) / (n + 1)
@settings(max_examples=500, deadline=None)
@given(
    lead_a=st.floats(-30.0, 30.0, allow_nan=False, allow_infinity=False),
    lead_b=st.floats(-30.0, 30.0, allow_nan=False, allow_infinity=False),
    nulls=st.lists(st.floats(-30.0, 30.0, allow_nan=False, allow_infinity=False), min_size=1, max_size=120),
    perm_seed=st.integers(0, 10000),
)
@example(lead_a=-8.191, lead_b=-7.500, nulls=[-8.343] * 23 + [-7.800] * 16, perm_seed=42)
def test_prop_permutation_p_value_identities(lead_a, lead_b, nulls, perm_seed):
    def perm_p(lead: float, arr: List[float]) -> float:
        k = sum(1 for v in arr if v <= lead)
        return (k + 1) / (len(arr) + 1)

    n = len(nulls)
    k_a = sum(1 for v in nulls if v <= lead_a)
    p_a = perm_p(lead_a, nulls)
    assert 0.0 < p_a <= 1.0
    assert (1.0 / (n + 1)) <= p_a <= 1.0

    shuffled = list(nulls)
    random.Random(perm_seed).shuffle(shuffled)
    assert perm_p(lead_a, shuffled) == p_a

    if lead_a <= lead_b:
        assert perm_p(lead_a, nulls) <= perm_p(lead_b, nulls)
    if k_a < n:
        assert p_a > (k_a / n)


# 3. Symmetry-corrected RMSD (Hungarian + Kabsch)
def _random_so3(rng: random.Random) -> np.ndarray:
    mat = np.array([[rng.gauss(0.0, 1.0) for _ in range(3)] for _ in range(3)], dtype=float)
    q, r = np.linalg.qr(mat)
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1.0
    return q


@settings(max_examples=500, deadline=None)
@given(
    n_atoms=st.integers(min_value=3, max_value=10),
    seed=st.integers(min_value=0, max_value=100000),
)
@example(n_atoms=5, seed=42)
def test_prop_symmetry_corrected_rmsd_invariants(n_atoms, seed):
    rng = random.Random(seed)
    elems_pool = ["C", "N", "O", "S"]
    elems = [rng.choice(elems_pool) for _ in range(n_atoms)]
    x = np.array([[rng.uniform(-20.0, 20.0) for _ in range(3)] for _ in range(n_atoms)], dtype=float)
    y = np.array([[rng.uniform(-20.0, 20.0) for _ in range(3)] for _ in range(n_atoms)], dtype=float)
    z = np.array([[rng.uniform(-20.0, 20.0) for _ in range(3)] for _ in range(n_atoms)], dtype=float)

    # In-place Hungarian metric checks
    d_xx = be.compute_symmetry_corrected_rmsd(x, x, elems, elems, align_kabsch=False)
    d_xy = be.compute_symmetry_corrected_rmsd(x, y, elems, elems, align_kabsch=False)
    d_yx = be.compute_symmetry_corrected_rmsd(y, x, elems, elems, align_kabsch=False)
    d_yz = be.compute_symmetry_corrected_rmsd(y, z, elems, elems, align_kabsch=False)
    d_xz = be.compute_symmetry_corrected_rmsd(x, z, elems, elems, align_kabsch=False)

    assert d_xx == 0.0
    assert d_xy >= 0.0
    assert abs(d_xy - d_yx) < 1e-9
    assert d_xz <= d_xy + d_yz + 1e-8

    idx_perm = list(range(n_atoms))
    rng.shuffle(idx_perm)
    x_perm = x[idx_perm]
    elems_perm = [elems[i] for i in idx_perm]
    assert be.compute_symmetry_corrected_rmsd(x, x_perm, elems, elems_perm, align_kabsch=False) < 1e-10

    # Kabsch + Hungarian rigid invariance
    rot = _random_so3(rng)
    trans = np.array([rng.uniform(-50.0, 50.0) for _ in range(3)], dtype=float)
    x_rigid = x @ rot.T + trans
    assert be.compute_symmetry_corrected_rmsd(x, x, elems, elems, align_kabsch=True) < 1e-10
    assert be.compute_symmetry_corrected_rmsd(x, x_rigid, elems, elems, align_kabsch=True) < 1e-6
    assert be.compute_symmetry_corrected_rmsd(x, x_perm, elems, elems_perm, align_kabsch=True) < 1e-6


# 4. Provenance RunSpec & audit invariants
@settings(max_examples=500, deadline=None)
@given(
    target_a=st.text(alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_", min_size=2, max_size=10),
    target_b=st.text(alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_", min_size=2, max_size=10),
    seed_a=st.one_of(st.none(), st.integers(1, 10000)),
    seed_b=st.one_of(st.none(), st.integers(1, 10000)),
    exh_a=st.integers(1, 32),
    cx=FINITE_COORD_ST,
    prot_a=st.sampled_from(["neutral", "acidic"]),
    prot_b=st.sampled_from(["neutral", "acidic"]),
)
def test_prop_runspec_collision_resistance_and_determinism(
    target_a, target_b, seed_a, seed_b, exh_a, cx, prot_a, prot_b
):
    s1 = prov.RunSpec(
        target=target_a, ligand_id="LIG", receptor_digest="a" * 32, ligand_digest="b" * 32,
        box_center=(cx, -0.0, 10.0), box_size=(28.0, 28.0, 28.0),
        exhaustiveness=exh_a, seed=seed_a, protonation=prot_a,
    )
    s1_negzero = prov.RunSpec(
        target=target_a, ligand_id="LIG", receptor_digest="a" * 32, ligand_digest="b" * 32,
        box_center=(cx, 0.0, 10.0), box_size=(28.0, 28.0, 28.0),
        exhaustiveness=exh_a, seed=seed_a, protonation=prot_a,
    )
    assert s1.spec_id() == s1_negzero.spec_id()
    assert s1.canonical_name() == s1_negzero.canonical_name()

    s2 = prov.RunSpec(
        target=target_b, ligand_id="LIG", receptor_digest="a" * 32, ligand_digest="b" * 32,
        box_center=(cx, 0.0, 10.0), box_size=(28.0, 28.0, 28.0),
        exhaustiveness=exh_a, seed=seed_b, protonation=prot_b,
    )
    if (target_a, seed_a, prot_a) != (target_b, seed_b, prot_b):
        assert s1.spec_id() != s2.spec_id()
        assert s1.canonical_name() != s2.canonical_name()


def test_runspec_rejects_traversal_and_nonfinite_and_trailing_stamp(tmp_path):
    with pytest.raises(ValueError):
        prov.RunSpec("../evil", "LIG", "a" * 32, "b" * 32, (0, 0, 0), (28, 28, 28), 8)
    with pytest.raises(ValueError):
        prov.RunSpec("3AIC", "LIG", "a" * 32, "b" * 32, (float("nan"), 0, 0), (28, 28, 28), 8)
    with pytest.raises(ValueError):
        prov.RunSpec("3AIC", "LIG", "a" * 32, "b" * 32, (0, 0, 0), (-28, 28, 28), 8)
    with pytest.raises(ValueError):
        prov.RunSpec("3AIC", "LIG", "a" * 32, "b" * 32, (0, 0, 0), (28, 28, 28), -5)
    with pytest.raises(ValueError):
        prov.RunSpec("3AIC", "LIG", "a" * 32, "b" * 32, (0, 0, 0), (28, 28, 28), 8, seed=True)
    with pytest.raises(ValueError):
        prov.RunSpec("   ", "LIG", "a" * 32, "b" * 32, (0, 0, 0), (28, 28, 28), 8)

    spec = prov.RunSpec("3AIC", "LIG", "a" * 32, "b" * 32, (1.0, 2.0, 3.0), (28.0, 28.0, 28.0), 8)
    p1 = spec.result_path(tmp_path)
    p2 = tmp_path / "other.pdbqt"
    line_a = "ATOM      1  CA  CYS A   1       1.000   2.000   0.000  1.00  0.00     0.000 C \n"
    line_b = "ATOM      2  N   CYS A   1       4.000   5.000   6.000  1.00  0.00     0.000 N \n"
    body = f"MODEL 1\n{line_a}{line_b}ENDMDL\n"
    p1.write_text(body, encoding="utf-8")
    p2.write_text(body, encoding="utf-8")

    # Reserve refuses silent overwrite
    with pytest.raises(prov.ResultPathExists):
        prov.reserve_result_path(p1, overwrite=False)

    # Appending forged REMARK PROVENANCE after ATOM must NOT satisfy header read_record
    p2.write_text(body + "REMARK PROVENANCE RUN_ID forged123\n", encoding="utf-8")
    assert prov.read_record(p2) is None
    rep = prov.audit([p1, p2])
    assert len(rep["findings"]) == 1
    assert rep["findings"][0]["kind"] == "unprovenanced"

    # Distinct run_ids with same coordinates -> contradiction
    prov.stamp(p1, prov.build_record(spec, ["vina"], run_id="runA", written_path=p1), sidecar=False)
    prov.stamp(p2, prov.build_record(spec, ["vina"], run_id="runB", written_path=p2), sidecar=False)
    rep2 = prov.audit([p1, p2])
    assert any(g["kind"] == "contradiction" for g in rep2["findings"])

    # Canonical coordinate normalization catches -0.000 & reordered atom clones
    p3 = tmp_path / "clone_reordered.pdbqt"
    p3.write_text(
        "REMARK PROVENANCE RUN_ID runC\nMODEL 1\n"
        + line_b
        + line_a.replace("  0.000", " -0.000")
        + "ENDMDL\n",
        encoding="utf-8",
    )
    rep3 = prov.audit([p1, p3])
    assert any(g["kind"] == "contradiction" for g in rep3["findings"])

    # Empty RUN_ID is treated as unprovenanced (no IndexError in CLI / no soft pass)
    p4 = tmp_path / "empty_rid1.pdbqt"
    p5 = tmp_path / "empty_rid2.pdbqt"
    p4.write_text("REMARK PROVENANCE RUN_ID \n" + body, encoding="utf-8")
    p5.write_text("REMARK PROVENANCE RUN_ID   \n" + body, encoding="utf-8")
    rep4 = prov.audit([p4, p5])
    assert rep4["findings"][0]["kind"] == "unprovenanced"

    # Broken symlink does not crash audit()
    broken = tmp_path / "broken_link.pdbqt"
    broken.symlink_to(tmp_path / "does_not_exist.pdbqt")
    rep5 = prov.audit([p1, broken])
    assert any(g["kind"] == "unreadable" for g in rep5["findings"])


# 5. solubility_shield & Henderson-Hasselbalch charge invariants
@settings(max_examples=500, deadline=None)
@given(
    seq=SEQ_ST,
    ph1=st.floats(-500.0, 500.0, allow_nan=False, allow_infinity=False),
    ph2=st.floats(-500.0, 500.0, allow_nan=False, allow_infinity=False),
    is_cyclic=st.booleans(),
)
@example(seq="cahwrpwhc", ph1=-500.0, ph2=500.0, is_cyclic=True)
def test_prop_solubility_shield_invariants(seq, ph1, ph2, is_cyclic):
    low, high = (ph1, ph2) if ph1 <= ph2 else (ph2, ph1)
    q_low = ss.calc_net_charge_at_ph(seq, low, is_cyclic=is_cyclic)
    q_high = ss.calc_net_charge_at_ph(seq, high, is_cyclic=is_cyclic)
    assert q_low >= q_high

    sw = ss.calc_stephan_switch(seq)
    sw_lower = ss.calc_stephan_switch(f"  {seq.lower()}  ")
    assert sw["delta_q_stephan"] >= 0.0
    assert sw["histidine_count"] == sw_lower["histidine_count"] == seq.upper().count("H")

    # GRAVY bounded in [-4.5, +4.5] when computed cleanly
    gravy = sum(ss.KD_HYDROPATHY[c] for c in seq.upper()) / len(seq)
    assert -4.5 <= gravy <= 4.5

    # Proline shielding: replacing non-P residue immediately after R/K with P removes cleavage
    p_orig = ss.count_protease_cleavage_sites(seq)["cleavage_site_count"]
    shielded = "".join(
        "P" if (i > 0 and seq[i - 1] in ("R", "K") and seq[i] not in ("R", "K", "P")) else c
        for i, c in enumerate(seq)
    )
    assert ss.count_protease_cleavage_sites(shielded)["cleavage_site_count"] <= p_orig


# 6. Gate honesty invariant
@settings(max_examples=500, deadline=None)
@given(
    vina=st.one_of(st.none(), st.just(float("nan")), st.floats(-15.0, 5.0)),
    ddg=st.one_of(st.none(), st.just(float("nan")), st.floats(-5.0, 5.0)),
    ss_d=st.one_of(st.none(), st.just(float("nan")), st.floats(0.0, 5.0)),
    q60=st.one_of(st.just(float("nan")), st.floats(-5.0, 12.0)),
    dq=st.one_of(st.just(float("nan")), st.floats(-2.0, 5.0)),
    prot=st.integers(0, 8),
)
@example(vina=float("nan"), ddg=float("nan"), ss_d=float("nan"), q60=float("nan"), dq=float("nan"), prot=0)
def test_prop_gate_honesty_invariant(vina, ddg, ss_d, q60, dq, prot):
    res = go.falsify_and_rank_node({
        "contenders": [{
            "sequence": "CAHWRPWHC", "vina_3aic_kcal": vina, "selectivity_ddg": ddg,
            "ss_bond_angstrom": ss_d, "q_ph60": q60, "delta_q_stephan": dq, "protease_sites": prot,
        }]
    })["contenders"][0]
    all_ok = (
        ss_d is not None and math.isfinite(ss_d) and 1.95 <= ss_d <= 2.25
        and math.isfinite(q60) and q60 <= ss.MAX_DONNAN_CHARGE_PH6
        and math.isfinite(dq) and dq >= 1.0
        and prot == 0
        and ddg is not None and math.isfinite(ddg) and ddg <= -0.80
        and vina is not None and math.isfinite(vina) and vina <= -7.50
    )
    if not all_ok:
        assert res["falsification_status"] != STATUS_SURVIVED
        assert res["pareto_rank"] != 1

    # Verify FalsificationEngine gates never report PASSED_IN_SILICO when boolean is False,
    # and un-benchmarked sequences never fabricate CPHWRPWHC docking affinities.
    engine = fe.FalsificationEngine()
    for seq in ("CRRRWWRRRRC", "CYYYYYYYC"):
        audit = engine.run_falsification_audit(seq)
        for g in audit["gates"].values():
            flag = g.get("lead_passed", g.get("passed", False))
            if not flag:
                assert g.get("classification") != "PASSED_IN_SILICO"
    unknown_g2 = engine.run_falsification_audit("CYYYYYYYC")["gates"]["gate2_offtarget_selectivity"]
    assert unknown_g2["lead_passed"] is False
    assert unknown_g2["lead_selectivity"] is None
    assert unknown_g2["classification"] == "MISSING_DOCKING_DATA"


# 7. REMARK 2 RESOLUTION parser robustness
@settings(max_examples=500, deadline=None)
@given(
    res=st.decimals(min_value="0.50", max_value="6.50", places=2),
    pad_left=st.text(alphabet=" ", min_size=1, max_size=6),
    pad_mid=st.text(alphabet=" ", min_size=1, max_size=6),
    lower=st.booleans(),
)
@example(res="2.50", pad_left="   ", pad_mid="   ", lower=False)
def test_prop_remark2_resolution_parser(res, pad_left, pad_mid, lower):
    line = f"REMARK{pad_left}2 RESOLUTION.{pad_mid}{res} ANGSTROMS."
    if lower:
        line = line.lower()
    header = "REMARK   2\n" + line + "\nREMARK   2 RESOLUTION. NOT APPLICABLE.\n"
    parsed = prov.parse_remark2_resolution(header)
    assert parsed == pytest.approx(float(res))
    assert prov.parse_remark2_resolution("ATOM      1  N   GLY A   1       1.000   2.000   3.000\n") is None


# 8. Disulfide geometry gate in ContenderVault
@settings(max_examples=500, deadline=None)
@given(
    ss_val=st.one_of(
        st.just(float("nan")),
        st.just(float("inf")),
        st.just(float("-inf")),
        st.floats(-10.0, 10.0),
    )
)
@example(ss_val=float("nan"))
@example(ss_val=float("inf"))
@example(ss_val=float("-inf"))
def test_prop_disulfide_geometry_gate(tmp_path_factory, ss_val):
    d = tmp_path_factory.mktemp("vault_ss")
    v = ContenderVault(db_path=d / "v.sqlite", ledger_csv=d / "v.csv")
    row = {
        "contender_id": "test_c1", "sequence": "CAHWRPWHC", "generation": 1, "heavy_atoms": 84,
        "vina_3aic_kcal": -8.1, "vinardo_3aic_kcal": -5.0, "ligand_efficiency": 0.1,
        "vina_1smd_kcal": -7.2, "selectivity_ddg": -0.9, "openmm_relaxed_kj": -1000.0,
        "ss_bond_angstrom": ss_val, "q_ph72": 0.4, "q_ph60": 2.0, "q_ph52": 2.1,
        "delta_q_stephan": 1.6, "protease_sites": 0, "pareto_rank": 1,
        "falsification_status": "CORROBORATED", "pose_sha256": "abc",
    }
    v.add_contender(row)
    saved = v.get_contender("test_c1")
    assert saved is not None
    if not math.isfinite(ss_val) or not (1.95 <= ss_val <= 2.25):
        assert saved["falsification_status"] == "FALSIFIED_BROKEN_DISULFIDE"
        assert saved["pareto_rank"] == 3
    else:
        assert saved["falsification_status"] == "CORROBORATED"
        assert saved["pareto_rank"] == 1


# 9. Formal Z3 proofs across arithmetic and gate invariants
def test_z3_formal_invariants():
    # A. Permutation p = (k + 1) / (n + 1): 0 < p <= 1 and strictly > k / n when k < n
    k, n = z3.Ints("k n")
    s1 = z3.Solver()
    s1.add(n >= 1, k >= 0, k <= n)
    p = z3.ToReal(k + 1) / z3.ToReal(n + 1)
    # Try to find counterexample to: p > 0 and p <= 1 and (k < n => p > k/n)
    s1.add(z3.Or(p <= 0, p > 1, z3.And(k < n, p <= z3.ToReal(k) / z3.ToReal(n))))
    assert s1.check() == z3.unsat, f"Counterexample found: {s1.model()}"

    # B. Stephan switch histidine threshold: for H >= 0 with D = E = Y = 0,
    # exact 0.809 * H >= 1.0 iff H >= 2. (Acidic E contributes +0.100/residue, so
    # without D = E = 0, CAEEAPWHC achieves delta_q = 1.008 with only H = 1.)
    h, d, e, y = z3.Ints("h d e y")
    s2 = z3.Solver()
    s2.add(h >= 0, d == 0, e == 0, y == 0)
    dq = z3.RealVal("0.809") * z3.ToReal(h)
    s2.add((dq >= 1) != (h >= 2))
    assert s2.check() == z3.unsat, f"Counterexample found: {s2.model()}"
    # Empirical boundary check for acidic Glu contribution: H=1, E=2 exceeds 1.0
    acidic_sw = ss.calc_stephan_switch("CAEEAPWHC")
    assert acidic_sw["histidine_count"] == 1 and acidic_sw["is_ph_switch_active"] is True

    # C. Disulfide gate [1.95, 2.25] complements disjointness and non-emptiness
    ss_d = z3.Real("ss_d")
    s3 = z3.Solver()
    accepted = z3.And(ss_d >= z3.RealVal("1.95"), ss_d <= z3.RealVal("2.25"))
    rejected = z3.Or(ss_d < z3.RealVal("1.95"), ss_d > z3.RealVal("2.25"))
    s3.add(accepted == rejected)
    assert s3.check() == z3.unsat


def test_redteam_regressions_edge_cases(tmp_path):
    # 1. solubility_shield rejects empty and non-AA strings cleanly
    for bad_seq in ("", "CXYZ123C"):
        with pytest.raises(ValueError):
            ss.calc_net_charge_at_ph(bad_seq, 7.0)
        with pytest.raises(ValueError):
            ss.calc_stephan_switch(bad_seq)
        with pytest.raises(ValueError):
            ss.count_protease_cleavage_sites(bad_seq)

    # 2. vault handles openmm_relaxed_kj=None cleanly and rejects NaN ints & string reals
    v = ContenderVault(db_path=tmp_path / "rt.sqlite", ledger_csv=tmp_path / "rt.csv")
    base = {
        "contender_id": "rt_ok", "sequence": "CAHWRPWHC", "generation": 1, "heavy_atoms": 84,
        "vina_3aic_kcal": -8.1, "vinardo_3aic_kcal": -5.0, "ligand_efficiency": 0.1,
        "vina_1smd_kcal": -7.2, "selectivity_ddg": -0.9, "openmm_relaxed_kj": None,
        "ss_bond_angstrom": 2.05, "q_ph72": 0.4, "q_ph60": 2.0, "q_ph52": 2.1,
        "delta_q_stephan": 1.6, "protease_sites": 0, "pareto_rank": 1,
        "falsification_status": "CORROBORATED", "pose_sha256": "abc",
    }
    base_snapshot = dict(base)
    v.add_contender(base)
    assert base == base_snapshot  # add_contender does not mutate caller dict
    saved_ok = v.get_contender("rt_ok")
    assert saved_ok["falsification_status"] == "CORROBORATED"
    assert saved_ok["openmm_relaxed_kj"] is None

    nan_int = dict(base, contender_id="rt_nan_gen", generation=float("nan"))
    v.add_contender(nan_int)
    assert v.get_contender("rt_nan_gen")["falsification_status"] == "EVALUATION_ERROR"

    for bad_om in (float("nan"), float("inf"), float("-inf"), True, "bad"):
        with pytest.raises(ValueError):
            v.add_contender(dict(base, contender_id="rt_bad_om", openmm_relaxed_kj=bad_om))

    with pytest.raises(ValueError):
        v.add_contender(dict(base, contender_id="rt_bad_str", vina_3aic_kcal="bad"))

    # 3. orchestrator rejects omitted q_ph60/protease_sites and negative protease_sites
    missing_q60 = go.falsify_and_rank_node({
        "contenders": [{
            "sequence": "CAHWRPWHC", "vina_3aic_kcal": -8.5, "selectivity_ddg": -1.2,
            "ss_bond_angstrom": 2.05, "delta_q_stephan": 1.6,
        }]
    })["contenders"][0]
    assert missing_q60["falsification_status"] != STATUS_SURVIVED

    neg_prot = go.falsify_and_rank_node({
        "contenders": [{
            "sequence": "CAHWRPWHC", "vina_3aic_kcal": -8.5, "selectivity_ddg": -1.2,
            "ss_bond_angstrom": 2.05, "q_ph60": 2.0, "delta_q_stephan": 1.6, "protease_sites": -5,
        }]
    })["contenders"][0]
    assert neg_prot["falsification_status"] != STATUS_SURVIVED

    # 4. biophysics_engine validates shapes/elements and matches subset centroids for Na != Nb
    with pytest.raises(ValueError):
        be.compute_symmetry_corrected_rmsd([[0, 0], [1, 1]], [[0, 0], [1, 1]], ["C", "C"], ["C", "C"])
    with pytest.raises(ValueError):
        be.compute_symmetry_corrected_rmsd([[0, 0, 0], [1, 0, 0]], [[0, 0, 0], [1, 0, 0]], ["C"], ["C"])

    tri = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    tri_plus_outlier = np.vstack([tri, [100.0, 100.0, 100.0]])
    assert be.compute_symmetry_corrected_rmsd(tri, tri_plus_outlier, ["C", "N", "O"], ["C", "N", "O", "S"], align_kabsch=True) < 1e-9

    # 5. parse_remark2_resolution handles missing paths and omitted ANGSTROM safely
    assert prov.parse_remark2_resolution(tmp_path / "missing.pdb") is None
    assert prov.parse_remark2_resolution("REMARK   2 RESOLUTION.  1.50\n") == pytest.approx(1.50)

    # 6. Callers handle invalid-character sequences without crashing
    import foundry_manager as fm
    bad_pre = fm.precheck_sequence("CAHX")
    assert bad_pre["precheck_passed"] is False and bad_pre["valid"] is False
    bad_fe = fe.FalsificationEngine().evaluate_biophysics("CAHX")
    assert bad_fe["is_viable"] is False and bad_fe["ph_switch_active"] is False
    bad_orch = go.evaluate_solubility_node({"contenders": [{"sequence": "CAHX", "generation": 1}]})["contenders"][0]
    assert bad_orch["falsification_status"] == "EVALUATION_ERROR"


@settings(max_examples=500, deadline=None)
@given(
    om_val=st.one_of(
        st.none(),
        st.just(float("nan")),
        st.just(float("inf")),
        st.just(float("-inf")),
        st.floats(-5000.0, 5000.0),
    ),
    use_legacy_notnull=st.booleans(),
)
@example(om_val=None, use_legacy_notnull=True)
@example(om_val=float("nan"), use_legacy_notnull=False)
def test_prop_vault_openmm_null_and_nonfinite(tmp_path_factory, om_val, use_legacy_notnull):
    import sqlite3

    d = tmp_path_factory.mktemp("vault_om")
    db_path = d / "legacy.sqlite"
    if use_legacy_notnull:
        # Pre-seed legacy schema with NOT NULL on openmm_relaxed_kj to test safe migration
        with sqlite3.connect(db_path) as conn:
            conn.executescript(
                ContenderVault(d / "dummy.sqlite")._contenders_table_sql("contenders").replace(
                    "openmm_relaxed_kj REAL,", "openmm_relaxed_kj REAL NOT NULL,"
                )
            )
    v = ContenderVault(db_path=db_path, ledger_csv=d / "legacy.csv")
    row = {
        "contender_id": "om_c1", "sequence": "CAHWRPWHC", "generation": 1, "heavy_atoms": 84,
        "vina_3aic_kcal": -8.1, "vinardo_3aic_kcal": -5.0, "ligand_efficiency": 0.1,
        "vina_1smd_kcal": -7.2, "selectivity_ddg": -0.9, "openmm_relaxed_kj": om_val,
        "ss_bond_angstrom": 2.05, "q_ph72": 0.4, "q_ph60": 2.0, "q_ph52": 2.1,
        "delta_q_stephan": 1.6, "protease_sites": 0, "pareto_rank": 1,
        "falsification_status": "CORROBORATED", "pose_sha256": "abc",
    }
    if om_val is None:
        v.add_contender(row)
        saved = v.get_contender("om_c1")
        assert saved is not None
        assert saved["openmm_relaxed_kj"] is None
        assert saved["falsification_status"] == "CORROBORATED"
    elif not math.isfinite(om_val):
        with pytest.raises(ValueError):
            v.add_contender(row)
    else:
        v.add_contender(row)
        saved = v.get_contender("om_c1")
        assert saved is not None
        assert saved["openmm_relaxed_kj"] == pytest.approx(om_val)


def test_p0_classifier_csv_upsert_and_no_hardcoded_binaries_or_benchmarks(tmp_path, monkeypatch):
    import csv
    import json
    import sqlite3
    import importlib.util
    from vault import classify_contender

    # 1. Unified classifier: strict -7.50 affinity cutoff & SURVIVED_ALL_GATES
    assert classify_contender(-7.50, -0.80, 2.05, 2.0, 1.6, 0) == (STATUS_SURVIVED, 1)
    assert classify_contender(-7.49, -0.80, 2.05, 2.0, 1.6, 0) == ("SUBTHRESHOLD_AFFINITY", 2)
    assert classify_contender(-8.00, -0.79, 2.05, 2.0, 1.6, 0) == ("FALSIFIED_AMYLASE_CROSSREACTIVITY", 2)

    # 2. Vault add_contender upsert does not duplicate CSV rows
    db_path = tmp_path / "upsert.sqlite"
    csv_path = tmp_path / "upsert.csv"
    v = ContenderVault(db_path=db_path, ledger_csv=csv_path)
    base = {
        "contender_id": "up_1", "sequence": "CAHWRPWHC", "generation": 1, "heavy_atoms": 84,
        "vina_3aic_kcal": -8.1, "vinardo_3aic_kcal": -5.0, "ligand_efficiency": 0.1,
        "vina_1smd_kcal": -7.2, "selectivity_ddg": -0.9, "openmm_relaxed_kj": None,
        "ss_bond_angstrom": 2.05, "q_ph72": 0.4, "q_ph60": 2.0, "q_ph52": 2.1,
        "delta_q_stephan": 1.6, "protease_sites": 0, "pareto_rank": 1,
        "falsification_status": STATUS_SURVIVED, "pose_sha256": "abc",
    }
    v.add_contender(base)
    v.add_contender(dict(base, vina_3aic_kcal=-8.3))
    assert v.get_count() == 1
    with csv_path.open(newline="", encoding="utf-8") as fh:
        csv_rows = list(csv.DictReader(fh))
    assert len(csv_rows) == 1
    assert float(csv_rows[0]["vina_3aic_kcal"]) == pytest.approx(-8.3)

    # 3. 39 scrambled permutations in falsification_benchmark.json match SQLite real 1SMD scores
    fb = json.loads((REPO_ROOT / "demo_data" / "results" / "falsification_benchmark.json").read_text(encoding="utf-8"))
    conn = sqlite3.connect(f"file:{REPO_ROOT / 'data' / 'foundry_contenders.sqlite'}?mode=ro", uri=True)
    db_1smd = dict(
        conn.execute(
            "SELECT contender_id, vina_1smd_kcal FROM contenders WHERE falsification_status = 'SCRAMBLED_NULL_CONTROL'"
        ).fetchall()
    )
    conn.close()
    perms = fb["scrambled_null_test"]["permutations"]
    assert len(perms) == 39
    assert not all(p["vina_1smd_kcal"] == -7.0 for p in perms)
    for p in perms:
        assert p["vina_1smd_kcal"] == pytest.approx(db_1smd[p["contender_id"]])

    # 4. Production python files contain no hardcoded /usr/bin/vina or world-shared /tmp/foundry_* paths
    for py_path in list(REPO_ROOT.glob("*.py")) + list((REPO_ROOT / "scripts").glob("*.py")):
        txt = py_path.read_text(encoding="utf-8")
        assert "/usr/bin/vina" not in txt, f"Hardcoded /usr/bin/vina in {py_path.name}"
        assert "/tmp/foundry_" not in txt, f"Shared /tmp dir in {py_path.name}"

    # 5. Disproof script fails cleanly to NOT_COMPUTED instead of substituting fallback literals
    spec = importlib.util.spec_from_file_location(
        "disproof_p0", str(REPO_ROOT / "scripts" / "run_exhaustive_disproof.py")
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod._read_vina_score(tmp_path / "missing.pdbqt") is None
    monkeypatch.setattr(mod, "_query_vault_affinity", lambda seq: None)
    assert mod.evaluate_angle9_lysozyme_counter_screen()["classification"] == "NOT_COMPUTED"
    assert mod.evaluate_angle10_linear_control()["classification"] == "NOT_COMPUTED"
