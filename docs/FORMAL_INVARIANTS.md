# Formal Invariants, Proofs, and Property-Based Verification

This document catalogs the mathematical, biophysical, security, and scientific-integrity invariants enforced across the DrNemo Caries Foundry codebase, together with their Z3 SMT proofs, Hypothesis property suites (`tests/test_properties_and_invariants.py`, 500 examples per property), and real defects uncovered during verification and independent adversarial red-team review.

## 1. Permutation Test Estimator Invariant

* **Formula:** `p = (k + 1) / (n + 1)` where `n >= 1` is the scrambled null battery size and `0 <= k <= n` is the count of scrambled draws with score `<= lead`.
* **Z3 Proof (`test_z3_formal_invariants`, `unsat`):**
  * Strictly positive and bounded: `0 < p <= 1` for all `n >= 1`, `0 <= k <= n`.
  * Conservative over the raw proportion whenever `k < n`: `(k + 1) / (n + 1) > k / n`.
* **Hypothesis Properties (`test_prop_permutation_p_value_identities`):**
  * Permutation invariance under arbitrary list shuffles.
  * Monotonicity with respect to lead score: `lead_a <= lead_b => p(lead_a) <= p(lead_b)`.
  * Lower bound: `1 / (n + 1) <= p <= 1`.
* **Empirical Grounding:** For `CAHWRPWHC` (`n = 39`, `k = 23`), `(23 + 1) / (39 + 1) = 0.600` rather than the naive ratio `23 / 39 = 0.5897`.

## 2. Glue-Atom & Hydrogen Exclusion Invariant

* **Rule:** AutoDock/Meeko macrocycle glue pseudo-atoms (`{"G", "G0", "G1", "G2", "G3"}`) and hydrogens (`{"H", "HD", "HS"}`) must never be counted as heavy atoms or enter element-matched RMSD / clash / closest-atom metrics. Real atoms named `CG0` with element carbon (`C`) are retained.
* **Counterexamples Found & Fixed:**
  * `scripts/compute_paper_numbers.py` (`pdbqt_best_mode` and `pdbqt_mode`) and `scripts/run_real_campaign.py` (`parse_heavy_atoms_pdbqt`) previously missed `G1..G3`, column-77 `G` types (`line[76:79]`), or `HS` hydrogens.
  * Fix: Unified exclusion across `biophysics_engine.parse_pdbqt_heavy_atoms`, `compute_paper_numbers.pdbqt_best_mode` / `pdbqt_mode`, and `run_real_campaign.parse_heavy_atoms_pdbqt`, pinned in `test_prop_glue_atom_exclusion`.

## 3. Element-Matched RMSD Metric & SE(3) Alignment Invariants

* **Naming:** this metric minimises over element-preserving pairings, which is the
  definition given below. It is not a graph-symmetry correction, whose pairings are a
  subset of these, so it returns a lower bound on the symmetry-corrected RMSD. The
  function is still named `compute_symmetry_corrected_rmsd`; the identifier is wrong and
  is left unchanged here because renaming it touches a test module that cannot be
  collected in every environment.

* **Definition (`biophysics_engine.compute_symmetry_corrected_rmsd`):** Minimum-cost element-preserving Hungarian assignment (`scipy.optimize.linear_sum_assignment`), optionally preceded by iterative proper `SO(3)` Kabsch refinement (`det(R) = +1`, `_kabsch_rotation`) seeded from identity plus the 4 proper principal-axis sign frames, centering on matched subset `(ia, ib)` centroids per iteration.
* **Verified Properties (`test_prop_symmetry_corrected_rmsd_invariants`):**
  * Non-negativity (`rmsd >= 0`).
  * Permutation invariance for fixed coordinates (`align_kabsch=False`): shuffling atom order within equal-multiset structures yields `rmsd == 0` within floating tolerance (`< 1e-9`).
  * Triangle inequality (`align_kabsch=False`): `d(A, C) <= d(A, B) + d(B, C)` over equal element multisets, because `min_{pi} sqrt((1/N) sum ||a_i - b_{pi(i)}||^2)` is the exact quotient metric on `S_N` orbits.
  * Rigid `SE(3)` invariance (`align_kabsch=True`) for generic asymmetric clouds, plus strict validation of `(N, 3)` finite coordinate shapes and matching element-list lengths (`ValueError` otherwise). Finite-seed Kabsch alternation uses 5 deterministic seeds (identity + 4 principal-axis frames); exact point-cloud symmetry degeneracies represent the documented horizon of local principal-axis seeding.

## 4. Provenance Audit & `RunSpec` Integrity Invariants

* **Rules (`provenance.py`, `scripts/check_result_provenance.py`):**
  1. `RunSpec.spec_id()` normalizes signed zero (`-0.0 -> 0.0`) so equivalent coordinates produce identical spec hashes.
  2. Non-finite coordinates/dimensions, non-positive `box_size`, non-positive `exhaustiveness`, boolean `seed`, and path traversal / control / bidi characters in `target`, `ligand_id`, `protonation`, and `scoring` are rejected at construction (`ValueError`).
  3. `scan_pdbqt_provenance_and_digest` stops parsing `REMARK PROVENANCE` metadata once `MODEL`, `ATOM`, or `HETATM` begins, preventing trailing header forgery, and rejects empty/whitespace-only `RUN_ID` stamps as unprovenanced.
  4. `audit()` flags both exact raw-column MD5 collisions and canonicalized sorted-coordinate collisions (`-0.000`, shifted spacing inside columns 31 to 54, or swapped atom ordering) when distinct `run_id` stamps collide (`contradiction`).
  5. File discovery walks symlinked directories with `(st_dev, st_ino)` cycle protection, matches `.pdbqt` case-insensitively, and converts broken symlinks into explicit `unreadable` findings rather than crashing.
  6. `parse_remark2_resolution` extracts positive finite Angstrom values regardless of whitespace padding, optional `ANGSTROMS` suffix, or case, ignoring `NOT APPLICABLE` and safely returning `None` for non-existent paths.

## 5. Solubility Shield, Henderson-Hasselbalch Charge, & Protease Invariants

* **Z3 Proof (`test_z3_formal_invariants`, `unsat`):**
  * When `D = 0, E = 0, Y = 0` and `H >= 0` on a cyclic peptide, exact `0.809 * H >= 1.0` holds if and only if `H >= 2`.
  * **Acidic Residue Counterexample (Discovered & Documented):** Without `D = E = 0`, glutamic acid (`E`, pKa `4.25`) gains `+0.100` charge from pH `7.2` to `5.2`. Thus chitosan-viable `CAEEAPWHC` (`H = 1, E = 2`) reaches `delta_q_stephan = 1.008 >= 1.0` with only 1 histidine. Both `vault.py` (`STATUS_MEANINGS`) and `solubility_shield.py` (`gate_note`) now explicitly state the `D = E = Y = 0` premise.
* **Hypothesis Properties (`test_prop_solubility_shield_invariants`):**
  * Weakly monotonic net charge across pH: `pH1 <= pH2 => Q(pH1) >= Q(pH2)` over `[-500, +500]` (`_hh_fraction` exponential clamping).
  * Strict amino-acid validation (`ACDEFGHIKLMNPQRSTVWY`; rejects `""` and invalid letters with `ValueError`).
  * Case/whitespace invariance on `calc_stephan_switch` and exact match of `histidine_count` with `seq.upper().count("H")`.
  * Kyte-Doolittle GRAVY within `[-4.5, +4.5]` and Proline protease shielding monotonicity (`sites(shielded) <= sites(original)`).

## 6. Falsification Gate Honesty & Non-Finite Input Invariants

* **Z3 Proof (`test_z3_formal_invariants`, `unsat`):**
  * The disulfide acceptance interval `1.95 <= ss_d <= 2.25` and rejection region `ss_d < 1.95 or ss_d > 2.25` partition the finite real line strictly with zero overlap.
* **Counterexamples Found & Fixed:**
  1. `vault.py` (`_is_valid_disulfide`, `ContenderVault.add_contender`): Preserves `openmm_relaxed_kj=None` cleanly as SQL `NULL` (with automatic nullable column migration on legacy `NOT NULL` SQLite databases rather than fabricating `0.0`), rejects non-numeric strings, booleans, and non-finite `openmm_relaxed_kj` (`NaN`/`Inf`) via `ValueError`, maps `None`/non-finite/out-of-range core floats or integer counts (`generation`, `heavy_atoms`, `protease_sites`, `pareto_rank`) to `FALSIFIED_BROKEN_DISULFIDE` or `EVALUATION_ERROR` (`pareto_rank = 3`) without mutating caller dicts or triggering SQLite `IntegrityError`. `get_rank_1_contenders()` enforces all physical and selectivity filters consistently with `get_pareto_champion()`.
  2. `gtfb_orchestrator.py` (`falsify_and_rank_node`): Removed silent passing defaults on omitted `q_ph60`/`protease_sites` and rejected negative or boolean `protease_sites`.
  3. `falsification_engine.py`: Normalizes input sequences, derives `gate5`/`gate6` classifications from booleans, and returns `None` (`MISSING_DOCKING_DATA`) instead of `CPHWRPWHC`'s `-8.062` / `-7.902` affinities for un-benchmarked sequences.
  4. `dashboard.py`: Unpacks all 3 return values of `fm.enqueue_sequence_for_docking(clean_seq)` to eliminate `ValueError` on manual queue submission.
  5. `scripts/run_real_campaign.py` & `scripts/run_campaign.py`: Coerce `ss_dist is None` to `0.0` + `FALSIFIED_BROKEN_DISULFIDE` and enforce `not stephan_ok` in the `FALSIFIED_ORAL_BARRIER` branch.
