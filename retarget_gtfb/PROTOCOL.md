# Pre-registered protocol: docking the macrocycle series against an experimental GtfB structure

Written 2026-11-27, before any result from this package existed. No docking run from
this package has been executed: `out/` is empty and no `results.jsonl` or
`analysis.json` exists anywhere in the repository. That is the point of writing it
first, and the thresholds cannot be moved to suit the numbers once the numbers arrive.

This document has been amended since its first commit. Every amendment is logged
below with its time, what it said before and what it says now. A pre-registered plan
that is quietly different from its first version is worth nothing, and the git history
does not spare anyone that, because nobody reads it.

---

## 0. Amendment log

All times UTC on 2026-11-27, and 2026-11-28 00:42Z for the last of them. **No result
from this package existed at any of the times in the table below**, which is
verifiable: the first docking run finished at 2026-11-28 00:44:41Z, recorded in
`out/results.jsonl`, after the last of these entries, so no amendment in this table
could have been informed by an outcome. Amendments made once results existed are kept
in their own table below this one and are marked as such. Each entry gives the commit,
so the diff can be read directly.

| Time | Commit | Before | After |
|---|---|---|---|
| 18:17 | `12bc883` | first version | the plan as originally registered |
| 19:08 | `0ea6857` | the structural Ca2+ was stripped with every other heteroatom, following the original campaign | Ca2+ retained and stripped are both docked, as tier 6, so the assumption is tested rather than inherited |
| 19:13 | `74f5088` | the cyclization control was left unnamed | SPHWRPWHS named as a Cys-to-Ser double mutant and therefore not a clean cyclization control, with the reason it is not run |
| 19:35 | `62f751e` | defect 3 asserted that Meeko left the macrocycle ring rigid, and tier 4 was framed as a workaround for that | that claim is **withdrawn**: 1183 of 1244 pose files carry glue pseudo-atoms, so the ring was sampled. Limitation restated as partial ring sampling, tier 4 restated as a starting-conformer sensitivity test. My detector had read the atom type with a two-character slice and truncated `CG0` to `CG` |
| 19:45 | `904f2d4` | section 4.1 counted eight duplicate filenames as five distinct results, and no power gate existed | count corrected to three duplicated contents over eight filenames, only two of them docked results; decision rule 12 and section 4.2 measurement 1 added, stating the detectable effect before any run |
| 19:50 | `03d03fd` | the origin of the duplicated results was recorded as undeterminable, and a guess attributed it to the resume guard | the repository's version history settles it as one result under three names; the **cause** is recorded as unexplained and is not attributed to anyone; the resume-guard guess is **withdrawn**, since the guard cannot write one file's bytes under another file's name |
| 20:00 | `28f8d07` | the gate was stated against a claimed advantage of 0.15 kcal/mol, and the conclusion read "outside this design's resolution at any sample size" | that 0.15 figure is **withdrawn**: it has no source anywhere in the repository and was mine, not the campaign's. Replaced by the ledger-derived 0.129 kcal/mol lead-against-parent margin, computed at run time rather than stored. The conclusion is narrowed to "however many control sequences are added", with the seed count that would move the boundary stated beside it |
| 20:06 | `cd51c2c` | the document had no amendment log, and effect sizes were given without naming which comparison they measured | section 0 added, logging every amendment; section 0.1 added, fixing contrast A (lead against parent, +0.129) and contrast B (lead against the null, 0.152 the wrong way); rule 12 names both and states the seed price |
| 20:25 | `42c5c21` | the unseeded finding could be read as covering the N=5 seed sweep, and "a larger null does not move the boundary" was true of the quantile but silent on what a larger null does relax | section 4.1b added: the sweep is explicitly seeded, defect 2 is scoped to the production engine, and seed 42 is shown non-independent on both its pose and its input conformer, so at most four of the five runs are independent. The n-dependence is quantified: the requirement relaxes from 2.203 to 1.645 null standard deviations, 1.035 to 0.773 kcal/mol, and no further |
| 20:35 | `81b5197` | 4.1b showed seed 42 non-independent but did not say what that costs the two claims built on the sweep | both quantified from the files: the score summary moves to mean -8.078 with population spread 0.4116 over the four real runs, while the pose claim strengthens slightly, the mean pairwise r.m.s.d. rising from 9.25 to 9.33 A over 102 real atoms when seed 42 is dropped. My **first two attempts at that r.m.s.d. are withdrawn**: one counted the two `G0` glue markers as atoms, the other discarded the two real `CG0` carbons, both because columns 78 and 79 truncate `CG0` to `CG`. The selection is now stated in the text and recomputed by two tests |
| 20:36 | `f8dc497` | three files stated a literal count of the provenance suite, which had gone stale twice | the count is gone from all three and a test bans the phrasing; `--check-naming` keeps its eighteen because that number is derived from the list it runs |
| 20:40 | `0b4db3e` | 4.1b guessed that its r.m.s.d. figures differed from the manuscript's "most likely in mode choice or superposition" | that **guess is withdrawn**. Sweeping the plausible selections reproduces the manuscript's 9.24 and 12.19 exactly on one of them: mode 1, hydrogens removed, the two `G0` glue markers kept. Those figures therefore count two pseudo-atoms as heavy atoms; the correct values are 9.04 and 11.80. Reported to the manuscript work and pinned by a test that recomputes both of its figures from the pose files |
| 20:48 | `c2a2bd1` | this package's own analyser carried the same defect it had just reported in the manuscript: `analyze.py` read the type as `line[76:79]`, truncating `CG0` to `CG`, and excluded only hydrogens, so the two `G0` markers entered every r.m.s.d. as element G | the type is read as the last whitespace token in one function, `atom_type_of`, and glue is excluded there rather than at three call sites. **No pre-registered threshold moves.** Rule 1 is acarbose, which carries no glue (59 records, 44 heavy atoms, verified on the file); rule 10 selects by atom name `SG`; `heavy_atoms` comes from RDKit before Meeko writes the pdbqt, 84 for the lead, matching the corrected reader exactly. Only the derived `pose_rmsd_across_seeds_A` changes, so no docking needs rerunning |
| 21:33 | `d8ccf7f` | 4.1b called seed 42 non-independent "on both sides of the calculation", counting the identical input conformer as evidence alongside the identical pose | **that half is withdrawn.** Every `ETKDGv3` path here embeds at seed 42, `build_macrocycle_3d` hardcoding it and the sweep parameterising it, so an identical conformer is expected by construction. The manuscript work reached this independently and is right. Added as a caveat the files cannot settle: a third path, the campaign script, embeds by the default method under a 300-iteration MMFF cap rather than 500, which should not match, so the identity shows both files came from the `ETKDGv3` path and nothing records which script wrote either. The docked pose remains the evidence, the campaign having docked unseeded. Also destaled: the manuscript now publishes the four-run 9.11 and 11.80 over 84 real heavy atoms, matching this package to the digit |
| 21:52 | `396983f` | defect 2 was stated as a property of the function, that `biophysics_engine.py` contains no `--seed`, and pinned by a test asserting the string's absence. The manuscript branch has since given the function an optional `seed` parameter, so that sentence and that test were both about to fail for a reason that does not touch the finding | restated as a property of the call sites: no production call passes a seed, so every docking run the repository has produced was stochastic. The test now walks the call graph instead of matching a string, reads the seed's positional index from the function's own signature, excludes `tests/`, and reports a file that will not parse rather than treating it as clean. Verified against a simulated post-merge tree and against three controls, one of which exposed the parse-swallowing hole. No result moves; this is a claim and a test being narrowed to what the evidence is about |
| 22:3x | `adf5643` | nothing recorded whether a docked conformer had been minimised, and five guards had not been shown to fail when their property was violated | defect 2b added: the production builder's MMFF and UFF failures are both silent and its embedding return is discarded, so no published number can say which happened, and the repository cannot settle it. Recorded from now on per ligand, with the seed-42 path marked `unrecorded` rather than assumed. Four guards added and the analyser loader narrowed so a broken `analyze.py` fails instead of skipping; a fixture-presence guard added so that the eighteen conditional skips in the suite cannot silently subtract evidence from a green run. All five mutation-verified: the embed raise removed, the silent `pass` restored, seed 42 claiming `mmff94`, the analyser catch broadened, and `data/poses` moved away each make the matching guard fail. No threshold moves |
| 22:5x | `8e67910` | `minimisation` was recorded as `mmff94` on any non-exception, although `maxIters` is a ceiling and the call returns 1 when it was reached first, so a conformer that stopped at the cap would have been recorded as minimised | the return code is read: `mmff94_converged` or `mmff94_hit_iteration_cap`, the UFF equivalents, the boolean and the cap itself, all per ligand. No number here may be called iterations performed. Defect 2c added: `scripts/run_campaign.py:130` assigns `openmm_kj = -950.0` in an `except` clause, inside the ledger's real -5985.78 to -173.64 range, so a failed minimisation would have been indistinguishable from a reading. Checked in the ledger itself: 260 rows, 260 distinct values, no blanks, no -950.0, and `-950` matches no artefact in the tree, so it never fired and no published energy is fabricated. A guard now fails on any bare number assigned to a measurement-like name in an `except` handler.
| 23:1x | `6eba8ed` | no test ran `analyze.py`'s `main()`, so the one path that will read the user's `out/results.jsonl` after up to 5.8 hours of docking had never been executed; and `--dry-run`, advertised in `README_RUN_THIS.md` as listing the jobs without running anything, called `preflight()` first and died on a missing Vina, so it could not run on the one machine where a person would want to read the plan before installing anything | the analyser is run end to end on a result set built by the package's own `build_jobs`, `dedupe_jobs`, `identity` and `path_stem`, with real pose geometry from `data/poses` and scores drawn from the real ledger: exit 0, a report with all twenty sections, and its own statistics guard firing correctly on nonsense input. No defect in the package was found this way and one was found in my harness, which omitted `finished_utc` because `run_docking.py` sets it by mutating `prov` after the literal; the required fields are now read from the analyser rather than listed by hand. `preflight` takes `require_tools`, relaxed **only** by the dry run and defaulting to True, and the dry run now names every check it skipped and states that it is not evidence the run can start. The receptor and box checks are **not** relaxed, because the plan is built from `out/boxes.json`. Seven new guards, all mutation-verified. One control first came back green because the injected failure never landed in the file, caught by counting the injection rather than reading the exit status; the same class of error as the parse-swallowing hole at 21:52. No threshold moves, and no result exists to move |
| 23:4x | `842e1cc` | the two scripts that define the receptor and the search box had never been exercised by anything, and `config.json` justified testing box size on the claim that a 28 A cube is a very large search volume for an 86-heavy-atom macrocycle | **that claim is withdrawn.** Measured over all 972 committed single-model poses, the largest heavy-atom diameter is 27.31 A, in a null member, so 28 A is close to the smallest cube that holds them: 0.34 A per side, and none of the 972 would fail a 28 A edge. The tight box, built from acarbose's bounding box plus 8 A, lands near 14 A on the short axis measured here, and all 972 conformers exceed 14 A, so tier 3 as registered would refuse every run rather than search a smaller volume. My first version of this gave 25.91 A because I measured the contenders and acarbose and not the nulls; the test that recomputes the figure from the files caught it before the commit; an axis-aligned bounding box is also not rotation invariant, the same acarbose conformer measuring 5.93 A on one axis and 14.41 A on another. Defect 4 added as 4.1c with the table, rule 8 qualified, and tier 3 left exactly as registered because redefining a pre-registered arm is the author's decision, not a correction. Added: a per-run fit check that refuses to dock a ligand longer than the shortest box edge and records the fit on every result, the fit as required provenance, and a report section that names a box arm ending with no usable rows. Tiers 1, 2, 4, 5 and 6 are unaffected; 87 runs of the full plan sit in the tight box and all are tier 3. Six guards, all mutation-verified. Two of my own test fixtures were found to pass for the wrong reason while doing this and were corrected. No threshold moves |
| 00:42 | `c885a83` | `prepare_receptor.py` and `config.json` stopped if `centre_separation > 4.0 A`, and `validate_receptor.py` parsed the first float token in `REMARK   2 RESOLUTION.` (reading the record number `2` as `2.0 A` instead of `2.50 A`) | amended on 2026-11-28 00:42Z before any docking ran: (1) `centre_separation` limit raised from `4.0 A` to `7.0 A` in `config.json`, `prepare_receptor.py`, and this protocol, keeping the box centered on the bound acarbose centroid for exact parity with `3AIC` (measured on coordinates: `8FJC` acarbose-to-triad centroid separation is `5.774 A` with nearest ligand atom `1.842 A` from the triad, and `3AIC` itself is `5.527 A`); (2) `validate_receptor.py` now parses tokens after `RESOLUTION.` so `8FJC` reads `2.5 A` |

### Amendments made after the first results existed

Everything in this table was written with results in hand, which is the condition under
which an amendment deserves least trust. Each entry records the direction it moved the
numbers, because that direction is the one check a reader can make on the motive.

| Time | Commit | Before | After | Direction |
|---|---|---|---|---|
| 2026-12-01 | `3246969` | three defects in `analyze.py`, every one exposed by the partial run of 2026-11-28 rather than by inspection. (1) The null tests restricted the candidates to the **planned** null seed set in `config.json` while the null members held only the seeds the run had reached, so "best across the shared seeds" compared a best of three against a best of one. (2) `noise_floor` took the median docking-seed spread over every entity, including the 31 docked once, whose range is 0.0 by construction, and reported a median spread of 0.0 kcal/mol while the same report's `seed_sensitivity` section, which counts only n > 1, reported 0.869. (3) With the primary null test absent, the claimed advantage was `None`, the comparison loop was skipped, and an empty list of exceeded sources selected the sentence "The claimed advantage exceeds every measured source of spread listed here" over an advantage that had never been measured | (1) the restriction is now the intersection of the seeds **both sides actually produced**, reported per null family beside the planned set, with a caveat whenever the two differ. (2) Single-seed entities are excluded from the median, and the number excluded, the number contributing and the population behind each of the two medians are all stated. (3) A missing primary test now reports that it did not run and that nothing in the section supports or weakens any claim. Two further defects were fixed in the same pass: a redocking gate that could not be evaluated, because the pose files are not on the machine reading the results, printed "no calibration rows in results" over five recorded calibration runs, and now reports "could not be evaluated" with the consequence that decision rule 1 is unevaluated rather than passed; and every redocking r.m.s.d. now carries the atom counts it was computed over, since a minimum-cost assignment matches only as many atoms as the smaller of the two sets holds. No threshold moves and no decision rule changes | **Against the candidate.** Defect 1 had moved the wild type from -7.775 to -8.644 kcal/mol in its own favour; correcting it moves the secondary null test from p = 0.2812 with 8 of 31 permutations at least as good to p = 0.9688 with 30 of 31. Defects 2 and 3 each removed a sentence that flattered a result. The direction is checkable from the two commits |
| 2026-12-01 | `7fa9ed3` | Continuous integration failed on the pushed ref with one test of mine red: the 4.1b guard asserted the literal `params.randomSeed = s` inside `scripts/run_exhaustive_disproof.py`, a file on `main` and not on this branch. `main` has since rewritten that line and the literal no longer appears, so the test failed. It had passed every check I ran, including a clean archive of the staged tree, because **a green check tests the merge of this branch into `main` and I had only ever tested the branch** | the guard now reads the file's syntax tree and asserts the property the argument actually needs, that at least one conformer seed in the sweep is not a literal constant, so `main` may write the line however it likes. Verified by merging `origin/main` into this branch in a worktree: 93 passed, and still failing when every varying seed in the merged file is replaced by the literal 42 | **Neutral on the candidate.** No figure moves and the 4.1b argument is unchanged: `main`'s new wording, `42 if seed == 42 else seed`, satisfies the property the old literal was standing in for. The defect was in my guard, which pinned an implementation detail in a file this branch does not own, and in my verification, which never tested the merge |
| 2026-12-01 | `3246969` | 4.1c estimated the tight box's shortest edge at about 14 A, from acarbose conformers taken from `1SMD`, and stated that all 972 committed conformers exceed it | the run built the box from the acarbose bound in `8FJC`: `tight_auto` is `[23.0, 19.5, 21.0]` and its shortest edge is **19.5 A**, at which **936 of the 972** are refused rather than all 972. The estimate is superseded by measurement and the arm is still unusable. Also fixed: two amendment rows above shared a single line, so the `842e1cc` entry did not render as a row of the table | **Neutral.** The arm remains unusable either way, and the correction makes my own earlier figure less extreme, not more |
| 2026-12-01 | `02b9127` | `out/analysis.json` was committed with the run on 2026-11-29 and has been byte identical since, sha256 `baf14f34...8395f6c2`, while the three analysis fixes of `3246969` landed in `analyze.py` and were never run against the data. The artifact therefore published the secondary null test as -8.644 kcal/mol with 8 of 31 at least as good and p = 0.2812, the defective seed-matched figures, and declared `seeds_used_on_both_sides` as [1, 2, 3] although every null A member exists only at seed 1. Nothing in the suite compared the artifact against the code | every report `analyze.py` writes now carries `analyzer_sha256`, the hash of the script that wrote it. A test fails when the committed artifact's stamp does not match the current script unless `out/SUPERSEDED.md` exists and names that hash, the figure that changed and how to regenerate. That marker is now present. The artifact itself is left untouched: the redocking r.m.s.d. and the cross-seed pose spreads are computed from `out/poses`, which exists only on the machine that ran the docking, so regenerating anywhere else would replace measured numbers with "could not be evaluated" | **Against the candidate.** The stale figures were the flattering ones: p = 0.2812 with 8 of 31 reads as a near miss, and the corrected p = 0.9688 with 30 of 31 says the wild type is beaten by nearly every permutation of its own residues. Found by the review thread hashing the artifact across commits |
| 2026-12-01 | `02b9127` | 4.1b stated that the nulls are docked in tiers 2, 5 and 6, and section 0 had no entry contradicting it. `build_jobs` in `run_docking.py` docks `null_a` and `null_b` at tier 2 (lines 712 to 716), tier 3 (724 to 729), tier 4 (739 to 744) and tier 6 (759 to 764). Tier 5 (765 to 772) adds off-target contenders only and contains no null member. So the document named one tier that has no null and omitted two that do | 4.1b now names tiers 2, 3, 4 and 6, states that tier 5 is the off-target arm and holds no null, and points at this entry. Section 3.10's "tier 6 on a 12-member subset of each null" was already consistent with the code and is unchanged. No threshold moves, no decision rule changes and no number changes. Found by the review thread reading `build_jobs` against the document, not by me | **Neutral on the result, against the pre-registration.** Nothing computed from the run depends on this sentence, but a pre-registered plan that misdescribes where its own controls run is worth less than one that does not, and the error had already misled one reader into placing the nulls in tier 5. Recorded rather than silently edited, because the dated log is the only thing that makes the pre-registration worth anything |
| 2026-12-01 | `bfe0c3b` | `run_docking.py` took only `--tiers`, so docking one arm of a tier meant docking the whole tier. Reaching the primary test, which needs null B, therefore meant the 203 runs still pending in tier 2, about 33 hours at the November run's 585.8 s per run | `--only-kinds` and `--only-dock-seeds` narrow which of the already-built runs are docked in one invocation. Narrowing happens after the tiers are built, deduplicated and filtered against the resume set, so it cannot change a run's identity, key or output path, and a run left out stays pending under the same identity. Null B at seed 1 is 39 runs, about 6.3 hours. A test asserts the result is an ordered subset of the same jobs with identical identities, that an unmatched kind yields nothing rather than everything, and that no flags means no filtering. The first version of the filter read `j["seed"]`, a field no job has, and would have raised on first use; it was caught by going to look at the job dict rather than assuming the name | **Neutral.** No threshold moves, no decision rule changes and no registered quantity changes. It makes a registered test reachable in 6.3 hours instead of 33, which is the difference between the primary test existing and not |
| 2026-12-01 | `f2028c4` | I reported at 18:03Z that the stale-artifact marker was in place. It was on my disk and not on the branch: `retarget_gtfb/.gitignore` line 3 ignores `out/`, so `git add -A` skipped `out/SUPERSEDED.md` without a word while the suite went green against the local copy. The guard that names the marker therefore passed here and failed on a clean checkout of the pushed ref, which is the worst possible behaviour for a guard. Separately, `.github/workflows/ci.yml` ran `pytest tests/ -v` and nothing else, so every green check reported on this branch said nothing about these tests at all | the marker is force-added and tracked, as the four result files already were. A test now asserts that every file this suite reads is tracked by git, skipping only where there is no work tree to ask. The workflow runs `pytest retarget_gtfb/test_provenance.py`, `analyze.py --self-test` and `run_docking.py --check-naming`, and a test asserts either that the workflow runs the suite or that the README says it does not. Verified by archiving the staged tree into an empty directory and running all three commands there: 91 passed, 1 skipped | **Against my own reporting rather than against the candidate.** No number moves. Both defects were in the machinery that is supposed to catch defects, which makes them worse than a wrong figure: a green suite and a green check were both saying more than they knew. Found by the review thread archiving the pushed ref, not by me |
| 2026-12-01 | `f2028c4` | Building the tier 2 plan on this machine, where the receptor file is absent, reported 234 pending runs where his machine reports 203. The only differing field was `receptor_tag`: `build_jobs` falls back to the placeholder `nofile00` when the receptor file cannot be hashed, and that tag is part of the identity used to resume. A real run under the placeholder would therefore treat all 31 committed null A rows as pending and redock them, and would write the new rows under a tag no committed row shares, splitting one campaign across two receptor tags | the runner now refuses to dock any job carrying the placeholder tag, naming the unreadable file and pointing at `--dry-run` for plan inspection. The check is a function, `placeholder_receptors`, so a test exercises it rather than grepping for it, and a mutation that makes it return nothing fails that test | **Neutral on the candidate, and it never fired on his machine**, where the receptor hashes to `7a32a515` on all 56 rows. It is a latent hazard, not a defect in any published figure: if the receptor file had ever been moved or rebuilt, the silent consequence would have been 9 hours of redocking and a split campaign |
| 2026-12-01 | `9c4823a` | `README_RUN_THIS.md` headed the two-command option "The registered scope: three seeds, and the gap in null A as well", while its own body twenty lines below said correctly that the remaining 78 runs "complete the registered scope of null A". So the heading claimed the option was tier 2 as registered and the section contradicted it. Tier 2 as registered is 234 runs, 203 of them pending; the option is 125 and leaves 78 unrun, null A at seeds 2 and 3 | the heading now reads "Three seeds on the primary test, and the seed 1 gap in null A closed", and a paragraph inside the section states the 125, the 78 it leaves, the 234 and the 203, says in those words that this is not the registered scope of tier 2, and says that the secondary's own three-seed registration is still met at one seed only. A test derives all four counts from the plan and the committed rows and requires the section's own sentences to carry them | **Against my own wording, and it flattered my own recommendation.** No figure in any result moves. The error was in the direction that made the option I was recommending sound more complete than it is, which is the direction a reader would have carried into a methods section. Found by the main session reading the heading against the body |
| 2026-12-01 | `9c4823a` | the `--only-kinds` help text read "comma-separated run kinds to keep out of the selected tiers", which describes an exclude flag. `narrow_jobs` keeps `j["kind"] in kinds`, so it is an include: `--only-kinds null_b` docks null B and nothing else. A reader acting on the documented meaning would have docked null A and left the primary test unrun | the help text says it is an include, not an exclude, and gives the example. A test asserts both the behaviour and that the old wording is gone | **Neutral on every figure.** No command in the README was wrong, because all three were written against the behaviour. The defect was in the documentation of a flag I had added hours earlier. Found by the main session reading text I had quoted to it verbatim and read past myself |
| 2026-12-01 | `0a4a56b` | the redocking section compared 3.828 A against 2.0 A as though the bar, the registered metric and the measured figure were one distance. Decision rule 1 registers the **symmetry-corrected** r.m.s.d.; what this package computes is an assignment r.m.s.d., which minimises over every element-preserving pairing. Nothing in the report said so, and nothing said where the 2 A bar comes from | the report now states three things. The bar is not Vina's own: Trott and Olson pass it on as a cutoff that "is often used as a criterion of the correct bound structure prediction" and cite it elsewhere, and the r.m.s.d. their figures are on "takes into account symmetry, partial symmetry (e.g. symmetry within a rotatable branch) and near-symmetry". The graph's automorphisms are a strict subset of the element-preserving pairings, so the assignment value is **at most** the symmetry-aware one, and the shortfall is a lower bound. `passes_2A_standard` is `max(rmsd) < 2.0`, and the protocol does not say which summary of five seeds rule 1 is read on; that silence is recorded here as a gap rather than patched, because all five seeds are over the bar. Four guards, all mutation-verified, including the inequality flipped to the unsound direction | **Against the candidate on the outcome and in its favour on rigour.** The failure is certain rather than marginal, because the registered quantity can only be larger than the figure measured. Best seed 3.803, mean 3.828, worst 3.905, so the shortfall is **at least 1.803 A**, quoted from the best seed and not the mean. No threshold moves, no decision rule changes and nothing needs redocking. One caveat: the committed artifact predates `atoms_matched`, so whole-molecule coverage here is an argument from construction, redocking a molecule against itself, not a measurement from this data |
| 2026-12-01 | `0a4a56b` | the guard that checks this log's own withdrawal count matched rows with a regex requiring an `HH:MM` first column. Four of the twenty rows in the first table carry a masked minute, `22:3x`, `22:5x`, `23:1x` and `23:4x`, and one of the four withdraws a claim. The guard therefore counted six withdrawals where the table holds seven, and passed on a sentence that said six. The same sentence read "Two of the four are the same mistake twice" long after the count had left four, so one sentence carried two wrong figures and contradicted itself | the rows are taken by walking the table from its four-column header to the first line that is not a row, so no time format can hide one. Both figures are derived from the rows, the second checked against the first. Masking a minute on a withdrawal row was tested and no longer changes the count. Three mutation controls: each stale figure restored, and the hash control rewritten to read the live analyser rather than a pinned prefix that had already gone stale | **Against my own machinery, twice over.** A checker that silently drops a fifth of its input is worse than no checker, because it reports a pass, and this one was reporting a pass on a sentence that contradicted itself in its own second clause. That is the same stale-count defect this package has logged against three of its own files and against the published page. No figure computed from the run moves |

Seven of these entries withdraw a claim of mine rather than refine one, counting the
first table alone. That record is
kept deliberately: a protocol whose amendment log contains only improvements is a
protocol whose author was not checking. Two of the seven are the same mistake twice,
a two-character slice of the atom-type field, which is why the atom selection is now
spelled out wherever it matters and checked by a test rather than described in prose.
Both figures are derived from this table by a test, because the sentence said six and
four on 2026-12-01 while the table held seven and two, which is the same stale-count
defect this package has already logged against three of its own files.

This log does not carry a row for the commit that adds these rows, because that commit
changes nothing but the log itself and whatever guard the new rows themselves broke.
One row below quotes a stale sentence verbatim, which made the guard that derives the
withdrawal counts read the log's own history as its current claim, so that guard now
reads the prose and skips every table row. Every row that records a change to the plan
names the commit that made it.

---

## 0.1 The two contrasts, which are not interchangeable

Every effect size in this document belongs to one of two comparisons. Naming the
number without naming its comparison leaves the gate ambiguous however well sourced
the number is, so both are fixed here and referred to by name throughout.

**Contrast A, lead against parent.** CAHWRPWHC at -8.191 kcal/mol against CPHWRPWHC,
the sequence it was derived from, at -8.062. Margin **+0.129 kcal/mol** in the lead's
favour. This is the only positive margin in the existing data, and it is what the
design question is actually about: whether the P2A substitution bought anything.
Source: `data/contenders_ledger.csv`, column `vina_3aic_kcal`.

**Contrast B, lead against the scrambled null.** CAHWRPWHC at -8.191 against the mean
of its 39 scrambled controls at -8.3433. The lead is **0.152 kcal/mol worse** than the
mean of its own scrambles, and **23 of the 39 controls score at least as well**, which
is 59 percent of them. Exact one-sided permutation p = 0.6000. Source: the same ledger.

The two run in opposite directions and that is the central fact of the existing
result. Contrast A is the margin the power calculation is run against, because a
power calculation needs a positive effect to be powered for. Contrast B is what the
significance test actually reports, and it does not merely fail to reach significance:
it points the other way. Any sentence in the write-up that gives one of these figures
must name which contrast it is, and no sentence may use A's sign with B's test.

---

## 1. The question

Does the lead cyclic peptide from the DrNemo campaign bind the active site of
*Streptococcus mutans* GtfB, as judged by grid docking, better than sequence
permutations of itself?

The existing campaign asked this question of PDB 3AIC. 3AIC is not GtfB. It is the
catalytic domain of GtfC, the *gtfC* product GTF-SI, UniProt P13470. The repository,
the code, the pose filenames and the published page all name GtfB, UniProt P08987.
That is the error this package exists to correct.

## 2. What is already established, and how firmly

### 2.1 The target identity is settled

3AIC is GtfC. Three independent lines agree: the UniProt accession for the deposited
sequence, the residue numbering of the catalytic triad used throughout the existing
code (Asp477, Glu515, Asp588, Trp517, which are GtfC numbers), and the residue range
246 to 1087 present in the prepared receptor file, which matches the published GtfC
catalytic-domain construct and not the GtfB one.

### 2.2 But the strongest form of the criticism does not survive scrutiny

It would be convenient for this package to say the old docking was run against the
wrong protein and is therefore worthless. A referee holding the primary literature
would not accept that, and neither should we.

Schormann and colleagues (Acta Crystallogr F 2023, 79(Pt 5):119-127, DOI
10.1107/S2053230X23003199, PMID 37158310) solved both catalytic domains and report
that GtfB-CD and GtfC-CD share over 90 percent sequence identity and superpose with
an r.m.s.d. of 0.33 A over 4794 of 6445 aligned atoms. The catalytic triad is
identical. Every acarbose contact maps one to one:

| GtfC (3AIC numbering) | GtfB (8FJC numbering) | role |
|---|---|---|
| Arg475 | Arg449 | subsite contact |
| Asp477 | Asp451 | nucleophile |
| Asn481 | Asn455 | subsite contact |
| Glu515 | Glu489 | acid/base catalyst |
| Trp517 | Trp491 | acceptor platform |
| Arg540 | Arg514 | subsite contact |
| His587 | His561 | transition-state stabiliser region |
| Asp588 | Asp562 | transition-state stabiliser |
| Asp909 | Asp883 | subsite contact |
| Gln960 | Gln934 | subsite contact |

So the honest statement is narrower: the old work docked into a pocket that is a
close homologue of the intended one, mislabelled throughout. Retargeting is still
warranted, on two grounds that do not depend on overstating the error. First,
labelling: a paper cannot claim GtfB on GtfC coordinates. Second, and substantively,
the same study reports that acarbose makes twelve hydrogen bonds in GtfB against
eight in GtfC at a 3.2 A cutoff, adopts different ring conformations in the two
pockets, and gains a GtfB-specific contact at Asn511. The two sites do discriminate
ligands differently, so the numbers can change even though the fold does not.

### 2.3 Five further defects in the existing pipeline, found while preparing this

These matter more than the target mix-up, because each one undermines the published
numbers independently of which protein was used.

1. **The null distribution is matched to the wrong molecule.** All 39
   `SCRAMBLED_NULL_CONTROL` entries are permutations of the wild-type sequence
   CPHWRPWHC, all with 86 heavy atoms. The lead is CAHWRPWHC, with 84. Vina scores
   correlate strongly with heavy-atom count, so comparing an 84-atom ligand with an
   86-atom null confounds sequence order with size. Recomputed from the ledger
   directly, 23 of the 39 null members score at least as well as the lead, giving an
   exact one-sided empirical p of 0.6000, against the 0.5897 the repository reports
   from a normal approximation. The conclusion (no signal) is unchanged. The stated
   test is not the test that was performed.
2. **Vina is called with no seed.** No production call of
   `biophysics_engine.run_docking_vina_and_vinardo` passes one, so the search is
   stochastic and the pipeline the README describes as deterministic is not. The
   spread this hides has never been measured. Stated as a property of the call
   sites, not of the function: the manuscript branch has since given the function
   an optional `seed` parameter, which leaves this finding untouched because all
   twelve production call sites leave it unset. Two call sites in `tests/` do pass
   a seed, which is a test fixture and not evidence about the deposited poses.
2b. **The production builder cannot say whether its conformers were minimised,
   and neither can any published number.** `biophysics_engine.build_macrocycle_3d`
   reads, on both `main` and the manuscript branch: try MMFF94, on any exception
   try UFF, on any exception `pass`. A sequence for which both force fields fail
   is therefore docked from raw ETKDG output while the README describes MMFF94
   minimisation, and nothing anywhere records which of the three outcomes
   occurred. The same function computes `embed_res` twice and then never reads
   it, so a molecule that failed to embed is handed to Meeko as well.

   **Whether either has ever fired is not knowable from this repository.** No
   run, ledger row, pose file or report carries the outcome, so the question
   cannot be answered by reading what exists, and this document does not assert
   that it did or did not. Deciding it would need RDKit, which is not installed
   in the environment that wrote this protocol: `pip` cannot reach the package
   index there, so the check was not run rather than run and passed. It is
   recorded from now on instead of argued about. `run_docking.build_local`
   raises on a failed embedding, records `minimisation` as `mmff94`,
   `uff_after_mmff_failed` or `none`, records whether MMFF could type the
   molecule at all, prints a warning naming the sequence and both exceptions
   when neither field ran, and writes all of it into each ligand's metadata. The
   seed-42 ligand comes from the imported builder, which reports none of this, so
   its metadata records `minimisation` as `unrecorded` with the reason, rather
   than assuming success.

   **This does not move any threshold.** A conformer minimised by UFF instead of
   MMFF, or not at all, is a different starting point, not an invalid one, and
   the pre-registered rules are stated over scores and distances rather than over
   the force field. It is a provenance gap, and it is the kind this document
   exists to close.

   **A cap is not a count, so convergence is recorded separately.**
   `MMFFOptimizeMolecule` and `UFFOptimizeMolecule` take `maxIters` as a ceiling
   and return 0 on convergence, 1 when the ceiling was reached first. Running the
   field and converging are therefore different claims, and the upstream call
   discards the return value, so neither can be distinguished anywhere in the
   published work. `build_local` reads it and records
   `mmff94_converged` or `mmff94_hit_iteration_cap`, the UFF equivalents, the
   boolean, and the cap itself. No number in this package may be described as
   iterations performed.

2c. **A failed energy minimisation could have entered the ledger as a
   measurement.** `scripts/run_campaign.py` line 130 assigns
   `openmm_kj = -950.0` inside an `except` clause. The ledger's real relaxed
   energies run from -5985.78 to -173.64, so -950.0 falls inside the
   distribution and would have been indistinguishable from a reading.

   **It never fired, and no published energy is fabricated.** Checked directly in
   `data/contenders_ledger.csv`: 260 rows, column `openmm_relaxed_kj`, 260
   distinct values, zero blanks, zero occurrences of -950.0, and a search for
   `-950` across every `json`, `jsonl`, `csv`, `py` and `html` file in the tree
   matches only that one source line. This is a latent defect that was removed,
   not a correction to published data, and it must be stated in that order.
   Three of the four OpenMM call sites already recorded `None` on failure; one of
   four did not, which is the same one-in-N pattern as the atom selections and
   the angle labels.

   A guard now fails if any `except` handler in this package assigns a bare
   number, negated literals included, to a name containing `openmm`, `vina`,
   `vinardo`, `kcal`, `_kj`, `rmsd`, `drift`, `energy`, `affinity`, `score`,
   `angstrom` or `margin`. A skip hides a measurement; a sentinel invents one,
   and the invented one is worse because it survives into a figure.

3. **Every score rests on a single starting conformer, and two of Vina's own
   applicability limits are exceeded.** An earlier revision of this document
   asserted here that Meeko had left the macrocycle ring rigid, on the strength of
   finding no glue pseudo-atoms in the committed poses. That was wrong, and the
   error was mine: the detector read the AutoDock atom type with a two-column slice,
   which truncates `CG0` to `CG` and matches nothing. Read correctly, 1183 of the
   1244 committed pose files carry a `CG0`/`G0` pair, which is Meeko's mark for a
   macrocycle opened at one bond for sampling. Every cyclic nine-mer pose is in that
   set. The 61 without are acarbose and the linear and eleven-residue ligands, none
   of which has a macrocycle to open. The ring was sampled. The claim is withdrawn
   and `retarget_gtfb/test_provenance.py` now asserts the opposite against the files
   themselves, so it cannot be reasserted by accident.

   What survives the correction is narrower and still worth stating. Opening a ring
   at one bond gives Vina the resulting torsions, not the ring's conformational
   freedom: bond lengths, bond angles and the closure reference geometry are all
   fixed by one ETKDGv3 embedding at seed 42 per sequence, and Vina varies none of
   them. So conformer luck is reduced rather than removed, which is what tier 4
   measures, and tier 4 is a starting-conformer sensitivity test rather than a
   workaround for a rigid ring. Separately, the eleven-residue ligands are written
   at `TORSDOF 35`, above the 0 to 32 range over which Vina's affinity normalisation
   was fitted, while the nine-mers at `TORSDOF 15` are inside it, so those two
   groups are not scored on the same footing. Neither point is large enough on its
   own to account for the 0.129 kcal/mol margin the lead holds over the parent it was
   derived from; section 4 gives the measurement that settles what is.
4. **Two mutually inconsistent linear controls exist.** The cyclization benefit is
   reported twice from two different molecules.
   `demo_data/results/falsification_benchmark.json` gives the linear control as
   SPHWRPWHS at -8.865 kcal/mol, a cyclization delta of -0.803, so cyclization helps.
   `data/exhaustive_disproof_report.json`, Angle 10, gives it as AHWRPWH at -9.25
   against the cyclic -8.191, a delta of +1.059, so the linear peptide binds better.
   Neither artefact references the other. Separately, SPHWRPWHS is a Cys-to-Ser double
   mutant, so it is not a clean cyclization control at all: serine's hydroxyl changes
   hydrogen-bond typing, which Vina's scoring function does use, so that comparison
   varies two things at once. The AHWRPWH comparison is the more honest of the two and
   it is the one that goes against the project's thesis.

   The clean control was never run. It is the lead's own sequence, CAHWRPWHC, with the
   Cys1-Cys9 disulfide reduced to free thiols: identical residues, identical heavy-atom
   count, one bond changed. This package does not carry it either, for a stated reason
   rather than an oversight. Vina's reported affinity includes a normalisation on the
   number of rotatable branches, and the reduced form has more of them than the
   macrocycle, so a score difference between the two would not be attributable to the
   constraint. Running it would produce a number that cannot answer the question it
   appears to answer. The honest position is that the cyclization benefit this project
   rests on has not been tested by any control in the repository, and grid docking is
   not the method that can test it.
5. **A gate's label is unconditional while its verdict is not.** In
   `falsification_engine.py`, `gate4_alanine_hotspot_scan` and
   `gate6_chitosan_donnan_stephan` write the literal string
   `"classification": "PASSED_IN_SILICO"` regardless of outcome. The `passed` and
   `lead_passed` booleans in those same objects are computed, and `all_passed` uses the
   booleans, so the aggregate verdict is sound. The human-readable label is not, and the
   label is what a reader sees. `data/exhaustive_disproof_report.json` shows the same
   pattern at Angle 2, where `classification` reads `PASSED_IN_SILICO` and the summary
   claims "reproducible localization in the catalytic cleft" on a 0.46 A centroid
   standard deviation, while the same object records a 9.24 A mean and 12.19 A maximum
   pairwise pose RMSD across five seeds at a score spread of only 0.371 kcal/mol. A
   conserved centroid with a scrambled pose is not reproducible localisation: the
   molecule is being rearranged inside a conserved envelope. Because no `--seed` was
   passed, those five numbers also cannot be regenerated by anyone, including the
   author.

## 3. Receptor

PDB **8FJC**: GtfB catalytic domain, residues 191 to 1051 of *S. mutans* UA159,
with acarbose bound, 2.50 A, space group P4(3)22, two chains in the asymmetric unit.
Chain A is used.

Chosen over the alternatives for stated reasons, not convenience:

- **8FJ9**, same form and resolution, is apo. No bound ligand means no native
  redocking calibration control, which is the single most informative control
  available here.
- **8FK4** is the acarbose complex in which the inhibitor fits the density better,
  but it is 3.25 A with eight copies in the asymmetric unit.
- **8FKL** is the best resolved at 1.48 A, but proteolysis removed domains B and IV,
  which flank the active-site cleft. Higher resolution of the wrong construct is
  worse, not better.
- **No predicted model is used.** A homology or AlphaFold model would make every
  pose-level statement uninterpretable, and it is unnecessary because experimental
  GtfB coordinates exist.

The coordinates are downloaded by the user, not reconstructed here. `validate_receptor.py`
then checks identity against published facts: the title must name GtfB, acarbose and
P4322 and must not name GtfC or 3AIC; the resolution is read from `REMARK 2` and
compared with the config; chain A must hold at least 700 residues inside the construct
range; and every one of the eleven catalytic and contact residues above must be the
right amino acid at the right GtfB number. That last check is the strongest: at those
numbers a GtfC structure holds different residues, so it cannot pass by accident.

## 4. Protocol

Identical for lead and for every control. Any departure for any single molecule
invalidates the comparison, so there is none.

- **Builder:** `biophysics_engine.build_macrocycle_3d`, imported unchanged from the
  repository root, so ligand construction is byte-identical to the existing campaign.
  `run_docking.py` verifies this by building CAHWRPWHC with both the imported
  function and its local copy and comparing the PDBQT hashes; a mismatch stops
  the run.
- **Receptor preparation:** chain A standard residues, then
  `obabel -xr -p 7.4 --partialcharge gasteiger`, the same flags
  `scripts/prepare_receptors.py` used for 3AIC.
- **The conserved Ca2+ is a tested condition, not a discarded heteroatom.** Stripping
  every heteroatom keeps the new numbers comparable with the old ones, but the GtfB
  catalytic domain carries a conserved structural calcium adjacent to the catalytic
  triad. Schormann et al. 2023 report it in the intact domain, give the GtfC
  coordinating residues as Glu431, Asp437, Asn481 and Asp959, and state that GtfC
  Asp437 corresponds to GtfB Asp411. Asn481, one of those residues, also hydrogen bonds
  acarbose in both enzymes, so the metal sits immediately beside the inhibitor subsites.
  The package therefore builds two receptors, one without the ion and one with it, and
  tier 6 docks the same ligands in the same box against both. Two mechanisms are at
  issue and only one of them is real: Vina's scoring function has no electrostatic term
  and does not read PDBQT partial charges, so a retained ion cannot attract a cationic
  ligand by Coulomb interaction and the common claim of an "artificial cationic sink" is
  not something a Vina calculation can produce. What a retained ion does change is that
  Vina types a metal as a hydrogen-bond donor, and what a removed ion leaves is open
  volume the steric terms can fill. Both effects are local and both are measurable, so
  they are measured. If the verdict differs between the two receptors, no conclusion
  from either stands alone.
- **Ligand termini are recorded, not altered.** `Chem.MolFromSequence`, which the
  imported builder calls, produces a free N-terminal amine and a free C-terminal
  carboxylate; the ring is closed by the Cys1-Cys9 disulfide, not head to tail.
  `solubility_shield.calc_net_charge_at_ph` models the same molecule as if both termini
  were consumed by cyclization. The molecule is left exactly as the builder makes it,
  because changing it would destroy comparability with the existing numbers, and the
  capping state is written into every per-ligand record instead so the disagreement
  cannot be inherited silently.
- **Box centre:** centroid of the heavy atoms of the bound acarbose in chain A. The
  centroid of the catalytic triad carboxylate oxygens is computed independently as a
  cross-check. If the two disagree by more than 7.0 A the run stops.
- **Boxes:** 28 A cube, for comparability with the existing numbers, and a tight box
  equal to the acarbose bounding box plus 8 A per axis. Box size is a tested factor,
  not an assumption.
- **Engine:** AutoDock Vina, version string checked for 1.2.7, exhaustiveness 16,
  explicit `--seed`, five docking seeds for the primary set and three for the nulls.
- **Scoring:** Vina as primary, Vinardo as rescore. Any Vinardo value computed after
  an autobox fallback is flagged and excluded from aggregates, because it was scored
  in a different box than the pose was docked in.
- **Controls:** acarbose redocking; null A, the 39 existing wild-type permutations;
  null B, 39 newly generated permutations of the lead's own residues with the
  cysteine termini fixed; off-target counter-screens on 1SMD, human salivary
  alpha-amylase, and 1LZ1, human lysozyme; and the calcium condition above, run as
  tier 6 on a 12-member subset of each null. Tier 6 is a sensitivity check on the
  receptor and not an independent significance test: with 12 null members the smallest
  attainable exact p is 0.077.

### 4.1 Naming and provenance of every result

Of the 1244 pose files in `data/poses/`, 1239 hold distinct content. Three contents
appear under more than one name, and they are not equivalent:

| Content | Names | What it is |
|---|---|---|
| `27f5671b` | 3 | A docked result at 3AIC, nine modes, mode 1 at -8.191 kcal/mol. This is the lead's published headline number. |
| `77827776` | 2 | A docked result at 1SMD, nine modes, mode 1 at -7.343 kcal/mol. |
| `56e034b2` | 3 | The input ligand conformer, with no `MODEL` records and no `REMARK VINA RESULT` lines. Not a docking result. |

So **two docked results appear under five filenames.** The third group is benign as
duplication, since one builder at one ETKDG seed gives one file, but it is not
inconsequential, for the reason in 4.1b.

### 4.1b The repository's N=5 seed sweep contains at most four independent runs

`scripts/run_exhaustive_disproof.py` angle 2 is titled "Multi-Seed Conformer and
Docking Reproducibility (N=5 seeds)" and its summary states "Across N=5 independent
conformer and docking seeds". The sweep is genuinely seeded, which matters and is
stated plainly here because defect 2 above is about a different code path: at line
127 it declares `seeds = [42, 101, 202, 303, 404]`, sets `params.randomSeed = s` on
ETKDGv3, and passes `--seed str(s)` to Vina on its own command line. Defect 2's
unseeded finding is scoped to `biophysics_engine.run_docking_vina_and_vinardo`, the
production pipeline, none of whose twelve production call sites passes a seed. The
sweep's figures are not affected by it.

Seed 42 is affected by something else. Both of its artefacts are byte-identical to the
campaign's own:

| Seed | Docked pose, coordinates over all 9 modes | Input conformer |
|---|---|---|
| 42 | identical to `contender_mutant_P2A_CAHWRPWHC_3aic.pdbqt` | identical to `contender_mutant_P2A_CAHWRPWHC.pdbqt` |
| 101, 202, 303, 404 | mutually distinct | distinct |

Verified by hashing the coordinate columns of every `MODEL` record: seed 42 and the
campaign pose both digest to the same value, and the other four do not match each
other or it. The input conformers duplicate in the same pattern, which is the
`56e034b2` group above.

The two halves of that table are not equally good evidence, and an earlier version of
this section treated them as though they were. **The conformer match carries no
weight.** Every path that builds this ligand embeds with seed 42 hardcoded or
parameterised to the same value: `biophysics_engine.build_macrocycle_3d` sets
`ETKDGv3` with `params.randomSeed = 42`, and the sweep sets `params.randomSeed = s` on
the same `ETKDGv3` with the same `MMFFOptimizeMolecule` call, so asking the sweep for
seed 42 rebuilds that conformer by construction. An identical input conformer is the
expected result, not a suspicious one. That narrowing came from the manuscript work,
which reached it independently, and it is correct.

One caveat on it, which the files cannot resolve. A third path,
`scripts/run_falsification_campaign.py` line 56, embeds with a plain
`EmbedMolecule(mol, randomSeed=42)`, which is the default method and not `ETKDGv3`,
followed by `MMFFOptimizeMolecule(maxIters=300)`, a 300-iteration cap rather than
500. A cap is not a count: these functions return 0 on convergence and 1 when the
cap was reached first, so neither number may be reported as iterations performed.
That recipe should
not produce byte-identical coordinates to the other two. So the identity is evidence
that both files came from the `ETKDGv3` path rather than from the campaign script, and
nothing in either file records which script wrote it.

**The docked pose match is the evidence.** The campaign's docking ran through
`biophysics_engine.run_docking_vina_and_vinardo` from a call site that passes no
seed, so Vina drew its own. A nine-mode byte-identical match between an unseeded run and a
seed-42 run is not something determinism produces. Two readings remain and the files
distinguish neither: the file is one result standing under three names, or the whole
group came from a single seeded run of the disproof script and was relabelled, in
which case the determinism is real but all three names are still one run. In both
readings seed 42's arm is not an independent replicate. The repository's claim of five
independent conformer and docking seeds is therefore **not supported**: at most four
are independent, and any dispersion computed over all five is computed over a set
containing one non-independent member.

What that costs the repository's two angle 2 claims is not the same for each, and the
difference is worth stating because one of them survives intact.

The **score** summary moves. The published figure is mean -8.10 plus or minus 0.37
kcal/mol over five. On the four independent runs (-8.565, -7.837, -8.374, -7.535) it
is mean -8.078 with population spread 0.4116, the same convention. The sample
standard deviation of those four is 0.4753, which is the figure the manuscript's
variance work already uses, so that work is unaffected.

The **pose** claim does not move. All five docked files are mutually distinct, five
distinct coordinate digests, so the pairwise comparison is over five real poses even
though one of them was not produced by seed 42.

The atom selection has to be stated, because this ligand's files make it easy to get
wrong, and because this package's own analyser got it wrong in the same way until
`c2a2bd1`. The selection now used everywhere in this package is heavy atoms excluding
Meeko glue: the type is read as the last whitespace-separated token of the record, `G0`
through `G3` are dropped as markers rather than atoms, `CG0` through `CG3` are kept as
carbon, and `H`, `HD` and `HS` are dropped. A test bans reading that field by column at
all, and the pytest-free self-test checks the selection, because `RUN_ME.sh` runs the
self-test unconditionally and pytest only if it is installed. Mode 1 holds 104 `ATOM` records, but two of them are Meeko glue markers typed
`G0`, which are not atoms and are excluded here. Two further records are the
macrocycle closure carbons typed `CG0`, which are real carbons and are kept. Columns
78 and 79 alone truncate `CG0` to `CG`, and a selection written on that two-character
field will either count the glue markers as carbon or discard two real ones. The same
truncation is what produced the withdrawn rigid-ring claim recorded in the amendment
log, so it is called out rather than left implicit.

On that selection, mode 1, in place, with no superposition and no fitting: over all
102 real atoms the mean pairwise r.m.s.d. rises from 9.25 to 9.33 A when seed 42 is
dropped, across six pairs instead of ten, with the worst pair at 11.84 A between
seeds 101 and 404, both independent. Over the 84 heavy atoms it rises from 9.04 to
9.11 A, worst pair 11.80 A, the same two seeds. So the conclusion that the score
reproduces and the pose does not strengthens very slightly when the non-independent
member is removed, rather than depending on it.

The manuscript no longer publishes a glue-inclusive figure. As of its commit `f82bc3a`
it publishes the four-run 9.11 A mean, 11.80 A worst pair and 0.39 A centroid spread
over the 84 real heavy atoms, and names 9.34, 12.19 and 0.38 in its own text as what
the earlier figures did. Its four-run values are this package's to the digit, reached
independently on both sides.

The figures it published before that, 9.24 A mean and 12.19 A worst over five, are kept
here because the selection that produces them is worth naming and because the table
below is why this package's own reader was audited. It is mode 1 with the eighteen
hydrogens removed and the two `G0` glue markers kept, 86 records:

| Selection | n | Mean over five | Worst pair |
|---|---|---|---|
| all records | 104 | 9.41 | 12.16 |
| real atoms, glue excluded | 102 | 9.25 | 11.84 |
| **hydrogens removed, glue kept** | **86** | **9.24** | **12.19** |
| heavy atoms, glue excluded | 84 | 9.04 | 11.80 |

So the figures published before `f82bc3a` counted two pseudo-atoms as heavy atoms. The
glue markers sit at the macrocycle closure and move with it, which is why including
them inflates a distance rather than leaving it alone. The correct five-pose values are
9.04 A mean and 11.80 A worst; the four-pose values, which is what both sides now
publish, are 9.11 A and 11.80 A. The conclusion never changed, both being far above the
2.0 A convention, but the figure would have been 0.39 A too large with a pseudo-atom as
the cause. Recorded here because the finding came out of this package's own
atom-selection fix, and because the same table is why that fix was needed.

So the correction needed is to the label and to the score summary, not to the finding.

This is why the `56e034b2` group is not merely untidy. It is the evidence that the
seed sweep's first member is not what the sweep says it is. An earlier revision of this section counted all eight filenames as
covering five distinct results, which was wrong arithmetic on my part, and it also
treated the benign group as part of the defect. Corrected here, and reconciled with
the independent repository-wide count made in the manuscript work.

The defect that remains is the two docked groups. Nothing inside those files records
a seed, a command line, a run identifier or a time, so from the files alone there is
no way to tell whether each was one run saved several times or several runs that
collapsed onto one, and no way to tell the benign case from the real ones without
inspecting the contents by hand.

For these two groups the question was settled from outside the files, by the
repository's version history rather than by anything in the pose data. That history
shows the campaign path created and its content replaced on the same day, and both
audit paths created later in a single commit already holding the replaced content,
never having held anything else. So no independent docking output was ever written to
those two paths: it is one result standing under three names at 3AIC, and the same
pattern gives one result under two names at 1SMD.

The **cause** is not established and is not asserted here. The files carry no seed, no
command line, no run identifier and no timestamp, and the repository's only log file
is empty, so there is no record of how the duplication arose. The supportable
statement is that the duplication is unexplained and that its origin cannot be
attested to. Nothing here claims that anyone copied anything. An earlier guess of mine
that the resume guard accounted for it is withdrawn, because the guard cannot write
one file's bytes under a different file's name.

That the files themselves could not answer this is the whole point. Version history
happened to be available in this instance and will not be in general, which is why the
ambiguity is designed out below rather than audited for afterwards.

- **Every output path is derived, never chosen.** The stem of every file a run writes
  is `t<tier>` followed by the run's kind, ligand identifier, receptor identifier,
  protonation state, box, docking seed, conformer seed, exhaustiveness, a short
  content hash of the receptor file and a short content hash of the ligand file. No
  label is supplied by hand anywhere in the package. Two runs that differ in any one
  of those parameters cannot write to the same path, and two different receptor or
  ligand files cannot either, whatever they are called.
- **The protonation state is named rather than implied.** There is one state in this
  package and it is `as_built_no_pH_model_free_termini`, because the builder goes
  through `Chem.MolFromSequence` and `AddHs`, which applies no pH model and leaves the
  termini free. Naming it means a second state added later cannot silently collide
  with this one.
- **Resume keys on scientific identity, not on the tier label,** so a run requested by
  two tiers is docked once and reported in both, and re-running after an interruption
  cannot duplicate or skip work. The record carries both.
- **Every result record carries its own provenance:** the full Vina command line, the
  seed, exhaustiveness, box centre and size, the Vina version string, the MD5 and
  SHA-256 of both the receptor and the ligand file, a run identifier unique to that
  invocation, start and finish times in UTC, and the SHA-256 of the pose file written.
  The two files sent back are therefore self-describing; nothing has to be taken on
  trust from a filename.
- **An existing result is never overwritten silently.** A pose file sitting at a
  deterministic path that no recorded result claims is an orphan from an interrupted
  or edited run. The run refuses it and says so, and `--overwrite` is the only way
  past. Nothing in the analysis needs that flag.
- **The analysis fails loudly on the failure described above.** `provenance_audit`
  reports it and the analysis exits non-zero if one pose content appears under more
  than one distinct run, if one path was written with more than one content, or if a
  run identifier is reused. The report is written first, so a nine-hour run is never
  discarded over a check that can be read afterwards.
- **It is tested against the real failure, not only against a fixture.**
  `retarget_gtfb/test_provenance.py` takes the duplicated files out of `data/poses/`
  and shows the check catching them, asserts that each of the ten run parameters
  changes the output path, and asserts that a reused run identifier and a path holding
  two contents are both caught. Thirty-eight checks, all passing, run in under a
  second. They are a precondition of the docking rather than a tier of it.

### 4.1c Defect 4: the tight box is smaller than the ligands it would dock

Registered before any run of this package. Every figure here is recomputed from the
committed pose files by a test, so none of it rests on my arithmetic alone.

A ligand's rotation-invariant size is its diameter, the largest distance between two
of its heavy atoms. Vina keeps the whole ligand inside the box, so a rigid body of
diameter D can only take an orientation along a box edge of length e when D is at
most e. Measured over every committed single-conformer pose of every sequence this
package docks, hydrogens and Meeko's G pseudo-atoms excluded and the CG closure
carbons kept:

Over all 972 committed single-model conformers in `data/poses`, which cover the
contenders, the mutants, both null sets and acarbose, the median diameter is 22.37 A
and the largest is **27.31 A**, in `scrambled_39_CHPHPWRWC_1smd_split_3`, an
86-heavy-atom member of the null. The largest is a null member and not a contender,
which matters because the nulls are docked in tiers 2, 3, 4 and 6. Tier 5 holds no null member at all: it is the off-target arm and docks only the contenders. This sentence named tier 5 and omitted tiers 3 and 4 until 2026-12-01, and the amendment log records the correction, because a reader looking up where the nulls run was being told the wrong tier.

| ligand | heavy atoms | median diameter | largest diameter |
|---|---|---|---|
| scrambled_39 CHPHPWRWC, a null member | 86 | 23.05 A | **27.31 A** |
| CPHWRPWHC, the parent | 86 | 22.58 A | 25.91 A |
| CRRRWWRRRRC, the naive baseline | 118 | 23.19 A | 24.59 A |
| CAHWRPWHC, the lead | 84 | 21.54 A | 24.47 A |
| CPHWRAWHC, the P6A mutant | 84 | 22.15 A | 24.27 A |
| acarbose, the native | 44 | 17.53 A | 18.96 A |

How many of the 972 would not fit a given cube edge, which is the quantity that
decides whether a box arm can produce data at all:

| edge | conformers that would not fit |
|---|---|
| 28.0 A, the campaign's box | 0 of 972 |
| 27.0 A | 2 of 972 |
| 26.0 A | 17 of 972 |
| 24.0 A | 132 of 972 |
| 20.0 A | 911 of 972 |
| 19.5 A, the tight box's measured short edge | **936 of 972** |
| 14.0 A, my superseded estimate of that edge | 972 of 972 |

My first version of this table gave 25.91 A as the maximum, because I measured the
four contenders and acarbose and not the nulls. The test that recomputes the figure
from the files is what caught it. The correction makes the 28 A box tighter than I
said, 0.34 A per side rather than 1.04 A, and leaves every conclusion below standing.

Three consequences, in order of how much they matter.

**The claim that 28 A is a very large search volume for these ligands is withdrawn.**
It was the stated rationale for testing box size at all. The most extended conformer
on record reaches 27.31 A, so a 28 A cube leaves 0.34 A per side for it. The smallest
cube that holds every one of the 972 is 28 A, with 2 A of clearance per side it is
32 A, and with 4 A it is 36 A. The campaign's box is therefore at the bottom of the
range these ligands can be docked in, not the top of it. The box may still be large relative to the
binding cleft, which is a different and untested concern, and nothing here supports or
refutes it.

**The tight arm, tier 3, would measure truncation rather than a smaller search.**
`tight_auto` is built as the acarbose bounding box plus 8 A per axis. The first version
of this section estimated its short edge at about 14 A from acarbose conformers taken
from `1SMD`, whose sorted bounding-box axes measure 5.93, 11.73 and 14.41 A at their
medians. **That estimate is superseded by measurement.** The run of 2026-11-28 built the
box from the acarbose bound in `8FJC`, whose extent is 14.77, 11.49 and 12.66 A, giving
`tight_auto` = `[23.0, 19.5, 21.0]` and a shortest edge of **19.5 A**
(`out/boxes.json`). At 19.5 A, **936 of the 972** committed conformers would be refused,
not all 972: the arm is unusable rather than empty, and acarbose itself now fits. The
conclusion is unchanged and the figure behind it is not mine but the structure's. Even
at 20 A, 911 of the 972 would not fit. Decision rule 1, the acarbose
redocking gate, is evaluated per box, and acarbose is both the smallest ligand here and
the one the box was sized from, so any edge at which that gate can still be read is one
where the contenders are the more constrained of the two. A reordering measured there
would read as box size when it was reach.

**An axis-aligned bounding box is not a rotation-invariant measure of a molecule.**
The same acarbose conformer measures 5.93 A on one axis and 14.41 A on another. A box
built from one inherits the arbitrary orientation of whatever frame the coordinates
happen to be in, so the same complex solved in a different crystal setting would give a
different pre-registered box. The diameter does not have that property, which is why
the per-run check uses it.

**What changes now, and what does not.** Nothing is dropped or resized on my own
judgement: tier 3 stays exactly as registered until its author decides, because
redefining a pre-registered arm is not a correction of a mistake, it is a change of
experiment. What is added is that no run can now pretend the ligand fitted when it did
not. `dock_one` measures the ligand before docking, refuses the run when the diameter
exceeds the shortest edge, and records `ligand_diameter_A`, `box_min_edge_A` and
`box_clearance_per_side_A` on every result; the analyser requires the first two as
provenance and names any box arm that ends with no usable rows instead of folding it
into a count. The practical effect, if tier 3 is run unchanged, is an arm that is
refused rather than an arm that quietly reports constrained scores.

**Confirmed by the run, not only predicted.** All 56 runs of the 2026-11-28 campaign
docked in the 28 A box, every one recorded its own fit, and the fit check refused
nothing: the smallest clearance on record is 1.451 A per side, for the naive 11-mer
baseline at a diameter of 25.098 A. No run in that set was in the tight box, so the
arm's unusability has still not been observed directly, only computed.

**Not affected:** tiers 1, 2, 4, 5 and 6 all dock in the 28 A box, which fits all 972
conformers on record, so the runs this package has been asked for are unaffected. Of
the full six-tier plan, 87 runs sit in the tight box and all of them are tier 3. The
one caveat on the 28 A box is that 0.34 A per side is thin: a freshly built conformer
more extended than any of the 972 would be refused rather than docked, and the
refusal would be recorded with both numbers rather than scored. That is the intended
behaviour, and it is the reason the reference figure is called a lower bound.

**The open decision, for the author.** Either drop tier 3 and record that the box-size
hypothesis was rejected on arithmetic before any compute, or restate it in the only
direction available, a box larger than 28 A, which tests whether the campaign's box was
too small rather than too large. Both are defensible. Neither is mine to take.

### 4.2 Measurements made from the results, costing no docking runs

Four things are computed from data the run already produces. Each is here because a
claim in the existing campaign cannot be adjudicated without it.

1. **Minimum detectable effect.** An exact one-sided permutation test on *n* nulls
   returns p = (k+1)/(n+1), so *n* bounds the question before any score exists. On
   the existing 39-member null the smallest attainable p is 0.025, and to reach
   p < 0.05 the candidate must beat every null member, which means scoring at or
   below the best of them. On the ledger's own numbers that threshold is
   -9.378 kcal/mol, which is **1.035 kcal/mol better than the null mean** of
   -8.3433 kcal/mol. The margin actually at issue is **contrast A**, 0.129 kcal/mol,
   the lead against its parent. The floor is **8.02 times** that margin. The test this
   floor belongs to is **contrast B**, the lead against the scrambled null, where the
   lead is 0.152 kcal/mol on the wrong side and 23 of 39 controls score at least as
   well. So the gate reads: the only positive margin in the data is contrast A's
   0.129, the test that would have to detect it is contrast B's, and contrast B's
   floor is eight times the margin. **This is what gates the wording of the
   conclusion.**

   The margin is computed from the ledger at run time rather than carried here as a
   constant, because an earlier revision of this section asserted a claimed advantage
   of 0.15 kcal/mol, naming no contrast, and that figure has no source anywhere in the
   repository. It
   appears in no document, no result file and no script, and the only stated threshold
   in the project is the +0.70 kcal/mol alanine hotspot gate, which measures something
   else. The number was mine and it should not have been pre-registered as his.
   Withdrawn, and replaced by a quantity with a file behind it.
   Without it, a p value above 0.05 reads as "no effect" when what it means is "no
   power", and those are different claims. Reported for every null test, both
   pairings, both summary statistics.

   **What a larger null would not buy.** The obvious remedy is to enlarge the null,
   and it does not work here, which is worth stating before anyone spends a week on
   it. The n in (k+1)/(n+1) bounds the smallest p attainable, so a larger null does
   lift that bound. But the test itself asks whether the candidate falls in the most
   extreme 5 percent of its own permutation distribution, and that boundary is a
   property of the distribution's spread, not of its size. The existing null has a
   standard deviation of 0.470 kcal/mol, so the 5 percent boundary sits about
   **0.773 kcal/mol** better than the null mean and stays there however many
   permutations are drawn. A larger null estimates that boundary more precisely; it
   does not move it, though it does relax what is *attainable* and that is worth
   quantifying rather than waving at. At n = 39 the candidate must beat every control,
   which on this null means 2.203 standard deviations better than the mean, or
   1.035 kcal/mol. As n grows the required rank relaxes: the largest number of controls
   the candidate may lose to is the largest j with (j+1)/(n+1) < 0.05, so j = 0 at
   n = 39, 8 at n = 199 and 48 at n = 999, and the required quantile rises toward 0.05
   from below (0.0250, 0.0450, 0.0490). The requirement therefore falls from
   2.203 standard deviations toward 1.645 and stops there, which in kcal/mol is 1.035
   falling to 0.773. **A larger null buys 25 percent and then nothing.** The
   0.129 kcal/mol margin is **0.275 standard deviations** from
   the null mean, and against the null the lead falls on the wrong side entirely: its
   -8.191 kcal/mol is 0.152 kcal/mol **worse** than the null mean of -8.343, with
   59 percent of null members scoring at least as well. So the honest statement is
   not that the effect is small and the sample too small to see it. It is that an
   advantage of this size is not distinguishable from sequence-order noise **however
   many control sequences are added**.

   That phrasing is deliberately narrower than "at any sample size", which overreaches
   and a reviewer would catch. Adding controls does not move the boundary, but
   averaging *m* docking seeds per control shrinks the measured spread by about the
   square root of *m*, so measurement effort does move it. Quantified at the 0.129
   margin and the null's spread of 0.4697 kcal/mol: reaching the one-sided 5 percent
   boundary needs **36 seeds per control**, about 1,440 docking runs across 39
   controls and one candidate, and 80 percent power needs **82 seeds**, about 3,280
   runs. So the honest claim is that the effect is beyond reach at this level of
   replication, with the cost of buying it stated, rather than beyond reach in
   principle.

   Whether that cost is worth paying is a separate question and the answer is
   probably no: 0.129 kcal/mol is **4.5 percent** of the 2.85 kcal/mol standard error
   Trott and Olson report over their own benchmark set, and even the 1.035 kcal/mol
   needed to beat every control is **36.3 percent** of it. Resolving a margin of that
   size would be a claim about the scoring function rather than about the peptide,
   which is why this stays a method result. `analyze.py` prints this as
   `power_by_best.asymptotic_requirement_kcal` and
   `effect_in_null_terms.advantage_in_null_sd` on every null test, so the sentence in
   the paper is read off the output rather than reasoned about afresh.
2. **Score against ligand size.** Vina's reported affinity grows with heavy-atom
   count. Regressed over all 260 contenders in the existing ledger, which span 60 to
   118 heavy atoms, the slope is **-0.0234 kcal/mol per heavy atom**
   (Pearson r = -0.282, r-squared = 0.08). The existing null is built from
   permutations of the wild type at 86 heavy atoms while the lead it is compared
   against has 84, so the published comparison carries a 2-atom size difference worth
   about **-0.047 kcal/mol**, roughly 36 percent of contrast A's 0.129 kcal/mol. Null B
   fixes the pairing; the slope is reported so that the residual size term can be
   subtracted rather than assumed away. Where a subset spans fewer than five heavy
   atoms the slope is withheld rather than printed, because a slope fitted over a
   two-atom span looks authoritative and is not.
3. **Ligand efficiency beside the raw score.** Score divided by heavy-atom count, with
   the rank correlation between the two orderings and whether they pick the same
   winner. A ranking that reverses between them is a ranking by molecular weight.
4. **Vina against Vinardo, with what that is not.** Rank correlation and mean absolute
   difference. Vinardo is a reparameterisation of the same functional form, scored on
   the same pose by the same program, so agreement between them is one method agreeing
   with itself and is not independent confirmation. It is reported because
   disagreement would be informative, not because agreement is.

These feed a single `noise_floor` block that puts the claimed advantage beside the
docking-seed spread, the embedding-seed spread, the pose spread across seeds, Vina's
reference standard error and the minimum detectable effect, so that decision rules 4,
5 and 6 below can actually be adjudicated instead of discussed. A more negative score
is better, so an advantage is the null mean minus the candidate's score, and a
negative advantage means the candidate scored worse than its own null.

## 5. Decision rules, fixed in advance

Each is stated with what the outcome would mean, so no result can be reinterpreted
after it arrives.

| # | Test | Threshold declared now | If it fails |
|---|---|---|---|
| 1 | **Redocking calibration.** Symmetry-corrected RMSD of redocked acarbose against its crystallographic pose. | Under 2.0 A | Over 2.0 A means the protocol cannot reproduce a pose that is known to be correct in this box. No pose-level claim about any other ligand is then supportable, whatever the scores are. The existing campaign reports 4.51 A on 3AIC and proceeded anyway. This package will not. |
| 2 | **Primary null test.** Lead CAHWRPWHC against null B, composition matched. | Exact one-sided empirical p below 0.05 | At or above 0.05 the lead is indistinguishable from a random ordering of its own residues, and the campaign has no sequence-specific signal. That is the declared negative outcome and it is an acceptable result. |
| 3 | **Secondary null test.** Wild type CPHWRPWHC against null A. | Same | Same. Reported whatever it shows. |
| 4 | **Seed sensitivity.** Spread of Vina scores across docking seeds for a single molecule. | Any score difference claimed between molecules must exceed this spread | If seed spread exceeds the lead-minus-null difference, that difference is search noise and no ranking is reportable. |
| 5 | **Starting-conformer sensitivity.** Spread across five ETKDGv3 embedding seeds. Meeko opens the macrocycle at one bond, so Vina samples the resulting torsions, but bond lengths, bond angles and the ring-closure geometry stay as the embedding set them. | Same | If conformer spread exceeds the lead-minus-null difference, the campaign measured conformer-generation luck. |
| 6 | **Pose convergence.** Heavy-atom RMSD between the top poses from different docking seeds. | Reported separately from score convergence, never conflated with it | Converged scores with divergent poses means the scoring function is reaching the same number by different arrangements, which is a known failure mode of large boxes and is not evidence of a binding mode. |
| 7 | **Mode gap.** Energy difference between pose modes 1 and 2. | Reported, no threshold | A gap under about 0.3 kcal/mol means the top pose is not meaningfully preferred over the runner-up. |
| 8 | **Box-size effect.** Score and rank change between the 28 A and tight boxes. | Reported, no threshold | A reordering of lead against controls between boxes means the original ranking was an artefact of box size. **Qualified by defect 4 (4.1c):** the tight box as defined is shorter than every contender's diameter, so a reordering there may be truncation of the ligand's reachable orientations rather than box size. This rule cannot be read at all until tier 3's definition is settled. |
| 9 | **Off-target selectivity.** Delta delta G against 1SMD and 1LZ1. | Must exceed about 1 kcal/mol to be discussed at all | Vina's own standard error on its reference set is around 2.85 kcal/mol. Differences well inside that are not selectivity. |
| 10 | **Geometry integrity.** Cys1 SG to CysN SG distance in every built ligand. | 2.00 to 2.15 A | Outside that range the disulfide is not a disulfide and the molecule docked was not the molecule intended. |
| 11 | **Provenance integrity.** No pose content under more than one run, no path holding more than one content, no reused run identifier. | Zero of each | Any one of them means two results cannot be told apart, so no number in the set can be attributed. This gate runs before any other is read and the analysis exits non-zero when it fails. It is the gate the existing campaign has already failed: two docked results under five filenames, one of them the lead's headline -8.191. |
| 12 | **Power.** Minimum detectable effect from the null's own size and spread, against the margin being claimed, with both named by contrast. | Contrast A's margin must exceed contrast B's minimum detectable effect before any verdict is read. A figure stated without its contrast fails this rule on its own | Where the claimed difference is below the floor, the correct word is uninformative, not negative. A test that could not have found an effect of the claimed size has not ruled one out. On the existing 39-member null the floor is 1.035 kcal/mol against a sourced margin of 0.129, so this gate decides how the result is written up whichever way the p value falls. A second, harder floor is reported beside it: the 5 percent boundary of the null's own spread, 0.773 kcal/mol at a null standard deviation of 0.470, which no sample size moves. A margin below that boundary is to be reported as beyond reach at this level of replication, in the same breath as its price: at contrast A's 0.129 kcal/mol against a control spread of 0.4697, about **36 seeds per control** to reach the one-sided 5 percent boundary, roughly **1,440 docking runs**, and **82 seeds** for 80 percent power, roughly **3,280 runs**. Not "a small effect awaiting more data", and not "beyond reach in principle", because adding controls cannot move the boundary but averaging seeds can. The margin is computed from the ledger, never carried as a constant. |

### What a positive result would and would not establish

If tests 1 through 5 all pass, the correct claim is: *in this docking protocol, on
this structure, the lead scores better than permutations of its own sequence, with
a converged pose, beyond seed and conformer noise.* That is a hypothesis worth
testing at the bench. It is not evidence of inhibition. Docking scores are not
binding affinities, and this is a rigid-receptor calculation on a macrocycle whose
ring is opened at one bond from a single embedded conformer, which is close to the
worst case for the method. No claim about
activity, potency or selectivity follows from any outcome here.

### What a negative result would establish

Equally little about the molecule, and quite a lot about the campaign. A null result
would say the computational screen does not support its lead, which is a publishable
negative finding about the method and the screen, and is the honest endpoint if that
is what the numbers show.

### How a difference below the floor is to be reported

If the primary test returns p above 0.05 while the claimed difference sits below the
minimum detectable effect, the supportable sentence is that **the screen does not
discriminate the lead from matched permutations of its own residues, and is not
powered to, so it supports neither the molecule nor its absence.** It is not "the
peptide does not bind", which docking cannot establish, and it is not "the peptide
binds weakly", which the scores do not support either. A larger null would be needed
to make the test informative, and the number required follows from the floor rather
than from preference.

## 6. Known limitations, stated now rather than discovered later

1. **Docking alone establishes neither activity nor inactivity.** Both directions
   are unsupported. A score is not an affinity.
2. **The receptor is rigid.** GH70 glucansucrases have a mobile cleft; a single
   crystal conformer cannot represent it.
3. **Ring sampling is partial, not absent.** Meeko opens the macrocycle at one
   bond, so Vina samples the torsions that opening exposes. It does not sample bond
   lengths, bond angles or the ring-closure geometry, all of which are fixed by a
   single ETKDGv3 embedding per sequence. Tier 4 measures how much the choice of
   embedding matters; it does not remove the dependence. An earlier revision of this
   document stated that the ring was rigid and that no ring sampling occurred at
   all. That was wrong and is corrected in section 2.3, defect 3.
4. **One receptor conformation, one protonation state.** pH 7.4 Gasteiger charges,
   though the relevant environment in dental plaque is acidic. The existing campaign
   has the same limitation.
5. **Crystallisation artefacts.** 8FJC was grown from 2 M ammonium sulfate. Sulfate
   may occupy the negatively charged subsites that an arginine-rich ligand would
   target. Heteroatoms are stripped for docking and any within 6 A of the box centre
   are reported, because a cationic ligand scoring well in a site a sulfate occupies
   in the crystal is a finding that needs stating.
6. **Vinardo rescoring is a rescore, not an independent method.** It shares the
   pose. Agreement between Vina and Vinardo is weaker evidence than it appears.
7. **No solvation, no entropy, no explicit water.** Standard for grid docking and
   a standing limitation of every number in this package and the previous one.
8. **Null B is one of many possible nulls.** It fixes composition and net charge and
   varies order. It does not control for, say, hydrophobic moment or the position of
   the tryptophans.
9. **n equals 39 bounds the achievable p-value.** With 39 null members the smallest
   attainable exact p is 1/40, which is 0.025. A single test can clear 0.05; it
   cannot support a strong claim of significance on its own.
10. **Grid docking is being asked to do something it was not built for.** AutoDock Vina
    was parameterised and validated on small drug-like ligands. These are 1.2 kDa
    macrocyclic nonapeptides with roughly 14 rotatable branches and, because Meeko did
    not open the ring, no ring sampling at all. The existing campaign's own data show
    what that costs: at Angle 2 in `data/exhaustive_disproof_report.json`, five seeds
    land poses 9.24 A apart on average and 12.19 A apart at worst while the scores vary
    by only 0.371 kcal/mol, which is a scoring surface too flat to discriminate between
    genuinely different placements; and at Angle 10 the linear heptapeptide AHWRPWH
    scores -9.25 against the cyclic -8.191, so on this scoring function the constraint
    the whole design rests on is a penalty. Neither observation is a reason to stop
    docking, but both are reasons that a score difference of a few tenths of a
    kilocalorie between two peptides cannot carry a claim about binding. The 2.0 A
    redocking gate in the decision rules exists for this reason and gates every
    pose-level claim here. If it fails, the honest output of this package is a
    methodological negative, not a weaker version of a positive.
11. **One number in the source paper is internally inconsistent, and this package
    follows the version that is independently checkable.** Schormann et al. 2023 state
    in their introduction that the GtfC active site consists of Asp437 as nucleophile,
    Glu431 as acid/base and Asp959 as transition-state stabiliser. Those are the same
    three residues the same paragraph gives as Ca2+-coordinating, and the paper's
    discussion, its section 3.2 and its Table 4 all give the triad instead as Asp477,
    Glu515 and Asp588. Table 4's residue-by-residue PISA comparison is the checkable
    one, so the validator uses it: GtfB Asp451, Glu489, Asp562 and Trp491, every pair
    at the same 26-residue offset. The introduction's sentence appears to reuse the
    calcium-site numbers by mistake. This is recorded because the package's residue
    checks would be wrong if the other reading were right, and because a referee may
    raise it.

## 7. Provenance

- Sequences are generated mechanically from `data/contenders_ledger.csv`, not
  transcribed. `sequences.json` records the SHA-256 of the ledger it was built from.
- Null B is drawn with a fixed seed from the enumerated set of distinct permutations
  of the lead's interior positions, with the lead itself excluded, and every member
  is asserted to match the lead's composition.
- The receptor file's SHA-256 is recorded at validation and compared on every later
  run. If it changes, the run stops rather than silently mixing two receptors into
  one result set.
- Every docking record carries its receptor id, box id, docking seed, conformer seed,
  torsion count, Vinardo scoring context and full mode list.
- No number in this package is copied from any previous artefact. `analyze.py`
  recomputes all of them from the raw records, and its statistics are checked by
  `analyze.py --self-test` against cases with known answers before any real analysis
  is allowed to run.
