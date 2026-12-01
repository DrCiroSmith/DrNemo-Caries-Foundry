---
title: 'DrNemo-Caries-Foundry: Automated Structural-Biology Design and Biophysical Falsification Suite for Candidate Biofilm Inhibitors'
tags:
  - structural biology
  - computational chemistry
  - cyclic peptides
  - directed evolution
  - Streptococcus mutans
  - AutoDock Vina
  - RDKit
  - LangGraph
authors:
  - name: Roi Castrellon, DDS
    # Add verified ORCID from orcid.org/register before JOSS submission
    affiliation: 1
affiliations:
  - name: DrNemo Oral Biophysics Research, Miami, FL, USA
    index: 1
date: 15 November 2026
bibliography: paper.bib
---

# Summary

Dental caries is a polymicrobial biofilm disease driven by the diet and by interactions between the microbiota and the biofilm matrix on a solid surface [@Bowen2018]. *Streptococcus mutans* is a matrix-producing pathogen in that community, secreting the exoenzyme Glucosyltransferase-SI (GTF-SI, gtfC gene product, UniProt P13470), which uses dietary sucrose to synthesize glucan. The structural study of this enzyme describes it as synthesizing both soluble and insoluble glucan [@Ito2011], so it is not solely an insoluble-glucan synthase; the insoluble $\alpha$-1,3-linked fraction is the one that anchors bacteria to the enamel surface and limits diffusion, holding acid against the tooth.

Traditional oral antimicrobials such as chlorhexidine broadly eliminate bacteria, disrupting the commensal oral microbiome and inducing dysbiosis. `DrNemo-Caries-Foundry` is an open-source, automated computational biology framework that designs, screens, and attempts to falsify candidate macrocyclic peptide inhibitors directed against the catalytic cleft of *S. mutans* GTF-SI. It combines multi-agent state machines, all-atom conformer generation by RDKit distance geometry followed by an MMFF94 minimisation call whose return value the run that produced the deposited conformers discarded [@Halgren1996; @Landrum2020], empirical grid-based docking via AutoDock Vina v1.2.7 [@Trott2010; @Eberhardt2021], and a six-gate Popperian screening battery, reported in `FALSIFICATION_BENCHMARK.md`. A separate and larger disproof battery of twelve angles, `scripts/run_exhaustive_disproof.py`, is then run against whatever the six gates pass. The lead candidate clears all six screening gates, which is not corroboration, and the audit of the twelve-angle run and of the campaign behind it is reported in `paper/negative_result_GTF-SI.md`. The software is offered as an instrument for subjecting generated sequences to falsifiable tests, not as evidence that any sequence it produced binds anything.

# Statement of Need

A significant challenge in modern machine-learning-driven drug discovery is the reliance on surrogate heuristic scoring functions. Heuristics based on charge density, sequence composition, or uncalibrated contact potentials frequently reward trivial patterns (such as poly-cationic sequences) while failing to account for steric clashes, host off-target cross-reactivity, oral enzymatic digestion, or formulation incompatibilities.

`DrNemo-Caries-Foundry` addresses this challenge by embedding the Popperian principle of falsifiability directly into the automated design loop [@Popper1959]. Rather than searching solely for confirmatory signals, the platform actively executes an automated falsification battery:
1. **Redocking Calibration:** Redocking the crystallographic acarbose of *S. mutans* GTF-SI (RCSB PDB: `3AIC`, 3.11 Å resolution, solved in complex with acarbose and maltose) [@Ito2011] against the 2.0 Å convention for a correct bound-structure prediction [@Trott2010]. On this target the calibration fails and is recorded as failing: the symmetry-corrected heavy-atom RMSD is 4.507 Å and the centroid displacement 3.03 Å, so the setup places the ligand in the right cleft and does not reproduce its binding mode.
2. **Host Off-Target Counter-Screening:** Quantifying selectivity against human salivary $\alpha$-amylase (RCSB PDB: `1SMD`, 1.60 Å resolution) [@Ramasubbu1996] to ensure host dietary digestion is unhindered.
3. **Sequence-Scrambled Null Distributions:** Generating sequence permutations of the parent peptide ($N=39$), which are composition-matched to the parent and not to the lead, and a linearized control, to test whether a candidate separates from sequences of its own composition. The lead does not separate: 23 of the 39 controls score at least as well as it does.
4. **Alanine-Scanning Hotspot Mapping:** Testing every position for an energetic anchor. None was found.
5. **Oral Enzymatic Stability:** Scanning for salivary trypsin-like kallikreins and microbial *Porphyromonas gingivalis* RgpB gingipain cleavage motifs.
6. **Colloidal and Microenvironmental Biophysics:** Simulating Donnan equilibrium potential in cationic chitosan-tripolyphosphate (TPP) nanoparticle matrices and evaluating pH-dependent protonation across the cariogenic Stephan curve [@Stephan1944].

# Computational Architecture

The system is organized into modular layers orchestrated by Python:

```
[ CycleDesigner Node ] --> Conformationally Constrained Macrocycles (C...C)
          |
[ Solubility Shield ]  --> Chitosan Matrix & Donnan Equilibrium Gating
          |
[ RDKit Conformer Gen ]--> Distance Geometry + MMFF94 Minimisation Call
          |
[ AutoDock Vina v1.2 ] --> Empirical Grid Docking against RCSB 3AIC & 1SMD
          |
[ Falsification Suite] --> 6-Gate Screen, then 12-Angle Disproof Battery
          |
[ Synthesis Pipeline ] --> Automated Solid-Phase Peptide Synthesis (SPPS) Manual
```

1. **Macrocyclic Conformer Engine:** Cyclic peptides ($C\dots C$) are built *in silico* with disulfide macrocyclization clamps, modeled via RDKit distance geometry, and passed to an MMFF94 minimisation call. The run that produced the deposited conformers discarded that call's return value, so the repository cannot state which force field, if any, minimised any deposited structure.
2. **Docking Engine:** Automated receptor preparation and OpenBabel/Meeko transduction prepare target PDBQT files with Gasteiger partial charges. Docking grid dimensions are centered on catalytic cleft coordinates ($x=192.072, y=44.370, z=197.309$ for `3AIC`; $x=8.778, y=49.724, z=17.278$ for `1SMD`) using uncompressed $28.0\text{ \AA}$ search grids, which are uniform across both targets. Search exhaustiveness was not uniform across the campaign that produced the figures below: 16 for the redocking calibration, the linearized control, the parent peptide, the naive eleven-mer and all seven alanine-scan mutants; 8 for the 39 scrambled nulls and the first-wave contenders; and 4 for the generation 2 and generation 3 candidates. Any comparison that crosses those groups crosses a change in search effort.
3. **Interactive Studio:** A zero-backend client-side viewer implemented with `3Dmol.js` renders real dual-chain complexes (Chain A: GTF-SI pocket, Chain B: cyclic peptide) directly in the browser with biophysical binding poses and charge spectrum mapping.

# Case Study: Empirical Falsification of Heuristic Leads

To validate the framework, this benchmark contrasts a high-scoring naive poly-arginine candidate (`CRRRWWRRRRC`) generated by heuristic charge-density optimization against the initial lead (`CPHWRPWHC`) and the candidate carried forward from it, its P2A mutant (`CAHWRPWHC`). That candidate is not a Pareto champion and is not corroborated: on the recorded objectives it is dominated by nine of the seventeen other candidates that survived every gate, and it ranks last of eighteen on selectivity. It is presented here as the lead the campaign pursued, which is a different thing:

| Biophysical Evaluation Parameter | Naive Poly-Arginine (`CRRRWWRRRRC`) | Initial WT Lead (`CPHWRPWHC`) | Lead carried forward (`CAHWRPWHC`) | Popperian Outcome |
| :--- | :--- | :--- | :--- | :--- |
| **GTF-SI (3AIC) Vina Affinity** | $-7.586\text{ kcal/mol}$ | $-8.062\text{ kcal/mol}$ | $\mathbf{-8.191\text{ kcal/mol}}$ | Lead lies inside its own null distribution: 23 of 39 scrambled controls score at least as well |
| **Amylase (1SMD) Vina Affinity** | $-7.580\text{ kcal/mol}$ | $-7.902\text{ kcal/mol}$ | $\mathbf{-7.343\text{ kcal/mol}}$ | Host Off-Target Counter-Screen |
| **Host Selectivity ($\Delta\Delta G$)** | $-0.006\text{ kcal/mol}$ | $-0.16\text{ kcal/mol}$ | $\mathbf{-0.85\text{ kcal/mol}}$ | **Naive and WT fail the $\le -0.80$ gate; P2A clears it by $0.05\text{ kcal/mol}$, which is 1.8 per cent of the scoring error the same engine is benchmarked at** |
| **Oral Protease Cleavage Sites** | **7 sites** (Salivary degradation) | **0 sites** (Pro-shielded `RP`) | **0 sites** (Pro-shielded `RP`) | Baseline Falsified (Enzyme Lysis) |
| **Chitosan Donnan Compatibility** | Net Charge $+7.00 > +4.0$ | Net Charge $+2.05 \le +4.0$ | Net Charge $\mathbf{+2.05 \le +4.0}$ | Baseline Falsified (Entrapment) |
| **Stephan-Curve pH Switch ($\Delta Q$)** | $\Delta Q = \mathbf{0.00}$ (no titratable histidine) | $\Delta Q = \mathbf{+1.62}$ | $\Delta Q = \mathbf{+1.62}$ ($Q_{5.2} = +2.75$) | Henderson-Hasselbalch composition arithmetic only: the shift is $+0.809$ per histidine, so this column counts histidines |
| **Disulfide Bridge Integrity** | $d_{S-S} = 2.06\text{ \AA}$ | $d_{S-S} = 2.06\text{ \AA}$ | $d_{S-S} = \mathbf{2.06\text{ \AA}}$ | All three are cyclic and this row separates none of them. The linearized control `SPHWRPWHS` is a different candidate and is not in this table |
| **OpenMM Relaxed Potential Energy** | $-5,985.78\text{ kJ/mol}$ | $-1,165.5\text{ kJ/mol}$ | $\mathbf{-1,235.93}$ or $\mathbf{-1,234.68\text{ kJ/mol}}$ | Isolated macrocycle in implicit solvent, minimisation only, no integrator stepped and no receptor present. Not comparable across composition: 118 heavy atoms against 86 and 84. The two records of the lead disagree and neither is preferred here |
| **Overall Scientific Verdict** | **FALSIFIED (failed multiple gates)** | **FALSIFIED (amylase cross-reactivity)** | **SURVIVED ALL GATES, which is not corroboration: it is dominated by 9 of the 17 other survivors and does not separate from its scrambled nulls** | **No candidate advanced on evidence of inhibition** |

**Four cells in this table disagreed with the run record, and they are corrected above rather than footnoted.** Every number in it was traced back to the file it comes out of. The naive control's amylase score was published as $-6.500\text{ kcal/mol}$ and its selectivity difference as $-1.09\text{ kcal/mol}$; `data/contenders_ledger.csv` records $-7.580$ and $-0.006$ for that sequence, and the withdrawn pair appears in no artefact in the repository. The two withdrawn figures were arithmetically consistent with each other, because $-7.586$ against $-6.500$ gives exactly $-1.086$, so an internal check of the table would have cleared them; only comparison against the ledger catches them. The consequence is not cosmetic. At $-1.09$ the naive poly-arginine baseline clears the $\le -0.80$ selectivity gate and outranks the lead on the one axis the lead was advanced for; at the recorded $-0.006$ it is indistinguishable between the target and the host enzyme and fails that gate outright. The wild-type relaxed potential energy was published as $-1,166.06\text{ kJ/mol}$, a figure that likewise appears in no artefact, where both the ledger and `demo_data/results/falsification_benchmark.json` record $-1,165.5$. The naive control's entry in that row was published as N/A while the ledger records $-5,985.78\text{ kJ/mol}$ for it. The same two naive-control cells were found and corrected in `FALSIFICATION_BENCHMARK.md` earlier in this review, and the test written then parsed that file alone, so the defect survived here in a document that carries an author's name. That is the seventh time in this audit that a defect found in one file turned out to sit in others.

Alanine scanning of the wild-type scaffold `CPHWRPWHC` ($-8.062\text{ kcal/mol}$), of which the lead `CAHWRPWHC` is the `P2A` mutant, identified **no energetic anchor**. Only three of seven substitutions lose any affinity at all (`H3A` $+0.193$, `W7A` $+0.257$, `H8A` $+0.084\text{ kcal/mol}$), and none approaches the $+0.70\text{ kcal/mol}$ threshold set in advance for a hotspot, so the scan does not support a residue-level binding hypothesis. Three substitutions improve the docking score (`W4A` $-0.207$, `R5A` $-0.469$, `P6A` $-0.828\text{ kcal/mol}$), which is itself evidence that the score is not reading sequence-specific contacts: removing a tryptophan, an arginine or a proline from a nine-mer should not improve a specific interaction. `P6A` also opens a trypsin cleavage site at Arg5 that the wild-type proline turn shields, so its apparent affinity gain is a liability. These shifts are reported against the $2.85\text{ kcal/mol}$ standard error that Vina's authors report for predicted against experimental binding free energies over their 190-complex test set [@Trott2010], which is also the source of the $2.0\text{ \AA}$ redocking convention applied above. The same source reports $2.75\text{ kcal/mol}$ for the 116 of those complexes that are outside the training set, so $2.85$ is the more conservative of the two figures available. It is a benchmark-wide affinity error and not a discrimination threshold for a selectivity margin, and the hotspot threshold, not that figure, is what the scan is judged against. OpenMM Amber14/GBn2 implicit-solvent minimisation measures isolated macrocycle conformational strain relaxation rather than cross-composition free energy. Every finding here is an in silico hypothesis and requires wet-lab enzymatic and cellular falsification.

# Scope and Wet-Lab Validation Boundary

AutoDock Vina rigid-receptor grid docking, Vinardo empirical scoring, and OpenMM implicit-solvent energy minimization serve as rigorous in silico candidate triage and falsification filters. Computational docking cannot substitute for experimental wet-lab verification. Confirmatory testing, including surface plasmon resonance (SPR) equilibrium binding assays ($K_D$), radiolabeled sucrose glucan synthesis inhibition ($IC_{50}$), saliva-coated hydroxyapatite (sHA) adsorption kinetics, and multi-species dental biofilm demineralization assays, is strictly required prior to any clinical or therapeutic claims.

# Software Design & Reproducibility

`DrNemo-Caries-Foundry` is fully containerized via Docker and automated via continuous integration on GitHub Actions. All biophysical metrics, docking poses in PDBQT format, and SQLite databases are versioned and reproducible. A Standard Operating Procedure is provided as Jupyter notebooks (`notebooks/SOP_01_Biophysical_Falsification_Protocol.ipynb` and its companions). Regenerating the published docking scores from raw coordinates is not possible: every call site that produced them left AutoDock Vina's seed unset, so a rerun does not return the deposited numbers. Four independent rebuild-and-redock runs of the lead span $1.03\text{ kcal/mol}$. The engine now accepts a seed, which fixes future runs and not the deposited ones. This is documented in `paper/negative_result_GTF-SI.md`.

# Acknowledgements

The author acknowledges the Protein Data Bank (RCSB PDB) for structural coordinate accessibility (`3AIC` and `1SMD`) and the developers of AutoDock Vina, RDKit, Meeko, and OpenMM for open-source biophysical infrastructure.

# References
