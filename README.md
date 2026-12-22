# Population-Anchored Computational Toxicology Prioritizes Candidate Multi-Target Pathways of Bis(1,3-dichloro-2-propyl) Phosphate Toxicity

Data, structural inputs, summary tables, and analysis scripts accompanying the revised manuscript submitted to *Toxicology Mechanisms and Methods* (Taylor & Francis; Submission ID: `261598164`).

**Authors:** Xinhao Jin, Qi Sun* (Capital Medical University, Beijing, China)

## Repository Structure

- **`01_target_lists/`** — The 159-gene BDCPP candidate pool (`BDCPP_STRING_input_159_FINAL.txt`), 61 structurally druggable docked targets (`COMPLETE_DOCKING_WITH_SD_61.csv`), and multi-platform prediction summaries (SuperPred, SwissTargetPrediction, TargetNet, PharmMapper).
- **`02_transcriptomics_gse133076/`** — Zebrafish TDCPP hepatic transcriptome (`GSE133076`) orthologue mapping, GSEA, exact hypergeometric over-representation, and 1,000-random-set null permutation summaries.
- **`03_docking_and_openfold3/`** — Rigid-receptor docking scores, AutoDock Vina 1.2.5 comparative/decoy benchmark (`BDCPP_anion`, `BDCPP_neutral`, `TDCPP`, `DPHP`, `BCEP`, and 6 unrelated decoy proteins), OpenFold3 co-folded poses and confidence metrics, Kabsch-aligned heavy-atom RMSDs, and unrelated-ligand negative-control query configurations.
- **`04_molecular_dynamics/`** — GROMACS/ACPYPE anionic BDCPP topology (`qtot = -1.000`), MDP settings, 9-system PBC-exact dynamic contact occupancy summaries (20–50 ns, 151 frames), and completed `CASP9_apo` and `S1PR3-POPC` explicit lipid-bilayer `.xvg` trajectories.
- **`05_mr_and_colocalization/`** — Two-sample MR and MVMR cancer summary tables (IEU OpenGWAS), 434-pair `coloc.abf` Bayesian colocalization and Sanderson–Windmeijer conditional F-statistics, and kidney-outcome MR/colocalization tables (GTEx v10 `Kidney_Cortex` & `Whole_Blood` vs. eGFR, CKD, and UACR).
- **`06_pbmc_virtual_knockout/`** — Single-cell `scTenifoldKnk` PBMC (`GSE226488` / `GSM7077865`) significant perturbed gene tables, cell-type-stratified (Monocyte, T-cell, Pooled) virtual knockouts, and 10 expression-matched random-gene null controls.
- **`scripts/`** — Reproducible Python and R analysis scripts (no API tokens or credentials included; set your own IEU OpenGWAS token locally to re-query OpenGWAS).

## Data Sources & Privacy

- NHANES 2011–2018 public-use biomonitoring files are de-identified and publicly released by the U.S. CDC/NCHS.
- Transcriptomic (`GSE133076`), single-cell PBMC (`GSE226488`), GTEx v10, eQTLGen, TCGA/TIMER 3.0, and IEU OpenGWAS datasets are publicly available under their respective access policies.

## License

Released under the [MIT License](LICENSE).
