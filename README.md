# Integrating Human Biomonitoring with Multi-Layer Computational Target Prioritization for Bis(1,3-dichloro-2-propyl) Phosphate

Data, structural inputs, summary tables, and analysis scripts accompanying the revised manuscript submitted to *Toxicology Mechanisms and Methods* (Taylor & Francis; Submission ID: `261598164.R1`).

**Authors:** Xinhao Jin, Qi Sun* (School of Pharmaceutical Sciences, Capital Medical University, Beijing 100069, PR China)

## Repository Structure

- `00_nhanes_biomonitoring/` — Survey-weighted NHANES 2011–March 2020 multi-cycle urinary BDCPP summaries, NHANES 2013–2014 16-phenotype single-pollutant models, unified `svyglm` renal sensitivity analyses (`n = 1,444` and `eGFR >= 60`, `n = 1,317`), and non-overlapping 2011–2018 temporal trend regression (`+14.3%/cycle`, `P = 9.06e-6`).
- `01_target_lists/` — Four-platform target prediction outputs (`SuperPred`, `SwissTargetPrediction`, `TargetNet`, `PharmMapper`; 266 human-mapped targets), the 159-gene STRING/GSEA candidate pool (`BDCPP_STRING_input_159_FINAL.txt`), and the complete 61-target rigid docking tables (`COMPLETE_DOCKING_TABLE_61.csv`, `DOCKING_SUMMARY_61_TARGETS_CORRECTED.csv`).
- `02_transcriptomics_gse133076/` — Zebrafish 10-day TDCPP hepatic transcriptome (`GSE133076`; Chen et al., 2019) orthologue mapping, GSEA, exact hypergeometric over-representation, 1,000 size-matched random-set permutations, and 1,000 GO+KEGG annotation-matched null permutations (`gse133076_annotation_matched_null_summary.csv`).
- `03_docking_and_alphafold3/` — Unified AutoDock Vina 1.2.5 (`exhaustiveness = 32`, `seed = 42`, `vina125_e32_unified_tableS8.csv`) and legacy centroid/pocket comparative/decoy benchmarks (`BDCPP_anion`, `BDCPP_neutral`, `TDCPP`, `DPHP`, `BCEP`, and 6 unrelated decoy proteins in centroid and pocket-centered boxes), official Google DeepMind AlphaFold 3 (v3.0.6, 2,048-sequence MSA) 29-query / 145-model benchmark summaries, six-target urea/glucose/caffeine negative-control site-overlap audits, and full-length Cα / ligand RMSDs against docked poses (top `.cif` structures archived in `03_docking_and_openfold3/alphafold3_official/top_models/`).
- `04_molecular_dynamics/` — GROMACS 2025.4 / ACPYPE monoanionic BDCPP topology (`qtot = -1.000`), MDP settings, 10-target 50-ns AF3-seeded MD trajectories (`af3_10targets_50ns_md/`, including `S1PR3` in an explicit 214-POPC bilayer), 20–50 ns OpenMM 8.5 Amber OBC2 MM/GBSA per-frame energies with 5-block (6 ns/block) SEMs and autocorrelation-adjusted effective sample sizes (`md_mmgbsa_ess_block_sem.csv`), and four 50-ns apo-protein controls (`r1_apo_and_membrane_controls/`).
- `05_mr_and_colocalization/` — Two-sample MR and MVMR cancer summary tables across 79 genes and 7 IEU OpenGWAS cohorts (378 MR pairs), 434-pair `coloc.abf` Bayesian colocalization and Sanderson–Windmeijer conditional F-statistics, and GTEx v10 kidney-outcome MR/colocalization tables (`Kidney_Cortex` & `Whole_Blood` vs. CKDGen eGFR, CKD, and UACR).
- `06_pbmc_virtual_knockout/` — Resting human PBMC (`GSE226488` / `GSM7077865`, `n = 6,420` QC-passed cells) `scTenifoldKnk` significant perturbed gene tables and full-cell-set (`n = 6,420` pooled, `n = 1,681` Monocyte, `n = 3,097` T cell) 1-to-1 jointly matched (expression, detection rate, and pcNet degree) virtual knockout null comparisons (`pbmc_full6420_matched_ko_summary.csv`, `pbmc_full6420_matched_ko_comparison.csv`).
- `scripts/` — Reproducible Python and R analysis scripts (no API tokens or credentials included).

## Data Sources & Privacy

- NHANES 2011–March 2020 public-use biomonitoring files are de-identified and publicly released by the U.S. CDC/NCHS.
- Transcriptomic (`GSE133076`, `GSE147560`), single-cell PBMC (`GSE226488`), GTEx v10/v11, eQTLGen, TCGA/TIMER 3.0, and IEU OpenGWAS datasets are publicly available under their respective access policies.

## License

Released under the [MIT License](LICENSE).
