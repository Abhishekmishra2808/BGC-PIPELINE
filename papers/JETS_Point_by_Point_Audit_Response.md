# Point-by-Point Response to JETS Detailed Technical Editorial Audit Report

**Revised Title:** BGC-QDR: An Integrated Bioinformatics Pipeline for Biosynthetic Gene Cluster Discovery and Comparative Quantum–Classical Ranking  
**Authors:** Abhishek Mishra (abhishek43csea24@bpitindia.edu.in), Ansh Rai (anshrai331@gmail.com)  
**Affiliation:** B.Tech. in Computer Science, Bhagwan Parshuram Institute of Technology, Delhi, India

We thank the Editorial Office of the *Journal of Emerging Technologies for Society, and Governance* (JETS) for the extraordinarily thorough Technical Editorial Audit. We carefully audited our source code, raw outputs, and statistical protocols against every single item raised, executed comprehensive new verification experiments (unified 10-fold CV, PCA- and budget-matched baselines, homology-aware GCF-held-out CV, multi-seed VQC ablation, held-out permutation importance, full DeepBGC re-execution, and ranking sensitivity sweeps), and rebuilt the manuscript directly in the official JETS template with all changes highlighted in yellow.

## Editorial Requirement 1 — Mandatory Methodological and Reproducibility Materials

Completed in full. All requested materials have been generated, SHA-256 checksummed, and archived under `reproducibility/` in our public GitHub repository (https://github.com/Abhishekmishra2808/BGC-PIPELINE): (a) complete source code and exact MIBiG 4.0 archive (`data/mibig_gbk_4.0/`, 2,636 records, SHA-256 in `reproducibility/dataset_checksums.sha256`); (b) record-level 2,636-row dataset with accession IDs, biosynthetic labels, provenance rule tags, and all 20 features (`reproducibility/mibig_4.0_dataset.csv`); (c) per-fold out-of-fold probabilities, predicted classes, true labels, and fold assignments for every model across both stratified and GCF-held-out 10-fold CV (`reproducibility/cv_fold_assignments.csv`, `cv_predictions_stratified.csv`, `cv_predictions_gcf_grouped.csv`); (d) raw numerical JSON/CSV outputs underlying Tables 1–9 and Figures 1–9 (`unified_cv_stratified.json`, `unified_cv_gcf_grouped.json`, `ablation_multiseed_results.json`, `permutation_importance_and_correlations.json`, `mibig_antismash_per_locus_table.csv`, `deepbgc_per_region_predictions.csv`, `novelty_and_ranking_sensitivity.json`); and (e) novelty and ranking scripts (`scripts/novelty_assessment.py`, `scripts/domain_jaccard_novelty.py`, `scripts/vqc_ranking.py`).

## Editorial Requirement 2 — Suggested Revised Title

Adopted verbatim as recommended: "BGC-QDR: An Integrated Bioinformatics Pipeline for Biosynthetic Gene Cluster Discovery and Comparative Quantum–Classical Ranking." Updated on the title page, Cite Article box, and highlighted in yellow.

## Editorial Requirement 3 — References and Literature Review (Minimum 25 Verifiable References)

Completed in full. Expanded the literature review into a structured three-part synthesis (Section 2.1–2.3) and increased the reference list from 8 IEEE-style items to 39 verifiable, peer-reviewed scholarly references formatted strictly in APA 7th Edition (alphabetical, with verified Crossref DOIs / JMLR / arXiv links). Every reference is explicitly cited in-text using APA parenthetical/narrative style, including MIBiG 4.0 (Zdouc et al., 2025), antiSMASH 7.0 (Blin et al., 2023), DeepBGC (Hannigan et al., 2019), PRISM 4 (Skinnider et al., 2020), GECCO (Carroll et al., 2021), SanntiS (Sanchez et al., 2023), BiG-SCAPE/BiG-SLiCE/BiG-FAM/BiG-MAP/METABOLIC, natural product bioactivity prediction, QML theory & benchmarking (Havlíček et al., 2019; Cerezo et al., 2021; McClean et al., 2018; Huang et al., 2021; Abbas et al., 2021; Bowles et al., 2024), and statistical methodology (Holm, 1979; Dietterich, 1998; Nadeau & Bengio, 2003; Demšar, 2006; Strobl et al., 2007; Altmann et al., 2010).

## Editorial Requirement 4 — Official JETS Template & Yellow Highlighting

Completed in full. The revised manuscript was built directly inside the official `JETS_Template_Form_c107.docx` template preserving all journal headers/footers, logos, Article Info and Cite Article boxes, 2.5 cm mirror margins, Arial typography, <200-word Abstract, 6 Keywords, APA 7th references, and all required statements (CRediT, Acknowledgments, Conflict of Interest, Data Availability, Ethical Approval). Two copies are supplied: `BGC_QDR_JETS_Revised_Highlighted.docx` (with all modifications highlighted in yellow) and `BGC_QDR_JETS_Revised_Clean.docx`.

## Audit Finding 1 — DeepBGC Product-Class Totals (Numerical Inconsistency)

Resolved via full re-execution and raw TSV audit (`benchmarking/audit_deepbgc_outputs.py`). Re-running DeepBGC 0.1.31 (`--prodigal-meta-mode`) on the exact 535 ≥5 kb eDNA contigs yields 210 predicted regions (54 classified + 156 unclassified = 210). Crucially, 3 classified regions receive multi-label hyphenated product classes (e.g., hybrid classes), causing individual class-tag occurrences to sum to 57 while disjoint region totals sum strictly to 210. Table 9 and Section 4.8 now explicitly distinguish region counts from overlapping class-tag counts, and raw per-region predictions are exported to `reproducibility/deepbgc_per_region_predictions.csv`.

## Audit Finding 2 — Confusion Matrices vs. Table I (Reporting Mismatch)

Resolved via unified re-evaluation (`benchmarking/run_jets_audit_suite.py`). Code audit revealed that our prior script trained Random Forest with different hyperparameters in `run_cv()` (200 trees, depth 10) vs. `run_classical_comparison()` (300 trees, depth 12) and evaluated VQC on 80 subsampled instances per fold vs. ~264 for classical models. We eliminated this discrepancy entirely: all models now use identical hyperparameters, identical 10-fold splits, and identical full validation folds (mean 263.6 BGCs/fold; pooled n = 2,636 for every model including VQC). Table 1 and Figure 3 (average confusion matrices) are generated from the exact same prediction matrix (`reproducibility/cv_predictions_stratified.csv`).

## Audit Finding 3 — Unadjusted Significance Tests (Multiplicity & Fold Dependence)

Resolved in Section 3.5, Section 4.2, and Table 2. We pre-specified three comparison families (3 pairwise tests per family), applied Holm–Bonferroni multiplicity adjustment (Holm, 1979), reported paired ΔAUC with 95% confidence intervals and matched-pairs rank-biserial effect sizes (r_rb), and supplemented Wilcoxon tests with the Nadeau–Bengio (2003) corrected resampled t-test acknowledging 10-fold training overlap (Dietterich, 1998; Demšar, 2006). Against full 20-feature baselines, VQC ROC-AUC is significantly lower than Random Forest (ΔAUC = -0.095, p_Holm = 0.0059), Logistic Regression (ΔAUC = -0.070, p_Holm = 0.0059), and MLP (ΔAUC = -0.069, p_Holm = 0.0059).

## Audit Finding 4 — Detection Count Is Not Sensitivity

Resolved throughout Section 4.8, Table 9, Figure 9, and Section 5. All 'sensitivity / most sensitive' wording for unannotated eDNA has been replaced with 'prediction yield', with explicit caveats that higher prediction counts without metagenomic ground truth reflect unknown proportions of true and false positives. Three-way contig-level overlap across BGC-QDR (121), DeepBGC (181 unique contigs), and antiSMASH 7.1 (3) is now quantified (`reproducibility/deepbgc_audit_summary.json`).

## Audit Finding 5 — Full-Assembly VQC Ranking Not Demonstrated

Resolved via explicit scope delimitation and scientific justification. We accurately qualified the Abstract, Introduction (Contributions), Section 4.8 (Table 8), Discussion (Limitations), and Conclusion to state that end-to-end VQC ranking was executed on all 121 candidates of the ≥5 kb eDNA subset, whereas the 36,270-contig full assembly v2 run validated batched Pfam/rule detection (537 candidates, 351.9 min) only (`--skip-vqc`). Scientific justification for not retroactively scoring the 537 full-assembly candidates: intermediate full-assembly HMMER `domain_table.csv` and `bgc_candidates.csv` files were pruned prior to repository archiving (commit `fd8b904`), and re-executing 352 minutes of full-assembly batched hmmscan would not alter any methodological conclusion since full end-to-end VQC scoring is already verified on the 121 ≥5 kb subset.

## Audit Finding 6 — Construction of Active/Inactive Labels (Foundational Validity)

Resolved with complete record-level provenance and honest reframing (Section 3.3 and `reproducibility/mibig_4.0_dataset.csv`). Auditing all 2,636 MIBiG 4.0 GenBank records confirms that 100% of binary labels were assigned deterministically by `subregion` biosynthetic superfamily membership: PKS/NRPS/ribosomal/terpene → 1 (2,162 records, 82.0%) and saccharide/other → 0 (474 records, 18.0%), with 0 records triggering the comment-keyword fallback and 0 missing feature values. We explicitly reframe the binary target throughout the manuscript as a 'biosynthetic-superfamily drug-potential proxy' rather than validated clinical efficacy, and transparently discuss structural coupling between predictors and target labels in Sections 3.3 and 5.

## Audit Finding 7 — Homologous BGCs Across CV Folds (Generalization Risk)

Resolved quantitatively (Sections 3.4 & 4.3, Table 3, `reproducibility/homology_overlap_summary.json` and `unified_cv_gcf_grouped.json`). Pairwise `sec_met_domain` Jaccard analysis revealed that 72.69% of validation BGCs in standard stratified 10-fold CV share Jaccard ≥ 0.70 with a training-fold cluster (38.24% exact match). Clustering all 2,636 BGCs into 899 Domain-Architecture GCFs at Jaccard ≥ 0.70 and running 10-fold `StratifiedGroupKFold` reduced cross-fold overlap to 0.00%. Under GCF-held-out evaluation, ROC-AUC drops across models as expected, while classical Random Forest (0.822) continues to outperform VQC (0.730).

## Audit Finding 8 — Different Input Representations (Fairness of Benchmark)

Resolved in Sections 3.4, 4.1, and Tables 1–2. Added PCA-matched classical baselines (Random Forest, Logistic Regression, MLP at 4, 6, and 8 PCA components fitted strictly inside each training fold) AND representation-plus-budget-matched baselines trained on the identical 6 PCA components and 250-sample training subsample used by VQC. On PCA-6 (n = 250), classical ROC-AUC drops to 0.812 (RF), 0.836 (LR), and 0.703 (MLP) vs. 0.804 for VQC, directly isolating PCA compression loss and training-budget constraints from quantum circuit inductive bias.

## Audit Finding 9 — Architecture Ablation (Model-Selection Robustness)

Resolved via multi-seed ablation (Section 4.5, Table 4, Figure 5, `reproducibility/ablation_multiseed_results.json`). Evaluated all 5 VQC configurations across 5 independent random seeds (seeds 42–46) on untouched 15% hold-out test sets (n = 396 BGCs/seed, with internal 80-sample early stopping strictly inside training pools). Leading configurations (4q × 3L: ROC-AUC 0.781 ± 0.073, 95% CI [0.691, 0.871]; 8q × 2L: 0.764 ± 0.055, 95% CI [0.696, 0.833]) exhibit overlapping confidence intervals; accordingly, all claims of definitive architectural superiority were removed.

## Audit Finding 10 — antiSMASH Comparison and Locus Counts

Resolved via full per-locus audit (Section 4.7, Table 7, Figure 8, `reproducibility/mibig_antismash_per_locus_table.csv`). Corrected the typographical error in original Table V: antiSMASH 7.1.0 detected ≥1 region on 11/15 loci (not 13/15), calling 13 total regions because `BGC0001321` was split into 3 subregions, whereas BGC-QDR detected 14/15 loci (14 regions). Table 7 now lists every locus's length, true MIBiG reference class, coordinates, BGC-QDR confidence, and explicit biological class concordance (BGC-QDR: 13/15; antiSMASH: 11/15).

## Audit Finding 11 — Novelty and Final Ranking Formula

Resolved via explicit mathematical specification, new domain-Jaccard module, worked examples, and weight sensitivity sweep (Sections 3.6 & 4.8, Equations (1)–(3), Table 8, `scripts/domain_jaccard_novelty.py`, `reproducibility/novelty_and_ranking_sensitivity.json`). We transparently documented that `vqc_ranking.py` computes S_final = 0.6·C_det + 0.4·P_VQC (Equation (2)) while `novelty_assessment.py` computes a separate sequence heuristic, and implemented exact MIBiG 4.0 domain-set Jaccard novelty (Equation (3)) in `scripts/domain_jaccard_novelty.py`. We confirmed near-zero correlation between novelty and VQC activity score (Spearman ρ = -0.123), provided numerical worked examples, and verified ranking stability across w_q ∈ [0.0, 1.0] (e.g., w_q = 0.2 vs 0.4: ρ = 0.993, Top-20 overlap = 17/20).

## Audit Finding 12 — Feature Importance and Biology

Resolved in Section 4.6, Table 5, Figure 6, and `reproducibility/permutation_importance_and_correlations.json`. Added 10-fold held-out ROC-AUC permutation importance (20 repeats/fold) alongside MDI importance and a 20×20 Spearman rank correlation matrix (`feature_correlation_matrix.csv`). Top permutation predictors are `PP-binding` (ΔAUC = 0.0560), `Condensation` (0.0288), and `cluster_length_kb` (0.0272), with 35 collinear pairs (|ρ| ≥ 0.45). All causal biological claims were replaced with restrained statistical-association framing.

## Audit Finding 13 — Code and Exact Environment

Resolved via full permanent URL (https://github.com/Abhishekmishra2808/BGC-PIPELINE), exact `pip freeze` dependency lockfile (`reproducibility/requirements_lock.txt`), SHA-256 checksums (`reproducibility/dataset_checksums.sha256`), exact random seeds (`42` for CV; `42–46` for multi-seed ablation), complete fold indices and per-fold predictions, and end-to-end plotting/audit scripts (`benchmarking/run_jets_audit_suite.py`, `audit_deepbgc_outputs.py`, `generate_jets_figures.py`, `build_jets_manuscript.py`). Also corrected the angle-embedding normalization description in Section 3.2 from [0, π] to [-1, 1] radians to match `scripts/vqc_ranking.py` verbatim.

## Audit Finding 14 — Literature and Presentation

Resolved completely. Eliminated all broken table headers, duplicated 'Metric' rows, and unrendered Markdown asterisks; converted all citations and the 39-entry reference list to APA 7th Edition; verified every in-text citation and table/figure cross-reference; and formatted the entire manuscript strictly in the official JETS `.docx` template.
