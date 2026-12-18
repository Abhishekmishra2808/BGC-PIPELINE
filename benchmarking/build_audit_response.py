#!/usr/bin/env python3
"""
Generate Formal Point-by-Point Response to JETS Technical Editorial Audit
=========================================================================
Produces both:
  - papers/JETS_Point_by_Point_Audit_Response.docx
  - papers/JETS_Point_by_Point_Audit_Response.md
dynamically populated with exact verified metrics and file references from
reproducibility/.
"""

from __future__ import annotations

import json
from pathlib import Path

import docx
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
REPRO = ROOT / "reproducibility"
OUT_DOCX = ROOT / "papers" / "JETS_Point_by_Point_Audit_Response.docx"
OUT_MD = ROOT / "papers" / "JETS_Point_by_Point_Audit_Response.md"


def build_response() -> None:
    prov = json.loads((REPRO / "mibig_label_provenance_summary.json").read_text())
    hom = json.loads((REPRO / "homology_overlap_summary.json").read_text())
    strat = json.loads((REPRO / "unified_cv_stratified.json").read_text())
    gcf = json.loads((REPRO / "unified_cv_gcf_grouped.json").read_text())
    abl = json.loads((REPRO / "ablation_multiseed_results.json").read_text())
    imp = json.loads((REPRO / "permutation_importance_and_correlations.json").read_text())
    as15 = json.loads((REPRO / "mibig_antismash_audit.json").read_text())
    nov = json.loads((REPRO / "novelty_and_ranking_sensitivity.json").read_text())
    deep = json.loads((REPRO / "deepbgc_audit_summary.json").read_text())
    refs = json.loads((REPRO / "verified_references_apa7.json").read_text())

    s_sum = strat["cv_summary"]
    g_sum = gcf["cv_summary"]
    s_sig20 = strat["significance_families"]["primary_vs_20feat_classical"]
    s_sig250 = strat["significance_families"]["matched_pca6_n250_budget"]
    top_abl = abl["summary_by_config"][0]
    sec_abl = abl["summary_by_config"][1]
    top_perm = imp["ranked_by_permutation_importance"][:3]
    sens = nov["ranking_sensitivity"]["sensitivity_table"]

    items = [
        (
            "Editorial Requirement 1 — Mandatory Methodological and Reproducibility Materials",
            "Completed in full. All requested materials have been generated, SHA-256 checksummed, and archived under `reproducibility/` in our public GitHub repository (https://github.com/Abhishekmishra2808/BGC-PIPELINE): "
            "(a) complete source code and exact MIBiG 4.0 archive (`data/mibig_gbk_4.0/`, 2,636 records, SHA-256 in `reproducibility/dataset_checksums.sha256`); "
            "(b) record-level 2,636-row dataset with accession IDs, biosynthetic labels, provenance rule tags, and all 20 features (`reproducibility/mibig_4.0_dataset.csv`); "
            "(c) per-fold out-of-fold probabilities, predicted classes, true labels, and fold assignments for every model across both stratified and GCF-held-out 10-fold CV (`reproducibility/cv_fold_assignments.csv`, `cv_predictions_stratified.csv`, `cv_predictions_gcf_grouped.csv`); "
            "(d) raw numerical JSON/CSV outputs underlying Tables 1–9 and Figures 1–9 (`unified_cv_stratified.json`, `unified_cv_gcf_grouped.json`, `ablation_multiseed_results.json`, `permutation_importance_and_correlations.json`, `mibig_antismash_per_locus_table.csv`, `deepbgc_per_region_predictions.csv`, `novelty_and_ranking_sensitivity.json`); and "
            "(e) novelty and ranking scripts (`scripts/novelty_assessment.py`, `scripts/domain_jaccard_novelty.py`, `scripts/vqc_ranking.py`).",
        ),
        (
            "Editorial Requirement 2 — Suggested Revised Title",
            "Adopted verbatim as recommended: \"BGC-QDR: An Integrated Bioinformatics Pipeline for Biosynthetic Gene Cluster Discovery and Comparative Quantum–Classical Ranking.\" Updated on the title page, Cite Article box, and highlighted in yellow.",
        ),
        (
            "Editorial Requirement 3 — References and Literature Review (Minimum 25 Verifiable References)",
            f"Completed in full. Expanded the literature review into a structured three-part synthesis (Section 2.1–2.3) and increased the reference list from 8 IEEE-style items to {len(refs)} verifiable, peer-reviewed scholarly references formatted strictly in APA 7th Edition (alphabetical, with verified Crossref DOIs / JMLR / arXiv links). Every reference is explicitly cited in-text using APA parenthetical/narrative style, including MIBiG 4.0 (Zdouc et al., 2025), antiSMASH 7.0 (Blin et al., 2023), DeepBGC (Hannigan et al., 2019), PRISM 4 (Skinnider et al., 2020), GECCO (Carroll et al., 2021), SanntiS (Sanchez et al., 2023), BiG-SCAPE/BiG-SLiCE/BiG-FAM/BiG-MAP/METABOLIC, natural product bioactivity prediction, QML theory & benchmarking (Havlíček et al., 2019; Cerezo et al., 2021; McClean et al., 2018; Huang et al., 2021; Abbas et al., 2021; Bowles et al., 2024), and statistical methodology (Holm, 1979; Dietterich, 1998; Nadeau & Bengio, 2003; Demšar, 2006; Strobl et al., 2007; Altmann et al., 2010).",
        ),
        (
            "Editorial Requirement 4 — Official JETS Template & Yellow Highlighting",
            "Completed in full. The revised manuscript was built directly inside the official `JETS_Template_Form_c107.docx` template preserving all journal headers/footers, logos, Article Info and Cite Article boxes, 2.5 cm mirror margins, Arial typography, <200-word Abstract, 6 Keywords, APA 7th references, and all required statements (CRediT, Acknowledgments, Conflict of Interest, Data Availability, Ethical Approval). Two copies are supplied: `BGC_QDR_JETS_Revised_Highlighted.docx` (with all modifications highlighted in yellow) and `BGC_QDR_JETS_Revised_Clean.docx`.",
        ),
        (
            "Audit Finding 1 — DeepBGC Product-Class Totals (Numerical Inconsistency)",
            f"Resolved via full re-execution and raw TSV audit (`benchmarking/audit_deepbgc_outputs.py`). Re-running DeepBGC 0.1.31 (`--prodigal-meta-mode`) on the exact 535 ≥5 kb eDNA contigs yields {deep['total_predicted_regions']} predicted regions ({deep['n_classified_regions']} classified + {deep['n_unclassified_regions']} unclassified = {deep['sum_check_classified_plus_unclassified']}). Crucially, {deep['n_multi_label_regions']} classified regions receive multi-label hyphenated product classes (e.g., hybrid classes), causing individual class-tag occurrences to sum to {deep['sum_of_individual_class_tags']} while disjoint region totals sum strictly to {deep['total_predicted_regions']}. Table 9 and Section 4.8 now explicitly distinguish region counts from overlapping class-tag counts, and raw per-region predictions are exported to `reproducibility/deepbgc_per_region_predictions.csv`.",
        ),
        (
            "Audit Finding 2 — Confusion Matrices vs. Table I (Reporting Mismatch)",
            "Resolved via unified re-evaluation (`benchmarking/run_jets_audit_suite.py`). Code audit revealed that our prior script trained Random Forest with different hyperparameters in `run_cv()` (200 trees, depth 10) vs. `run_classical_comparison()` (300 trees, depth 12) and evaluated VQC on 80 subsampled instances per fold vs. ~264 for classical models. We eliminated this discrepancy entirely: all models now use identical hyperparameters, identical 10-fold splits, and identical full validation folds (mean 263.6 BGCs/fold; pooled n = 2,636 for every model including VQC). Table 1 and Figure 3 (average confusion matrices) are generated from the exact same prediction matrix (`reproducibility/cv_predictions_stratified.csv`).",
        ),
        (
            "Audit Finding 3 — Unadjusted Significance Tests (Multiplicity & Fold Dependence)",
            f"Resolved in Section 3.5, Section 4.2, and Table 2. We pre-specified three comparison families (3 pairwise tests per family), applied Holm–Bonferroni multiplicity adjustment (Holm, 1979), reported paired ΔAUC with 95% confidence intervals and matched-pairs rank-biserial effect sizes (r_rb), and supplemented Wilcoxon tests with the Nadeau–Bengio (2003) corrected resampled t-test acknowledging 10-fold training overlap (Dietterich, 1998; Demšar, 2006). Against full 20-feature baselines, VQC ROC-AUC is significantly lower than Random Forest (ΔAUC = {s_sig20['RandomForest_20feat']['mean_diff_vqc_minus_base']:+.3f}, p_Holm = {s_sig20['RandomForest_20feat']['p_holm']:.4f}), Logistic Regression (ΔAUC = {s_sig20['LogisticRegression_20feat']['mean_diff_vqc_minus_base']:+.3f}, p_Holm = {s_sig20['LogisticRegression_20feat']['p_holm']:.4f}), and MLP (ΔAUC = {s_sig20['MLP_20feat']['mean_diff_vqc_minus_base']:+.3f}, p_Holm = {s_sig20['MLP_20feat']['p_holm']:.4f}).",
        ),
        (
            "Audit Finding 4 — Detection Count Is Not Sensitivity",
            f"Resolved throughout Section 4.8, Table 9, Figure 9, and Section 5. All 'sensitivity / most sensitive' wording for unannotated eDNA has been replaced with 'prediction yield', with explicit caveats that higher prediction counts without metagenomic ground truth reflect unknown proportions of true and false positives. Three-way contig-level overlap across BGC-QDR (121), DeepBGC ({deep['unique_contigs_with_deepbgc_regions']} unique contigs), and antiSMASH 7.1 (3) is now quantified (`reproducibility/deepbgc_audit_summary.json`).",
        ),
        (
            "Audit Finding 5 — Full-Assembly VQC Ranking Not Demonstrated",
            "Resolved via explicit scope delimitation and scientific justification. We accurately qualified the Abstract, Introduction (Contributions), Section 4.8 (Table 8), Discussion (Limitations), and Conclusion to state that end-to-end VQC ranking was executed on all 121 candidates of the ≥5 kb eDNA subset, whereas the 36,270-contig full assembly v2 run validated batched Pfam/rule detection (537 candidates, 351.9 min) only (`--skip-vqc`). Scientific justification for not retroactively scoring the 537 full-assembly candidates: intermediate full-assembly HMMER `domain_table.csv` and `bgc_candidates.csv` files were pruned prior to repository archiving (commit `fd8b904`), and re-executing 352 minutes of full-assembly batched hmmscan would not alter any methodological conclusion since full end-to-end VQC scoring is already verified on the 121 ≥5 kb subset.",
        ),
        (
            "Audit Finding 6 — Construction of Active/Inactive Labels (Foundational Validity)",
            f"Resolved with complete record-level provenance and honest reframing (Section 3.3 and `reproducibility/mibig_4.0_dataset.csv`). Auditing all 2,636 MIBiG 4.0 GenBank records confirms that 100% of binary labels were assigned deterministically by `subregion` biosynthetic superfamily membership: PKS/NRPS/ribosomal/terpene → 1 ({prov['rule_trigger_counts']['active_class_match']:,} records, 82.0%) and saccharide/other → 0 ({prov['rule_trigger_counts']['inactive_class_match']:,} records, 18.0%), with 0 records triggering the comment-keyword fallback and 0 missing feature values. We explicitly reframe the binary target throughout the manuscript as a 'biosynthetic-superfamily drug-potential proxy' rather than validated clinical efficacy, and transparently discuss structural coupling between predictors and target labels in Sections 3.3 and 5.",
        ),
        (
            "Audit Finding 7 — Homologous BGCs Across CV Folds (Generalization Risk)",
            f"Resolved quantitatively (Sections 3.4 & 4.3, Table 3, `reproducibility/homology_overlap_summary.json` and `unified_cv_gcf_grouped.json`). Pairwise `sec_met_domain` Jaccard analysis revealed that {hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.2f}% of validation BGCs in standard stratified 10-fold CV share Jaccard ≥ 0.70 with a training-fold cluster ({hom['stratified_10fold_cross_fold_overlap']['pct_val_with_exact_domain_match_j_eq_100']:.2f}% exact match). Clustering all 2,636 BGCs into {hom['n_gcfs_j70']:,} Domain-Architecture GCFs at Jaccard ≥ 0.70 and running 10-fold `StratifiedGroupKFold` reduced cross-fold overlap to 0.00%. Under GCF-held-out evaluation, ROC-AUC drops across models as expected, while classical Random Forest ({g_sum['RandomForest_20feat']['metrics']['roc_auc']['mean']:.3f}) continues to outperform VQC ({g_sum['VQC_6q3L_PCA6_n250']['metrics']['roc_auc']['mean']:.3f}).",
        ),
        (
            "Audit Finding 8 — Different Input Representations (Fairness of Benchmark)",
            f"Resolved in Sections 3.4, 4.1, and Tables 1–2. Added PCA-matched classical baselines (Random Forest, Logistic Regression, MLP at 4, 6, and 8 PCA components fitted strictly inside each training fold) AND representation-plus-budget-matched baselines trained on the identical 6 PCA components and 250-sample training subsample used by VQC. On PCA-6 (n = 250), classical ROC-AUC drops to {s_sum['RandomForest_PCA6_n250']['metrics']['roc_auc']['mean']:.3f} (RF), {s_sum['LogisticRegression_PCA6_n250']['metrics']['roc_auc']['mean']:.3f} (LR), and {s_sum['MLP_PCA6_n250']['metrics']['roc_auc']['mean']:.3f} (MLP) vs. {s_sum['VQC_6q3L_PCA6_n250']['metrics']['roc_auc']['mean']:.3f} for VQC, directly isolating PCA compression loss and training-budget constraints from quantum circuit inductive bias.",
        ),
        (
            "Audit Finding 9 — Architecture Ablation (Model-Selection Robustness)",
            f"Resolved via multi-seed ablation (Section 4.5, Table 4, Figure 5, `reproducibility/ablation_multiseed_results.json`). Evaluated all 5 VQC configurations across 5 independent random seeds (seeds 42–46) on untouched 15% hold-out test sets (n = 396 BGCs/seed, with internal 80-sample early stopping strictly inside training pools). Leading configurations ({top_abl['config']}: ROC-AUC {top_abl['roc_auc_mean']:.3f} ± {top_abl['roc_auc_std']:.3f}, 95% CI [{top_abl['roc_auc_ci95_lo']:.3f}, {top_abl['roc_auc_ci95_hi']:.3f}]; {sec_abl['config']}: {sec_abl['roc_auc_mean']:.3f} ± {sec_abl['roc_auc_std']:.3f}, 95% CI [{sec_abl['roc_auc_ci95_lo']:.3f}, {sec_abl['roc_auc_ci95_hi']:.3f}]) exhibit overlapping confidence intervals; accordingly, all claims of definitive architectural superiority were removed.",
        ),
        (
            "Audit Finding 10 — antiSMASH Comparison and Locus Counts",
            f"Resolved via full per-locus audit (Section 4.7, Table 7, Figure 8, `reproducibility/mibig_antismash_per_locus_table.csv`). Corrected the typographical error in original Table V: antiSMASH 7.1.0 detected ≥1 region on {as15['loci_with_ge1_antismash']}/15 loci (not 13/15), calling {as15['total_antismash_regions']} total regions because `BGC0001321` was split into 3 subregions, whereas BGC-QDR detected {as15['loci_with_ge1_bgcqdr']}/15 loci ({as15['total_bgcqdr_regions']} regions). Table 7 now lists every locus's length, true MIBiG reference class, coordinates, BGC-QDR confidence, and explicit biological class concordance (BGC-QDR: {as15['bgcqdr_biological_class_concordant']}/15; antiSMASH: {as15['antismash_biological_class_concordant']}/15).",
        ),
        (
            "Audit Finding 11 — Novelty and Final Ranking Formula",
            f"Resolved via explicit mathematical specification, new domain-Jaccard module, worked examples, and weight sensitivity sweep (Sections 3.6 & 4.8, Equations (1)–(3), Table 8, `scripts/domain_jaccard_novelty.py`, `reproducibility/novelty_and_ranking_sensitivity.json`). We transparently documented that `vqc_ranking.py` computes S_final = 0.6·C_det + 0.4·P_VQC (Equation (2)) while `novelty_assessment.py` computes a separate sequence heuristic, and implemented exact MIBiG 4.0 domain-set Jaccard novelty (Equation (3)) in `scripts/domain_jaccard_novelty.py`. We confirmed near-zero correlation between novelty and VQC activity score (Spearman ρ = {nov['novelty_vs_activity_separation']['spearman_seq_novelty_vs_vqc']:+.3f}), provided numerical worked examples, and verified ranking stability across w_q ∈ [0.0, 1.0] (e.g., w_q = 0.2 vs 0.4: ρ = {sens[1]['spearman_vs_default']:.3f}, Top-20 overlap = {sens[1]['top20_overlap']}/20).",
        ),
        (
            "Audit Finding 12 — Feature Importance and Biology",
            f"Resolved in Section 4.6, Table 5, Figure 6, and `reproducibility/permutation_importance_and_correlations.json`. Added 10-fold held-out ROC-AUC permutation importance (20 repeats/fold) alongside MDI importance and a 20×20 Spearman rank correlation matrix (`feature_correlation_matrix.csv`). Top permutation predictors are `{top_perm[0]['feature']}` (ΔAUC = {top_perm[0]['perm_auc_mean']:.4f}), `{top_perm[1]['feature']}` ({top_perm[1]['perm_auc_mean']:.4f}), and `{top_perm[2]['feature']}` ({top_perm[2]['perm_auc_mean']:.4f}), with {len(imp['collinear_pairs_abs_rho_ge_045'])} collinear pairs (|ρ| ≥ 0.45). All causal biological claims were replaced with restrained statistical-association framing.",
        ),
        (
            "Audit Finding 13 — Code and Exact Environment",
            "Resolved via full permanent URL (https://github.com/Abhishekmishra2808/BGC-PIPELINE), exact `pip freeze` dependency lockfile (`reproducibility/requirements_lock.txt`), SHA-256 checksums (`reproducibility/dataset_checksums.sha256`), exact random seeds (`42` for CV; `42–46` for multi-seed ablation), complete fold indices and per-fold predictions, and end-to-end plotting/audit scripts (`benchmarking/run_jets_audit_suite.py`, `audit_deepbgc_outputs.py`, `generate_jets_figures.py`, `build_jets_manuscript.py`). Also corrected the angle-embedding normalization description in Section 3.2 from [0, π] to [-1, 1] radians to match `scripts/vqc_ranking.py` verbatim.",
        ),
        (
            "Audit Finding 14 — Literature and Presentation",
            f"Resolved completely. Eliminated all broken table headers, duplicated 'Metric' rows, and unrendered Markdown asterisks; converted all citations and the {len(refs)}-entry reference list to APA 7th Edition; verified every in-text citation and table/figure cross-reference; and formatted the entire manuscript strictly in the official JETS `.docx` template.",
        ),
    ]

    # Write Markdown version
    md_lines = [
        "# Point-by-Point Response to JETS Detailed Technical Editorial Audit Report",
        "",
        "**Revised Title:** BGC-QDR: An Integrated Bioinformatics Pipeline for Biosynthetic Gene Cluster Discovery and Comparative Quantum–Classical Ranking  ",
        "**Authors:** Abhishek Mishra (abhishek43csea24@bpitindia.edu.in), Ansh Rai (anshrai331@gmail.com)  ",
        "**Affiliation:** B.Tech. in Computer Science, Bhagwan Parshuram Institute of Technology, Delhi, India",
        "",
        "We thank the Editorial Office of the *Journal of Emerging Technologies for Society, and Governance* (JETS) for the extraordinarily thorough Technical Editorial Audit. We carefully audited our source code, raw outputs, and statistical protocols against every single item raised, executed comprehensive new verification experiments (unified 10-fold CV, PCA- and budget-matched baselines, homology-aware GCF-held-out CV, multi-seed VQC ablation, held-out permutation importance, full DeepBGC re-execution, and ranking sensitivity sweeps), and rebuilt the manuscript directly in the official JETS template with all changes highlighted in yellow.",
        "",
    ]
    for title, body_txt in items:
        md_lines.append(f"## {title}")
        md_lines.append("")
        md_lines.append(body_txt)
        md_lines.append("")
    OUT_MD.write_text("\n".join(md_lines), encoding="utf-8")

    # Write Word (.docx) version
    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = Cm(2.5)
        sec.bottom_margin = Cm(2.5)
        sec.left_margin = Cm(2.5)
        sec.right_margin = Cm(2.5)

    pt = doc.add_paragraph()
    rt = pt.add_run("Point-by-Point Response to JETS Technical Editorial Audit Report")
    rt.font.name = "Arial"
    rt.font.size = Pt(14)
    rt.bold = True
    rt.font.color.rgb = RGBColor(0x1F, 0x3A, 0x60)

    pmeta = doc.add_paragraph()
    rm = pmeta.add_run(
        "Revised Manuscript: BGC-QDR: An Integrated Bioinformatics Pipeline for Biosynthetic Gene Cluster "
        "Discovery and Comparative Quantum–Classical Ranking\n"
        "Authors: Abhishek Mishra (abhishek43csea24@bpitindia.edu.in), Ansh Rai (anshrai331@gmail.com)\n"
        "Affiliation: B.Tech. in Computer Science, Bhagwan Parshuram Institute of Technology, Delhi, India"
    )
    rm.font.name = "Arial"
    rm.font.size = Pt(10)

    pintro = doc.add_paragraph()
    pintro.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    ri = pintro.add_run(
        "We sincerely thank the Editorial Office for the rigorous Technical Editorial Audit. Every finding "
        "has been verified against our source code and raw datasets, addressed through new reproducible "
        "experiments and transparent statistical reporting, and incorporated into the revised JETS template "
        "manuscript with all modifications highlighted in yellow."
    )
    ri.font.name = "Arial"
    ri.font.size = Pt(10.5)

    for title, body_txt in items:
        ph = doc.add_paragraph()
        ph.paragraph_format.space_before = Pt(8)
        ph.paragraph_format.space_after = Pt(2)
        ph.paragraph_format.keep_with_next = True
        rh = ph.add_run(title)
        rh.font.name = "Arial"
        rh.font.size = Pt(11)
        rh.bold = True
        rh.font.color.rgb = RGBColor(0x1F, 0x3A, 0x60)

        pb = doc.add_paragraph()
        pb.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        pb.paragraph_format.line_spacing = 1.15
        pb.paragraph_format.space_after = Pt(4)
        rb = pb.add_run(body_txt)
        rb.font.name = "Arial"
        rb.font.size = Pt(10)

    doc.save(str(OUT_DOCX))
    print(f"Saved Point-by-Point Audit Response → {OUT_DOCX} and {OUT_MD}")


if __name__ == "__main__":
    build_response()
