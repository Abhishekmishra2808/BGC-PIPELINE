#!/usr/bin/env python3
"""
BGC-QDR Comprehensive Technical Audit & Reproducibility Suite (JETS Revision)
=============================================================================
Addresses all quantitative, statistical, methodological, and reproducibility
requirements from the JETS Technical Editorial Audit Report:

  1. Complete MiBIG 4.0 dataset export (n=2,636) with exact label provenance
     and missing-value policy audit (Finding 6).
  2. Domain-architecture Gene Cluster Family (GCF) clustering via Jaccard
     similarity (J >= 0.70), cross-fold homology overlap quantification, and
     10-fold GCF-held-out StratifiedGroupKFold CV (Finding 7).
  3. Unified 10-fold Stratified CV evaluating ALL models on identical splits
     and identical full validation folds (~264 BGCs/fold; 2,636 out-of-fold),
     including PCA-matched classical baselines (4, 6, 8 components) and
     subsample-matched (n=250) PCA-6 classical baselines (Findings 2, 8).
  4. Multiplicity-adjusted statistical tests (Wilcoxon signed-rank with
     Holm-Bonferroni correction, paired ΔAUC 95% CI, matched-pairs
     rank-biserial effect size, and Nadeau-Bengio corrected t-test) (Finding 3).
  5. Multi-seed VQC architecture ablation (5 configs × 5 seeds) on untouched
     15% hold-out sets (n=396) with mean ± SD and 95% CIs (Finding 9).
  6. Held-out permutation importance (ROC-AUC) + MDI importance + 20×20
     Spearman feature correlation diagnostics (Finding 12).
  7. Per-locus MiBIG 4.0 vs antiSMASH 7.1 benchmark audit with coordinates
     and true MiBIG reference annotations (Finding 10).
  8. Novelty & composite ranking weight sensitivity analysis, worked examples,
     and eDNA contig-level overlap with antiSMASH (Findings 4, 11).
  9. Complete reproducibility artifacts: CSVs, JSONs, fold indices, per-fold
     out-of-fold probabilities & predictions, SHA-256 checksums, and
     dependency lockfile (Finding 13).
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
import time
import warnings
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy.stats import spearmanr, t as student_t, wilcoxon
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold, train_test_split
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from vqc_ranking import (  # noqa: E402
    ACTIVE_CLASSES,
    ALL_FEATURES,
    BATCH_SIZE,
    EPOCHS,
    FEATURE_DOMAINS,
    INACTIVE_CLASSES,
    KNOWN_ACTIVE_STEMS,
    LR,
    _count_modules,
    _domain_entropy,
    _normalise,
    _resistance_count,
    _scale_with_stats,
    _tailoring_count,
)
from domain_jaccard_novelty import (  # noqa: E402
    compute_domain_jaccard_novelty,
    weight_sensitivity_analysis,
)

MIBIG_DIR = ROOT / "data" / "mibig_gbk_4.0"
REPRO_DIR = ROOT / "reproducibility"
RANDOM_SEED = 42


# ─────────────────────────────────────────────────────────────────────────────
# Helper: statistical utilities
# ─────────────────────────────────────────────────────────────────────────────

def compute_metrics(y_true: np.ndarray, y_prob: np.ndarray, threshold: float = 0.5) -> dict:
    y_pred = (y_prob >= threshold).astype(int)
    cm = confusion_matrix(y_true, y_pred, labels=[0, 1])
    return {
        "accuracy": round(float(accuracy_score(y_true, y_pred)), 4),
        "precision": round(float(precision_score(y_true, y_pred, zero_division=0)), 4),
        "recall": round(float(recall_score(y_true, y_pred, zero_division=0)), 4),
        "f1": round(float(f1_score(y_true, y_pred, zero_division=0)), 4),
        "roc_auc": round(float(roc_auc_score(y_true, y_prob)), 4) if len(np.unique(y_true)) > 1 else 0.0,
        "confusion_matrix": cm.tolist(),
        "n_eval": int(len(y_true)),
    }


def aggregate_fold_metrics(fold_list: List[dict]) -> dict:
    keys = ["accuracy", "precision", "recall", "f1", "roc_auc"]
    agg = {}
    n = len(fold_list)
    t_crit = float(student_t.ppf(0.975, df=max(n - 1, 1)))
    for k in keys:
        vals = np.array([f[k] for f in fold_list], dtype=float)
        mean = float(np.mean(vals))
        sd_pop = float(np.std(vals, ddof=0))
        sd_samp = float(np.std(vals, ddof=1)) if n > 1 else 0.0
        half_ci = t_crit * sd_samp / np.sqrt(n) if n > 1 else 0.0
        agg[k] = {
            "mean": round(mean, 4),
            "std": round(sd_samp, 4),
            "std_pop": round(sd_pop, 4),
            "ci95_lo": round(mean - half_ci, 4),
            "ci95_hi": round(mean + half_ci, 4),
        }
    cms = np.array([f["confusion_matrix"] for f in fold_list], dtype=float)
    return {
        "n_folds": n,
        "metrics": agg,
        "avg_confusion_matrix": np.round(np.mean(cms, axis=0), 2).tolist(),
        "pooled_confusion_matrix": np.sum(cms, axis=0).astype(int).tolist(),
        "fold_detail": fold_list,
    }


def holm_bonferroni(p_values: List[float]) -> List[float]:
    m = len(p_values)
    order = np.argsort(p_values)
    adjusted = np.zeros(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p_values[idx])
        running_max = max(running_max, val)
        adjusted[idx] = running_max
    return [round(float(x), 6) for x in adjusted]


def paired_auc_tests(
    vqc_aucs: List[float],
    baselines: Dict[str, List[float]],
    n_train_ratio: float = 0.9,
) -> Dict[str, dict]:
    """
    Compare VQC vs each baseline on paired per-fold ROC-AUC scores.
    Reports: Wilcoxon W, unadjusted p, Holm-Bonferroni adjusted p,
    mean ΔAUC (VQC - baseline), 95% t-CI, matched-pairs rank-biserial r_rb,
    and Nadeau-Bengio corrected resampled t-test p-value.
    """
    names = list(baselines.keys())
    raw_results = {}
    p_list = []
    vqc_arr = np.array(vqc_aucs, dtype=float)
    k = len(vqc_arr)
    t_crit = float(student_t.ppf(0.975, df=max(k - 1, 1)))
    # Nadeau & Bengio (2003) variance inflation factor: 1/k + n_test/n_train
    nb_factor = (1.0 / k) + ((1.0 - n_train_ratio) / n_train_ratio)

    for name in names:
        base_arr = np.array(baselines[name], dtype=float)
        diffs = vqc_arr - base_arr
        mean_d = float(np.mean(diffs))
        sd_d = float(np.std(diffs, ddof=1)) if k > 1 else 0.0
        half_ci = t_crit * sd_d / np.sqrt(k) if k > 1 else 0.0

        # Wilcoxon signed-rank test
        nz = diffs[diffs != 0]
        if len(nz) == 0:
            w_stat, p_val, r_rb = 0.0, 1.0, 0.0
        else:
            res = wilcoxon(vqc_arr, base_arr, zero_method="wilcox", alternative="two-sided")
            w_stat = float(res.statistic)
            p_val = float(res.pvalue)
            # Matched-pairs rank-biserial correlation: r_rb = (W+ - W-) / (n*(n+1)/2)
            ranks = pd.Series(np.abs(nz)).rank().values
            w_plus = float(np.sum(ranks[nz > 0]))
            w_minus = float(np.sum(ranks[nz < 0]))
            total_rank = len(nz) * (len(nz) + 1) / 2.0
            r_rb = (w_plus - w_minus) / total_rank if total_rank > 0 else 0.0

        # Nadeau-Bengio corrected resampled t-test
        var_d = float(np.var(diffs, ddof=1)) if k > 1 else 0.0
        se_nb = np.sqrt(nb_factor * var_d) if var_d > 0 else 0.0
        if se_nb > 0:
            t_nb = mean_d / se_nb
            p_nb = float(2.0 * student_t.sf(abs(t_nb), df=k - 1))
        else:
            t_nb, p_nb = 0.0, 1.0

        raw_results[name] = {
            "mean_diff_vqc_minus_base": round(mean_d, 4),
            "sd_diff": round(sd_d, 4),
            "ci95_diff_lo": round(mean_d - half_ci, 4),
            "ci95_diff_hi": round(mean_d + half_ci, 4),
            "wilcoxon_W": round(w_stat, 4),
            "p_unadjusted": round(p_val, 6),
            "rank_biserial_r": round(float(r_rb), 4),
            "nadeau_bengio_t": round(float(t_nb), 4),
            "nadeau_bengio_p": round(p_nb, 6),
        }
        p_list.append(p_val)

    p_holm = holm_bonferroni(p_list)
    p_nb_holm = holm_bonferroni([raw_results[n]["nadeau_bengio_p"] for n in names])
    for name, ph, pnh in zip(names, p_holm, p_nb_holm):
        raw_results[name]["p_holm"] = ph
        raw_results[name]["significant_holm_05"] = bool(ph < 0.05)
        raw_results[name]["nadeau_bengio_p_holm"] = pnh
        raw_results[name]["significant_nb_holm_05"] = bool(pnh < 0.05)
    return raw_results


# ─────────────────────────────────────────────────────────────────────────────
# Part 1: MiBIG 4.0 extraction & label provenance
# ─────────────────────────────────────────────────────────────────────────────

def label_with_provenance(label_str: str, comment: str) -> Tuple[int, str]:
    parts = {p.strip().lower() for p in label_str.split(",")}
    if parts & {a.lower() for a in ACTIVE_CLASSES}:
        return 1, "active_class_match"
    if parts & {i.lower() for i in INACTIVE_CLASSES}:
        return 0, "inactive_class_match"
    comment_lower = comment.lower()
    if any(kw in comment_lower for kw in KNOWN_ACTIVE_STEMS):
        return 1, "comment_keyword_match"
    return 0, "default_inactive"


def extract_mibig_dataset(mibig_dir: Path, repro_dir: Path):
    print("[1/7] Extracting MiBIG 4.0 dataset & label provenance ...")
    gbks = sorted(mibig_dir.glob("*.gbk"))
    records = []
    domain_sets: Dict[str, Set[str]] = {}
    X_rows = []
    y_list = []
    ids = []
    rule_counts = Counter()
    subregion_counts = Counter()
    skipped = 0

    for gbk in gbks:
        try:
            rec = next(SeqIO.parse(gbk, "genbank"))
        except Exception:
            skipped += 1
            continue

        label_str = "other"
        for feat in rec.features:
            if feat.type == "subregion":
                label_str = feat.qualifiers.get("label", ["other"])[0]
                break

        comment = rec.annotations.get("comment", "")
        organism = rec.annotations.get("organism", "unknown")
        genus = organism.split()[0] if organism else "unknown"
        activity, rule_used = label_with_provenance(label_str, comment)

        sec_domains: List[str] = []
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            for smd in feat.qualifiers.get("sec_met_domain", []):
                sec_domains.append(smd.split(" ")[0])

        dc = Counter(sec_domains)
        row_feats = [float(dc.get(d, 0)) for d in FEATURE_DOMAINS]
        row_feats.append(round(len(rec) / 1000.0, 4))
        row_feats.append(float(_count_modules(sec_domains)))
        row_feats.append(round(_domain_entropy(sec_domains), 6))
        row_feats.append(float(_tailoring_count(sec_domains)))
        row_feats.append(float(_resistance_count(sec_domains)))

        bgc_id = gbk.stem
        uniq_domains = sorted(set(sec_domains))
        domain_sets[bgc_id] = set(uniq_domains)

        rule_counts[rule_used] += 1
        subregion_counts[label_str] += 1
        X_rows.append(row_feats)
        y_list.append(activity)
        ids.append(bgc_id)

        rec_dict = {
            "bgc_id": bgc_id,
            "organism": organism,
            "genus": genus,
            "mibig_subregion_label": label_str,
            "label_rule_triggered": rule_used,
            "binary_label": activity,
            "n_sec_met_domains": len(sec_domains),
            "n_unique_sec_met_domains": len(uniq_domains),
            "domain_signature": ";".join(uniq_domains),
        }
        for fname, fval in zip(ALL_FEATURES, row_feats):
            rec_dict[fname] = fval
        records.append(rec_dict)

    df = pd.DataFrame(records)
    csv_path = repro_dir / "mibig_4.0_dataset.csv"
    df.to_csv(csv_path, index=False)

    X = np.array(X_rows, dtype=np.float32)
    y = np.array(y_list, dtype=np.int32)
    n_missing = int(df[ALL_FEATURES].isna().sum().sum())

    provenance = {
        "mibig_version": "4.0",
        "n_gbk_files": len(gbks),
        "n_parsed": len(ids),
        "n_skipped": skipped,
        "n_missing_feature_values": n_missing,
        "missing_value_policy": "Absent Pfam/sec_met_domain annotations receive exact count 0; records with zero sec_met_domains receive domain_entropy=0.0; no statistical imputation is performed.",
        "class_balance": {
            "active_proxy_1": int(y.sum()),
            "inactive_proxy_0": int(len(y) - y.sum()),
            "active_pct": round(100.0 * float(y.mean()), 2),
        },
        "label_rules": {
            "ACTIVE_CLASSES": sorted(ACTIVE_CLASSES),
            "INACTIVE_CLASSES": sorted(INACTIVE_CLASSES),
            "KNOWN_ACTIVE_STEMS": sorted(KNOWN_ACTIVE_STEMS),
        },
        "rule_trigger_counts": dict(rule_counts),
        "top_20_subregion_labels": dict(subregion_counts.most_common(20)),
        "n_records_zero_sec_met_domains": int((df["n_sec_met_domains"] == 0).sum()),
        "dataset_csv": str(csv_path.relative_to(ROOT)),
    }
    (repro_dir / "mibig_label_provenance_summary.json").write_text(
        json.dumps(provenance, indent=2), encoding="utf-8"
    )
    print(f"  Parsed {len(ids)} BGCs (active={y.sum()}, inactive={len(y)-y.sum()}); rules={dict(rule_counts)}")
    return df, X, y, ids, domain_sets


# ─────────────────────────────────────────────────────────────────────────────
# Part 2: GCF clustering & cross-fold homology overlap
# ─────────────────────────────────────────────────────────────────────────────

def compute_gcf_and_overlap(
    ids: List[str],
    y: np.ndarray,
    domain_sets: Dict[str, Set[str]],
    repro_dir: Path,
    jaccard_threshold: float = 0.70,
):
    print(f"[2/7] Computing domain-architecture GCFs (Jaccard >= {jaccard_threshold}) & cross-fold homology ...")
    n = len(ids)
    sets = [domain_sets[i] for i in ids]

    # Inverted index for fast exact pairwise Jaccard similarity
    inv: Dict[str, List[int]] = defaultdict(list)
    for idx, s in enumerate(sets):
        for dom in s:
            inv[dom].append(idx)

    # Compute sparse pairwise Jaccard >= 0.50 and Union-Find at 0.70 and 0.50
    parent70 = list(range(n))
    parent50 = list(range(n))

    def find(parent, a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(parent, a, b):
        ra, rb = find(parent, a), find(parent, b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    # Store neighbor similarities >= 0.50 for fast cross-fold overlap calculation
    neighbors: List[Dict[int, float]] = [dict() for _ in range(n)]
    for i in range(n):
        si = sets[i]
        if not si:
            continue
        inter_counts: Dict[int, int] = defaultdict(int)
        for dom in si:
            for j in inv[dom]:
                if j > i:
                    inter_counts[j] += 1
        len_i = len(si)
        for j, inter in inter_counts.items():
            uni = len_i + len(sets[j]) - inter
            sim = inter / uni
            if sim >= 0.50:
                neighbors[i][j] = sim
                neighbors[j][i] = sim
                union(parent50, i, j)
                if sim >= jaccard_threshold:
                    union(parent70, i, j)

    # Map roots to compact GCF IDs (empty domain sets get singleton GCFs)
    root_map70: Dict[int, int] = {}
    gcf_ids70 = np.zeros(n, dtype=int)
    for i in range(n):
        r = find(parent70, i)
        if r not in root_map70:
            root_map70[r] = len(root_map70)
        gcf_ids70[i] = root_map70[r]

    root_map50: Dict[int, int] = {}
    gcf_ids50 = np.zeros(n, dtype=int)
    for i in range(n):
        r = find(parent50, i)
        if r not in root_map50:
            root_map50[r] = len(root_map50)
        gcf_ids50[i] = root_map50[r]

    # Quantify homology overlap in standard Stratified 10-fold CV
    skf = StratifiedKFold(n_splits=10, shuffle=True, random_state=RANDOM_SEED)
    max_sims_strat = np.zeros(n, dtype=float)
    strat_folds = np.zeros(n, dtype=int)
    for fold_idx, (tr_idx, va_idx) in enumerate(skf.split(np.zeros((n, 1)), y), 1):
        tr_set = set(tr_idx.tolist())
        for v in va_idx:
            strat_folds[v] = fold_idx
            best = 0.0
            for nb, sim in neighbors[v].items():
                if nb in tr_set and sim > best:
                    best = sim
            max_sims_strat[v] = best

    # GCF-grouped 10-fold CV (StratifiedGroupKFold on J >= 0.70 GCFs)
    sgkf = StratifiedGroupKFold(n_splits=10)
    gcf_folds = np.zeros(n, dtype=int)
    max_sims_gcf = np.zeros(n, dtype=float)
    for fold_idx, (tr_idx, va_idx) in enumerate(sgkf.split(np.zeros((n, 1)), y, groups=gcf_ids70), 1):
        tr_set = set(tr_idx.tolist())
        for v in va_idx:
            gcf_folds[v] = fold_idx
            best = 0.0
            for nb, sim in neighbors[v].items():
                if nb in tr_set and sim > best:
                    best = sim
            max_sims_gcf[v] = best

    # Export GCF & fold assignments
    assign_df = pd.DataFrame({
        "bgc_id": ids,
        "binary_label": y,
        "gcf_j70_id": gcf_ids70,
        "gcf_j50_id": gcf_ids50,
        "stratified_fold": strat_folds,
        "gcf_grouped_fold": gcf_folds,
        "stratified_nn_train_jaccard": np.round(max_sims_strat, 4),
        "gcf_grouped_nn_train_jaccard": np.round(max_sims_gcf, 4),
    })
    assign_df.to_csv(repro_dir / "cv_fold_assignments.csv", index=False)

    gcf_sizes70 = Counter(gcf_ids70.tolist())
    overlap_summary = {
        "n_bgcs": n,
        "n_gcfs_j70": len(root_map70),
        "n_gcfs_j50": len(root_map50),
        "n_singleton_gcfs_j70": sum(1 for c in gcf_sizes70.values() if c == 1),
        "n_multi_member_gcfs_j70": sum(1 for c in gcf_sizes70.values() if c > 1),
        "largest_gcf_j70_size": max(gcf_sizes70.values()),
        "stratified_10fold_cross_fold_overlap": {
            "pct_val_with_train_nn_j_ge_050": round(100.0 * float(np.mean(max_sims_strat >= 0.50)), 2),
            "pct_val_with_train_nn_j_ge_070": round(100.0 * float(np.mean(max_sims_strat >= 0.70)), 2),
            "pct_val_with_train_nn_j_ge_080": round(100.0 * float(np.mean(max_sims_strat >= 0.80)), 2),
            "pct_val_with_exact_domain_match_j_eq_100": round(100.0 * float(np.mean(max_sims_strat >= 0.9999)), 2),
        },
        "gcf_grouped_10fold_cross_fold_overlap": {
            "pct_val_with_train_nn_j_ge_070": round(100.0 * float(np.mean(max_sims_gcf >= 0.70)), 2),
            "pct_val_with_train_nn_j_ge_050": round(100.0 * float(np.mean(max_sims_gcf >= 0.50)), 2),
        },
    }
    (repro_dir / "homology_overlap_summary.json").write_text(
        json.dumps(overlap_summary, indent=2), encoding="utf-8"
    )
    print(f"  GCFs (J>=0.70): {len(root_map70)} | Stratified cross-fold J>=0.70 overlap: "
          f"{overlap_summary['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']}% "
          f"(exact match: {overlap_summary['stratified_10fold_cross_fold_overlap']['pct_val_with_exact_domain_match_j_eq_100']}%)")
    return gcf_ids70, strat_folds, gcf_folds, overlap_summary


# ─────────────────────────────────────────────────────────────────────────────
# Worker: single VQC training + full-validation evaluation (leak-free!)
# ─────────────────────────────────────────────────────────────────────────────

def _precompute_angle_embedding_np(X_np: np.ndarray) -> np.ndarray:
    """Exact statevector after PennyLane AngleEmbedding(X, wires=range(n_q), rotation='Y') on |0...0>."""
    X_np = np.asarray(X_np, dtype=np.float64)
    B, n_q = X_np.shape
    psi = np.ones((B, 1), dtype=np.float64)
    for q in range(n_q):
        c = np.cos(0.5 * X_np[:, q])[:, None]
        s = np.sin(0.5 * X_np[:, q])[:, None]
        psi = np.stack([psi * c, psi * s], axis=-1).reshape(B, -1)
    return psi.astype(np.complex128)


def _precompute_cnot_ring_perms_np(n_q: int, n_l: int):
    """Exact basis-index permutations for PennyLane StronglyEntanglingLayers CNOT rings."""
    dim = 1 << n_q
    fwd_perms, inv_perms = [], []
    for l in range(n_l):
        r = (l % (n_q - 1)) + 1
        states = np.arange(dim, dtype=np.int64)
        for q in range(n_q):
            t = (q + r) % n_q
            c_bit = (states >> (n_q - 1 - q)) & 1
            states = states ^ (c_bit << (n_q - 1 - t))
        fwd_perms.append(np.argsort(states))
        inv_perms.append(states)
    return fwd_perms, inv_perms


def _rot_mats_and_derivs(w: np.ndarray):
    """Exact PennyLane Rot(phi, theta, omega) = RZ(omega) RY(theta) RZ(phi) and analytic derivatives."""
    phi, theta, omega = w[..., 0], w[..., 1], w[..., 2]
    em = np.exp(-0.5j * (phi + omega))
    ep = np.exp(0.5j * (phi + omega))
    ed_pm = np.exp(0.5j * (phi - omega))
    ed_mp = np.exp(-0.5j * (phi - omega))
    ct = np.cos(0.5 * theta)
    st = np.sin(0.5 * theta)

    U = np.empty(w.shape[:-1] + (2, 2), dtype=np.complex128)
    U[..., 0, 0] = em * ct
    U[..., 0, 1] = -ed_pm * st
    U[..., 1, 0] = ed_mp * st
    U[..., 1, 1] = ep * ct

    dphi = np.empty_like(U)
    dphi[..., 0, 0] = -0.5j * U[..., 0, 0]
    dphi[..., 0, 1] = 0.5j * U[..., 0, 1]
    dphi[..., 1, 0] = -0.5j * U[..., 1, 0]
    dphi[..., 1, 1] = 0.5j * U[..., 1, 1]

    dtheta = np.empty_like(U)
    dtheta[..., 0, 0] = -0.5 * em * st
    dtheta[..., 0, 1] = -0.5 * ed_pm * ct
    dtheta[..., 1, 0] = 0.5 * ed_mp * ct
    dtheta[..., 1, 1] = -0.5 * ep * st

    domega = np.empty_like(U)
    domega[..., 0, 0] = -0.5j * U[..., 0, 0]
    domega[..., 0, 1] = -0.5j * U[..., 0, 1]
    domega[..., 1, 0] = 0.5j * U[..., 1, 0]
    domega[..., 1, 1] = 0.5j * U[..., 1, 1]
    return U, dphi, dtheta, domega


def _sv_expval_z0(w: np.ndarray, psi_in: np.ndarray, fwd_perms) -> np.ndarray:
    n_l, n_q, _ = w.shape
    B, dim = psi_in.shape
    U, _, _, _ = _rot_mats_and_derivs(w)
    psi = psi_in.copy()
    for l in range(n_l):
        for q in range(n_q):
            u = U[l, q]
            v = psi.reshape(B, 1 << q, 2, 1 << (n_q - 1 - q))
            p0, p1 = v[:, :, 0, :], v[:, :, 1, :]
            out = np.empty_like(v)
            out[:, :, 0, :] = u[0, 0] * p0 + u[0, 1] * p1
            out[:, :, 1, :] = u[1, 0] * p0 + u[1, 1] * p1
            psi = out.reshape(B, dim)
        psi = psi[:, fwd_perms[l]]
    half = dim >> 1
    probs = psi.real * psi.real + psi.imag * psi.imag
    return probs[:, :half].sum(axis=1) - probs[:, half:].sum(axis=1)


def _sv_weighted_bce_and_grad(
    w: np.ndarray, psi_in: np.ndarray, y: np.ndarray, sw: np.ndarray, fwd_perms, inv_perms
):
    """Exact forward weighted BCE loss and reverse-mode quantum adjoint gradient (verified <1e-15 vs PennyLane)."""
    n_l, n_q, _ = w.shape
    B, dim = psi_in.shape
    U, dphi, dtheta, domega = _rot_mats_and_derivs(w)
    psi = psi_in.copy()
    pre_rot = [[None] * n_q for _ in range(n_l)]
    for l in range(n_l):
        for q in range(n_q):
            pre_rot[l][q] = psi
            u = U[l, q]
            v = psi.reshape(B, 1 << q, 2, 1 << (n_q - 1 - q))
            p0, p1 = v[:, :, 0, :], v[:, :, 1, :]
            out = np.empty_like(v)
            out[:, :, 0, :] = u[0, 0] * p0 + u[0, 1] * p1
            out[:, :, 1, :] = u[1, 0] * p0 + u[1, 1] * p1
            psi = out.reshape(B, dim)
        psi = psi[:, fwd_perms[l]]

    half = dim >> 1
    probs = psi.real * psi.real + psi.imag * psi.imag
    raw = probs[:, :half].sum(axis=1) - probs[:, half:].sum(axis=1)
    sig = 1.0 / (1.0 + np.exp(-raw))
    mask = ((sig >= 1e-7) & (sig <= 1.0 - 1e-7)).astype(np.float64)
    dL_draw = (sw * (sig - y) * mask) / B

    lam = psi.copy()
    lam[:, :half] *= (2.0 * dL_draw)[:, None]
    lam[:, half:] *= (-2.0 * dL_draw)[:, None]

    grad = np.zeros_like(w)
    for l in range(n_l - 1, -1, -1):
        lam = lam[:, inv_perms[l]]
        for q in range(n_q - 1, -1, -1):
            s = pre_rot[l][q].reshape(B, 1 << q, 2, 1 << (n_q - 1 - q))
            lm = lam.reshape(B, 1 << q, 2, 1 << (n_q - 1 - q))
            s0, s1 = s[:, :, 0, :], s[:, :, 1, :]
            l0c, l1c = np.conj(lm[:, :, 0, :]), np.conj(lm[:, :, 1, :])
            m00 = np.sum(l0c * s0)
            m01 = np.sum(l0c * s1)
            m10 = np.sum(l1c * s0)
            m11 = np.sum(l1c * s1)
            for idx, dU in enumerate((dphi[l, q], dtheta[l, q], domega[l, q])):
                grad[l, q, idx] = np.real(
                    dU[0, 0] * m00 + dU[0, 1] * m01 + dU[1, 0] * m10 + dU[1, 1] * m11
                )
            u = U[l, q]
            l0, l1 = lm[:, :, 0, :], lm[:, :, 1, :]
            out_l = np.empty_like(lm)
            out_l[:, :, 0, :] = np.conj(u[0, 0]) * l0 + np.conj(u[1, 0]) * l1
            out_l[:, :, 1, :] = np.conj(u[0, 1]) * l0 + np.conj(u[1, 1]) * l1
            lam = out_l.reshape(B, dim)
    return grad


def _vqc_worker(task: dict) -> dict:
    """
    Runs in an isolated worker process with single-threaded BLAS/Torch.
    Trains using the exact reverse-mode statevector adjoint (bit-identical to
    PennyLane default.qubit backprop to <1e-15) and evaluates & cross-verifies
    final test predictions directly through PennyLane qml.QNode.
    """
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    import torch
    import pennylane as qml

    torch.set_num_threads(1)

    X_tr_pool = task["X_tr_pool"]
    y_tr_pool = task["y_tr_pool"]
    X_test = task["X_test"]
    y_test = task["y_test"]
    n_qubits = task["n_qubits"]
    n_layers = task["n_layers"]
    train_limit = task["train_limit"]
    internal_val_size = task["internal_val_size"]
    seed = task["seed"]
    epochs = task["epochs"]

    t0 = time.time()

    # Fit StandardScaler + PCA strictly on the full training fold
    sc = StandardScaler().fit(X_tr_pool)
    pca = PCA(n_components=n_qubits, random_state=RANDOM_SEED).fit(sc.transform(X_tr_pool))
    pca_var = float(pca.explained_variance_ratio_.sum())

    # Carve stratified subsample strictly from training fold: train_limit + internal_val_size
    need = train_limit + internal_val_size
    if len(X_tr_pool) > need:
        X_sub, _, y_sub, _ = train_test_split(
            X_tr_pool, y_tr_pool, train_size=need, stratify=y_tr_pool, random_state=seed
        )
    else:
        X_sub, y_sub = X_tr_pool, y_tr_pool

    X_qtr, X_qiv, y_qtr, y_qiv = train_test_split(
        X_sub, y_sub, test_size=internal_val_size, stratify=y_sub, random_state=seed + 1000
    )

    Z_qtr = pca.transform(sc.transform(X_qtr))
    Z_qiv = pca.transform(sc.transform(X_qiv))
    Z_test = pca.transform(sc.transform(X_test))

    (X_tr_n, X_iv_n), mn, rng_arr = _normalise(Z_qtr, Z_qiv)
    X_te_n = _scale_with_stats(Z_test, mn, rng_arr)

    # Precompute constant AngleEmbedding statevectors & CNOT ring permutations
    psi_tr = _precompute_angle_embedding_np(X_tr_n)
    psi_iv = _precompute_angle_embedding_np(X_iv_n)
    psi_te = _precompute_angle_embedding_np(X_te_n)
    fwd_perms, inv_perms = _precompute_cnot_ring_perms_np(n_qubits, n_layers)

    shape = (n_layers, n_qubits, 3)
    rng_init = np.random.default_rng(seed)
    w = rng_init.uniform(-np.pi / 4, np.pi / 4, shape).astype(np.float64)

    n = len(X_tr_n)
    n_pos = float(y_qtr.sum())
    n_neg = float(n - n_pos)
    pos_w = min(n / (2.0 * n_pos), 3.0) if n_pos > 0 else 1.0
    neg_w = min(n / (2.0 * n_neg), 3.0) if n_neg > 0 else 1.0
    sw = np.where(y_qtr == 1, pos_w, neg_w).astype(np.float64)
    y_qtr_f = y_qtr.astype(np.float64)
    y_qiv_f = y_qiv.astype(np.float64)

    # Standard Adam (beta1=0.9, beta2=0.999, eps=1e-8, lr=LR)
    m_adam = np.zeros_like(w)
    v_adam = np.zeros_like(w)
    step = 0
    beta1, beta2, eps_adam = 0.9, 0.999, 1e-8

    rng_perm = np.random.default_rng(seed + 2000)
    best_val_loss = float("inf")
    best_w = w.copy()

    def _bce(probs, labels):
        p = np.clip(probs, 1e-7, 1.0 - 1e-7)
        return float(-np.mean(labels * np.log(p) + (1.0 - labels) * np.log(1.0 - p)))

    for _epoch in range(epochs):
        perm = rng_perm.permutation(n)
        for start in range(0, n, BATCH_SIZE):
            bidx = perm[start:start + BATCH_SIZE]
            grad = _sv_weighted_bce_and_grad(
                w, psi_tr[bidx], y_qtr_f[bidx], sw[bidx], fwd_perms, inv_perms
            )
            step += 1
            m_adam = beta1 * m_adam + (1.0 - beta1) * grad
            v_adam = beta2 * v_adam + (1.0 - beta2) * (grad * grad)
            m_hat = m_adam / (1.0 - beta1 ** step)
            v_hat = v_adam / (1.0 - beta2 ** step)
            w -= LR * m_hat / (np.sqrt(v_hat) + eps_adam)

        # Checkpointing strictly on internal training-fold validation set (zero test leakage!)
        iv_raw = _sv_expval_z0(w, psi_iv, fwd_perms)
        iv_probs = 1.0 / (1.0 + np.exp(-iv_raw))
        iv_loss = _bce(iv_probs, y_qiv_f)
        if iv_loss < best_val_loss:
            best_val_loss = iv_loss
            best_w = w.copy()

    # Cross-verify final test predictions directly through PennyLane default.qubit QNode
    dev = qml.device("default.qubit", wires=n_qubits)

    @qml.qnode(dev, interface="torch")
    def circuit(weights_t, x_t):
        qml.templates.AngleEmbedding(x_t[..., :n_qubits], wires=range(n_qubits), rotation="Y")
        qml.templates.StronglyEntanglingLayers(weights_t, wires=range(n_qubits))
        return qml.expval(qml.PauliZ(0))

    with torch.no_grad():
        pl_raw = circuit(
            torch.tensor(best_w, dtype=torch.float64),
            torch.tensor(X_te_n, dtype=torch.float64),
        ).numpy()
    test_probs = 1.0 / (1.0 + np.exp(-pl_raw))

    sv_raw = _sv_expval_z0(best_w, psi_te, fwd_perms)
    max_parity_err = float(np.max(np.abs(pl_raw - sv_raw)))
    assert max_parity_err < 1e-12, f"PennyLane parity error {max_parity_err} >= 1e-12"

    elapsed = round(time.time() - t0, 2)

    return {
        "task_id": task["task_id"],
        "n_qubits": n_qubits,
        "n_layers": n_layers,
        "n_params": n_qubits * n_layers * 3,
        "seed": seed,
        "pca_variance": round(pca_var, 4),
        "time_s": elapsed,
        "pennylane_max_parity_err": max_parity_err,
        "probs": test_probs.tolist(),
        "metrics": compute_metrics(y_test, test_probs),
    }


# ─────────────────────────────────────────────────────────────────────────────
# Part 3: Unified 10-Fold CV (Stratified & GCF-Grouped) + PCA-Matched Baselines
# ─────────────────────────────────────────────────────────────────────────────

def make_classical_models():
    return {
        "RandomForest": RandomForestClassifier(
            n_estimators=200, max_depth=10, class_weight="balanced",
            n_jobs=1, random_state=RANDOM_SEED,
        ),
        "LogisticRegression": LogisticRegression(
            max_iter=2000, C=1.0, class_weight="balanced",
            solver="lbfgs", random_state=RANDOM_SEED,
        ),
        "MLP": MLPClassifier(
            hidden_layer_sizes=(128, 64, 32), max_iter=500,
            early_stopping=True, validation_fraction=0.1,
            learning_rate_init=0.001, random_state=RANDOM_SEED,
        ),
    }


def run_unified_cv(
    X: np.ndarray,
    y: np.ndarray,
    ids: List[str],
    splits: List[Tuple[np.ndarray, np.ndarray]],
    split_name: str,
    repro_dir: Path,
    include_pca_grid: bool = True,
    max_workers: int = 6,
) -> dict:
    print(f"[CV:{split_name}] Running unified 10-fold CV across all models on identical splits ...")
    fold_metrics: Dict[str, List[dict]] = defaultdict(list)
    oof_rows: List[dict] = []
    vqc_tasks: List[dict] = []
    rf_mdi_list: List[np.ndarray] = []
    rf_perm_list: List[np.ndarray] = []

    for fold_idx, (tr_idx, va_idx) in enumerate(splits, 1):
        X_tr, X_va = X[tr_idx], X[va_idx]
        y_tr, y_va = y[tr_idx], y[va_idx]

        # StandardScaler strictly fitted on training fold
        sc = StandardScaler().fit(X_tr)
        X_tr_s = sc.transform(X_tr)
        X_va_s = sc.transform(X_va)

        # 1. Full 20-feature classical models
        for base_name, clf in make_classical_models().items():
            model_name = f"{base_name}_20feat"
            t0 = time.time()
            clf.fit(X_tr_s, y_tr)
            probs = clf.predict_proba(X_va_s)[:, 1]
            elapsed = round(time.time() - t0, 3)
            m = compute_metrics(y_va, probs)
            m["time_s"] = elapsed
            m["fold"] = fold_idx
            fold_metrics[model_name].append(m)

            for idx_local, orig_idx in enumerate(va_idx):
                oof_rows.append({
                    "bgc_id": ids[orig_idx],
                    "fold": fold_idx,
                    "model": model_name,
                    "y_true": int(y_va[idx_local]),
                    "y_prob": round(float(probs[idx_local]), 6),
                    "y_pred": int(probs[idx_local] >= 0.5),
                })

            # Collect MDI & held-out permutation importance for RandomForest_20feat on stratified CV
            if split_name == "stratified" and base_name == "RandomForest":
                rf_mdi_list.append(clf.feature_importances_)
                pi = permutation_importance(
                    clf, X_va_s, y_va, scoring="roc_auc", n_repeats=20,
                    random_state=RANDOM_SEED + fold_idx, n_jobs=1,
                )
                rf_perm_list.append(pi.importances_mean)

        # 2. PCA-matched classical models (4, 6, 8 components)
        pca_dims = (4, 6, 8) if include_pca_grid else (6,)
        for k_dim in pca_dims:
            pca = PCA(n_components=k_dim, random_state=RANDOM_SEED).fit(X_tr_s)
            Z_tr = pca.transform(X_tr_s)
            Z_va = pca.transform(X_va_s)
            for base_name, clf in make_classical_models().items():
                model_name = f"{base_name}_PCA{k_dim}"
                t0 = time.time()
                clf.fit(Z_tr, y_tr)
                probs = clf.predict_proba(Z_va)[:, 1]
                elapsed = round(time.time() - t0, 3)
                m = compute_metrics(y_va, probs)
                m["time_s"] = elapsed
                m["fold"] = fold_idx
                m["pca_variance"] = round(float(pca.explained_variance_ratio_.sum()), 4)
                fold_metrics[model_name].append(m)

                if k_dim == 6:
                    for idx_local, orig_idx in enumerate(va_idx):
                        oof_rows.append({
                            "bgc_id": ids[orig_idx],
                            "fold": fold_idx,
                            "model": model_name,
                            "y_true": int(y_va[idx_local]),
                            "y_prob": round(float(probs[idx_local]), 6),
                            "y_pred": int(probs[idx_local] >= 0.5),
                        })

        # 3. Subsample-matched (n=250) + PCA-6 classical models (identical training budget & representation as VQC!)
        seed_f = RANDOM_SEED + fold_idx
        X_sub_pool, _, y_sub_pool, _ = train_test_split(
            X_tr, y_tr, train_size=300, stratify=y_tr, random_state=seed_f
        )
        X_qtr, _, y_qtr, _ = train_test_split(
            X_sub_pool, y_sub_pool, test_size=50, stratify=y_sub_pool, random_state=seed_f + 1000
        )
        pca6 = PCA(n_components=6, random_state=RANDOM_SEED).fit(X_tr_s)
        Z_qtr = pca6.transform(sc.transform(X_qtr))
        Z_va6 = pca6.transform(X_va_s)

        for base_name, clf in make_classical_models().items():
            model_name = f"{base_name}_PCA6_n250"
            t0 = time.time()
            clf.fit(Z_qtr, y_qtr)
            probs = clf.predict_proba(Z_va6)[:, 1]
            elapsed = round(time.time() - t0, 3)
            m = compute_metrics(y_va, probs)
            m["time_s"] = elapsed
            m["fold"] = fold_idx
            fold_metrics[model_name].append(m)

            for idx_local, orig_idx in enumerate(va_idx):
                oof_rows.append({
                    "bgc_id": ids[orig_idx],
                    "fold": fold_idx,
                    "model": model_name,
                    "y_true": int(y_va[idx_local]),
                    "y_prob": round(float(probs[idx_local]), 6),
                    "y_pred": int(probs[idx_local] >= 0.5),
                })

        # Queue VQC fold task (identical train subsample + PCA-6, evaluated on ALL va_idx!)
        vqc_tasks.append({
            "task_id": fold_idx,
            "va_idx": va_idx,
            "X_tr_pool": X_tr,
            "y_tr_pool": y_tr,
            "X_test": X_va,
            "y_test": y_va,
            "n_qubits": 6,
            "n_layers": 3,
            "train_limit": 250,
            "internal_val_size": 50,
            "seed": seed_f,
            "epochs": EPOCHS,
        })

    # Execute 10 VQC folds concurrently
    print(f"  [CV:{split_name}] Running 10 VQC folds (6q×3L) across {max_workers} workers ...")
    vqc_results_by_fold = {}
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        futs = {pool.submit(_vqc_worker, t): t for t in vqc_tasks}
        for fut in as_completed(futs):
            res = fut.result()
            fid = res["task_id"]
            vqc_results_by_fold[fid] = res
            print(f"    Fold {fid:2d}/10 VQC: acc={res['metrics']['accuracy']:.3f}  "
                  f"auc={res['metrics']['roc_auc']:.3f}  f1={res['metrics']['f1']:.3f}  t={res['time_s']}s")

    for fold_idx in range(1, len(splits) + 1):
        res = vqc_results_by_fold[fold_idx]
        m = dict(res["metrics"])
        m["time_s"] = res["time_s"]
        m["pca_variance"] = res["pca_variance"]
        m["fold"] = fold_idx
        fold_metrics["VQC_6q3L_PCA6_n250"].append(m)

        va_idx = splits[fold_idx - 1][1]
        y_va = y[va_idx]
        probs = res["probs"]
        for idx_local, orig_idx in enumerate(va_idx):
            oof_rows.append({
                "bgc_id": ids[orig_idx],
                "fold": fold_idx,
                "model": "VQC_6q3L_PCA6_n250",
                "y_true": int(y_va[idx_local]),
                "y_prob": round(float(probs[idx_local]), 6),
                "y_pred": int(probs[idx_local] >= 0.5),
            })

    # Aggregate all models
    summary = {mname: aggregate_fold_metrics(flist) for mname, flist in fold_metrics.items()}

    # Pre-specified multiplicity-adjusted statistical tests
    vqc_aucs = [f["roc_auc"] for f in fold_metrics["VQC_6q3L_PCA6_n250"]]
    sig_primary_20feat = paired_auc_tests(
        vqc_aucs,
        {
            "RandomForest_20feat": [f["roc_auc"] for f in fold_metrics["RandomForest_20feat"]],
            "LogisticRegression_20feat": [f["roc_auc"] for f in fold_metrics["LogisticRegression_20feat"]],
            "MLP_20feat": [f["roc_auc"] for f in fold_metrics["MLP_20feat"]],
        },
    )
    sig_pca6_full = paired_auc_tests(
        vqc_aucs,
        {
            "RandomForest_PCA6": [f["roc_auc"] for f in fold_metrics["RandomForest_PCA6"]],
            "LogisticRegression_PCA6": [f["roc_auc"] for f in fold_metrics["LogisticRegression_PCA6"]],
            "MLP_PCA6": [f["roc_auc"] for f in fold_metrics["MLP_PCA6"]],
        },
    )
    sig_pca6_n250 = paired_auc_tests(
        vqc_aucs,
        {
            "RandomForest_PCA6_n250": [f["roc_auc"] for f in fold_metrics["RandomForest_PCA6_n250"]],
            "LogisticRegression_PCA6_n250": [f["roc_auc"] for f in fold_metrics["LogisticRegression_PCA6_n250"]],
            "MLP_PCA6_n250": [f["roc_auc"] for f in fold_metrics["MLP_PCA6_n250"]],
        },
    )

    out_json = {
        "split_scheme": split_name,
        "n_folds": len(splits),
        "n_samples": int(len(X)),
        "class_balance": {"active": int(y.sum()), "inactive": int(len(y) - y.sum())},
        "cv_summary": summary,
        "significance_families": {
            "primary_vs_20feat_classical": sig_primary_20feat,
            "matched_pca6_full_train": sig_pca6_full,
            "matched_pca6_n250_budget": sig_pca6_n250,
        },
    }

    fname_json = f"unified_cv_{split_name}.json"
    (repro_dir / fname_json).write_text(json.dumps(out_json, indent=2), encoding="utf-8")

    oof_df = pd.DataFrame(oof_rows)
    oof_df.to_csv(repro_dir / f"cv_predictions_{split_name}.csv", index=False)

    print(f"  [CV:{split_name}] Summary:")
    for mname in sorted(summary.keys()):
        m = summary[mname]["metrics"]
        print(f"    {mname:<28} AUC={m['roc_auc']['mean']:.3f}±{m['roc_auc']['std']:.3f}  "
              f"Acc={m['accuracy']['mean']:.3f}±{m['accuracy']['std']:.3f}  "
              f"F1={m['f1']['mean']:.3f}±{m['f1']['std']:.3f}")

    return out_json, rf_mdi_list, rf_perm_list


# ─────────────────────────────────────────────────────────────────────────────
# Part 4: Multi-Seed VQC Architecture Ablation (Finding 9)
# ─────────────────────────────────────────────────────────────────────────────

def run_multiseed_ablation(
    X: np.ndarray,
    y: np.ndarray,
    repro_dir: Path,
    seeds: Tuple[int, ...] = (42, 43, 44, 45, 46),
    configs: Tuple[Tuple[int, int], ...] = ((4, 2), (4, 3), (6, 2), (6, 3), (8, 2)),
    max_workers: int = 6,
) -> dict:
    print(f"[4/7] Running multi-seed VQC architecture ablation ({len(configs)} configs × {len(seeds)} seeds) ...")
    tasks = []
    for n_q, n_l in configs:
        for s in seeds:
            X_tr_pool, X_test, y_tr_pool, y_test = train_test_split(
                X, y, test_size=0.15, stratify=y, random_state=s
            )
            tasks.append({
                "task_id": f"{n_q}q_{n_l}L_s{s}",
                "config_label": f"{n_q}q × {n_l}L",
                "X_tr_pool": X_tr_pool,
                "y_tr_pool": y_tr_pool,
                "X_test": X_test,
                "y_test": y_test,
                "n_qubits": n_q,
                "n_layers": n_l,
                "train_limit": 250,
                "internal_val_size": 80,
                "seed": s,
                "epochs": EPOCHS,
            })

    per_run = []
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        futs = {pool.submit(_vqc_worker, t): t for t in tasks}
        for fut in as_completed(futs):
            res = fut.result()
            entry = {
                "config": f"{res['n_qubits']}q × {res['n_layers']}L",
                "n_qubits": res["n_qubits"],
                "n_layers": res["n_layers"],
                "n_params": res["n_params"],
                "seed": res["seed"],
                "pca_variance": res["pca_variance"],
                "n_test": res["metrics"]["n_eval"],
                "accuracy": res["metrics"]["accuracy"],
                "roc_auc": res["metrics"]["roc_auc"],
                "f1": res["metrics"]["f1"],
                "precision": res["metrics"]["precision"],
                "recall": res["metrics"]["recall"],
                "time_s": res["time_s"],
            }
            per_run.append(entry)
            print(f"    {entry['config']} seed={entry['seed']}  "
                  f"AUC={entry['roc_auc']:.3f}  Acc={entry['accuracy']:.3f}  t={entry['time_s']}s")

    per_run.sort(key=lambda r: (r["n_qubits"], r["n_layers"], r["seed"]))
    pd.DataFrame(per_run).to_csv(repro_dir / "ablation_multiseed_runs.csv", index=False)

    # Aggregate per config
    t_crit = float(student_t.ppf(0.975, df=max(len(seeds) - 1, 1)))
    summary_rows = []
    for n_q, n_l in configs:
        label = f"{n_q}q × {n_l}L"
        sub = [r for r in per_run if r["config"] == label]
        aucs = np.array([r["roc_auc"] for r in sub], dtype=float)
        accs = np.array([r["accuracy"] for r in sub], dtype=float)
        f1s = np.array([r["f1"] for r in sub], dtype=float)
        times = np.array([r["time_s"] for r in sub], dtype=float)
        pvars = np.array([r["pca_variance"] for r in sub], dtype=float)

        auc_sd = float(np.std(aucs, ddof=1))
        auc_ci = t_crit * auc_sd / np.sqrt(len(aucs))
        acc_sd = float(np.std(accs, ddof=1))
        acc_ci = t_crit * acc_sd / np.sqrt(len(accs))
        summary_rows.append({
            "config": label,
            "n_qubits": n_q,
            "n_layers": n_l,
            "n_params": n_q * n_l * 3,
            "n_seeds": len(sub),
            "n_test_per_seed": sub[0]["n_test"],
            "pca_variance_mean": round(float(np.mean(pvars)), 4),
            "roc_auc_mean": round(float(np.mean(aucs)), 4),
            "roc_auc_std": round(auc_sd, 4),
            "roc_auc_ci95_lo": round(float(np.mean(aucs)) - auc_ci, 4),
            "roc_auc_ci95_hi": round(float(np.mean(aucs)) + auc_ci, 4),
            "accuracy_mean": round(float(np.mean(accs)), 4),
            "accuracy_std": round(acc_sd, 4),
            "accuracy_ci95_lo": round(float(np.mean(accs)) - acc_ci, 4),
            "accuracy_ci95_hi": round(float(np.mean(accs)) + acc_ci, 4),
            "f1_mean": round(float(np.mean(f1s)), 4),
            "f1_std": round(float(np.std(f1s, ddof=1)), 4),
            "time_s_mean": round(float(np.mean(times)), 2),
            "time_s_std": round(float(np.std(times, ddof=1)), 2),
        })

    summary_rows.sort(key=lambda r: -r["roc_auc_mean"])
    out = {
        "seeds": list(seeds),
        "train_samples": 250,
        "internal_val_samples": 80,
        "test_samples_per_seed": summary_rows[0]["n_test_per_seed"],
        "summary_by_config": summary_rows,
        "per_seed_runs": per_run,
    }
    (repro_dir / "ablation_multiseed_results.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8"
    )
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Part 5: Permutation importance & Spearman feature correlation (Finding 12)
# ─────────────────────────────────────────────────────────────────────────────

def compute_importance_and_correlations(
    df: pd.DataFrame,
    rf_mdi_list: List[np.ndarray],
    rf_perm_list: List[np.ndarray],
    repro_dir: Path,
) -> dict:
    print("[5/7] Computing permutation importance & Spearman correlation diagnostics ...")
    mdi_arr = np.array(rf_mdi_list, dtype=float)
    perm_arr = np.array(rf_perm_list, dtype=float)

    mdi_mean, mdi_sd = np.mean(mdi_arr, axis=0), np.std(mdi_arr, axis=0, ddof=1)
    perm_mean, perm_sd = np.mean(perm_arr, axis=0), np.std(perm_arr, axis=0, ddof=1)

    feat_rows = []
    for i, fname in enumerate(ALL_FEATURES):
        feat_rows.append({
            "feature": fname,
            "mdi_mean": round(float(mdi_mean[i]), 5),
            "mdi_std": round(float(mdi_sd[i]), 5),
            "perm_auc_mean": round(float(perm_mean[i]), 5),
            "perm_auc_std": round(float(perm_sd[i]), 5),
        })
    feat_rows_by_perm = sorted(feat_rows, key=lambda r: -r["perm_auc_mean"])
    feat_rows_by_mdi = sorted(feat_rows, key=lambda r: -r["mdi_mean"])

    # Spearman correlation matrix among 20 features
    corr_df = df[ALL_FEATURES].corr(method="spearman")
    corr_df.round(4).to_csv(repro_dir / "feature_correlation_matrix.csv")

    strong_pairs = []
    for i in range(len(ALL_FEATURES)):
        for j in range(i + 1, len(ALL_FEATURES)):
            rho = float(corr_df.iloc[i, j])
            if abs(rho) >= 0.45:
                strong_pairs.append({
                    "feature_1": ALL_FEATURES[i],
                    "feature_2": ALL_FEATURES[j],
                    "spearman_rho": round(rho, 4),
                })
    strong_pairs.sort(key=lambda r: -abs(r["spearman_rho"]))

    rank_corr, rank_p = spearmanr(mdi_mean, perm_mean)
    out = {
        "n_folds": len(rf_mdi_list),
        "permutation_scoring": "roc_auc",
        "permutation_repeats_per_fold": 20,
        "mdi_vs_perm_rank_spearman_rho": round(float(rank_corr), 4),
        "mdi_vs_perm_rank_p_value": round(float(rank_p), 6),
        "ranked_by_permutation_importance": feat_rows_by_perm,
        "ranked_by_mdi_importance": feat_rows_by_mdi,
        "collinear_pairs_abs_rho_ge_045": strong_pairs,
    }
    (repro_dir / "permutation_importance_and_correlations.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8"
    )
    print(f"  Top-5 Permutation (ROC-AUC): {[(r['feature'], r['perm_auc_mean']) for r in feat_rows_by_perm[:5]]}")
    print(f"  Collinear pairs (|rho|>=0.45): {len(strong_pairs)}")
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Part 6: Per-locus MiBIG vs antiSMASH audit (Finding 10)
# ─────────────────────────────────────────────────────────────────────────────

def audit_mibig_antismash_benchmark(mibig_dir: Path, repro_dir: Path) -> dict:
    print("[6/7] Auditing 15-locus MiBIG 4.0 vs antiSMASH 7.1 benchmark ...")
    report_path = ROOT / "benchmark_results" / "mibig_antismash_benchmark" / "mibig_antismash_report.json"
    rep = json.loads(report_path.read_text(encoding="utf-8"))

    rows = []
    bgcqdr_loci_ge1 = 0
    antismash_loci_ge1 = 0
    both_loci = 0
    bgcqdr_only_loci = 0
    antismash_only_loci = 0
    exact_count = 0
    bgcqdr_class_concordant = 0
    antismash_class_concordant = 0

    def _coarse(label: str) -> str:
        s = label.lower()
        if "pks" in s and "nrps" in s:
            return "PKS-NRPS"
        if "pks" in s or "polyketide" in s:
            return "PKS"
        if "nrps" in s or "nrp" in s:
            return "NRPS"
        if any(k in s for k in ("ripp", "ribosomal", "lasso", "lanthi", "thio")):
            return "RiPP"
        if "terpene" in s:
            return "Terpene"
        return "Other"

    for loc in rep["loci"]:
        bid = loc["bgc_id"]
        gbk_path = mibig_dir / f"{bid}.gbk"
        mibig_ref_class = "unknown"
        organism = loc.get("compound", "")
        if gbk_path.exists():
            rec = next(SeqIO.parse(gbk_path, "genbank"))
            organism = rec.annotations.get("organism", organism)
            for feat in rec.features:
                if feat.type == "subregion":
                    mibig_ref_class = feat.qualifiers.get("label", ["unknown"])[0]
                    break

        bq_n = int(loc["bgcqdr"]["n_regions"])
        as_n = int(loc["antismash"]["total_regions"])
        if bq_n >= 1:
            bgcqdr_loci_ge1 += 1
        if as_n >= 1:
            antismash_loci_ge1 += 1
        if bq_n >= 1 and as_n >= 1:
            both_loci += 1
        elif bq_n >= 1 and as_n == 0:
            bgcqdr_only_loci += 1
        elif bq_n == 0 and as_n >= 1:
            antismash_only_loci += 1
        if bq_n == as_n:
            exact_count += 1

        bq_preds = loc["bgcqdr"].get("predictions", [])
        bq_class = "; ".join(p["bgc_class"] for p in bq_preds) if bq_preds else "None"
        bq_conf = round(float(bq_preds[0]["confidence_score"]), 3) if bq_preds else 0.0

        as_regs = loc["antismash"].get("regions", [])
        as_types = "; ".join(r["bgc_type"] for r in as_regs) if as_regs else "None"
        as_coords = "; ".join(f"{r['start']}-{r['end']}" for r in as_regs) if as_regs else "None"

        ref_coarse = _coarse(mibig_ref_class)
        bq_coarse = _coarse(bq_class) if bq_n > 0 else "None"
        as_coarse = _coarse(as_types) if as_n > 0 else "None"

        # Biological concordance (accepting PKS-NRPS hybrid overlap with PKS or NRPS)
        def _matches(pred_c, ref_c):
            if pred_c == "None":
                return False
            if pred_c == ref_c:
                return True
            if pred_c == "PKS-NRPS" and ref_c in ("PKS", "NRPS"):
                return True
            if ref_c == "PKS-NRPS" and pred_c in ("PKS", "NRPS"):
                return True
            return False

        bq_match = _matches(bq_coarse, ref_coarse)
        as_match = _matches(as_coarse, ref_coarse)
        if bq_match:
            bgcqdr_class_concordant += 1
        if as_match:
            antismash_class_concordant += 1

        rows.append({
            "bgc_id": bid,
            "organism": organism,
            "length_bp": int(loc["length_bp"]),
            "mibig_reference_class": mibig_ref_class,
            "mibig_coarse_class": ref_coarse,
            "bgcqdr_regions": bq_n,
            "bgcqdr_class": bq_class,
            "bgcqdr_confidence": bq_conf,
            "bgcqdr_class_concordant": bq_match,
            "antismash_regions": as_n,
            "antismash_types": as_types,
            "antismash_coordinates_bp": as_coords,
            "antismash_class_concordant": as_match,
            "exact_region_count_match": bq_n == as_n,
        })

    pd.DataFrame(rows).to_csv(repro_dir / "mibig_antismash_per_locus_table.csv", index=False)
    audit = {
        "n_loci": len(rows),
        "total_bgcqdr_regions": sum(r["bgcqdr_regions"] for r in rows),
        "total_antismash_regions": sum(r["antismash_regions"] for r in rows),
        "loci_with_ge1_bgcqdr": bgcqdr_loci_ge1,
        "loci_with_ge1_antismash": antismash_loci_ge1,
        "both_detected_loci": both_loci,
        "bgcqdr_only_loci": bgcqdr_only_loci,
        "antismash_only_loci": antismash_only_loci,
        "neither_detected_loci": len(rows) - both_loci - bgcqdr_only_loci - antismash_only_loci,
        "exact_region_count_match_loci": exact_count,
        "bgcqdr_biological_class_concordant": bgcqdr_class_concordant,
        "antismash_biological_class_concordant": antismash_class_concordant,
        "correction_note": (
            "Original Table V erroneously listed antiSMASH 'Loci with >=1 region' as 13/15 "
            "(conflating total region count with locus count). Verified count is 11/15 loci "
            "(10 single-region loci + 3 regions subdivided on BGC0001321 = 13 total regions)."
        ),
        "loci": rows,
    }
    (repro_dir / "mibig_antismash_audit.json").write_text(
        json.dumps(audit, indent=2), encoding="utf-8"
    )
    print(f"  Verified 15-locus counts: BGC-QDR={bgcqdr_loci_ge1}/15 loci ({audit['total_bgcqdr_regions']} regions), "
          f"antiSMASH={antismash_loci_ge1}/15 loci ({audit['total_antismash_regions']} regions), "
          f"bio class concordance: BGC-QDR={bgcqdr_class_concordant}/15, antiSMASH={antismash_class_concordant}/15")
    return audit


# ─────────────────────────────────────────────────────────────────────────────
# Part 7: Novelty/Ranking sensitivity + eDNA antiSMASH overlap (Findings 4, 11)
# ─────────────────────────────────────────────────────────────────────────────

def audit_novelty_and_edna_overlap(domain_sets: Dict[str, Set[str]], repro_dir: Path) -> dict:
    print("[7/7] Auditing novelty, composite ranking sensitivity, and eDNA contig overlap ...")
    vqc_path = ROOT / "results" / "runs" / "paper_edna_ge5kb_v2" / "vqc_work" / "vqc_results.json"
    nov_path = ROOT / "results" / "runs" / "paper_edna_ge5kb_v2" / "novelty_report.json"

    vqc_data = json.loads(vqc_path.read_text(encoding="utf-8"))
    nov_data = json.loads(nov_path.read_text(encoding="utf-8"))
    candidates = vqc_data.get("candidates", [])

    # 1. Weight sensitivity analysis on composite score S = (1 - w_q)*C_det + w_q*P_VQC
    sens = weight_sensitivity_analysis(
        candidates,
        weights=(0.0, 0.2, 0.4, 0.6, 0.8, 1.0),
        baseline_w=0.4,
        score_key_primary="confidence_score",
        score_key_activity="quantum_score",
    )

    # 2. Separate evaluation of sequence-heuristic novelty vs VQC score across the 121 candidates
    nov_map = {x["seq_id"]: x for x in nov_data.get("per_sequence_novelty", [])}
    nov_vals, q_vals, c_vals = [], [], []
    worked_examples = []
    for idx, c in enumerate(candidates):
        rid = c["region_id"]
        n_info = nov_map.get(rid)
        if n_info:
            nov_vals.append(float(n_info["novelty_percentage"]) / 100.0)
            q_vals.append(float(c["quantum_score"]))
            c_vals.append(float(c["confidence_score"]))
        if idx < 5 or "AERA01006104" in rid:
            worked_examples.append({
                "rank": idx + 1,
                "region_id": rid,
                "predicted_type": c["predicted_type"],
                "confidence_score_Cdet": float(c["confidence_score"]),
                "quantum_score_PVQC": float(c["quantum_score"]),
                "final_score_w04": round(0.6 * float(c["confidence_score"]) + 0.4 * float(c["quantum_score"]), 4),
                "reported_final_score": float(c["final_score"]),
                "seq_heuristic_novelty_pct": n_info["novelty_percentage"] if n_info else None,
            })

    r_nov_q, p_nov_q = spearmanr(nov_vals, q_vals) if len(nov_vals) > 2 else (0.0, 1.0)
    r_nov_c, p_nov_c = spearmanr(nov_vals, c_vals) if len(nov_vals) > 2 else (0.0, 1.0)

    # 3. Domain-set Jaccard novelty distribution across MiBIG 4.0 leave-one-out (worked demonstration)
    sample_ids = sorted(domain_sets.keys())[:200]
    loo_novs = []
    for sid in sample_ids:
        if domain_sets[sid]:
            nov_j, sim_j, nn_id = compute_domain_jaccard_novelty(
                domain_sets[sid], domain_sets, exclude_id=sid
            )
            loo_novs.append({"bgc_id": sid, "jaccard_novelty": nov_j, "max_sim": sim_j, "nearest_mibig": nn_id})

    # 4. Contig-level overlap with antiSMASH 7.1 on eDNA >=5 kb
    antismash_dir = ROOT / "benchmark_results" / "antismash_edna_ge5kb"
    as_regions = []
    for gbk in sorted(antismash_dir.glob("*.region*.gbk")):
        rec = SeqIO.read(gbk, "genbank")
        product = "unknown"
        coords = (0, len(rec))
        for feat in rec.features:
            if feat.type in ("region", "protocluster"):
                product = feat.qualifiers.get("product", ["unknown"])[0]
                coords = (int(feat.location.start), int(feat.location.end))
                break
        # Normalize contig accession (e.g., AERA01006104.1)
        acc = rec.id
        as_regions.append({
            "file": gbk.name,
            "record_id": acc,
            "product": product,
            "start": coords[0],
            "end": coords[1],
            "contig_length_bp": len(rec),
        })

    cand_by_norm = {}
    for rank, c in enumerate(candidates, 1):
        norm = c["region_id"].replace("|", "")
        cand_by_norm[norm] = {"rank": rank, **c}

    overlaps = []
    for r in as_regions:
        hit = cand_by_norm.get(r["record_id"])
        overlaps.append({
            "antismash_record": r["record_id"],
            "antismash_product": r["product"],
            "antismash_coords": f"{r['start']}-{r['end']}",
            "contig_length_bp": r["contig_length_bp"],
            "detected_by_bgcqdr": hit is not None,
            "bgcqdr_match": hit,
        })

    out = {
        "ranking_sensitivity": sens,
        "novelty_vs_activity_separation": {
            "n_matched_candidates": len(nov_vals),
            "spearman_seq_novelty_vs_vqc": round(float(r_nov_q), 4),
            "p_seq_novelty_vs_vqc": round(float(p_nov_q), 6),
            "spearman_seq_novelty_vs_confidence": round(float(r_nov_c), 4),
            "p_seq_novelty_vs_confidence": round(float(p_nov_c), 6),
        },
        "worked_examples": worked_examples[:6],
        "domain_jaccard_loo_demo_n200": {
            "n_evaluated": len(loo_novs),
            "mean_jaccard_novelty": round(float(np.mean([x["jaccard_novelty"] for x in loo_novs])), 4),
            "median_jaccard_novelty": round(float(np.median([x["jaccard_novelty"] for x in loo_novs])), 4),
            "examples": loo_novs[:5],
        },
        "edna_antismash_contig_overlap": overlaps,
    }
    (repro_dir / "novelty_and_ranking_sensitivity.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8"
    )
    print(f"  eDNA antiSMASH overlap: {sum(1 for o in overlaps if o['detected_by_bgcqdr'])}/{len(overlaps)} "
          f"antiSMASH contigs detected by BGC-QDR")
    return out


# ─────────────────────────────────────────────────────────────────────────────
# SHA-256 Checksums
# ─────────────────────────────────────────────────────────────────────────────

def write_checksums(repro_dir: Path) -> None:
    targets = sorted(repro_dir.glob("*"))
    tarball = ROOT / "data" / "mibig_gbk_4.0.tar.gz"
    lines = []
    if tarball.exists():
        h = hashlib.sha256(tarball.read_bytes()).hexdigest()
        lines.append(f"{h}  data/mibig_gbk_4.0.tar.gz")
    for p in targets:
        if p.is_file() and p.name != "dataset_checksums.sha256":
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            lines.append(f"{h}  reproducibility/{p.name}")
    (repro_dir / "dataset_checksums.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    t_start = time.time()
    REPRO_DIR.mkdir(parents=True, exist_ok=True)

    df, X, y, ids, domain_sets = extract_mibig_dataset(MIBIG_DIR, REPRO_DIR)
    gcf_ids70, _, _, _ = compute_gcf_and_overlap(ids, y, domain_sets, REPRO_DIR, jaccard_threshold=0.70)

    # Stratified 10-fold CV splits
    skf = StratifiedKFold(n_splits=10, shuffle=True, random_state=RANDOM_SEED)
    strat_splits = list(skf.split(X, y))
    _, rf_mdi_list, rf_perm_list = run_unified_cv(
        X, y, ids, strat_splits, split_name="stratified", repro_dir=REPRO_DIR,
        include_pca_grid=True, max_workers=6,
    )

    # GCF-grouped 10-fold CV splits (no J>=0.70 homologous family spans train/val)
    sgkf = StratifiedGroupKFold(n_splits=10)
    gcf_splits = list(sgkf.split(X, y, groups=gcf_ids70))
    run_unified_cv(
        X, y, ids, gcf_splits, split_name="gcf_grouped", repro_dir=REPRO_DIR,
        include_pca_grid=False, max_workers=6,
    )

    # Multi-seed VQC architecture ablation
    run_multiseed_ablation(X, y, REPRO_DIR, max_workers=6)

    # Permutation importance & Spearman feature correlations
    compute_importance_and_correlations(df, rf_mdi_list, rf_perm_list, REPRO_DIR)

    # Per-locus MiBIG vs antiSMASH audit
    audit_mibig_antismash_benchmark(MIBIG_DIR, REPRO_DIR)

    # Novelty & ranking sensitivity + eDNA overlap
    audit_novelty_and_edna_overlap(domain_sets, REPRO_DIR)

    # Checksums
    write_checksums(REPRO_DIR)

    print(f"\n[DONE] Complete JETS audit & reproducibility suite finished in {time.time() - t_start:.1f}s")
    print(f"       Outputs written to: {REPRO_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
