#!/usr/bin/env python3
"""
Domain-Set Jaccard Novelty & Composite Ranking Module
=====================================================
Computes exact Pfam/sec_met_domain Jaccard novelty against MiBIG 4.0:

    J(D_i, D_m) = |D_i ∩ D_m| / |D_i ∪ D_m|
    N_Jaccard(i) = 1 - max_{m in MiBIG} J(D_i, D_m)

Also implements transparent, configurable composite ranking combining
detection confidence / novelty with predicted drug-potential probability
and supports weight-sensitivity analysis across w_q in [0, 1].
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, Iterable, List, Set, Tuple

import numpy as np
from Bio import SeqIO


def load_mibig_domain_sets(mibig_dir: Path) -> Dict[str, Set[str]]:
    """Extract unique sec_met_domain sets for all MiBIG 4.0 GenBank records."""
    domain_sets: Dict[str, Set[str]] = {}
    for gbk in sorted(mibig_dir.glob("*.gbk")):
        try:
            rec = next(SeqIO.parse(gbk, "genbank"))
        except Exception:
            continue
        domains: Set[str] = set()
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            for smd in feat.qualifiers.get("sec_met_domain", []):
                domains.add(smd.split(" ")[0])
        domain_sets[gbk.stem] = domains
    return domain_sets


def jaccard_similarity(set_a: Set[str], set_b: Set[str]) -> float:
    """Compute Jaccard similarity between two domain sets."""
    if not set_a and not set_b:
        return 0.0
    union = len(set_a | set_b)
    if union == 0:
        return 0.0
    return len(set_a & set_b) / union


def compute_domain_jaccard_novelty(
    query_domains: Set[str],
    reference_sets: Dict[str, Set[str]],
    exclude_id: str | None = None,
) -> Tuple[float, float, str | None]:
    """
    Compute domain-set Jaccard novelty for a single query BGC against MiBIG.

    Returns:
        (novelty_score, max_jaccard_similarity, nearest_mibig_id)
    """
    best_sim = 0.0
    best_id: str | None = None
    if not query_domains:
        return 1.0, 0.0, None
    for ref_id, ref_domains in reference_sets.items():
        if exclude_id is not None and ref_id == exclude_id:
            continue
        if not ref_domains:
            continue
        sim = jaccard_similarity(query_domains, ref_domains)
        if sim > best_sim:
            best_sim = sim
            best_id = ref_id
    return round(1.0 - best_sim, 6), round(best_sim, 6), best_id


def composite_score(
    confidence_or_novelty: float,
    activity_prob: float,
    w_activity: float = 0.4,
) -> float:
    """
    Linear composite score:
        S_final = (1 - w_activity) * confidence_or_novelty + w_activity * activity_prob
    """
    return float((1.0 - w_activity) * confidence_or_novelty + w_activity * activity_prob)


def weight_sensitivity_analysis(
    candidates: List[Dict],
    weights: Iterable[float] = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0),
    baseline_w: float = 0.4,
    score_key_primary: str = "confidence_score",
    score_key_activity: str = "quantum_score",
) -> Dict:
    """
    Evaluate ranking stability across composite weights w_activity in `weights`.
    Computes Spearman rank correlation and Top-10 / Top-20 Jaccard overlap
    relative to the default weight `baseline_w` (0.4).
    """
    from scipy.stats import spearmanr

    ids = [c["region_id"] for c in candidates]
    c_vals = np.array([float(c[score_key_primary]) for c in candidates], dtype=float)
    q_vals = np.array([float(c[score_key_activity]) for c in candidates], dtype=float)

    # Check independence between primary score (confidence/novelty) and activity score
    r_indep, p_indep = spearmanr(c_vals, q_vals)

    scores_by_w: Dict[float, np.ndarray] = {}
    order_by_w: Dict[float, List[str]] = {}
    for w in weights:
        s = (1.0 - w) * c_vals + w * q_vals
        scores_by_w[w] = s
        order_by_w[w] = [ids[i] for i in np.argsort(-s, kind="mergesort")]

    base_s = scores_by_w[baseline_w]
    base_top10 = set(order_by_w[baseline_w][:10])
    base_top20 = set(order_by_w[baseline_w][:20])

    rows = []
    for w in weights:
        rho, pval = spearmanr(base_s, scores_by_w[w])
        top10 = set(order_by_w[w][:10])
        top20 = set(order_by_w[w][:20])
        rows.append({
            "w_activity": round(float(w), 2),
            "w_primary": round(float(1.0 - w), 2),
            "spearman_vs_default": round(float(rho), 4),
            "p_value": round(float(pval), 6),
            "top10_overlap": len(base_top10 & top10),
            "top10_jaccard": round(len(base_top10 & top10) / len(base_top10 | top10), 4),
            "top20_overlap": len(base_top20 & top20),
            "top20_jaccard": round(len(base_top20 & top20) / len(base_top20 | top20), 4),
            "top1_region": order_by_w[w][0],
            "top1_score": round(float(scores_by_w[w][ids.index(order_by_w[w][0])]), 4),
        })

    return {
        "n_candidates": len(candidates),
        "primary_component": score_key_primary,
        "activity_component": score_key_activity,
        "baseline_w_activity": baseline_w,
        "primary_vs_activity_spearman_rho": round(float(r_indep), 4),
        "primary_vs_activity_p_value": round(float(p_indep), 6),
        "sensitivity_table": rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="MiBIG 4.0 Domain-Set Jaccard Novelty & Ranking Sensitivity")
    parser.add_argument("--mibig-dir", type=Path, required=True)
    parser.add_argument("--vqc-results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    vqc_data = json.loads(args.vqc_results.read_text(encoding="utf-8"))
    candidates = vqc_data.get("candidates", [])
    sens = weight_sensitivity_analysis(candidates)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(sens, indent=2), encoding="utf-8")
    print(f"Wrote ranking sensitivity analysis → {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
