#!/usr/bin/env python3
"""
Audit Raw DeepBGC Per-Region Predictions & Multi-Label Product Class Totals
===========================================================================
Directly addresses JETS Technical Audit Findings 1 and 4:
  - Parses raw DeepBGC `.bgc.tsv` output on the exact 535 eDNA >=5 kb contigs
  - Distinguishes region-level classified vs unclassified counts from
    multi-label individual product-class tag occurrences
  - Computes exact contig-level three-way overlap among BGC-QDR (121),
    DeepBGC, and antiSMASH 7.1 (3)
  - Exports reproducibility/deepbgc_per_region_predictions.csv and
    reproducibility/deepbgc_audit_summary.json
"""

from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path
import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
DEEPBGC_DIR = ROOT / "benchmark_results" / "deepbgc_ge5kb"
ANTISMASH_DIR = ROOT / "benchmark_results" / "antismash_edna_ge5kb"
VQC_PATH = ROOT / "results" / "runs" / "paper_edna_ge5kb_v2" / "vqc_work" / "vqc_results.json"
REPRO_DIR = ROOT / "reproducibility"


def norm_contig_id(raw_id: str) -> str:
    """Extract canonical ENA accession (e.g., AERA01006104.1) for cross-tool matching."""
    s = str(raw_id).strip()
    if "|" in s:
        return s.split("|")[-1]
    # antiSMASH strips pipes: ENAAERA01006104AERA01006104.1 -> take trailing AERA...
    idx = s.rfind("AERA")
    if idx != -1:
        return s[idx:]
    return s


def main() -> int:
    REPRO_DIR.mkdir(parents=True, exist_ok=True)
    tsvs = sorted(DEEPBGC_DIR.glob("*.bgc.tsv"))
    if not tsvs:
        raise FileNotFoundError(f"No .bgc.tsv found in {DEEPBGC_DIR}")
    tsv_path = tsvs[0]
    df = pd.read_csv(tsv_path, sep="\t")

    # Export full per-region predictions
    df.to_csv(REPRO_DIR / "deepbgc_per_region_predictions.csv", index=False)

    n_total = len(df)
    prod_col = "product_class" if "product_class" in df.columns else None
    act_col = "product_activity" if "product_activity" in df.columns else None

    exact_label_counts = Counter()
    split_tag_counts = Counter()
    n_unclassified = 0
    n_single_label = 0
    n_multi_label = 0
    multi_label_examples = []

    for _, row in df.iterrows():
        raw_cls = "" if (prod_col is None or pd.isna(row[prod_col])) else str(row[prod_col]).strip()
        if not raw_cls or raw_cls.lower() in ("nan", "none", "no confident class"):
            n_unclassified += 1
            exact_label_counts["no confident class"] += 1
        else:
            exact_label_counts[raw_cls] += 1
            tags = [t.strip() for t in raw_cls.split("-") if t.strip()]
            for t in tags:
                split_tag_counts[t] += 1
            if len(tags) > 1:
                n_multi_label += 1
                multi_label_examples.append({
                    "sequence_id": str(row.get("sequence_id", "")),
                    "nucl_start": int(row.get("nucl_start", 0)) if pd.notna(row.get("nucl_start")) else 0,
                    "nucl_end": int(row.get("nucl_end", 0)) if pd.notna(row.get("nucl_end")) else 0,
                    "product_class": raw_cls,
                    "deepbgc_score": round(float(row.get("deepbgc_score", 0.0)), 4) if pd.notna(row.get("deepbgc_score")) else None,
                })
            else:
                n_single_label += 1

    activity_exact = Counter()
    activity_split = Counter()
    if act_col:
        for _, row in df.iterrows():
            raw_act = "" if pd.isna(row[act_col]) else str(row[act_col]).strip()
            if not raw_act or raw_act.lower() in ("nan", "none"):
                activity_exact["no confident class"] += 1
            else:
                activity_exact[raw_act] += 1
                for t in raw_act.split("-"):
                    if t.strip():
                        activity_split[t.strip()] += 1

    # Three-way contig-level overlap
    deep_contigs = {norm_contig_id(x) for x in df["sequence_id"].dropna().unique()}
    vqc_data = json.loads(VQC_PATH.read_text(encoding="utf-8"))
    bgcqdr_contigs = {norm_contig_id(c["region_id"]) for c in vqc_data.get("candidates", [])}

    as_contigs = set()
    as_details = []
    for gbk in sorted(ANTISMASH_DIR.glob("*.region*.gbk")):
        rec = SeqIO.read(gbk, "genbank")
        cid = norm_contig_id(rec.id)
        as_contigs.add(cid)
        prod = "unknown"
        for f in rec.features:
            if f.type in ("region", "protocluster"):
                prod = f.qualifiers.get("product", ["unknown"])[0]
                break
        as_details.append({
            "contig_acc": cid,
            "antismash_product": prod,
            "in_bgcqdr": cid in bgcqdr_contigs,
            "in_deepbgc": cid in deep_contigs,
        })

    summary = {
        "source_tsv": str(tsv_path.relative_to(ROOT)),
        "total_predicted_regions": n_total,
        "unique_contigs_with_deepbgc_regions": len(deep_contigs),
        "n_classified_regions": n_single_label + n_multi_label,
        "n_single_label_regions": n_single_label,
        "n_multi_label_regions": n_multi_label,
        "n_unclassified_regions": n_unclassified,
        "sum_check_classified_plus_unclassified": (n_single_label + n_multi_label) + n_unclassified,
        "sum_of_individual_class_tags": sum(split_tag_counts.values()),
        "exact_region_level_product_classes": dict(exact_label_counts.most_common()),
        "split_individual_product_class_tags": dict(split_tag_counts.most_common()),
        "multi_label_regions": multi_label_examples,
        "exact_activity_labels": dict(activity_exact.most_common()),
        "split_activity_tags": dict(activity_split.most_common()),
        "three_way_contig_overlap": {
            "bgcqdr_contigs": len(bgcqdr_contigs),
            "deepbgc_contigs": len(deep_contigs),
            "antismash_contigs": len(as_contigs),
            "bgcqdr_and_deepbgc": len(bgcqdr_contigs & deep_contigs),
            "bgcqdr_and_antismash": len(bgcqdr_contigs & as_contigs),
            "deepbgc_and_antismash": len(deep_contigs & as_contigs),
            "all_three_tools": len(bgcqdr_contigs & deep_contigs & as_contigs),
            "antismash_contig_breakdown": as_details,
        },
    }
    (REPRO_DIR / "deepbgc_audit_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
