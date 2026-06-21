#!/usr/bin/env python3
"""
Generate publication figures for validation, antiSMASH comparison, and eDNA runs.

Usage:
    python benchmarking/generate_validation_figures.py
    python benchmarking/generate_validation_figures.py --output-dir results/ablation/figures
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.gridspec import GridSpec
except ImportError:
    sys.exit("matplotlib required: pip install matplotlib")

# Publication style
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

PALETTE = {
    "primary": "#2E86AB",
    "secondary": "#A23B72",
    "accent": "#F18F01",
    "success": "#3A7D44",
    "muted": "#6C757D",
    "light": "#E8F4F8",
    "pks": "#4C72B0",
    "nrps": "#55A868",
    "terpene": "#C44E52",
    "hybrid": "#8172B2",
    "unknown": "#CCB974",
}


def _save(fig: plt.Figure, out_dir: Path, name: str) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{name}.png"
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    return path


def fig_sco_validation(sco_json: Path, out_dir: Path) -> Path:
    """Per-class recall + overall concordance for S. coelicolor MiBIG validation."""
    data = json.loads(sco_json.read_text())
    per_bgc = data["per_bgc"]

    class_stats: dict[str, dict] = {}
    for r in per_bgc:
        cls = r.get("mibig_coarse", "Other")
        if cls not in class_stats:
            class_stats[cls] = {"tp": 0, "total": 0}
        class_stats[cls]["total"] += 1
        if r.get("match"):
            class_stats[cls]["tp"] += 1

    classes = sorted(class_stats.keys())
    recalls = [class_stats[c]["tp"] / class_stats[c]["total"] for c in classes]
    totals = [class_stats[c]["total"] for c in classes]

    fig = plt.figure(figsize=(10, 5))
    gs = GridSpec(1, 2, width_ratios=[1.4, 1], wspace=0.35)

    # Left: per-class recall
    ax1 = fig.add_subplot(gs[0])
    colors = [PALETTE.get(c.lower(), PALETTE["primary"]) for c in classes]
    bars = ax1.barh(classes, recalls, color=colors, edgecolor="white", height=0.6)
    ax1.set_xlim(0, 1.05)
    ax1.set_xlabel("Recall (class concordance)")
    ax1.set_title("S. coelicolor MiBIG Validation (17 BGCs)")
    ax1.axvline(0.647, color=PALETTE["muted"], ls="--", lw=1, label="Overall 64.7%")
    for bar, n in zip(bars, totals):
        ax1.text(bar.get_width() + 0.02, bar.get_y() + bar.get_height() / 2,
                 f"n={n}", va="center", fontsize=9, color=PALETTE["muted"])
    ax1.legend(loc="lower right", fontsize=8)

    # Right: donut — correct vs missed
    ax2 = fig.add_subplot(gs[1])
    correct = data["correctly_classified"]
    missed = data["total_bgcs_tested"] - correct
    wedges, texts, autotexts = ax2.pie(
        [correct, missed],
        labels=["Correct", "Misclassified"],
        autopct="%1.0f%%",
        colors=[PALETTE["success"], "#E8A0A0"],
        startangle=90,
        wedgeprops=dict(width=0.45, edgecolor="white"),
    )
    for t in autotexts:
        t.set_fontsize(11)
        t.set_fontweight("bold")
    ax2.set_title(f"Overall: {correct}/{data['total_bgcs_tested']} correct")

    fig.suptitle("Known-Genome Validation — Streptomyces coelicolor A3(2)",
                 fontsize=13, fontweight="bold", y=1.02)
    return _save(fig, out_dir, "fig_sco_validation")


def fig_antismash_comparison(out_dir: Path, report_json: Path | None = None) -> Path:
    """antiSMASH vs BGC-QDR region counts on MiBIG nucleotide extracts."""
    report_path = report_json or (
        _ROOT / "benchmark_results" / "mibig_antismash_benchmark" / "mibig_antismash_report.json"
    )

    if report_path.exists():
        data = json.loads(report_path.read_text())
        loci = data.get("loci", [])
        summary = data.get("summary", {})
    else:
        # Fallback: original 2-locus illustration
        loci = []
        summary = {}

    fig = plt.figure(figsize=(12, 5))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1])

    ax = fig.add_subplot(gs[0])
    if loci:
        labels = [f"{e['bgc_id']}\n({e['length_bp']//1000}kb)" for e in loci]
        ours = [e["comparison"]["bgcqdr_regions"] for e in loci]
        asm = [e["comparison"]["antismash_regions"] for e in loci]
        x = np.arange(len(loci))
        w = 0.38
        ax.bar(x - w / 2, ours, w, label="BGC-QDR", color=PALETTE["primary"])
        ax.bar(x + w / 2, asm, w, label="antiSMASH 7.1", color=PALETTE["accent"])
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=55, ha="right", fontsize=7)
        ax.set_ylabel("BGC regions detected")
        n = summary.get("n_loci", len(loci))
        ax.set_title(
            f"A. Per-locus region counts (n = {n} MiBIG extracts)"
        )
        ax.legend(loc="upper right", fontsize=8)
        ymax = max(max(ours + asm, default=1), 1)
        ax.set_ylim(0, ymax + 0.5)
    else:
        ax.text(0.5, 0.5, "No benchmark JSON found", ha="center", va="center")
        ax.axis("off")

    ax2 = fig.add_subplot(gs[1])
    ax2.axis("off")
    ax2.set_title("B. Summary statistics", pad=12)
    if summary:
        rows = [
            ["Metric", "Value"],
            ["Loci tested", str(summary.get("n_loci", "—"))],
            ["BGC-QDR regions (total)", str(summary.get("total_bgcqdr_regions", "—"))],
            ["antiSMASH regions (total)", str(summary.get("total_antismash_regions", "—"))],
            ["Exact count match", f"{summary.get('exact_count_match', '—')}/{summary.get('n_loci', '—')}"],
            ["Both tools detected", str(summary.get("both_detected", "—"))],
            ["BGC-QDR only", str(summary.get("bgcqdr_only", "—"))],
            ["antiSMASH only", str(summary.get("antismash_only", "—"))],
            ["Mean count agreement", f"{summary.get('mean_count_agreement_pct', '—')}%"],
        ]
        tbl = ax2.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center")
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(9)
        tbl.scale(1.1, 1.6)
        for (row, col), cell in tbl.get_celld().items():
            if row == 0:
                cell.set_facecolor(PALETTE["primary"])
                cell.set_text_props(color="white", fontweight="bold")

    title = "antiSMASH 7.1 vs BGC-QDR — MiBIG Reference Benchmark"
    if summary.get("n_loci"):
        title += f" (n = {summary['n_loci']})"
    fig.suptitle(title, fontsize=13, fontweight="bold")
    fig.tight_layout()
    return _save(fig, out_dir, "fig_antismash_comparison")


def fig_edna_application(
    qc_full: Path,
    qc_ge5: Path,
    pipeline_full: Path,
    pipeline_ge5: Path,
    bgc_csv_full: Path,
    bgc_csv_ge5: Path,
    out_dir: Path,
) -> Path:
    """eDNA QC funnel, full vs ≥5 kb BGC breakdown, and run comparison."""
    import csv

    def _load_types(csv_path: Path) -> Counter:
        types: Counter = Counter()
        if csv_path.exists():
            with open(csv_path) as f:
                for row in csv.DictReader(f):
                    types[row.get("predicted_type", "Other")] += 1
        return types

    qc_all = json.loads(qc_full.read_text()) if qc_full.exists() else {}
    qc_sub = json.loads(qc_ge5.read_text()) if qc_ge5.exists() else {}
    plog_full = json.loads(pipeline_full.read_text()) if pipeline_full.exists() else {}
    plog_ge5 = json.loads(pipeline_ge5.read_text()) if pipeline_ge5.exists() else {}

    bgc_full = _load_types(bgc_csv_full)
    bgc_ge5 = _load_types(bgc_csv_ge5)

    type_colors = {
        "PKS": PALETTE["pks"], "NRPS": PALETTE["nrps"], "PKS-NRPS": PALETTE["hybrid"],
        "Terpene": PALETTE["terpene"], "RiPP": "#DD8452", "Other": PALETTE["unknown"],
    }

    fig = plt.figure(figsize=(14, 6))
    gs = GridSpec(1, 4, width_ratios=[1.1, 1, 1, 1.1], wspace=0.42)

    # Panel A: QC funnel
    ax1 = fig.add_subplot(gs[0])
    stages = ["Input", "QC passed", "≥5 kb"]
    values = [
        qc_all.get("total_contigs", 36270),
        qc_all.get("passed", 18618),
        qc_sub.get("total_contigs", 535),
    ]
    colors_funnel = [PALETTE["muted"], PALETTE["primary"], PALETTE["secondary"]]
    y_pos = np.arange(len(stages))
    ax1.barh(y_pos, values, color=colors_funnel, height=0.55, edgecolor="white")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(stages)
    ax1.set_xlabel("Contig count")
    ax1.set_title("A. eDNA QC funnel")
    ax1.invert_yaxis()
    for i, v in enumerate(values):
        pct = 100 * v / values[0] if values[0] else 0
        ax1.text(v + 300, i, f"{v:,}\n({pct:.1f}%)", va="center", fontsize=8)

    def _pie_panel(ax, bgc_types: Counter, title: str) -> None:
        if not bgc_types:
            ax.text(0.5, 0.5, "No BGCs", ha="center", va="center")
            ax.set_title(title)
            return
        labels = list(bgc_types.keys())
        counts = [bgc_types[k] for k in labels]
        cols = [type_colors.get(k, PALETTE["muted"]) for k in labels]
        wedges, _, _ = ax.pie(
            counts, labels=None,
            autopct=lambda p: f"{p:.0f}%" if p > 6 else "",
            colors=cols, startangle=140,
            wedgeprops=dict(edgecolor="white", linewidth=1.5),
        )
        ax.legend(
            wedges, [f"{l} ({c})" for l, c in zip(labels, counts)],
            loc="center left", bbox_to_anchor=(1, 0.5), fontsize=7,
        )
        ax.set_title(title)

    # Panel B: full assembly classes
    ax2 = fig.add_subplot(gs[1])
    n_full = plog_full.get("bgc_count", sum(bgc_full.values()))
    _pie_panel(ax2, bgc_full, f"B. Full assembly\n(n = {n_full})")

    # Panel C: ≥5 kb classes
    ax3 = fig.add_subplot(gs[2])
    n_ge5 = plog_ge5.get("bgc_count", sum(bgc_ge5.values()))
    _pie_panel(ax3, bgc_ge5, f"C. ≥5 kb subset\n(n = {n_ge5})")

    # Panel D: run comparison
    ax4 = fig.add_subplot(gs[3])
    run_labels = ["Full\nassembly", "≥5 kb"]
    bgc_vals = [n_full, n_ge5]
    runtime_vals = [
        plog_full.get("duration_seconds", 0) / 60,
        plog_ge5.get("duration_seconds", 0) / 60,
    ]
    x = np.arange(len(run_labels))
    w = 0.35
    bars1 = ax4.bar(x - w / 2, bgc_vals, w, label="BGC candidates",
                    color=PALETTE["success"], edgecolor="white")
    ax4.set_ylabel("BGC candidates")
    ax4.set_xticks(x)
    ax4.set_xticklabels(run_labels)
    ax4.set_title("D. Run comparison")
    ax4_t = ax4.twinx()
    bars2 = ax4_t.bar(x + w / 2, runtime_vals, w, label="Runtime (min)",
                      color=PALETTE["accent"], edgecolor="white", alpha=0.85)
    ax4_t.set_ylabel("Runtime (min)")
    for bar, v in zip(bars1, bgc_vals):
        ax4.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + max(bgc_vals) * 0.02,
                 str(v), ha="center", fontweight="bold", fontsize=9)
    for bar, v in zip(bars2, runtime_vals):
        ax4_t.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + max(runtime_vals) * 0.02,
                   f"{v:.0f}", ha="center", fontweight="bold", fontsize=8, color=PALETTE["accent"])
    lines1, labels1 = ax4.get_legend_handles_labels()
    lines2, labels2 = ax4_t.get_legend_handles_labels()
    ax4.legend(lines1 + lines2, labels1 + labels2, loc="upper right", fontsize=8)

    fig.suptitle("Real eDNA Application — Activated Sludge Metagenome (GCA_000205625.1)",
                 fontsize=12, fontweight="bold", y=1.02)
    return _save(fig, out_dir, "fig_edna_application")


def fig_tool_comparison(json_path: Path, out_dir: Path) -> Path:
    """Three-way BGC-QDR vs antiSMASH vs DeepBGC bar chart."""
    data = json.loads(json_path.read_text()) if json_path.exists() else {}
    tools = ["BGC-QDR", "antiSMASH 7.1", "DeepBGC"]
    counts = [
        data.get("bgcqdr", {}).get("n_regions", 0),
        data.get("antismash", {}).get("n_regions", 0),
        data.get("deepbgc", {}).get("n_regions", 0),
    ]
    colors = [PALETTE["primary"], PALETTE["accent"], PALETTE["secondary"]]

    fig, ax = plt.subplots(figsize=(8, 5))
    bars = ax.bar(tools, counts, color=colors, width=0.55, edgecolor="white")
    ax.set_ylabel("BGC regions detected")
    ax.set_title("eDNA ≥5 kb — External Tool Comparison\n(535 contigs, activated sludge)")
    for bar, v in zip(bars, counts):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + max(counts) * 0.02,
                str(v), ha="center", fontweight="bold", fontsize=12)
    ax.set_ylim(0, max(counts) * 1.15 if counts else 1)
    note = ("antiSMASH reports high-confidence regions only on fragmented contigs;\n"
            "BGC-QDR domain rules yield more partial candidates on metagenomic eDNA.")
    ax.text(0.5, -0.18, note, transform=ax.transAxes, ha="center", fontsize=8,
            color=PALETTE["muted"])
    return _save(fig, out_dir, "fig_edna_tool_comparison")


def fig_validation_summary_grid(sco_json: Path, out_dir: Path) -> Path:
    """Heatmap-style per-BGC match matrix for paper."""
    data = json.loads(sco_json.read_text())
    per_bgc = data["per_bgc"]

    compounds = [r["compound"][:18] for r in per_bgc]
    matches = [1 if r["match"] else 0 for r in per_bgc]

    fig, ax = plt.subplots(figsize=(8, 7))
    y = np.arange(len(compounds))
    colors = [PALETTE["success"] if m else "#E8A0A0" for m in matches]
    ax.barh(y, [1] * len(compounds), color=colors, height=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['bgc_id']}  {r['compound'][:20]}" for r in per_bgc], fontsize=7)
    ax.set_xlim(0, 1)
    ax.set_xticks([])
    ax.set_title("Per-BGC Classification Concordance\n(S. coelicolor MiBIG ground truth)")
    legend_patches = [
        mpatches.Patch(color=PALETTE["success"], label="Correct"),
        mpatches.Patch(color="#E8A0A0", label="Misclassified"),
    ]
    ax.legend(handles=legend_patches, loc="lower right")
    for i, r in enumerate(per_bgc):
        label = r["our_class"][:22] if r["match"] else f"→ {r['our_class'][:18]}"
        ax.text(0.5, i, label, ha="center", va="center", fontsize=7,
                color="white" if r["match"] else "#333")
    return _save(fig, out_dir, "fig_sco_per_bgc")


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate validation & application figures")
    parser.add_argument("--output-dir", type=Path,
                        default=_ROOT / "results" / "ablation" / "figures")
    parser.add_argument("--sco-json", type=Path,
                        default=_ROOT / "validation_sco" / "sco_validation_report.json")
    args = parser.parse_args()

    paths = []
    if args.sco_json.exists():
        paths.append(fig_sco_validation(args.sco_json, args.output_dir))
        paths.append(fig_validation_summary_grid(args.sco_json, args.output_dir))
        print(f"  [OK] {paths[-2].name}")
        print(f"  [OK] {paths[-1].name}")
    else:
        print(f"  [SKIP] SCO validation JSON not found: {args.sco_json}")

    paths.append(fig_antismash_comparison(args.output_dir))
    print(f"  [OK] {paths[-1].name}")

    paths.append(fig_edna_application(
        _ROOT / "results" / "runs" / "paper_edna_v2" / "qc_report.json",
        _ROOT / "results" / "runs" / "paper_edna_ge5kb_v2" / "qc_report.json",
        _ROOT / "results" / "runs" / "paper_edna_v2" / "pipeline_log.json",
        _ROOT / "results" / "runs" / "paper_edna_ge5kb_v2" / "pipeline_log.json",
        _ROOT / "results" / "runs" / "paper_edna_v2" / "detection_work" / "bgc_candidates.csv",
        _ROOT / "results" / "runs" / "paper_edna_ge5kb_v2" / "detection_work" / "bgc_candidates.csv",
        args.output_dir,
    ))
    print(f"  [OK] {paths[-1].name}")

    cmp_json = _ROOT / "benchmark_results" / "edna_tool_comparison.json"
    paths.append(fig_tool_comparison(cmp_json, args.output_dir))
    print(f"  [OK] {paths[-1].name}")

    print(f"\nFigures written to {args.output_dir}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
