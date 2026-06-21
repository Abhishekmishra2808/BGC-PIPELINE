#!/usr/bin/env python3
"""Generate Figure 1 — BGC-QDR pipeline overview for publication."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

STEPS = [
    ("Input FASTA", "#E8F4FD"),
    ("Quality Control", "#D6EAF8"),
    ("ORF Calling\n(Prodigal)", "#AED6F1"),
    ("Pfam Annotation\n(HMMER)", "#85C1E9"),
    ("BGC Classification", "#5DADE2"),
    ("Novelty Assessment\n(MiBIG 4.0)", "#3498DB"),
    ("VQC Ranking\n(PennyLane)", "#2E86C1"),
    ("Ranked Candidates", "#1B4F72"),
]


def draw_pipeline(output: Path, dpi: int = 300) -> Path:
    fig, ax = plt.subplots(figsize=(4.5, 10))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, len(STEPS) * 1.35 + 0.5)
    ax.axis("off")

    box_w, box_h = 7.0, 0.95
    cx = 5.0
    y = len(STEPS) * 1.35

    for i, (label, color) in enumerate(STEPS):
        text_color = "white" if i >= len(STEPS) - 2 else "#1B2631"
        box = FancyBboxPatch(
            (cx - box_w / 2, y - box_h / 2),
            box_w,
            box_h,
            boxstyle="round,pad=0.08,rounding_size=0.15",
            linewidth=1.2,
            edgecolor="#2C3E50",
            facecolor=color,
        )
        ax.add_patch(box)
        ax.text(cx, y, label, ha="center", va="center", fontsize=11,
                fontweight="bold" if i in (0, len(STEPS) - 1) else "normal",
                color=text_color, linespacing=1.25)

        if i < len(STEPS) - 1:
            arrow = FancyArrowPatch(
                (cx, y - box_h / 2 - 0.05),
                (cx, y - 1.35 + box_h / 2 + 0.05),
                arrowstyle="-|>",
                mutation_scale=14,
                linewidth=1.5,
                color="#566573",
            )
            ax.add_patch(arrow)
        y -= 1.35

    ax.text(5.0, len(STEPS) * 1.35 + 0.55, "BGC-QDR Pipeline",
            ha="center", va="center", fontsize=14, fontweight="bold")
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return output


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output",
        default="results/ablation/figures/fig_pipeline_overview.png",
    )
    args = parser.parse_args()
    path = draw_pipeline(Path(args.output))
    print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
