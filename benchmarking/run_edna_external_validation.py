#!/usr/bin/env python3
"""
Compare BGC-QDR eDNA results with antiSMASH and DeepBGC outputs.

Usage:
    python benchmarking/run_edna_external_validation.py
    python benchmarking/run_edna_external_validation.py --run-dir results/runs/paper_edna_ge5kb_v2
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

def parse_antismash_dir(antismash_dir: Path) -> dict:
    """Parse antiSMASH 7.x output directory."""
    from Bio import SeqIO

    region_gbks = sorted(antismash_dir.rglob("*.region*.gbk"))
    if not region_gbks:
        return {"n_regions": 0, "by_class": {}, "regions": []}

    by_class: Counter = Counter()
    regions = []
    for gbk in region_gbks:
        try:
            rec = SeqIO.read(gbk, "genbank")
            bgc_type = "unknown"
            for feat in rec.features:
                if feat.type in ("region", "cluster", "protocluster"):
                    bgc_type = feat.qualifiers.get("product", ["unknown"])[0]
                    break
            by_class[bgc_type] += 1
            regions.append({"file": gbk.name, "bgc_type": bgc_type})
        except Exception:
            by_class["unknown"] += 1
    return {"n_regions": len(region_gbks), "by_class": dict(by_class), "regions": regions}


def _load_bgcqdr_csv(csv_path: Path) -> list[dict]:
    if not csv_path.exists():
        return []
    with open(csv_path) as f:
        return list(csv.DictReader(f))


def _parse_deepbgc_dir(out_dir: Path) -> dict:
    """Parse DeepBGC pipeline output directory."""
    tsv_files = list(out_dir.glob("*.bgc.tsv")) + list(out_dir.glob("**/*.bgc.tsv"))
    if not tsv_files:
        return {"n_regions": 0, "by_class": {}, "regions": [], "source": "not_found"}

    by_class: Counter = Counter()
    regions = []
    for tsv in tsv_files:
        with open(tsv) as f:
            header = f.readline().strip().split("\t")
            for line in f:
                if not line.strip():
                    continue
                fields = line.strip().split("\t")
                row = dict(zip(header, fields)) if len(fields) == len(header) else {}
                seq_id = row.get("sequence_id", fields[0] if fields else "?")
                product = row.get("product_class", row.get("product", "unknown"))
                by_class[product] += 1
                regions.append({
                    "sequence_id": seq_id,
                    "product_class": product,
                    "start": row.get("start", fields[1] if len(fields) > 1 else 0),
                    "end": row.get("end", fields[2] if len(fields) > 2 else 0),
                })

    return {
        "n_regions": len(regions),
        "by_class": dict(by_class),
        "regions": regions,
        "source": "parsed",
    }


def _contig_overlap(candidates: list[dict], antismash_regions: list[dict]) -> dict:
    """Match BGC-QDR region_ids to antiSMASH regions on same contig (count-level)."""
    our_contigs = {c["region_id"].split("_")[0] if "_" in c.get("region_id", "") else c.get("region_id", "")
                   for c in candidates}
    # antiSMASH region gbks use record id as stem
    return {
        "bgcqdr_contigs_with_bgc": len(our_contigs),
        "note": "Coordinate overlap requires per-record antiSMASH JSON parsing; "
                "reporting region counts per tool.",
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path,
                        default=_ROOT / "results" / "runs" / "paper_edna_ge5kb_v2")
    parser.add_argument("--antismash-dir", type=Path,
                        default=_ROOT / "benchmark_results" / "antismash_edna_ge5kb")
    parser.add_argument("--deepbgc-dir", type=Path,
                        default=_ROOT / "benchmark_results" / "deepbgc_ge5kb")
    parser.add_argument("--output", type=Path,
                        default=_ROOT / "benchmark_results" / "edna_tool_comparison.json")
    args = parser.parse_args()

    csv_path = args.run_dir / "detection_work" / "bgc_candidates.csv"
    candidates = _load_bgcqdr_csv(csv_path)
    bgcqdr_classes = Counter(c.get("predicted_type", "Other") for c in candidates)

    antismash = parse_antismash_dir(args.antismash_dir) if args.antismash_dir.exists() else {}
    deepbgc = _parse_deepbgc_dir(args.deepbgc_dir) if args.deepbgc_dir.exists() else {}

    vqc_path = args.run_dir / "vqc_work" / "vqc_results.json"
    vqc_summary = {}
    if vqc_path.exists():
        vqc_summary = json.loads(vqc_path.read_text())

    result = {
        "input": "eDNA ≥5 kb subset (535 contigs, GCA_000205625.1)",
        "bgcqdr": {
            "n_regions": len(candidates),
            "by_class": dict(bgcqdr_classes),
            "source": str(csv_path),
        },
        "antismash": {
            "n_regions": antismash.get("n_regions", 0),
            "by_class": antismash.get("by_class", {}),
            "source": str(args.antismash_dir),
            "available": bool(antismash.get("n_regions")),
        },
        "deepbgc": {
            "n_regions": deepbgc.get("n_regions", 0),
            "by_class": deepbgc.get("by_class", {}),
            "source": str(args.deepbgc_dir),
            "available": bool(deepbgc.get("n_regions")),
        },
        "vqc": {
            "available": vqc_summary.get("vqc_available", False),
            "candidates_scored": len(vqc_summary.get("candidates", [])),
            "top_n": vqc_summary.get("candidates", [])[:5],
        },
        "overlap_note": _contig_overlap(candidates, []),
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2))

    print("=" * 60)
    print("eDNA external tool comparison")
    print("=" * 60)
    print(f"  BGC-QDR:   {result['bgcqdr']['n_regions']} regions")
    print(f"  antiSMASH: {result['antismash']['n_regions']} regions")
    print(f"  DeepBGC:   {result['deepbgc']['n_regions']} regions")
    print(f"  VQC scored: {result['vqc']['candidates_scored']}")
    print(f"  → {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
