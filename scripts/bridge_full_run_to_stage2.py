#!/usr/bin/env python3
"""Bridge run_pipeline detection_work outputs to stage2 bgc_results.json for phases 3-6."""

from __future__ import annotations

import argparse
import ast
import json
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))
from config.paths import PIPELINE_RUNS_DIR, STAGE2_RESULTS_JSON  # noqa: E402


def _parse_domain_types(raw: str) -> list[str]:
    try:
        return ast.literal_eval(raw)
    except (ValueError, SyntaxError):
        return []


def build_bgc_results(detection_work: Path, input_fasta: Path) -> list[dict]:
    domain_table = pd.read_csv(detection_work / "domains" / "domain_table.csv")
    candidates_path = detection_work / "bgc_candidates.csv"
    candidates: dict[str, dict] = {}
    if candidates_path.exists():
        for _, row in pd.read_csv(candidates_path).iterrows():
            candidates[row["region_id"]] = row.to_dict()

    proteins = {
        rec.id: str(rec.seq).rstrip("*")
        for rec in SeqIO.parse(detection_work / "regions_proteins.faa", "fasta")
    }
    region_lengths = {
        rec.id: len(rec.seq) for rec in SeqIO.parse(input_fasta, "fasta")
    }

    gene_domains: dict[str, list[dict]] = defaultdict(list)
    gene_region: dict[str, str] = {}
    gene_coords: dict[str, dict] = {}

    for _, row in domain_table.iterrows():
        gid = str(row["gene_id"])
        rid = str(row["region_id"])
        gene_region[gid] = rid
        gene_coords[gid] = {
            "start": int(row.get("start", 0) or 0),
            "end": int(row.get("end", 0) or 0),
            "strand": int(row.get("strand", 1) or 1),
        }
        dt = str(row["domain_type"])
        gene_domains[gid].append(
            {
                "pfam_id": str(row["query_name"]),
                "bgc_type": dt if dt != "OTHER" else "Other",
                "domain_type": dt,
                "ievalue": float(row["evalue"]),
                "bitscore": float(row["score"]),
                "seq_start": int(row.get("seq_from", 0) or 0),
                "seq_end": int(row.get("seq_to", 0) or 0),
            }
        )

    region_genes: dict[str, list[str]] = defaultdict(list)
    for gid, rid in gene_region.items():
        region_genes[rid].append(gid)
    for gid, rid in ((g, g.rsplit("_", 1)[0]) for g in proteins if g not in gene_region):
        region_genes[rid].append(gid)
        gene_region[gid] = rid

    results: list[dict] = []
    for rid in sorted(region_lengths):
        cand = candidates.get(rid, {})
        bgc_class = cand.get("predicted_type", "Unknown")
        architecture: list[str] = []
        genes_out: list[dict] = []

        for gid in sorted(set(region_genes.get(rid, [])), key=lambda g: gene_coords.get(g, {}).get("start", 0)):
            coords = gene_coords.get(gid, {"start": 0, "end": 0, "strand": 1})
            domains = gene_domains.get(gid, [])
            for d in domains:
                if d["bgc_type"] != "Other":
                    architecture.append(d["bgc_type"])
            genes_out.append(
                {
                    "gene_id": gid,
                    "start": coords["start"],
                    "end": coords["end"],
                    "strand": coords["strand"],
                    "length": len(proteins.get(gid, "")),
                    "protein_seq": proteins.get(gid, ""),
                    "domains": domains,
                }
            )

        bgc_domain_types = [d for d in architecture]
        results.append(
            {
                "region_id": rid,
                "sequence_length": region_lengths.get(rid, 0),
                "bgc_class": bgc_class,
                "module_count": len(set(bgc_domain_types)),
                "completeness": cand.get("completeness", "unknown"),
                "score": float(cand.get("confidence_score", 0.0) or 0.0),
                "domain_architecture": architecture,
                "genes": genes_out,
            }
        )

    return results


def main() -> int:
    parser = argparse.ArgumentParser(description="Bridge detection_work → bgc_results.json")
    parser.add_argument("--detection-work", default=str(PIPELINE_RUNS_DIR / "full_run" / "detection_work"))
    parser.add_argument("--input-fasta", default=str(PIPELINE_RUNS_DIR / "full_run" / "input_filtered.fasta"))
    parser.add_argument("--output", default=str(STAGE2_RESULTS_JSON))
    args = parser.parse_args()

    detection_work = Path(args.detection_work)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)

    results = build_bgc_results(detection_work, Path(args.input_fasta))
    output.write_text(json.dumps(results, indent=2), encoding="utf-8")
    n_genes = sum(len(r["genes"]) for r in results)
    n_bgc = sum(1 for r in results if r["bgc_class"] != "Unknown")
    print(f"Wrote {output} — {len(results)} regions, {n_genes} genes, {n_bgc} classified BGC(s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
