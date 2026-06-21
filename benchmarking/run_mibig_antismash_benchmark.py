#!/usr/bin/env python3
"""
MiBIG antiSMASH benchmark: compare BGC-QDR vs antiSMASH 7.1 on curated loci.

Extracts nucleotide sequences from MiBIG 4.0 GBK files, runs BGC-QDR detection,
runs antiSMASH via Docker (antismash/standalone:7.1.0), and writes a summary JSON.

Usage:
    python benchmarking/run_mibig_antismash_benchmark.py
    python benchmarking/run_mibig_antismash_benchmark.py --only BGC0000038,BGC0000037
    python benchmarking/run_mibig_antismash_benchmark.py --skip-antismash
    python benchmarking/run_mibig_antismash_benchmark.py --skip-bgcqdr
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
_SCRIPTS = _ROOT / "scripts"
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from Bio import SeqIO  # noqa: E402

from config.paths import BENCHMARK_RESULTS_DIR, MIBIG_DIR  # noqa: E402

# 15 loci: 2 reference case studies + stratified length sample (5–150 kb)
DEFAULT_LOCI = [
    "BGC0000037", "BGC0000038",
    "BGC0000578", "BGC0001252", "BGC0001802", "BGC0000498",
    "BGC0000140", "BGC0002691", "BGC0001594", "BGC0002370",
    "BGC0001314", "BGC0001909", "BGC0001091", "BGC0000179",
    "BGC0001321",
]

DOCKER_IMAGE = "antismash/standalone:7.1.0"
OUT_ROOT = BENCHMARK_RESULTS_DIR / "mibig_antismash_benchmark"
FASTA_DIR = OUT_ROOT / "fasta"
BGCQDR_DIR = OUT_ROOT / "bgcqdr"
ANTISMASH_DIR = OUT_ROOT / "antismash"
REPORT_JSON = OUT_ROOT / "mibig_antismash_report.json"


def _compound_name(gbk_path: Path) -> str:
    rec = SeqIO.read(gbk_path, "genbank")
    for feat in rec.features:
        if feat.type == "cluster" and "compound" in feat.qualifiers:
            return feat.qualifiers["compound"][0]
    desc = (rec.description or rec.id or gbk_path.stem)[:60]
    return desc


def extract_fasta(bgc_id: str, mibig_dir: Path, out_dir: Path) -> Path:
    gbk = mibig_dir / f"{bgc_id}.gbk"
    if not gbk.exists():
        raise FileNotFoundError(gbk)
    rec = SeqIO.read(gbk, "genbank")
    out = out_dir / f"{bgc_id}_nt.fasta"
    out_dir.mkdir(parents=True, exist_ok=True)
    rec.id = bgc_id
    rec.description = bgc_id
    SeqIO.write(rec, out, "fasta")
    return out


def run_bgcqdr(fasta: Path, work_dir: Path) -> dict:
    from bgc_detection import read_bgc_count, run_bgc_detection

    work_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    det = run_bgc_detection(fasta, work_dir)
    bgc_csv = Path(det["bgc_csv"])
    bgc_log = Path(det["bgc_log"])

    predictions = []
    if bgc_csv.exists():
        with open(bgc_csv, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                predictions.append({
                    "region_id": row.get("contig_id", row.get("sequence_id", fasta.stem)),
                    "bgc_class": row.get("predicted_type", row.get("bgc_class", "Unknown")),
                    "confidence_score": float(row.get("confidence_score") or 0),
                    "completeness": row.get("completeness", "unknown"),
                })

    return {
        "n_regions": read_bgc_count(bgc_log, bgc_csv),
        "predictions": predictions,
        "runtime_s": round(time.time() - t0, 1),
        "status": det.get("detection_status", "unknown"),
    }


def run_antismash_docker(fasta: Path, out_dir: Path, force: bool = False) -> dict:
    region_gbks = list(out_dir.rglob("*.region*.gbk")) if out_dir.exists() else []
    if region_gbks and not force:
        return {"status": "cached", "output_dir": str(out_dir)}

    out_dir.mkdir(parents=True, exist_ok=True)
    mount_in = fasta.parent.resolve()
    mount_out = out_dir.parent.resolve()
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{mount_in}:/input:ro",
        "-v", f"{mount_out}:/output",
        DOCKER_IMAGE,
        fasta.name,
        "--output-dir", f"/output/{out_dir.name}",
        "--genefinding-tool", "prodigal",
    ]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
    elapsed = round(time.time() - t0, 1)
    if proc.returncode != 0:
        return {
            "status": "failed",
            "error": (proc.stderr or proc.stdout)[-2000:],
            "runtime_s": elapsed,
        }
    return {"status": "completed", "output_dir": str(out_dir), "runtime_s": elapsed}


def parse_antismash(out_dir: Path) -> dict:
    sys.path.insert(0, str(_SCRIPTS))
    from antismash_comparison import AntiSMASHComparator

    parsed = AntiSMASHComparator().parse_local_output(str(out_dir))
    if parsed.get("total_regions", 0) > 0:
        return parsed

    # Fallback: count regions from antiSMASH JSON (0-region runs have no *.region*.gbk)
    json_files = list(out_dir.glob("*_nt.json")) + list(out_dir.glob("*.json"))
    for jf in json_files:
        if jf.name in ("index.json",):
            continue
        try:
            data = json.loads(jf.read_text())
            records = data.get("records", [data])
            n = 0
            types: dict[str, int] = {}
            for rec in records:
                areas = rec.get("areas") or rec.get("regions") or []
                n += len(areas)
                for region in areas:
                    prod = region.get("products", region.get("product", ["unknown"]))
                    if isinstance(prod, list):
                        prod = prod[0] if prod else "unknown"
                    types[str(prod)] = types.get(str(prod), 0) + 1
            if n or json_files:
                return {
                    "total_regions": n,
                    "bgc_types": types,
                    "regions": [],
                    "source": "json",
                }
        except Exception:
            continue
    return parsed


def _legacy_antismash_dir(bgc_id: str) -> Path:
    return BENCHMARK_RESULTS_DIR / f"antismash_{bgc_id}"


def ensure_antismash_output(bgc_id: str, fasta: Path, out_dir: Path,
                            force: bool = False) -> dict:
    """Use cached output, legacy run, or launch Docker."""
    region_gbks = list(out_dir.rglob("*.region*.gbk")) if out_dir.exists() else []
    json_ok = list(out_dir.glob("*_nt.json")) if out_dir.exists() else []
    if (region_gbks or json_ok) and not force:
        return {"status": "cached", "output_dir": str(out_dir)}

    legacy = _legacy_antismash_dir(bgc_id)
    if legacy.exists() and not force:
        import shutil
        out_dir.mkdir(parents=True, exist_ok=True)
        for item in legacy.iterdir():
            dest = out_dir / item.name
            if item.is_dir():
                if dest.exists():
                    shutil.rmtree(dest)
                shutil.copytree(item, dest)
            else:
                shutil.copy2(item, dest)
        return {"status": "legacy", "output_dir": str(out_dir)}

    return run_antismash_docker(fasta, out_dir, force=force)


def load_bgcqdr_cached(work_dir: Path) -> dict:
    from bgc_detection import read_bgc_count

    bgc_csv = work_dir / "bgc_candidates.csv"
    bgc_log = work_dir / "bgc_classification.log.json"
    predictions = []
    if bgc_csv.exists():
        with open(bgc_csv, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                predictions.append({
                    "region_id": row.get("contig_id", row.get("sequence_id", "")),
                    "bgc_class": row.get("predicted_type", row.get("bgc_class", "Unknown")),
                    "confidence_score": float(row.get("confidence_score") or 0),
                    "completeness": row.get("completeness", "unknown"),
                })
    return {
        "n_regions": read_bgc_count(bgc_log, bgc_csv),
        "predictions": predictions,
        "status": "cached",
    }


def compare_locus(bgc_id: str, bgcqdr: dict, antismash: dict) -> dict:
    our_n = bgcqdr.get("n_regions", 0)
    as_n = antismash.get("total_regions", 0)
    if as_n > 0 or our_n > 0:
        diff = abs(our_n - as_n)
        denom = max(our_n, as_n)
        agreement = round((1 - diff / denom) * 100, 1) if denom else 100.0
    else:
        agreement = 100.0

    our_types = {}
    for p in bgcqdr.get("predictions", []):
        t = p.get("bgc_class", "Unknown")
        our_types[t] = our_types.get(t, 0) + 1

    return {
        "bgc_id": bgc_id,
        "bgcqdr_regions": our_n,
        "antismash_regions": as_n,
        "count_agreement_pct": agreement,
        "both_detected": our_n > 0 and as_n > 0,
        "bgcqdr_only": our_n > 0 and as_n == 0,
        "antismash_only": our_n == 0 and as_n > 0,
        "neither": our_n == 0 and as_n == 0,
        "bgcqdr_types": our_types,
        "antismash_types": antismash.get("bgc_types", {}),
    }


def aggregate(loci: list[dict]) -> dict:
    n = len(loci)
    if n == 0:
        return {}
    return {
        "n_loci": n,
        "total_bgcqdr_regions": sum(x["bgcqdr_regions"] for x in loci),
        "total_antismash_regions": sum(x["antismash_regions"] for x in loci),
        "exact_count_match": sum(
            1 for x in loci if x["bgcqdr_regions"] == x["antismash_regions"]
        ),
        "both_detected": sum(1 for x in loci if x["both_detected"]),
        "bgcqdr_only": sum(1 for x in loci if x["bgcqdr_only"]),
        "antismash_only": sum(1 for x in loci if x["antismash_only"]),
        "neither": sum(1 for x in loci if x["neither"]),
        "mean_count_agreement_pct": round(
            sum(x["count_agreement_pct"] for x in loci) / n, 1
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="MiBIG antiSMASH benchmark")
    parser.add_argument("--mibig-dir", type=Path, default=MIBIG_DIR)
    parser.add_argument("--loci", nargs="*", default=None,
                        help="BGC IDs (default: 15 curated loci)")
    parser.add_argument("--only", default=None,
                        help="Comma-separated subset of loci to run")
    parser.add_argument("--skip-bgcqdr", action="store_true")
    parser.add_argument("--skip-antismash", action="store_true")
    parser.add_argument("--force-antismash", action="store_true")
    args = parser.parse_args()

    loci = args.loci or DEFAULT_LOCI
    if args.only:
        only = {x.strip() for x in args.only.split(",")}
        loci = [x for x in loci if x in only]

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    results = []

    # Line-buffered progress for long Docker runs
    sys.stdout.reconfigure(line_buffering=True)  # type: ignore[attr-defined]

    print(f"MiBIG antiSMASH benchmark — {len(loci)} loci")
    for i, bgc_id in enumerate(loci, 1):
        print(f"\n[{i}/{len(loci)}] {bgc_id}")
        gbk = args.mibig_dir / f"{bgc_id}.gbk"
        compound = _compound_name(gbk) if gbk.exists() else bgc_id
        length_bp = len(SeqIO.read(gbk, "genbank").seq) if gbk.exists() else 0

        fasta = extract_fasta(bgc_id, args.mibig_dir, FASTA_DIR)
        entry = {
            "bgc_id": bgc_id,
            "compound": compound,
            "length_bp": length_bp,
        }

        if not args.skip_bgcqdr:
            print("  BGC-QDR detection ...")
            bgcqdr = run_bgcqdr(fasta, BGCQDR_DIR / bgc_id)
            entry["bgcqdr"] = bgcqdr
            print(f"    regions={bgcqdr['n_regions']}  ({bgcqdr['runtime_s']}s)")
        else:
            entry["bgcqdr"] = load_bgcqdr_cached(BGCQDR_DIR / bgc_id)

        if not args.skip_antismash:
            as_out = ANTISMASH_DIR / bgc_id
            print("  antiSMASH ...")
            run_meta = ensure_antismash_output(
                bgc_id, fasta, as_out, force=args.force_antismash)
            entry["antismash_run"] = run_meta
            if run_meta.get("status") in ("completed", "cached", "legacy"):
                antismash = parse_antismash(as_out)
                entry["antismash"] = antismash
                print(f"    regions={antismash['total_regions']}  "
                      f"({run_meta.get('runtime_s', run_meta.get('status', 'ok'))}s)")
            else:
                entry["antismash"] = {"total_regions": 0, "bgc_types": {}}
                print(f"    FAILED: {run_meta.get('error', '')[:120]}")
        else:
            entry["antismash"] = parse_antismash(ANTISMASH_DIR / bgc_id)

        cmp = compare_locus(
            bgc_id,
            entry.get("bgcqdr", {"n_regions": 0, "predictions": []}),
            entry.get("antismash", {"total_regions": 0, "bgc_types": {}}),
        )
        entry["comparison"] = cmp
        results.append(entry)

    summary_rows = [e["comparison"] for e in results]
    report = {
        "tool_versions": {"antismash": "7.1.0", "bgcqdr": "pipeline-v2"},
        "loci": results,
        "summary": aggregate(summary_rows),
    }
    REPORT_JSON.write_text(json.dumps(report, indent=2))
    s = report["summary"]
    print("\n" + "=" * 60)
    print(f"Report → {REPORT_JSON}")
    print(f"  Loci: {s.get('n_loci', 0)}")
    print(f"  BGC-QDR regions: {s.get('total_bgcqdr_regions', 0)}")
    print(f"  antiSMASH regions: {s.get('total_antismash_regions', 0)}")
    print(f"  Exact count match: {s.get('exact_count_match', 0)}/{s.get('n_loci', 0)}")
    print(f"  Both detected: {s.get('both_detected', 0)}")
    print(f"  BGC-QDR only: {s.get('bgcqdr_only', 0)}")
    print(f"  antiSMASH only: {s.get('antismash_only', 0)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
