"""
Canonical paths for BGC-PIPELINE.

All runtime data and generated outputs live under `data/` and `results/`.
Import from here instead of hard-coding paths in scripts.
"""

from __future__ import annotations

from pathlib import Path

# Repository root (BGC-PIPELINE/)
ROOT = Path(__file__).resolve().parents[1]

# ── External / large datasets ─────────────────────────────────────────────
DATA_DIR = ROOT / "data"
MIBIG_DIR = DATA_DIR / "mibig_gbk_4.0"
PFAM_DIR = DATA_DIR / "pfam_data"
PFAM_HMM = PFAM_DIR / "Pfam-A.hmm"
EDNA_DIR = DATA_DIR / "edna_fasta"

# ── Generated outputs ─────────────────────────────────────────────────────
RESULTS_DIR = ROOT / "results"
PIPELINE_RUNS_DIR = RESULTS_DIR / "runs"
STAGE2_DIR = RESULTS_DIR / "stage2"
STAGE2_INPUT_DIR = STAGE2_DIR / "input"
STAGE2_RESULTS_JSON = STAGE2_DIR / "bgc_results.json"
PHASE3_DIR = RESULTS_DIR / "phases" / "phase3"
PHASE4_DIR = RESULTS_DIR / "phases" / "phase4"
PHASE5_DIR = RESULTS_DIR / "phases" / "phase5"
PHASE6_DIR = RESULTS_DIR / "phases" / "phase6"
ABLATION_DIR = RESULTS_DIR / "ablation"

# ── Source code locations ─────────────────────────────────────────────────
SCRIPTS_DIR = ROOT / "scripts"
PIPELINE_DIR = ROOT / "pipeline"
STAGE2_DIR_CODE = ROOT / "stage2"
TESTS_DIR = ROOT / "tests"
FIXTURES_DIR = TESTS_DIR / "fixtures"
VALIDATION_DIR = ROOT / "validation"
BENCHMARKING_DIR = ROOT / "benchmarking"
BENCHMARK_RESULTS_DIR = ROOT / "benchmark_results"
