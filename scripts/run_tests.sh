#!/usr/bin/env bash
# BGC-QDR test runner — unit tests + optional pipeline smoke test
set -euo pipefail

cd "$(dirname "$0")/.."
ROOT="$(pwd)"

echo "=============================================="
echo " BGC-QDR Test Suite"
echo "=============================================="

echo ""
echo "→ Unit tests (pytest)..."
python3 -m pytest tests/ \
  -v \
  --ignore=tests/test_stage2_wsl.py \
  "$@"

echo ""
echo "→ Bug-fix verification script..."
python3 tests/test_bugfixes.py

if [[ "${RUN_PIPELINE_SMOKE:-0}" == "1" ]]; then
  echo ""
  echo "→ Pipeline smoke test (real Prodigal/HMMER, --skip-vqc)..."
  python3 scripts/run_pipeline.py \
    --input tests/fixtures/sample.fasta \
    --output results/runs/pytest_smoke \
    --skip-vqc
  echo "  Output: results/runs/pytest_smoke/pipeline_log.json"
fi

echo ""
echo "=============================================="
echo " All tests passed"
echo "=============================================="
