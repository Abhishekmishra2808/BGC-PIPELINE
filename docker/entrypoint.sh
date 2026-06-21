#!/bin/bash
# Run BGC-QDR pipeline smoke test inside Docker
set -euo pipefail

cd /workspace

echo "=============================================="
echo " BGC-QDR Docker pipeline run"
echo "=============================================="

python3 docker/prepare_fixtures.py

INPUT="tests/fixtures/docker_smoke.fasta"
OUTPUT="results/runs/docker_run"

echo ""
echo "→ Input QC + BGC detection + novelty (VQC skipped for speed)"
python3 scripts/run_pipeline.py \
  --input "$INPUT" \
  --output "$OUTPUT" \
  --skip-vqc

echo ""
echo "=============================================="
echo " Pipeline log"
echo "=============================================="
cat "$OUTPUT/pipeline_log.json"

echo ""
echo "=============================================="
echo " Done — outputs in $OUTPUT/"
echo "=============================================="
