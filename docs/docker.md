# Docker

Run the BGC-QDR pipeline and external tool comparisons in Linux containers. Docker is required for antiSMASH; the primary pipeline and DeepBGC also have Docker targets, though DeepBGC is more reliable via Conda (see [validation.md](validation.md)).

---

## Quick start

From the project root:

```bash
./docker/run_docker_tests.sh pipeline
```

**First run** builds the image (~5–15 min) and installs Python dependencies (PyTorch, PennyLane, etc.).

---

## Commands

| Command | Description |
|---------|-------------|
| `pipeline` or `bgcqdr` | Build + run pipeline smoke test (default) |
| `build` | Build BGC-QDR image only |
| `shell` | Open bash inside the container |
| `antismash` | Run antiSMASH 7.1 on eDNA ≥5 kb FASTA |
| `deepbgc` | DeepBGC comparison (Conda recommended instead) |
| `clean` | Remove local compose images and volumes |

---

## What the default pipeline run does

1. Creates `tests/fixtures/docker_smoke.fasta` (real sequence, not a Git LFS pointer)
2. Runs `scripts/run_pipeline.py --skip-vqc`
3. Writes outputs to `results/runs/docker_run/`

This is a smoke test, not a full paper reproduction.

---

## Data mounts

Large reference data must exist on the host and is mounted into the container:

| Host path | Purpose |
|-----------|---------|
| `data/mibig_gbk_4.0/` | MiBIG reference for novelty + VQC training |
| `data/pfam_data/Pfam-A.hmm` | Real Pfam domain scan |
| `data/edna_fasta/` | Metagenomic inputs for eDNA and antiSMASH runs |

Without Pfam, domain annotation falls back to placeholders and BGC detection will not be meaningful.

### Full pipeline with VQC inside Docker

```bash
./docker/run_docker_tests.sh shell

python scripts/run_pipeline.py \
  --input tests/fixtures/docker_smoke.fasta \
  --output results/runs/docker_full
```

Omit `--skip-vqc` once MiBIG is mounted.

---

## antiSMASH container

antiSMASH 7.1 runs via the `antismash/standalone:7.1.0` image:

```bash
./docker/run_docker_tests.sh antismash
```

This processes the eDNA ≥5 kb FASTA and writes to `benchmark_results/antismash_edna_ge5kb/`.

The MiBIG 15-locus benchmark (`benchmarking/run_mibig_antismash_benchmark.py`) also invokes antiSMASH via Docker internally — you do not need to run this manually for that benchmark.

**Note:** Pass only the basename of the input FASTA as the first argument to antiSMASH Docker (the benchmark script handles this).

---

## DeepBGC container

```bash
./docker/run_docker_tests.sh deepbgc
```

DeepBGC in Docker can fail on Biopython `Alphabet` compatibility. For paper reproduction, use the Conda setup instead:

```bash
bash scripts/setup_deepbgc_env.sh
conda run -n deepbgc deepbgc pipeline <input.fasta> -o benchmark_results/deepbgc_ge5kb
```

See `scripts/setup_deepbgc_env.sh` and `Dockerfile.deepbgc` for the patched install (Biopython 1.76 + `util.py` alphabet fix).

---

## Files

```
docker/
├── Dockerfile.bgcqdr      # Primary pipeline image
├── Dockerfile.deepbgc     # DeepBGC image (optional)
├── docker-compose.yml     # Service definitions
├── entrypoint.sh          # Container entrypoint
├── prepare_fixtures.py    # Smoke-test FASTA generator
└── run_docker_tests.sh    # Host-side runner
```

---

## Troubleshooting

| Issue | Fix |
|-------|-----|
| `Docker is not running` | Start Docker Desktop or the Docker daemon |
| Placeholder domains in output | Mount `data/pfam_data/Pfam-A.hmm` |
| VQC step fails | Mount `data/mibig_gbk_4.0/` |
| antiSMASH timeout on large loci | Benchmark script uses 900 s per locus; re-run with `--only <ID>` |
| DeepBGC GenBank errors | Use Conda env from `setup_deepbgc_env.sh` instead of Docker |
