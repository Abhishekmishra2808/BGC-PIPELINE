# BGC-QDR

**Biosynthetic Gene Cluster Quantum Discovery and Ranking** — an open-source pipeline for detecting biosynthetic gene clusters (BGCs) in metagenomic and genomic FASTA, assessing novelty against MiBIG 4.0, and ranking candidates with a variational quantum classifier (VQC).

The project is built for reproducible research. The primary workflow is a single CLI command; benchmarking and validation scripts reproduce every number in [papers/BGC.md](papers/BGC.md).

---

## What it does

```
FASTA input
    → Quality control (length, complexity, synthetic filter)
    → Prodigal ORF calling
    → Pfam HMM domain annotation (HMMER)
    → Rule-based BGC classification (PKS, NRPS, RiPP, Terpene, …)
    → MiBIG 4.0 novelty assessment
    → VQC drug-potential ranking (PennyLane)
    → Ranked candidates + pipeline log
```

**One command runs the full pipeline:**

```bash
python scripts/run_pipeline.py \
  --input <your.fasta> \
  --output results/runs/<run_name>
```

Add `--skip-vqc` for fast detection-only runs (no PennyLane training).

---

## Key results (paper benchmark)

These numbers come from completed runs in this repository. See [docs/paper-reproduction.md](docs/paper-reproduction.md) to regenerate them.

| Experiment | Result |
|------------|--------|
| **MiBIG 10-fold CV** — Random Forest ROC-AUC | 0.898 ± 0.032 |
| **MiBIG 10-fold CV** — VQC ROC-AUC | 0.835 ± 0.057 |
| **Wilcoxon** VQC vs RF | *p* = 0.0098 (VQC lower) |
| **MiBIG antiSMASH benchmark** (15 loci) | 14 vs 13 regions; 9/15 exact count match |
| **S. coelicolor validation** (17 BGCs) | 11/17 class concordance (64.7%) |
| **eDNA full assembly** (36,270 contigs) | 537 BGC candidates |
| **eDNA ≥5 kb subset** (535 contigs) | 121 BGC candidates |
| **eDNA tool comparison** (≥5 kb) | BGC-QDR 121 / DeepBGC 210 / antiSMASH 3 |

---

## Quick start

### 1. Install Python dependencies

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Install system tools

```bash
sudo apt update
sudo apt install -y prodigal hmmer git-lfs
git lfs pull    # required: test FASTAs are stored as LFS pointers
```

### 3. Download reference data (not in git)

| Path | Source |
|------|--------|
| `data/mibig_gbk_4.0/` | [MiBIG 4.0](https://mibig.secondarymetabolites.org/) GenBank export (~2,636 `.gbk` files) |
| `data/pfam_data/Pfam-A.hmm` | [Pfam](https://www.ebi.ac.uk/interpro/download/Pfam/) HMM database |

Without Pfam, domain annotation falls back to placeholder domains and BGC detection will not be meaningful.

### 4. Run a smoke test

```bash
python scripts/run_pipeline.py \
  --input tests/fixtures/real_bgcs2.fasta \
  --output results/runs/smoke_test
```

### 5. Reproduce paper benchmarks

```bash
# 10-fold CV + architecture ablation (~1–2 hours on CPU)
python benchmarking/run_ablation.py \
  --mibig-dir data/mibig_gbk_4.0 \
  --output results/ablation \
  --cv-folds 10 \
  --cv-only

# Generate MiBIG CV figures
python benchmarking/generate_paper_figures.py \
  --ablation-dir results/ablation

# Generate validation + eDNA figures
python benchmarking/generate_validation_figures.py
```

Full step-by-step guide: [docs/paper-reproduction.md](docs/paper-reproduction.md).

---

## Project structure

```
BGC-PIPELINE/
├── scripts/                  # Primary pipeline (start here)
│   ├── run_pipeline.py       # End-to-end orchestrator
│   ├── bgc_detection.py        # Prodigal + HMMER + classification
│   ├── vqc_ranking.py          # VQC training and candidate scoring
│   └── bridge_full_run_to_stage2.py
├── benchmarking/               # Paper experiments and figure generators
│   ├── run_ablation.py         # 10-fold CV, architecture ablation
│   ├── run_mibig_antismash_benchmark.py
│   ├── run_edna_external_validation.py
│   └── generate_*_figures.py
├── validation/                 # Ground-truth checks
├── pipeline/                   # Optional extended modules (phases 3–6)
├── data/                       # MiBIG, Pfam, eDNA inputs (gitignored)
├── results/
│   ├── runs/                   # Pipeline outputs per run
│   └── ablation/               # CV and ablation JSON + figures
├── benchmark_results/          # antiSMASH, DeepBGC, MiBIG benchmark JSON
├── papers/BGC.md               # Research paper draft
├── docs/                       # Documentation (you are here)
└── config/paths.py             # Canonical path constants
```

Path constants are defined in `config/paths.py`. Import from there instead of hard-coding paths in new scripts.

---

## Pipeline outputs

Each run writes to `results/runs/<name>/`:

| File / directory | Contents |
|------------------|----------|
| `input_filtered.fasta` | Sequences that passed QC |
| `qc_report.json` | Per-contig QC decisions |
| `detection_work/bgc_candidates.csv` | Detected BGC regions and predicted classes |
| `detection_work/domains/domain_table.csv` | Pfam hits per protein |
| `novelty_report.json` | Jaccard similarity vs MiBIG 4.0 |
| `vqc_work/vqc_summary.json` | VQC metrics and ranked candidates |
| `pipeline_log.json` | Run summary (timing, BGC count, step status) |

For large metagenomes (>10k ORFs), hmmscan runs in batches of 250 proteins by default (`HMM_SCAN_BATCH_SIZE` env var). This prevents timeouts on full-assembly runs.

---

## Documentation

| Document | What it covers |
|----------|----------------|
| [docs/REPOSITORY.md](docs/REPOSITORY.md) | **Reviewer guide** — where code, results, and benchmarks live |
| [data/README.md](data/README.md) | **Data manifest** — datasets, versions, download links |
| [docs/pipeline.md](docs/pipeline.md) | Architecture, modules, output layout |
| [docs/paper-reproduction.md](docs/paper-reproduction.md) | Reproduce every paper experiment and figure |
| [docs/validation.md](docs/validation.md) | S. coelicolor, antiSMASH, DeepBGC, MiBIG benchmarks |
| [docs/docker.md](docs/docker.md) | Container-based runs |
| [papers/BGC.md](papers/BGC.md) | Paper draft with all tables and figures |

---

## Extended modules (optional)

The primary pipeline is self-contained. Optional modules under `pipeline/` add virtual BGC reconstruction, metabolite prediction, and GCF clustering for supplementary analyses:

```bash
python scripts/bridge_full_run_to_stage2.py \
  --detection-work results/runs/my_run/detection_work \
  --input-fasta results/runs/my_run/input_filtered.fasta

python pipeline/phase3_architecture.py
python pipeline/phase4_metabolite.py
python pipeline/phase5_bigscape.py
```

VQC ranking in the primary pipeline (`vqc_ranking.py`) supersedes phase6 for integrated scoring. See [docs/pipeline.md](docs/pipeline.md) for details.

---

## Docker

```bash
./docker/run_docker_tests.sh pipeline    # smoke test
./docker/run_docker_tests.sh antismash   # antiSMASH 7.1 (requires Docker image pull)
```

See [docs/docker.md](docs/docker.md).

---

## Testing

```bash
# Fast unit tests (~10 s)
python3 -m pytest tests/ -q \
  --ignore=tests/test_stage2_wsl.py

# Include real pipeline smoke test (~30 s)
RUN_PIPELINE_SMOKE=1 ./scripts/run_tests.sh

# Check publication artifacts exist
python3 -m pytest tests/test_publication_smoke.py -v
```

---

## Requirements and limitations

**Python:** 3.10+ recommended. Core packages: PennyLane, PyTorch, scikit-learn, Biopython, pandas.

**System:** Prodigal and HMMER (`hmmscan`) on PATH. On Windows, `bgc_detection.py` may route through WSL; native Linux or Docker is preferred.

**Quantum:** All VQC experiments use PennyLane statevector simulation (CPU). No hardware deployment is included.

**Data:** MiBIG 4.0 and Pfam must be downloaded separately. eDNA test assembly `GCA_000205625.1` goes in `data/edna_fasta/`.

---

## Citation

If you use this software, cite the accompanying paper in [papers/BGC.md](papers/BGC.md) and the MiBIG, Pfam, antiSMASH, and PennyLane references listed there.
