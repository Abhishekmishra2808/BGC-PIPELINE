# Paper Reproduction Guide

This guide reproduces every experiment, table, and figure in [papers/BGC.md](../papers/BGC.md). The paper path is:

**Input QC → ORF calling → Pfam domains → BGC classification → MiBIG novelty → VQC ranking**

All of this runs through `scripts/run_pipeline.py` and `scripts/vqc_ranking.py`. Extended modules (`pipeline/phase3`–`phase5`) are optional and not required for the main paper.

---

## Prerequisites

### Software

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
sudo apt install -y prodigal hmmer git-lfs
git lfs pull
```

### Reference data

| Path | Required for | Source |
|------|--------------|--------|
| `data/mibig_gbk_4.0/` | CV, novelty, VQC | [MiBIG 4.0](https://mibig.secondarymetabolites.org/) (~2,636 `.gbk` files) |
| `data/pfam_data/Pfam-A.hmm` | Domain annotation | [Pfam download](https://www.ebi.ac.uk/interpro/download/Pfam/) |
| `data/edna_fasta/GCA_000205625.1.fasta` | eDNA application | NCBI assembly GCA_000205625.1 |

### Optional (external tool comparisons)

| Tool | Setup |
|------|-------|
| antiSMASH 7.1 | Docker image `antismash/standalone:7.1.0` (pulled automatically by benchmark scripts) |
| DeepBGC 0.1.31 | Conda env via `scripts/setup_deepbgc_env.sh` |

---

## Reproduction checklist

| Step | Experiment | Script | Primary output |
|------|------------|--------|----------------|
| 1 | 10-fold CV + architecture ablation | `benchmarking/run_ablation.py` | `results/ablation/cv_results.json` |
| 2 | MiBIG CV figures | `benchmarking/generate_paper_figures.py` | `results/ablation/figures/fig_cv_*.png` |
| 3 | eDNA full assembly | `scripts/run_pipeline.py` | `results/runs/paper_edna_v2/` |
| 4 | eDNA ≥5 kb subset + VQC | `run_pipeline.py` + `vqc_ranking.py` | `results/runs/paper_edna_ge5kb_v2/` |
| 5 | MiBIG antiSMASH benchmark (15 loci) | `benchmarking/run_mibig_antismash_benchmark.py` | `benchmark_results/mibig_antismash_benchmark/` |
| 6 | eDNA tool comparison | `benchmarking/run_edna_external_validation.py` | `benchmark_results/edna_tool_comparison.json` |
| 7 | S. coelicolor validation | `validation/validate_sco_genome.py` | `validation_sco/sco_validation_report.json` |
| 8 | Validation + eDNA figures | `benchmarking/generate_validation_figures.py` | `results/ablation/figures/fig_*.png` |

---

## Step 1 — 10-fold cross-validation and ablation

The paper reports **10-fold stratified CV** on 2,636 MiBIG 4.0 entries (2,162 active, 474 inactive).

### CV only (~1 hour)

```bash
python benchmarking/run_ablation.py \
  --mibig-dir data/mibig_gbk_4.0 \
  --output results/ablation \
  --cv-folds 10 \
  --cv-only
```

### Full ablation suite (~2–3 hours)

Adds architecture grid search and classical comparison:

```bash
python benchmarking/run_ablation.py \
  --mibig-dir data/mibig_gbk_4.0 \
  --output results/ablation \
  --cv-folds 10 \
  --ablation-configs 4:2,4:3,6:2,6:3,8:2
```

Use `--skip-vqc-ablation` to skip the qubit/layer grid. Use `--skip-vqc-cv` for classical-only CV (much faster, not paper numbers).

### Expected results (`cv_results.json`)

| Model | ROC-AUC (mean ± std) |
|-------|----------------------|
| Random Forest | 0.898 ± 0.032 |
| Logistic Regression | 0.874 ± 0.020 |
| MLP | 0.872 ± 0.024 |
| VQC (6q×3L) | 0.835 ± 0.057 |

Wilcoxon signed-rank (VQC vs classical): VQC vs RF *p* = 0.0098; vs LR *p* = 0.037; vs MLP *p* = 0.064.

Architecture ablation best config: **4 qubits × 3 layers**, hold-out AUC 0.737 (`ablation_architecture.json`).

### Output files

| File | Paper use |
|------|-----------|
| `cv_results.json` | Table I — model comparison |
| `ablation_architecture.json` | Table III — qubit/layer ablation |
| `classical_comparison.json` | Feature importance, confusion matrices |
| `cv_results.json` → `significance` | Wilcoxon *p*-values |
| `ablation_report.txt` | Human-readable summary |

---

## Step 2 — MiBIG CV figures

```bash
# Pipeline workflow diagram (Fig. 1)
python benchmarking/generate_pipeline_figure.py

# CV bar chart, architecture ablation, confusion matrices,
# feature importance, hold-out ROC (Figs. 2–6)
python benchmarking/generate_paper_figures.py \
  --ablation-dir results/ablation \
  --mibig-dir data/mibig_gbk_4.0
```

Figures are written to `results/ablation/figures/`:

| File | Description |
|------|-------------|
| `fig_pipeline_overview.png` | End-to-end pipeline (Fig. 1) |
| `fig_cv_roc_auc.png` | 10-fold CV ROC-AUC bar chart (Fig. 2) |
| `fig_architecture_ablation.png` | VQC qubit × layer grid (Fig. 3) |
| `fig_feature_importance.png` | Random Forest feature importance (Fig. 4) |
| `fig_confusion_matrices.png` | VQC + classical confusion matrices (Fig. 5) |
| `fig_roc_curves.png` | Hold-out ROC curves (Fig. 6) |

Use `--skip-roc` to skip VQC re-training for the ROC figure (faster; uses existing JSON).

---

## Step 3 — eDNA full assembly

Run detection and novelty on the complete 36,270-contig assembly. VQC is skipped here because the full run is detection-focused; ranking is done on the ≥5 kb subset (Step 4).

```bash
python scripts/run_pipeline.py \
  --input data/edna_fasta/GCA_000205625.1.fasta \
  --output results/runs/paper_edna_v2 \
  --skip-vqc
```

**Expected:** 537 BGC candidates, ~352 min wall time (`pipeline_log.json`).

Large metagenomes use batched hmmscan automatically (`HMM_SCAN_BATCH_SIZE=250`).

---

## Step 4 — eDNA ≥5 kb subset and VQC ranking

Filter to contigs ≥5 kb, run detection, then VQC as a separate step:

```bash
# Create ≥5 kb FASTA (or use pre-filtered file if present)
python -c "
from Bio import SeqIO
from pathlib import Path
src = Path('data/edna_fasta/GCA_000205625.1.fasta')
out = Path('data/edna_fasta/GCA_000205625.1_ge5kb.fasta')
recs = [r for r in SeqIO.parse(src, 'fasta') if len(r) >= 5000]
SeqIO.write(recs, out, 'fasta')
print(f'Wrote {len(recs)} contigs to {out}')
"

python scripts/run_pipeline.py \
  --input data/edna_fasta/GCA_000205625.1_ge5kb.fasta \
  --output results/runs/paper_edna_ge5kb_v2 \
  --skip-vqc

python -c "
import sys; sys.path.insert(0, 'scripts')
from vqc_ranking import run_vqc_ranking
run_vqc_ranking(
  'results/runs/paper_edna_ge5kb_v2/detection_work/bgc_candidates.csv',
  'results/runs/paper_edna_ge5kb_v2/detection_work/domains/domain_table.csv',
  'data/mibig_gbk_4.0',
  'results/runs/paper_edna_ge5kb_v2/vqc_work',
)
"
```

**Expected:** 121 BGC candidates, ~55 min detection; VQC hold-out accuracy 0.775, AUC 0.736 (`vqc_summary.json`).

---

## Step 5 — MiBIG antiSMASH benchmark (15 loci)

Compares BGC-QDR against antiSMASH 7.1 on 15 curated MiBIG nucleotide extracts (5–150 kb):

```bash
python benchmarking/run_mibig_antismash_benchmark.py \
  --mibig-dir data/mibig_gbk_4.0
```

Requires Docker. Loci: `BGC0000037`, `BGC0000038`, `BGC0000578`, `BGC0001252`, `BGC0001802`, `BGC0000498`, `BGC0000140`, `BGC0002691`, `BGC0001594`, `BGC0002370`, `BGC0001314`, `BGC0001909`, `BGC0001091`, `BGC0000179`, `BGC0001321`.

Re-run a subset: `--only BGC0000038,BGC0000578`. Reuse cached antiSMASH outputs: omit `--force-antismash`. Rebuild report from cache: `--skip-bgcqdr` or `--skip-antismash`.

**Expected summary** (`mibig_antismash_report.json`):

| Metric | Value |
|--------|-------|
| BGC-QDR regions (total) | 14 |
| antiSMASH regions (total) | 13 |
| Exact count match | 9 / 15 (60%) |
| Both tools detected | 10 / 15 |
| BGC-QDR only | 4 |
| antiSMASH only | 1 |
| Mean count agreement | 62.2% |

---

## Step 6 — eDNA external tool comparison

Compare BGC-QDR ≥5 kb results with antiSMASH and DeepBGC outputs:

```bash
# antiSMASH on ≥5 kb FASTA (Docker)
./docker/run_docker_tests.sh antismash

# DeepBGC via Conda (recommended over Docker for Biopython compatibility)
bash scripts/setup_deepbgc_env.sh
conda run -n deepbgc deepbgc pipeline \
  data/edna_fasta/GCA_000205625.1_ge5kb.fasta \
  -o benchmark_results/deepbgc_ge5kb

# Aggregate comparison
python benchmarking/run_edna_external_validation.py \
  --run-dir results/runs/paper_edna_ge5kb_v2 \
  --antismash-dir benchmark_results/antismash_edna_ge5kb \
  --deepbgc-dir benchmark_results/deepbgc_ge5kb \
  --output benchmark_results/edna_tool_comparison.json
```

**Expected region counts (≥5 kb):** BGC-QDR 121, DeepBGC 210, antiSMASH 3.

---

## Step 7 — Streptomyces coelicolor validation

```bash
python validation/validate_sco_genome.py
```

**Expected:** 11 / 17 class concordance (64.7%) on known MiBIG BGCs in *S. coelicolor* A3(2).

Output: `validation_sco/sco_validation_report.json`.

---

## Step 8 — Validation and application figures

```bash
python benchmarking/generate_validation_figures.py \
  --output-dir results/ablation/figures \
  --sco-json validation_sco/sco_validation_report.json
```

| File | Description |
|------|-------------|
| `fig_sco_validation.png` | S. coelicolor concordance (Fig. 7–8) |
| `fig_antismash_comparison.png` | MiBIG 15-locus benchmark (Fig. 9) |
| `fig_edna_application.png` | eDNA BGC class distribution (Fig. 10) |
| `fig_edna_tool_comparison.png` | BGC-QDR vs antiSMASH vs DeepBGC (Fig. 11) |

---

## Paper section mapping

### Methods

1. Input QC — `scripts/input_qc.py`
2. ORF prediction — Prodigal via `scripts/call_orfs.py`
3. Domain annotation — HMMER/Pfam, E-value ≤ 1×10⁻⁵
4. BGC classification — rule-based `scripts/classify_bgcs.py`
5. Novelty — domain Jaccard vs MiBIG 4.0
6. Feature vector — 20 features in `scripts/vqc_ranking.py`
7. VQC — PennyLane, 6 qubits × 3 layers, PCA, Adam lr=0.02
8. Evaluation — 10-fold stratified CV, Wilcoxon tests, architecture ablation

### Results (data sources)

| Paper item | Source file |
|------------|-------------|
| Table I — CV metrics | `results/ablation/cv_results.json` |
| Table II — per-fold detail | `cv_results.json` → `fold_detail` |
| Table III — architecture ablation | `ablation_architecture.json` |
| Table V — MiBIG antiSMASH | `benchmark_results/mibig_antismash_benchmark/mibig_antismash_report.json` |
| Table VI — eDNA summary | `results/runs/paper_edna_v2/pipeline_log.json`, `paper_edna_ge5kb_v2/` |
| Table VII — tool comparison | `benchmark_results/edna_tool_comparison.json` |
| Feature importance | `classical_comparison.json` |
| Wilcoxon tests | `cv_results.json` → `significance` |

### What to omit from the main paper

| Topic | Status |
|-------|--------|
| CNN Phase 1 | Removed — do not mention |
| phase3–5 virtual BGC / metabolites / GCF | Supplementary only |
| phase6 full benchmark | Use `run_ablation.py` instead |
| Full 36k antiSMASH run | Not performed (limitation) |

---

## Feature vector reference

Defined in `scripts/vqc_ranking.py` as `ALL_FEATURES` (20 dimensions):

- **15 domain counts** — PKS, NRPS, terpene, condensation, AMP-binding, glycosyltransferase, P450, and related Pfam families
- **2 structural** — cluster length (kb), biosynthetic module count
- **3 biological** — domain Shannon entropy, resistance-gene proxy, tailoring-enzyme count

Use **20 features** in the paper (not 17).

---

## Verify publication artifacts

```bash
python3 -m pytest tests/test_publication_smoke.py -v
```

This checks that key JSON reports and figure paths exist after a full reproduction run.
