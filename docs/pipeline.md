# Pipeline Architecture

This document explains how BGC-QDR is organized: the primary detection-and-ranking pipeline, optional extended modules, data requirements, and how each component maps to the research paper.

---

## Overview

BGC-QDR has two tiers:

| Tier | Purpose | Entry point |
|------|---------|-------------|
| **Primary pipeline** | Detect BGCs, assess novelty, rank with VQC | `scripts/run_pipeline.py` |
| **Extended modules** | Virtual BGC graphs, metabolite prediction, GCF clustering | `pipeline/phase3_*.py` … `phase6_*.py` |

The primary pipeline is complete on its own. You do not need the extended modules to reproduce the paper's main results (10-fold CV, eDNA application, antiSMASH comparison).

```
┌──────────────────────────────────────────────────────────────────┐
│  PRIMARY PIPELINE  (scripts/run_pipeline.py)                     │
│                                                                  │
│  FASTA → QC → Prodigal → Pfam/HMMER → classify → novelty → VQC  │
│                                                                  │
│  Output: results/runs/<name>/                                    │
└──────────────────────────────────────────────────────────────────┘
                              │
                   optional   │  bridge_full_run_to_stage2.py
                              ▼
┌──────────────────────────────────────────────────────────────────┐
│  EXTENDED MODULES  (pipeline/)                                   │
│                                                                  │
│  phase3: virtual BGC reconstruction                              │
│  phase4: metabolite / drug-property prediction                   │
│  phase5: BiG-SCAPE-style GCF clustering                          │
│  phase6: full ML benchmark on virtual BGCs (research)            │
│                                                                  │
│  Output: results/phases/phase3 … phase6                          │
└──────────────────────────────────────────────────────────────────┘
```

---

## Primary pipeline — step by step

| Step | Script | What it does |
|------|--------|--------------|
| 1. Input QC | `scripts/input_qc.py` | Removes short (<500 bp), low-complexity, and synthetic contigs |
| 2. ORF calling | `scripts/call_orfs.py` (Prodigal) | Predicts protein-coding genes on each contig |
| 3. Domain annotation | `scripts/parse_domains.py` + HMMER | Scans proteins against Pfam-A (`data/pfam_data/Pfam-A.hmm`, E-value ≤ 1×10⁻⁵) |
| 4. BGC classification | `scripts/classify_bgcs.py` | Rule-based typing: PKS, NRPS, RiPP, Terpene, PKS-NRPS, Other |
| 5. Novelty assessment | `scripts/novelty_assessment.py` | Domain-set Jaccard similarity vs MiBIG 4.0 |
| 6. VQC ranking | `scripts/vqc_ranking.py` | Trains VQC on MiBIG features; scores detected candidates |

`scripts/bgc_detection.py` wraps steps 2–4. `scripts/run_pipeline.py` orchestrates all six.

### Large metagenomes

On inputs with tens of thousands of ORFs, a single hmmscan pass can time out. `bgc_detection.py` batches hmmscan in groups of 250 proteins (configurable via `HMM_SCAN_BATCH_SIZE` and `HMM_SCAN_BATCH_TIMEOUT` environment variables). This is required for the full 36,270-contig eDNA assembly in the paper.

### VQC module

`scripts/vqc_ranking.py` is the active quantum ranking implementation. It trains a PennyLane VQC on MiBIG 4.0 and scores candidates from `bgc_candidates.csv`:

```python
from vqc_ranking import run_vqc_ranking

run_vqc_ranking(
    bgc_csv="detection_work/bgc_candidates.csv",
    domain_table_csv="detection_work/domains/domain_table.csv",
    mibig_dir="data/mibig_gbk_4.0",
    output_dir="vqc_work/",
)
```

Default hyperparameters: 6 qubits × 3 StronglyEntanglingLayers, PCA to 6 components, 60 epochs, Adam lr=0.02, class-weighted binary cross-entropy. Architecture ablation (4q–8q, 2L–3L) is in `benchmarking/run_ablation.py`.

VQC can be run separately after a detection-only pipeline run (`--skip-vqc`), which is how the paper's eDNA ≥5 kb ranking was produced.

---

## Feature vector (20 dimensions)

Each BGC is encoded for ML as a 20-dimensional vector defined in `scripts/vqc_ranking.py` (`ALL_FEATURES`):

| Group | Features |
|-------|----------|
| Domain counts (15) | PKS, NRPS, terpene, condensation, AMP-binding, glycosyltransferase, P450, and related Pfam families |
| Structural (2) | Cluster length (kb), biosynthetic module count |
| Biological (3) | Domain Shannon entropy, resistance-gene proxy, tailoring-enzyme count |

Features are Z-score normalized. The VQC receives PCA-reduced features (n components = qubit count), scaled to [0, π] for angle embedding.

MiBIG labels are binary: 2,162 active (82%) and 474 inactive (18%). All cross-validation folds are stratified.

---

## Extended modules (optional)

Run these only when you need virtual BGC graphs, metabolite predictions, or GCF families beyond the primary pipeline.

| Module | Script | Input | Output |
|--------|--------|-------|--------|
| Bridge | `scripts/bridge_full_run_to_stage2.py` | `detection_work/` from a pipeline run | `results/stage2/bgc_results.json` |
| Phase 3 | `pipeline/phase3_architecture.py` | `bgc_results.json` | Virtual BGCs, domain graphs |
| Phase 4 | `pipeline/phase4_metabolite.py` | Phase 3 outputs | NRPS/PKS metabolite predictions |
| Phase 5 | `pipeline/phase5_bigscape.py` | Phases 3–4 outputs | GCF clusters |
| Phase 6 | `pipeline/phase6_qml_training.py` | Phases 3–5 + MiBIG | Full ML comparison on virtual BGCs |

**Note:** VQC in the primary pipeline supersedes phase6 for integrated candidate scoring. Use `benchmarking/run_ablation.py` for the paper's MiBIG CV benchmarks instead of phase6.

### Stage2 folder

`stage2/stage2_production.py` is a standalone Prodigal + HMMER annotator that also produces `bgc_results.json`. In practice:

- Use **`run_pipeline.py`** for detection and novelty.
- Use **`bridge_full_run_to_stage2.py`** to feed extended modules.
- Use **`stage2/`** only if you have pre-extracted region FASTAs in `results/stage2/input/`.

---

## Data requirements

| Path | Required for | How to obtain |
|------|--------------|---------------|
| `data/mibig_gbk_4.0/` | Novelty, VQC training, all benchmarks | [MiBIG 4.0 download](https://mibig.secondarymetabolites.org/) |
| `data/pfam_data/Pfam-A.hmm` | Real domain annotation | [Pfam FTP](https://www.ebi.ac.uk/interpro/download/Pfam/) |
| `data/edna_fasta/` | eDNA experiments | NCBI assembly GCA_000205625.1 or your own FASTA |

All paths are defined in `config/paths.py`.

---

## Output layout

| Directory | Produced by | Key files |
|-----------|-------------|-----------|
| `results/runs/<name>/` | `run_pipeline.py` | `pipeline_log.json`, `bgc_candidates.csv` |
| `results/runs/<name>/vqc_work/` | `vqc_ranking.py` | `vqc_summary.json`, ranked candidates |
| `results/ablation/` | `run_ablation.py` | `cv_results.json`, `ablation_architecture.json` |
| `results/ablation/figures/` | Figure generators | All paper PNGs |
| `benchmark_results/` | Validation scripts | antiSMASH, DeepBGC, MiBIG benchmark JSON |
| `validation_sco/` | `validate_sco_genome.py` | S. coelicolor concordance report |
| `results/stage2/` | Bridge or stage2 | `bgc_results.json` |
| `results/phases/phase3/` … `phase6/` | Extended modules | Supplementary analyses |

---

## Paper mapping

| Paper section | Code / data |
|---------------|-------------|
| Pipeline workflow (Fig. 1) | `scripts/run_pipeline.py` |
| 10-fold CV (Tables I–II, Fig. 2) | `benchmarking/run_ablation.py` → `results/ablation/cv_results.json` |
| Architecture ablation (Table III, Fig. 3) | `results/ablation/ablation_architecture.json` |
| Feature importance (Fig. 4) | `results/ablation/classical_comparison.json` |
| Confusion matrices (Fig. 5) | `classical_comparison.json` + `cv_results.json` → `significance` |
| Hold-out ROC (Fig. 6) | `generate_paper_figures.py` |
| S. coelicolor validation (Fig. 7–8) | `validation/validate_sco_genome.py` |
| MiBIG antiSMASH benchmark (Table V, Fig. 9) | `benchmarking/run_mibig_antismash_benchmark.py` |
| eDNA application (Fig. 10, Table VI) | `results/runs/paper_edna_v2/`, `paper_edna_ge5kb_v2/` |
| eDNA tool comparison (Fig. 11, Table VII) | `benchmarking/run_edna_external_validation.py` |

Full reproduction commands: [paper-reproduction.md](paper-reproduction.md).

---

## Quick commands

```bash
# Full pipeline with VQC
python scripts/run_pipeline.py \
  --input data/edna_fasta/GCA_000205625.1.fasta \
  --output results/runs/my_edna_run

# Detection only (fast)
python scripts/run_pipeline.py \
  --input tests/fixtures/real_bgcs2.fasta \
  --output results/runs/smoke \
  --skip-vqc

# VQC on existing detection output
python -c "
import sys; sys.path.insert(0,'scripts')
from vqc_ranking import run_vqc_ranking
run_vqc_ranking(
  'results/runs/my_edna_run/detection_work/bgc_candidates.csv',
  'results/runs/my_edna_run/detection_work/domains/domain_table.csv',
  'data/mibig_gbk_4.0',
  'results/runs/my_edna_run/vqc_work',
)
"

# 10-fold CV benchmark
python benchmarking/run_ablation.py \
  --mibig-dir data/mibig_gbk_4.0 \
  --output results/ablation \
  --cv-folds 10 --cv-only
```
