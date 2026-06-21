# Validation and Benchmarking

This document covers all ground-truth checks and external-tool comparisons used in [papers/BGC.md](../papers/BGC.md). For full reproduction commands, see [paper-reproduction.md](paper-reproduction.md).

---

## Overview

| Validation | Script | Output |
|------------|--------|--------|
| S. coelicolor genome | `validation/validate_sco_genome.py` | `validation_sco/sco_validation_report.json` |
| Domain signatures | `validation/validate_signatures.py` | Console report |
| Pipeline output check | `validation/validate_bgc_pipeline.py` | Console report |
| MiBIG antiSMASH (15 loci) | `benchmarking/run_mibig_antismash_benchmark.py` | `benchmark_results/mibig_antismash_benchmark/` |
| eDNA tool comparison | `benchmarking/run_edna_external_validation.py` | `benchmark_results/edna_tool_comparison.json` |
| DeepBGC comparison | `benchmarking/compare_with_deepbgc.py` | `benchmark_results/deepbgc_*/` |

All validation scripts require `data/mibig_gbk_4.0/` and `data/pfam_data/Pfam-A.hmm` unless noted otherwise.

---

## Streptomyces coelicolor A3(2)

Validates domain scanning and BGC class prediction against 17 known MiBIG BGCs embedded in the *S. coelicolor* reference genome.

```bash
python validation/validate_sco_genome.py
```

**Paper result:** 11 / 17 class concordance (64.7%).

**Output:** `validation_sco/sco_validation_report.json` (gitignored).

The report includes per-BGC predicted vs expected class, sensitivity, and precision. Figures: `results/ablation/figures/fig_sco_validation.png` (via `generate_validation_figures.py`).

---

## MiBIG antiSMASH benchmark (15 loci)

Head-to-head comparison of BGC-QDR and antiSMASH 7.1 on 15 curated MiBIG nucleotide extracts ranging from 5 kb to 150 kb. This is the primary external validation in the paper (Table V, Fig. 9).

```bash
python benchmarking/run_mibig_antismash_benchmark.py \
  --mibig-dir data/mibig_gbk_4.0
```

### Curated loci

| BGC ID | Notes |
|--------|-------|
| BGC0000037 | Short extract (~8 kb) |
| BGC0000038 | *S. coelicolor* region (~58 kb) |
| BGC0000578 | Lassopeptide (antiSMASH lassopeptide call documented in paper) |
| BGC0001252, BGC0001802, BGC0000498 | Mid-size extracts |
| BGC0000140, BGC0002691, BGC0001594, BGC0002370 | Mixed classes |
| BGC0001314, BGC0001909, BGC0001091, BGC0000179, BGC0001321 | Including large terpene locus (~149 kb) |

### Options

| Flag | Purpose |
|------|---------|
| `--only BGC0000038,BGC0000578` | Run a subset of loci |
| `--skip-bgcqdr` | Rebuild report from cached BGC-QDR results |
| `--skip-antismash` | Skip antiSMASH (BGC-QDR only) |
| `--force-antismash` | Re-run antiSMASH even if cached |

### Requirements

- Docker with `antismash/standalone:7.1.0` image
- MiBIG GenBank files in `data/mibig_gbk_4.0/`

### Expected summary

From `benchmark_results/mibig_antismash_benchmark/mibig_antismash_report.json`:

| Metric | Value |
|--------|-------|
| Total BGC-QDR regions | 14 |
| Total antiSMASH regions | 13 |
| Exact region-count match | 9 / 15 |
| Both tools detected a BGC | 10 / 15 |
| BGC-QDR only | 4 |
| antiSMASH only | 1 |
| Mean count agreement | 62.2% |

antiSMASH runs via Docker with a 900 s timeout per locus. Cached outputs are stored under `benchmark_results/mibig_antismash_benchmark/antismash/<BGC_ID>/`.

---

## eDNA external tool comparison

Compares BGC-QDR, antiSMASH, and DeepBGC on the ≥5 kb eDNA subset (535 contigs).

### 1. Run BGC-QDR (if not already done)

```bash
python scripts/run_pipeline.py \
  --input data/edna_fasta/GCA_000205625.1_ge5kb.fasta \
  --output results/runs/paper_edna_ge5kb_v2 \
  --skip-vqc
```

### 2. Run antiSMASH (Docker)

```bash
./docker/run_docker_tests.sh antismash
```

Outputs: `benchmark_results/antismash_edna_ge5kb/`

### 3. Run DeepBGC (Conda — recommended)

Docker-based DeepBGC has Biopython compatibility issues. Use the Conda environment instead:

```bash
bash scripts/setup_deepbgc_env.sh

conda run -n deepbgc deepbgc pipeline \
  data/edna_fasta/GCA_000205625.1_ge5kb.fasta \
  -o benchmark_results/deepbgc_ge5kb
```

DeepBGC version in paper: **0.1.31**. Runtime on ≥5 kb subset: ~23 min.

### 4. Aggregate comparison

```bash
python benchmarking/run_edna_external_validation.py \
  --run-dir results/runs/paper_edna_ge5kb_v2 \
  --antismash-dir benchmark_results/antismash_edna_ge5kb \
  --deepbgc-dir benchmark_results/deepbgc_ge5kb \
  --output benchmark_results/edna_tool_comparison.json
```

**Paper result (region counts):** BGC-QDR 121, DeepBGC 210, antiSMASH 3.

Figure: `results/ablation/figures/fig_edna_tool_comparison.png`.

---

## DeepBGC standalone comparison

`benchmarking/compare_with_deepbgc.py` runs DeepBGC on eDNA FASTA and compares class distributions and runtime against BGC-QDR stage2 results:

```bash
python benchmarking/compare_with_deepbgc.py \
  --deepbgc-results benchmark_results/deepbgc_ge5kb
```

Requires `deepbgc` on PATH (Conda env `deepbgc`).

---

## Domain signature validation

Checks detected domains against known BGC Pfam signatures:

```bash
python validation/validate_signatures.py
```

Reads `results/stage2/bgc_results.json`. Run the bridge first if needed:

```bash
python scripts/bridge_full_run_to_stage2.py \
  --detection-work results/runs/<run>/detection_work \
  --input-fasta results/runs/<run>/input_filtered.fasta
```

---

## Pipeline output report

Sanity-checks a completed pipeline run:

```bash
python validation/validate_bgc_pipeline.py
```

---

## Single-locus antiSMASH test (legacy)

A minimal antiSMASH comparison on one erythromycin BGC:

```bash
python scripts/run_pipeline.py \
  --input validation/validation_test_BGC0000037.fasta \
  --output results/runs/antismash_test

python scripts/antismash_comparison.py \
  --input validation/validation_test_BGC0000037.fasta \
  --predictions results/runs/antismash_test/vqc_work/vqc_ranked_candidates.json \
  --output benchmark_results/antismash_comparison.json
```

For publication-quality external validation, use the 15-locus MiBIG benchmark instead.

---

## Automated tests

```bash
# antiSMASH validation unit test
python tests/test_antismash_validation.py

# Check all publication artifacts exist
python3 -m pytest tests/test_publication_smoke.py -v
```

---

## Interpreting disagreements

**BGC-QDR vs antiSMASH:** BGC-QDR uses Pfam domain rules and reports one region per contig cluster; antiSMASH uses its own cluster detection and may split or merge regions differently. On short extracts (e.g. BGC0000037), antiSMASH may report zero regions while BGC-QDR still detects domain signatures.

**BGC-QDR vs DeepBGC:** DeepBGC tends to call more regions on fragmented metagenomic contigs because it operates at a finer genomic resolution. The eDNA comparison is count-level, not coordinate-level overlap.

**S. coelicolor:** Concordance is measured at the BGC *class* level (PKS, NRPS, etc.), not exact region boundaries. Partial clusters and overlapping domains reduce concordance on complex loci.
