# Repository layout (for reviewers)

This repo is organized so you can find **code**, **paper results**, and **benchmark comparisons** in three obvious places.

---

## 1. Source code

| Folder | What it is |
|--------|------------|
| `scripts/` | **Main pipeline** — `run_pipeline.py`, detection, novelty, VQC |
| `benchmarking/` | Paper experiments — 10-fold CV, antiSMASH benchmark, figure generators |
| `validation/` | Ground-truth checks — S. coelicolor, signatures |
| `config/` | Path constants |
| `docker/` | Container smoke tests |
| `tests/` | Unit tests + small FASTA fixtures |
| `pipeline/` | Optional extended modules (phases 3–6) — not required for paper |
| `stage2/` | Optional legacy stage-2 annotator — not required for paper |

**Start here:** [README.md](README.md) → `python scripts/run_pipeline.py`

---

## 2. Latest paper results (`results/`)

| Path | Paper use |
|------|-----------|
| `results/ablation/cv_results.json` | 10-fold CV (Table I) |
| `results/ablation/ablation_architecture.json` | Qubit/layer ablation |
| `results/ablation/classical_comparison.json` | Feature importance |
| `results/ablation/figures/*.png` | All figures |
| `results/runs/paper_edna_v2/` | Full eDNA assembly (537 BGCs) |
| `results/runs/paper_edna_ge5kb_v2/` | eDNA ≥5 kb + VQC (121 BGCs) |

Older test runs under `results/runs/` have been removed; only the two paper runs above are kept.

---

## 3. External tool comparisons (`benchmark_results/`)

| Path | What it compares |
|------|------------------|
| `mibig_antismash_benchmark/mibig_antismash_report.json` | BGC-QDR vs antiSMASH on 15 MiBIG loci |
| `mibig_antismash_benchmark/fasta/` | Input extracts for those loci |
| `edna_tool_comparison.json` | BGC-QDR vs antiSMASH vs DeepBGC on eDNA ≥5 kb |
| `antismash_edna_ge5kb/` | Raw antiSMASH 7.1 output (eDNA subset) |
| `antismash_BGC0000037/`, `antismash_BGC0000038/` | Early single-locus antiSMASH tests |

These are **intentionally kept** so reviewers can see how external validation was done.

---

## 4. Other validation

| Path | Content |
|------|---------|
| `validation_sco/sco_validation_report.json` | S. coelicolor 17-BGC concordance |
| `validation/validation_test_BGC0000037.fasta` | Single-locus erythromycin test input |

---

## 5. Paper draft

`papers/BGC.md` — manuscript with tables and figure references.

---

## 6. What is NOT in the repo

| Item | Why | Documented in |
|------|-----|----------------|
| `data/mibig_gbk_4.0/` | ~322 MB — download from MiBIG | [data/README.md](../data/README.md) |
| `data/pfam_data/Pfam-A.hmm` | ~2.1 GB — download from Pfam | [data/README.md](../data/README.md) |
| `data/edna_fasta/` | ~31 MB — download from NCBI | [data/README.md](../data/README.md) |
| Website / frontend / backend | CLI-only project | — |

**Small benchmark inputs are included:** 15 MiBIG extracts in `benchmark_results/mibig_antismash_benchmark/fasta/`, plus `tests/fixtures/` and `validation/*.fasta`.

---

## Reproduce from scratch

See [docs/paper-reproduction.md](docs/paper-reproduction.md).
