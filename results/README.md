# Results

Latest paper outputs only. Older experimental runs have been removed.

## What's here

| Path | Description |
|------|-------------|
| `ablation/` | 10-fold CV, architecture ablation, paper figures |
| `runs/paper_edna_v2/` | Full eDNA assembly — 537 BGC candidates |
| `runs/paper_edna_ge5kb_v2/` | eDNA ≥5 kb subset — 121 BGCs + VQC ranking |

External tool comparisons live in `../benchmark_results/` (antiSMASH, DeepBGC, MiBIG 15-locus benchmark).

See [docs/REPOSITORY.md](../docs/REPOSITORY.md) for the full map.

## Regenerate

```bash
python benchmarking/run_ablation.py --mibig-dir data/mibig_gbk_4.0 --output results/ablation --cv-folds 10 --cv-only
python benchmarking/generate_paper_figures.py --ablation-dir results/ablation
python benchmarking/generate_validation_figures.py
```

Full guide: [docs/paper-reproduction.md](../docs/paper-reproduction.md).
