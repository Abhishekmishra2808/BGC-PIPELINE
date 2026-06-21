# Data used in BGC-QDR

Reviewers can see **exactly what we used** from this file. Full databases are **not** stored in git (too large); small subsets used in benchmarks **are** included elsewhere in the repo.

---

## Summary

| Dataset | Role in paper | Size | In this repo? |
|---------|---------------|------|----------------|
| MiBIG 4.0 | VQC training, novelty, 10-fold CV | ~322 MB (2,636 `.gbk`) | No — download |
| Pfam-A | HMMER domain annotation | ~2.1 GB | No — download |
| eDNA GCA_000205625.1 | Metagenomic application | ~31 MB | No — download |
| 15 MiBIG locus extracts | antiSMASH benchmark | ~716 KB | Yes — `benchmark_results/mibig_antismash_benchmark/fasta/` |
| Test / validation FASTAs | Smoke tests, SCO, single-locus | < 1 MB | Yes — `tests/fixtures/`, `validation/` |

**Total if all downloaded locally:** ~4.9 GB under `data/`

---

## 1. MiBIG 4.0 (required)

| Field | Value |
|-------|--------|
| **Version** | MiBIG 4.0 |
| **Count** | 2,636 GenBank records |
| **Labels** | 2,162 active (82%), 474 inactive (18%) |
| **Local path** | `data/mibig_gbk_4.0/*.gbk` |
| **Download** | https://mibig.secondarymetabolites.org/ |
| **Used for** | 10-fold CV, VQC training, novelty Jaccard, feature extraction |

```bash
mkdir -p data/mibig_gbk_4.0
# Download GenBank export from MiBIG 4.0 and extract to data/mibig_gbk_4.0/
```

---

## 2. Pfam-A (required for real detection)

| Field | Value |
|-------|--------|
| **Database** | Pfam-A HMM |
| **Local path** | `data/pfam_data/Pfam-A.hmm` |
| **Download** | https://www.ebi.ac.uk/interpro/download/Pfam/ |
| **Scan settings** | HMMER `hmmscan`, E-value ≤ 1×10⁻⁵ |
| **Used for** | Domain annotation on all ORFs |

```bash
mkdir -p data/pfam_data
# Download Pfam-A.hmm (+ run hmmpress once) into data/pfam_data/
```

Without Pfam, the pipeline falls back to placeholder domains and BGC calls are not meaningful.

---

## 3. eDNA assembly (paper application)

| Field | Value |
|-------|--------|
| **Accession** | GCA_000205625.1 |
| **Description** | Human gut metagenome assembly (36,270 contigs) |
| **Local path** | `data/edna_fasta/GCA_000205625.1.fasta` |
| **Download** | https://www.ncbi.nlm.nih.gov/assembly/GCA_000205625.1 |
| **Paper runs** | Full: 537 BGCs (`results/runs/paper_edna_v2/`); ≥5 kb: 121 BGCs (`paper_edna_ge5kb_v2/`) |

```bash
mkdir -p data/edna_fasta
# Download assembly FASTA from NCBI → data/edna_fasta/GCA_000205625.1.fasta
```

---

## 4. Data already in the repo (for reviewers)

These let reviewers inspect inputs **without** downloading multi-GB files:

| Location | Contents |
|----------|----------|
| `benchmark_results/mibig_antismash_benchmark/fasta/` | 15 nucleotide extracts (5–150 kb) for antiSMASH benchmark |
| `benchmark_results/mibig_antismash_benchmark/mibig_antismash_report.json` | Per-locus BGC-QDR vs antiSMASH comparison |
| `validation/validation_test_BGC0000037.fasta` | Erythromycin BGC (single-locus test) |
| `validation/validation_test_BGC0000001.fasta` | Additional validation input |
| `tests/fixtures/*.fasta` | Small real sequences for unit/smoke tests |

**15-locus MiBIG IDs:** BGC0000037, BGC0000038, BGC0000578, BGC0001252, BGC0001802, BGC0000498, BGC0000140, BGC0002691, BGC0001594, BGC0002370, BGC0001314, BGC0001909, BGC0001091, BGC0000179, BGC0001321

---

## 5. External tool versions (benchmarks)

| Tool | Version | Notes |
|------|---------|--------|
| antiSMASH | 7.1.0 | Docker `antismash/standalone:7.1.0` |
| DeepBGC | 0.1.31 | Conda env via `scripts/setup_deepbgc_env.sh` |
| Prodigal | system package | ORF calling |
| HMMER | system package | `hmmscan` against Pfam-A |

---

## Should we commit full `data/` to GitHub?

**Recommendation: no** for the full folder.

| Dataset | Commit to git? | Reason |
|---------|----------------|--------|
| Pfam-A (2.1 GB) | No | Exceeds GitHub limits; standard public download |
| MiBIG 4.0 (322 MB) | Optional via Git LFS | Possible but redundant with official MiBIG hosting |
| eDNA (31 MB) | Optional via Git LFS | Reasonable if you want one-click eDNA reproduction |
| 15-locus FASTAs | Already in `benchmark_results/` | Yes — keep |
| Test fixtures | Already in `tests/` and `validation/` | Yes — keep |

**Better for reviewers:** this README + committed **results** + **benchmark JSON/figures** + **small benchmark FASTAs**. Anyone can reproduce full runs after two downloads (MiBIG + Pfam) and one NCBI fetch (eDNA).

---

## Quick setup (reproduce paper)

```bash
# 1. Reference data (not in git)
#    → MiBIG 4.0 → data/mibig_gbk_4.0/
#    → Pfam-A.hmm → data/pfam_data/
#    → GCA_000205625.1 → data/edna_fasta/

# 2. Smoke test (uses tests/fixtures only)
python scripts/run_pipeline.py \
  --input tests/fixtures/real_bgcs2.fasta \
  --output results/runs/smoke_test --skip-vqc

# 3. Full paper reproduction
#    → docs/paper-reproduction.md
```
