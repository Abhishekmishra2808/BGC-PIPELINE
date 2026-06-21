# Benchmark results

Outputs from comparing BGC-QDR with antiSMASH, DeepBGC, and curated MiBIG loci.

## Latest summaries (paper)

| File | Description |
|------|-------------|
| `mibig_antismash_benchmark/mibig_antismash_report.json` | 15-locus MiBIG vs antiSMASH 7.1 |
| `edna_tool_comparison.json` | BGC-QDR vs antiSMASH vs DeepBGC on eDNA ≥5 kb |

## Raw tool outputs (for inspection)

| Folder | Description |
|--------|-------------|
| `mibig_antismash_benchmark/fasta/` | Nucleotide extracts per MiBIG locus |
| `antismash_edna_ge5kb/` | antiSMASH 7.1 run on eDNA ≥5 kb FASTA |
| `antismash_BGC0000037/`, `antismash_BGC0000038/` | Single-locus antiSMASH smoke tests |

Re-run benchmarks: [docs/validation.md](../docs/validation.md)
