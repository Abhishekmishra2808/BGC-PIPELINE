#!/usr/bin/env python3
"""Ensure Docker smoke-test FASTA exists (Git LFS pointers are not valid sequence files)."""

from __future__ import annotations

from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "docker_smoke.fasta"

# ~12 kb pseudo-contig — enough for Prodigal in metagenomic mode
SEQ = (
    "ATGACGTAACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
    "CTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCT"
) * 90


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    if OUT.exists():
        text = OUT.read_text(encoding="utf-8", errors="replace")
        if text.startswith(">") and "git-lfs" not in text.lower():
            print(f"Using existing fixture: {OUT}")
            return
    OUT.write_text(f">docker_smoke_contig1 length=12000\n{SEQ}\n", encoding="utf-8")
    print(f"Wrote Docker smoke-test FASTA → {OUT} ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
