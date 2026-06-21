#!/usr/bin/env python3
"""Regression tests for classifier-derived BGC counts."""

from __future__ import annotations

import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT))

import run_pipeline  # noqa: E402
from bgc_detection import read_bgc_count  # noqa: E402


def test_read_bgc_count_uses_classifier_outputs(tmp_path):
    """Count should come from classifier log/CSV, not FASTA-style header counts."""
    bgc_log = tmp_path / "bgc_classification.log.json"
    bgc_csv = tmp_path / "bgc_candidates.csv"

    bgc_log.write_text(json.dumps({"total_bgcs_detected": 2}), encoding="utf-8")
    bgc_csv.write_text(
        "region_id,confidence_score\nseq1_region_1,0.91\nseq2_region_1,0.35\n",
        encoding="utf-8",
    )

    assert read_bgc_count(bgc_log, bgc_csv, min_score=0.8) == 2


def test_pipeline_runner_writes_sequences_input_and_bgc_count_to_final_log(
    tmp_path, monkeypatch
):
    """Pipeline log should preserve total input count and classifier-derived BGC count."""

    input_fasta = tmp_path / "input.fasta"
    output_dir = tmp_path / "pipeline_output"
    input_fasta.write_text(
        ">seq1\nAAAA\n>seq2\nCCCC\n>seq3\nGGGG\n",
        encoding="utf-8",
    )

    def fake_run_input_qc(self):
        return True, str(self.input_fasta)

    def fake_run_novelty_assessment(self, _bgc_fasta):
        return True, str(self.output_dir / "novelty_report.json")

    def fake_run_bgc_detection(input_fasta, work_dir, **_kwargs):
        work_dir = Path(work_dir)
        (work_dir / "domains").mkdir(parents=True, exist_ok=True)
        orf_log = work_dir / "orf_calling.log.json"
        bgc_log = work_dir / "bgc_classification.log.json"
        bgc_csv = work_dir / "bgc_candidates.csv"
        domain_table = work_dir / "domains" / "domain_table.csv"

        orf_log.write_text(
            json.dumps(
                {
                    "status": "success",
                    "total_orfs_predicted": 7,
                    "input_hash": "abc123",
                }
            ),
            encoding="utf-8",
        )
        bgc_log.write_text(json.dumps({"total_bgcs_detected": 2}), encoding="utf-8")
        bgc_csv.write_text(
            "region_id,confidence_score\nseq1_region_1,0.92\nseq3_region_1,0.88\n",
            encoding="utf-8",
        )
        domain_table.write_text("region_id,domain_type\nseq1_region_1,PKS\n", encoding="utf-8")

        return {
            "bgc_count": 2,
            "orf_log": str(orf_log),
            "domain_table": str(domain_table),
            "bgc_csv": str(bgc_csv),
            "bgc_log": str(bgc_log),
            "detection_status": "completed",
            "detection_error": None,
        }

    monkeypatch.setattr(run_pipeline.PipelineRunner, "run_input_qc", fake_run_input_qc)
    monkeypatch.setattr(
        run_pipeline.PipelineRunner,
        "run_novelty_assessment",
        fake_run_novelty_assessment,
    )
    monkeypatch.setattr(run_pipeline, "run_bgc_detection", fake_run_bgc_detection)

    def fake_run_vqc_ranking(self, detection_meta):
        return {
            "vqc_available": True,
            "vqc_accuracy": 0.8,
            "vqc_roc_auc": 0.75,
            "candidates": [],
        }

    monkeypatch.setattr(
        run_pipeline.PipelineRunner,
        "run_vqc_ranking",
        fake_run_vqc_ranking,
    )

    runner = run_pipeline.PipelineRunner(str(input_fasta), str(output_dir))
    assert runner.run() is True

    pipeline_log = json.loads((output_dir / "pipeline_log.json").read_text(encoding="utf-8"))
    assert pipeline_log["sequences_input"] == 3
    assert pipeline_log["bgc_count"] == 2

    steps_by_name = {step["step"]: step for step in pipeline_log["steps"]}
    assert "orf_calling" in steps_by_name
    assert "domain_annotation" in steps_by_name
    assert "bgc_classification" in steps_by_name
    assert "vqc_ranking" in steps_by_name
    assert steps_by_name["orf_calling"]["status"] == "success"
    assert steps_by_name["bgc_classification"]["status"] == "success"
    assert steps_by_name["vqc_ranking"]["status"] == "success"
