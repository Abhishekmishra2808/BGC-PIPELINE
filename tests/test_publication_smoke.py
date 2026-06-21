#!/usr/bin/env python3
"""Smoke tests for paper-reproduction artifacts and core pipeline imports."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from config.paths import MIBIG_DIR, PFAM_HMM, FIXTURES_DIR  # noqa: E402
from vqc_ranking import ALL_FEATURES, N_FEATURES  # noqa: E402


class TestPublicationArtifacts:
    """Verify ablation outputs and figures exist after benchmark run."""

    ABLATION_DIR = REPO_ROOT / "results" / "ablation"
    FIGURES = (
        "fig_pipeline_overview.png",
        "fig_cv_roc_auc.png",
        "fig_architecture_ablation.png",
        "fig_confusion_matrices.png",
        "fig_feature_importance.png",
        "fig_roc_curves.png",
    )
    JSON_FILES = (
        "cv_results.json",
        "ablation_architecture.json",
        "classical_comparison.json",
        "ablation_report.txt",
    )

    @pytest.mark.parametrize("name", JSON_FILES)
    def test_ablation_outputs_exist(self, name: str):
        path = self.ABLATION_DIR / name
        assert path.exists(), f"Missing {path} — run benchmarking/run_ablation.py"

    @pytest.mark.parametrize("name", FIGURES)
    def test_figures_exist(self, name: str):
        path = self.ABLATION_DIR / "figures" / name
        assert path.exists(), f"Missing {path} — run generate_paper_figures.py"

    def test_cv_results_has_vqc_and_rf(self):
        data = json.loads((self.ABLATION_DIR / "cv_results.json").read_text())
        summary = data["cv_summary"]
        assert "VQC_PennyLane" in summary
        assert "RandomForest" in summary
        vqc_auc = summary["VQC_PennyLane"]["metrics"]["roc_auc"]["mean"]
        rf_auc = summary["RandomForest"]["metrics"]["roc_auc"]["mean"]
        assert 0.5 < vqc_auc < 1.0
        assert rf_auc > vqc_auc, "RF should outperform VQC on AUC (paper positioning)"

    def test_significance_tests_present(self):
        data = json.loads((self.ABLATION_DIR / "cv_results.json").read_text())
        assert "significance" in data
        assert "VQC_vs_RandomForest" in data["significance"]

    def test_architecture_ablation_best_config(self):
        data = json.loads((self.ABLATION_DIR / "ablation_architecture.json").read_text())
        best = data["best_config_by_roc_auc"]
        assert best is not None
        assert best["n_qubits"] in (4, 6, 8)
        assert best["roc_auc"] > 0.5


class TestCorePipeline:
    def test_feature_vector_is_20_dimensional(self):
        assert N_FEATURES == 20
        assert len(ALL_FEATURES) == 20

    def test_mibig_data_present(self):
        assert MIBIG_DIR.is_dir(), "data/mibig_gbk_4.0/ required for VQC training"
        gbks = list(MIBIG_DIR.glob("*.gbk"))
        assert len(gbks) > 1000

    def test_pfam_database_present(self):
        assert PFAM_HMM.exists(), "data/pfam_data/Pfam-A.hmm required for detection"

    def test_fixtures_available(self):
        fixtures = list(FIXTURES_DIR.glob("*.fasta"))
        assert len(fixtures) >= 3

    def test_config_paths_importable(self):
        from config.paths import PIPELINE_RUNS_DIR, STAGE2_RESULTS_JSON

        assert PIPELINE_RUNS_DIR.name == "runs"
        assert STAGE2_RESULTS_JSON.name == "bgc_results.json"

    def test_bridge_script_importable(self):
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            "bridge",
            REPO_ROOT / "scripts" / "bridge_full_run_to_stage2.py",
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        assert hasattr(mod, "build_bgc_results")
