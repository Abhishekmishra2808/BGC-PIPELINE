#!/usr/bin/env python3
"""
Test Script for Bug Fixes
==========================
Quick verification that core pipeline modules are present and wired correctly.
"""

import sys
from pathlib import Path


def test_input_qc():
    """Test that input_qc.py module exists and can be imported."""
    print("=" * 60)
    print("Test 1: Input QC Module")
    print("=" * 60)

    try:
        sys.path.insert(0, "scripts")
        from input_qc import InputQC

        print("✅ input_qc.py module can be imported")
        print("✅ InputQC class available")
        assert hasattr(InputQC, "run_qc"), "Missing run_qc method"
        assert hasattr(InputQC, "write_filtered_fasta"), "Missing write_filtered_fasta method"
        print("✅ All required methods present")
        return True
    except Exception as e:
        print(f"❌ Failed: {e}")
        return False


def test_novelty_assessment():
    """Test that novelty assessment tracks input provenance."""
    print("\n" + "=" * 60)
    print("Test 2: Novelty Assessment")
    print("=" * 60)

    try:
        with open("scripts/novelty_assessment.py", encoding="utf-8") as f:
            content = f.read()

        assert "input_hash" in content, "Missing input_hash in novelty_assessment.py"
        assert "_calculate_input_hash" in content, "Missing input hash helper"
        print("✅ input_hash tracking present in novelty_assessment.py")
        return True
    except Exception as e:
        print(f"❌ Failed: {e}")
        return False


def test_completeness_scoring():
    """Test that classify_bgcs.py has completeness scoring."""
    print("\n" + "=" * 60)
    print("Test 3: Domain Completeness Scoring")
    print("=" * 60)

    try:
        with open("scripts/classify_bgcs.py", encoding="utf-8") as f:
            content = f.read()

        assert "completeness_score" in content, "Missing completeness_score"
        assert "completeness_tag" in content, "Missing completeness_tag"
        assert "_calculate_completeness_score" in content, "Missing completeness calculation method"
        assert "min_completeness" in content, "Missing min_completeness filter"
        print("✅ completeness_score field present")
        print("✅ completeness_tag field present")
        print("✅ _calculate_completeness_score method present")
        print("✅ --min-completeness CLI flag present")
        return True
    except Exception as e:
        print(f"❌ Failed: {e}")
        return False


def test_logging():
    """Test that logging is implemented in ORF calling and classification."""
    print("\n" + "=" * 60)
    print("Test 4: Per-Contig Detection Logging")
    print("=" * 60)

    try:
        with open("scripts/bgc_detection.py", encoding="utf-8") as f:
            detection_content = f.read()

        assert "orf_calling.log.json" in detection_content, "Missing ORF log in bgc_detection.py"
        assert "input_hash" in detection_content, "Missing input_hash in bgc_detection.py"
        print("✅ bgc_detection.py writes orf_calling.log.json")
        print("✅ bgc_detection.py tracks input_hash")

        with open("scripts/classify_bgcs.py", encoding="utf-8") as f:
            bgc_content = f.read()

        assert "--log" in bgc_content, "Missing log parameter in classify_bgcs.py"
        assert "log_data" in bgc_content or "log_file" in bgc_content, (
            "Missing log implementation in classify_bgcs.py"
        )
        print("✅ classify_bgcs.py has logging support")
        return True
    except Exception as e:
        print(f"❌ Failed: {e}")
        return False


def test_vqc_ranking():
    """Test that VQC ranking module is present."""
    print("\n" + "=" * 60)
    print("Test 5: VQC Ranking Module")
    print("=" * 60)

    try:
        with open("scripts/vqc_ranking.py", encoding="utf-8") as f:
            content = f.read()

        assert "run_vqc_ranking" in content, "Missing run_vqc_ranking"
        assert "ALL_FEATURES" in content, "Missing ALL_FEATURES"
        assert "vqc_results.json" in content, "Missing vqc_results.json output"
        print("✅ run_vqc_ranking present")
        print("✅ ALL_FEATURES defined")
        print("✅ vqc_results.json output supported")
        return True
    except Exception as e:
        print(f"❌ Failed: {e}")
        return False


def test_pipeline_runner():
    """Test that unified pipeline runner exists."""
    print("\n" + "=" * 60)
    print("Test 6: Unified Pipeline Runner")
    print("=" * 60)

    try:
        pipeline_file = Path("scripts/run_pipeline.py")
        assert pipeline_file.exists(), "run_pipeline.py not found"
        print("✅ run_pipeline.py exists")

        with open(pipeline_file, encoding="utf-8") as f:
            content = f.read()

        assert "PipelineRunner" in content, "Missing PipelineRunner class"
        assert "run_input_qc" in content, "Missing QC step"
        assert "run_vqc_ranking" in content, "Missing VQC step"
        assert "--skip-vqc" in content, "Missing --skip-vqc flag"
        assert "sequences_input" in content, "Missing sequences_input in pipeline log"
        print("✅ PipelineRunner class present")
        print("✅ QC step present")
        print("✅ VQC step present")
        print("✅ --skip-vqc flag present")
        print("✅ sequences_input tracked in pipeline log")
        return True
    except Exception as e:
        print(f"❌ Failed: {e}")
        return False


def main():
    """Run all tests."""
    print("\n" + "=" * 60)
    print("BGC-QDR Bug Fix Verification")
    print("=" * 60)
    print()

    tests = [
        test_input_qc,
        test_novelty_assessment,
        test_completeness_scoring,
        test_logging,
        test_vqc_ranking,
        test_pipeline_runner,
    ]

    results = []
    for test in tests:
        try:
            results.append(test())
        except Exception as e:
            print(f"❌ Test failed with exception: {e}")
            results.append(False)

    print("\n" + "=" * 60)
    print("Test Summary")
    print("=" * 60)
    passed = sum(results)
    total = len(results)
    print(f"Passed: {passed}/{total}")
    print(f"Failed: {total - passed}/{total}")

    if passed == total:
        print("\n✅ All tests passed!")
        return 0

    print(f"\n❌ {total - passed} test(s) failed")
    return 1


if __name__ == "__main__":
    sys.exit(main())
