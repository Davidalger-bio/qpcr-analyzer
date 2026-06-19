"""
Correctness proof: feed the pipeline synthetic data built from KNOWN fold
changes, then assert the analysis recovers them within tolerance.

Run with:  python -m pytest -v   (or: python tests/test_analysis.py)
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from app.analysis import analyze
from app.synthetic import make_dataset, REFERENCE_GENE, CALIBRATOR


def test_recovers_known_fold_changes():
    df, ground_truth = make_dataset(seed=42)
    result = analyze(df, reference_gene=REFERENCE_GENE, calibrator_sample=CALIBRATOR)

    recovered = {(r.sample, r.target): r.fold_change for r in result.results}

    for key, intended in ground_truth.items():
        assert key in recovered, f"Missing result for {key}"
        # Allow ~12% tolerance: synthetic data has injected replicate noise.
        ratio = recovered[key] / intended
        assert 0.85 <= ratio <= 1.15, (
            f"{key}: expected ~{intended}, got {recovered[key]:.3f} "
            f"(ratio {ratio:.3f})"
        )


def test_calibrator_self_is_unity():
    df, _ = make_dataset(seed=1)
    result = analyze(df, reference_gene=REFERENCE_GENE, calibrator_sample=CALIBRATOR)
    # Calibrator vs itself should be ~1.0 fold for every target.
    for r in result.results:
        if r.sample == CALIBRATOR:
            assert abs(r.fold_change - 1.0) < 0.05


def test_rejects_missing_reference_gene():
    df, _ = make_dataset()
    try:
        analyze(df, reference_gene="NOT_A_GENE", calibrator_sample=CALIBRATOR)
    except ValueError as e:
        assert "not found" in str(e)
    else:
        raise AssertionError("Expected ValueError for missing reference gene")


if __name__ == "__main__":
    test_recovers_known_fold_changes()
    test_calibrator_self_is_unity()
    test_rejects_missing_reference_gene()
    print("All tests passed.")
