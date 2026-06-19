"""
Generate realistic synthetic qPCR Ct data with KNOWN ground-truth fold changes.

Because we build the data from target fold changes, we can later assert that the
analysis pipeline recovers those same numbers — that's the correctness proof.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

REFERENCE_GENE = "GAPDH"
CALIBRATOR = "Control"


def make_dataset(seed: int = 42) -> tuple[pd.DataFrame, dict]:
    """
    Returns (long_format_df, ground_truth).

    ground_truth maps (sample, target) -> intended fold change vs. the
    calibrator, so a test can verify recovery.
    """
    rng = np.random.default_rng(seed)

    # Reference gene mean Ct per sample (housekeeping should be ~stable).
    ref_ct = {"Control": 18.0, "Treated_A": 18.1, "Treated_B": 17.9}

    # Intended fold changes for each target gene, per treated sample, vs Control.
    # Control is the calibrator, so its fold change is 1.0 by definition.
    intended = {
        ("Control", "IL6"): 1.0,
        ("Treated_A", "IL6"): 4.0,    # 4x upregulated
        ("Treated_B", "IL6"): 8.0,    # 8x upregulated
        ("Control", "TNF"): 1.0,
        ("Treated_A", "TNF"): 0.5,    # 2x downregulated
        ("Treated_B", "TNF"): 0.25,   # 4x downregulated
    }

    # Baseline dCt (target - reference) for each gene in the calibrator.
    base_dct = {"IL6": 5.0, "TNF": 6.0}

    rows = []
    n_tech_reps = 3
    noise_sd = 0.12  # realistic technical replicate noise in Ct units

    for sample in ref_ct:
        # Reference gene replicates.
        for _ in range(n_tech_reps):
            rows.append(
                {
                    "Sample": sample,
                    "Target": REFERENCE_GENE,
                    "Ct": ref_ct[sample] + rng.normal(0, noise_sd),
                }
            )
        # Target gene replicates, derived so the fold change comes out as intended.
        for target in ("IL6", "TNF"):
            fold = intended[(sample, target)]
            ddct = -np.log2(fold)                       # invert fold change
            dct = base_dct[target] + ddct               # calibrator dCt + ddCt
            target_ct = ref_ct[sample] + dct            # back to absolute Ct
            for _ in range(n_tech_reps):
                rows.append(
                    {
                        "Sample": sample,
                        "Target": target,
                        "Ct": target_ct + rng.normal(0, noise_sd),
                    }
                )

    df = pd.DataFrame(rows)
    df["Ct"] = df["Ct"].round(3)

    ground_truth = {k: v for k, v in intended.items() if k[0] != CALIBRATOR}
    return df, ground_truth


if __name__ == "__main__":
    df, gt = make_dataset()
    df.to_csv("sample_data/example_qpcr.csv", index=False)
    print(f"Wrote sample_data/example_qpcr.csv ({len(df)} rows)")
    print("Ground-truth fold changes:", gt)
