"""
qPCR relative quantification — Livak (2^-ddCt) method.

This module is deliberately framework-agnostic: it takes a pandas DataFrame in,
returns plain Python data structures out. That keeps the bioanalytical logic
testable in isolation, with no FastAPI / HTTP involved.

Method reference: Livak & Schmittgen (2001), "Analysis of Relative Gene
Expression Data Using Real-Time Quantitative PCR and the 2^-ddCt Method".
"""

from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
import pandas as pd

# Conventional QC threshold: technical replicate Ct spread above this is
# considered unreliable in most qPCR SOPs.
CT_SD_WARNING_THRESHOLD = 0.5


@dataclass
class GeneResult:
    sample: str
    target: str
    mean_ct: float
    ct_sd: float
    n_replicates: int
    delta_ct: float
    delta_delta_ct: float
    fold_change: float
    log2_fold_change: float
    flags: list[str] = field(default_factory=list)


@dataclass
class AnalysisResult:
    reference_gene: str
    calibrator_sample: str
    results: list[GeneResult]
    global_flags: list[str] = field(default_factory=list)

    def to_records(self) -> list[dict]:
        return [
            {
                "Sample": r.sample,
                "Target": r.target,
                "Mean Ct": round(r.mean_ct, 3),
                "Ct SD": round(r.ct_sd, 3),
                "N": r.n_replicates,
                "dCt": round(r.delta_ct, 3),
                "ddCt": round(r.delta_delta_ct, 3),
                "Fold Change": round(r.fold_change, 4),
                "log2 FC": round(r.log2_fold_change, 4),
                "Flags": "; ".join(r.flags) if r.flags else "",
            }
            for r in self.results
        ]


def _validate(df: pd.DataFrame, reference_gene: str, calibrator_sample: str) -> None:
    required = {"Sample", "Target", "Ct"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"Input is missing required column(s): {', '.join(sorted(missing))}. "
            f"Expected columns: Sample, Target, Ct."
        )
    if df.empty:
        raise ValueError("Input contains no data rows.")

    # Ct must be numeric; non-numeric usually means 'Undetermined' wells or stray text.
    non_numeric = pd.to_numeric(df["Ct"], errors="coerce").isna() & df["Ct"].notna()
    if non_numeric.any():
        bad = df.loc[non_numeric, "Ct"].unique()[:5]
        raise ValueError(
            f"Ct column contains non-numeric values (e.g. {list(bad)}). "
            f"Remove or clean 'Undetermined'/empty wells before upload."
        )

    targets = set(df["Target"].unique())
    if reference_gene not in targets:
        raise ValueError(
            f"Reference gene '{reference_gene}' not found among targets: "
            f"{sorted(targets)}."
        )

    samples = set(df["Sample"].unique())
    if calibrator_sample not in samples:
        raise ValueError(
            f"Calibrator sample '{calibrator_sample}' not found among samples: "
            f"{sorted(samples)}."
        )


def analyze(
    df: pd.DataFrame,
    reference_gene: str,
    calibrator_sample: str,
) -> AnalysisResult:
    """
    Run the full ddCt pipeline.

    Steps:
      1. Average technical replicates per (Sample, Target); compute Ct SD.
      2. dCt   = mean_Ct(target) - mean_Ct(reference gene)        [per sample]
      3. ddCt  = dCt(sample) - dCt(calibrator)                    [per target]
      4. fold change = 2 ** (-ddCt)
    """
    df = df.copy()
    df["Ct"] = pd.to_numeric(df["Ct"], errors="coerce")
    _validate(df, reference_gene, calibrator_sample)

    # ---- Step 1: collapse technical replicates -------------------------------
    grouped = (
        df.groupby(["Sample", "Target"])["Ct"]
        .agg(mean_ct="mean", ct_sd="std", n="count")
        .reset_index()
    )
    # std() is NaN for a single replicate; treat as 0 spread for reporting.
    grouped["ct_sd"] = grouped["ct_sd"].fillna(0.0)

    # Lookup: mean Ct of the reference gene, per sample.
    ref_ct = (
        grouped[grouped["Target"] == reference_gene]
        .set_index("Sample")["mean_ct"]
        .to_dict()
    )

    # ---- Step 2: dCt ---------------------------------------------------------
    grouped["delta_ct"] = grouped.apply(
        lambda row: row["mean_ct"] - ref_ct.get(row["Sample"], np.nan), axis=1
    )

    # dCt of the calibrator, per target (the baseline each sample is compared to).
    cal_dct = (
        grouped[grouped["Sample"] == calibrator_sample]
        .set_index("Target")["delta_ct"]
        .to_dict()
    )

    results: list[GeneResult] = []
    global_flags: list[str] = []

    for _, row in grouped.iterrows():
        target = row["Target"]
        sample = row["Sample"]

        # The reference gene normalized against itself is trivially 1.0 and not
        # biologically meaningful to report as a fold change — skip it from the
        # target results but keep it available for normalization above.
        if target == reference_gene:
            continue

        flags: list[str] = []
        if row["ct_sd"] > CT_SD_WARNING_THRESHOLD:
            flags.append(f"high Ct SD ({row['ct_sd']:.2f} > {CT_SD_WARNING_THRESHOLD})")

        ddct = row["delta_ct"] - cal_dct.get(target, np.nan)
        fold = float(2 ** (-ddct))
        log2fc = float(-ddct)  # log2(2^-ddCt) = -ddCt

        results.append(
            GeneResult(
                sample=sample,
                target=target,
                mean_ct=float(row["mean_ct"]),
                ct_sd=float(row["ct_sd"]),
                n_replicates=int(row["n"]),
                delta_ct=float(row["delta_ct"]),
                delta_delta_ct=float(ddct),
                fold_change=fold,
                log2_fold_change=log2fc,
                flags=flags,
            )
        )

    if any(f for r in results for f in r.flags):
        global_flags.append(
            "One or more wells exceeded the Ct SD threshold — interpret those "
            "fold changes with caution."
        )

    # Sort for a stable, readable report: by target, then sample.
    results.sort(key=lambda r: (r.target, r.sample))

    return AnalysisResult(
        reference_gene=reference_gene,
        calibrator_sample=calibrator_sample,
        results=results,
        global_flags=global_flags,
    )
