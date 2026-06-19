"""
Render an analysis result to a clean, single-page PDF report:
  - header with method + assumptions stated up front
  - log2 fold-change bar chart
  - results table
  - footer noting the efficiency assumption (a real qPCR literacy detail)
"""

from __future__ import annotations

import io
from datetime import datetime

import matplotlib

matplotlib.use("Agg")  # headless backend, no display needed
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from app.analysis import AnalysisResult

BLUE = "#1D5C8A"


def build_pdf(result: AnalysisResult) -> bytes:
    """Return the report as PDF bytes."""
    buf = io.BytesIO()

    with PdfPages(buf) as pdf:
        fig = plt.figure(figsize=(8.5, 11))
        fig.subplots_adjust(left=0.1, right=0.95, top=0.93, bottom=0.07)

        # ---- Title block -----------------------------------------------------
        fig.text(0.1, 0.96, "qPCR Relative Quantification Report",
                 fontsize=18, fontweight="bold", color=BLUE)
        fig.text(0.1, 0.935,
                 f"Method: Livak (2^-ddCt)   |   "
                 f"Reference gene: {result.reference_gene}   |   "
                 f"Calibrator: {result.calibrator_sample}",
                 fontsize=9, color="#333333")
        fig.text(0.1, 0.92,
                 f"Generated: {datetime.now():%Y-%m-%d %H:%M}",
                 fontsize=8, color="#777777")

        # ---- Bar chart (log2 fold change) ------------------------------------
        ax = fig.add_axes([0.1, 0.55, 0.85, 0.30])
        labels = [f"{r.sample}\n{r.target}" for r in result.results]
        log2fc = [r.log2_fold_change for r in result.results]
        colors = [BLUE if v >= 0 else "#C0504D" for v in log2fc]

        bars = ax.bar(range(len(labels)), log2fc, color=colors, width=0.6)
        ax.axhline(0, color="#888888", linewidth=0.8)
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, fontsize=7)
        ax.set_ylabel("log2 fold change", fontsize=9)
        ax.set_title("Relative expression vs. calibrator", fontsize=11,
                     color=BLUE, fontweight="bold")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        for bar, r in zip(bars, result.results):
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2,
                    h + (0.1 if h >= 0 else -0.1),
                    f"{r.fold_change:.2f}x",
                    ha="center", va="bottom" if h >= 0 else "top",
                    fontsize=7, color="#333333")

        # ---- Results table ---------------------------------------------------
        ax_t = fig.add_axes([0.1, 0.18, 0.85, 0.30])
        ax_t.axis("off")
        records = result.to_records()
        col_labels = ["Sample", "Target", "Mean Ct", "Ct SD", "dCt",
                      "ddCt", "Fold", "log2FC", "Flags"]
        cell_text = [
            [str(rec["Sample"]), str(rec["Target"]), f"{rec['Mean Ct']:.2f}",
             f"{rec['Ct SD']:.2f}", f"{rec['dCt']:.2f}", f"{rec['ddCt']:.2f}",
             f"{rec['Fold Change']:.2f}", f"{rec['log2 FC']:.2f}",
             rec["Flags"][:22]]
            for rec in records
        ]
        table = ax_t.table(cellText=cell_text, colLabels=col_labels,
                           loc="upper center", cellLoc="center")
        table.auto_set_font_size(False)
        table.set_fontsize(7)
        table.scale(1, 1.4)
        for j in range(len(col_labels)):
            cell = table[0, j]
            cell.set_facecolor(BLUE)
            cell.set_text_props(color="white", fontweight="bold")

        # ---- Assumptions / footer -------------------------------------------
        notes = (
            "Assumptions & QC notes:\n"
            "* The 2^-ddCt method assumes ~100% amplification efficiency "
            "(amplicon doubles each cycle). If target and reference efficiencies "
            "differ substantially, use the Pfaffl method instead.\n"
            f"* Technical replicates flagged when Ct SD > 0.5.\n"
            "* Fold changes are relative to the calibrator sample, normalized to "
            "the reference gene."
        )
        fig.text(0.1, 0.10, notes, fontsize=7.5, color="#444444",
                 va="top", wrap=True)
        if result.global_flags:
            fig.text(0.1, 0.04,
                     "QC warnings: " + " ".join(result.global_flags),
                     fontsize=7.5, color="#C0504D", va="top", wrap=True)

        pdf.savefig(fig)
        plt.close(fig)

    buf.seek(0)
    return buf.read()
