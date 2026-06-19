# qPCR Relative Quantification Tool (2^-ddCt)

A web-based tool that takes raw qPCR Ct values, normalizes them to a reference
gene, calculates relative gene expression (fold change) versus a calibrator
sample using the **Livak (2^-ddCt) method**, and produces a clean, downloadable
PDF report with a fold-change bar chart and results table.

Built with a Python (FastAPI) backend for parsing and the bioanalytical math,
and a plain HTML/JavaScript frontend for upload and display.

---

## What it does

1. Accepts a CSV of qPCR Ct values (`Sample, Target, Ct`).
2. Averages technical replicates and flags wells with high Ct spread (SD > 0.5).
3. Calculates dCt (target − reference gene), ddCt (vs. calibrator), and
   fold change = 2^(−ddCt).
4. Generates a PDF report with a log2 fold-change bar chart, a full results
   table, and the method's efficiency assumption stated up front.

---

## Part 1 — One-time setup (Windows, starting from zero)

You only do this section **once**. Budget about 10 minutes.

### Step 1: Install Python

1. Go to <https://www.python.org/downloads/>
2. Click the big yellow **Download Python** button.
3. Run the installer. **IMPORTANT:** on the first screen, check the box at the
   bottom that says **"Add python.exe to PATH"** before clicking Install. This
   one checkbox prevents 90% of beginner problems.
4. Click **Install Now**, wait, then **Close**.

To confirm it worked: press the **Windows key**, type `cmd`, press Enter to open
the **Command Prompt** (this is your terminal). Type:

```
python --version
```

You should see something like `Python 3.12.x`. If you see an error instead,
Python wasn't added to PATH — re-run the installer and make sure that box is
checked.

### Step 2: Get the project folder

Put the `qpcr-analyzer` folder somewhere easy to find, e.g. your Desktop.

### Step 3: Open the terminal *inside* the project folder

1. Open the `qpcr-analyzer` folder in File Explorer.
2. Click the address bar at the top (where the folder path is shown).
3. Type `cmd` and press Enter. A terminal opens, already pointed at the folder.

You can confirm you're in the right place by typing `dir` — you should see
`app`, `static`, `requirements.txt`, etc.

### Step 4: Install the project's dependencies

In that terminal, run:

```
pip install -r requirements.txt
```

This downloads the libraries the tool needs (FastAPI, pandas, matplotlib, etc.).
It takes a minute or two the first time. Done once.

---

## Part 2 — Running the tool (every time)

1. Open the terminal inside the `qpcr-analyzer` folder (Step 3 above).
2. Run:

   ```
   uvicorn app.main:app --reload
   ```

3. You'll see a line like `Uvicorn running on http://127.0.0.1:8000`.
4. Open your web browser and go to: **<http://127.0.0.1:8000>**
5. Click **Download example CSV** to grab test data, upload it, leave the
   defaults (`GAPDH` / `Control`), and click **Analyze**. Then **Download PDF
   report**.

To stop the server, click the terminal window and press **Ctrl + C**.

---

## Trying it with the included example

The `sample_data/example_qpcr.csv` file contains synthetic data for two
treated samples vs. a control, across two genes (IL6, TNF). Expected results:
IL6 up ~4x and ~8x in the treated samples, TNF down to ~0.5x and ~0.25x. This
lets you demo the whole tool without needing a real instrument export.

### Using your own data

Your CSV needs three columns with these exact headers:

| Sample    | Target | Ct    |
|-----------|--------|-------|
| Control   | GAPDH  | 18.02 |
| Control   | IL6    | 23.01 |
| Treated_A | GAPDH  | 18.11 |
| ...       | ...    | ...   |

- **Sample** = the biological condition (Control, Treated, Patient_1…).
- **Target** = the gene assayed. One of these must be your reference
  (housekeeping) gene.
- **Ct** = the cycle threshold value. Put technical replicates as repeated rows.
- Remove `Undetermined` / empty wells before uploading.

---

## Running the tests (optional, but a good talking point)

The project includes tests that prove the math is correct by feeding the
pipeline synthetic data built from *known* fold changes and confirming it
recovers them. From the project folder:

```
python -m pytest -v
```

You should see 3 passing tests.

---

## How it works (the science, for your portfolio)

This implements the **Livak 2^-ddCt method** for relative quantification:

- **dCt** = Ct(target gene) − Ct(reference gene). Normalizes each sample to a
  stably-expressed housekeeping gene, correcting for input/loading differences.
- **ddCt** = dCt(sample) − dCt(calibrator). Expresses each sample relative to a
  chosen baseline condition.
- **Fold change** = 2^(−ddCt). Converts the cycle difference into a linear
  expression ratio (each Ct ≈ one doubling).

**Known limitation (stated in the report):** the 2^-ddCt method assumes ~100%
amplification efficiency for both target and reference. When efficiencies differ
meaningfully, the **Pfaffl method** (which incorporates measured efficiencies) is
the correct choice. Supporting Pfaffl is a natural next feature.

---

## Project structure

```
qpcr-analyzer/
├── app/
│   ├── analysis.py     # the ddCt math (framework-independent, fully tested)
│   ├── report.py       # PDF report generation (matplotlib)
│   ├── synthetic.py    # generates example data with known ground truth
│   └── main.py         # FastAPI endpoints
├── static/
│   └── index.html      # upload + results frontend
├── sample_data/
│   └── example_qpcr.csv
├── tests/
│   └── test_analysis.py
└── requirements.txt
```

---

## Roadmap (good things to mention in an interview)

- Pfaffl method with per-target amplification efficiencies.
- A second module for **cell viability / IC50 dose-response** (4-parameter
  logistic curve fitting) — the upload/validation/PDF scaffolding is already
  factored to support a second analysis type.
- Vendor-specific import parsers (BioRad, QuantStudio, LightCycler exports).
- Multi-reference-gene normalization (geometric mean of several housekeepers).
```
