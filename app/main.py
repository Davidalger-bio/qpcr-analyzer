"""
FastAPI backend for the qPCR ddCt analyzer.

Endpoints:
  GET  /                 -> serves the upload UI
  POST /analyze          -> CSV + config in, JSON results out
  POST /report           -> CSV + config in, PDF download out
  GET  /sample           -> download the example CSV to try the tool
"""

from __future__ import annotations

import io

import pandas as pd
from fastapi import FastAPI, UploadFile, File, Form, HTTPException
from fastapi.responses import HTMLResponse, StreamingResponse, FileResponse
from fastapi.staticfiles import StaticFiles
from pathlib import Path

from app.analysis import analyze
from app.report import build_pdf

BASE = Path(__file__).resolve().parent.parent

app = FastAPI(title="qPCR ddCt Analyzer", version="1.0")


def _read_csv(upload: UploadFile) -> pd.DataFrame:
    if not upload.filename.lower().endswith(".csv"):
        raise HTTPException(400, "Please upload a .csv file.")
    raw = upload.file.read()
    try:
        return pd.read_csv(io.BytesIO(raw))
    except Exception as e:
        raise HTTPException(400, f"Could not parse CSV: {e}")


@app.get("/", response_class=HTMLResponse)
def index():
    return (BASE / "static" / "index.html").read_text()


@app.get("/sample")
def sample():
    path = BASE / "sample_data" / "example_qpcr.csv"
    return FileResponse(path, media_type="text/csv", filename="example_qpcr.csv")


@app.post("/analyze")
def analyze_endpoint(
    file: UploadFile = File(...),
    reference_gene: str = Form(...),
    calibrator_sample: str = Form(...),
):
    df = _read_csv(file)
    try:
        result = analyze(df, reference_gene.strip(), calibrator_sample.strip())
    except ValueError as e:
        raise HTTPException(422, str(e))
    return {
        "reference_gene": result.reference_gene,
        "calibrator_sample": result.calibrator_sample,
        "results": result.to_records(),
        "global_flags": result.global_flags,
    }


@app.post("/report")
def report_endpoint(
    file: UploadFile = File(...),
    reference_gene: str = Form(...),
    calibrator_sample: str = Form(...),
):
    df = _read_csv(file)
    try:
        result = analyze(df, reference_gene.strip(), calibrator_sample.strip())
    except ValueError as e:
        raise HTTPException(422, str(e))
    pdf_bytes = build_pdf(result)
    return StreamingResponse(
        io.BytesIO(pdf_bytes),
        media_type="application/pdf",
        headers={"Content-Disposition": "attachment; filename=qpcr_report.pdf"},
    )
