#!/usr/bin/env python3
"""render_v5_figures.py — Wrapper for render_v5_figures.R + figure & forbidden-token QA."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
R_SCRIPT = Path(__file__).resolve().parent / "render_v5_figures.R"

EXPECTED_FIG_STEMS = [
    "Figure_1_Cohort_Flow_and_RiskSets_v5",
    "Figure_2_PreKRT_Trajectories_v5",
    "Figure_3_Stage3_Pathways_and_Physiology_v5",
    "Figure_4_Benchmarks_Calibration_and_48h_v5",
]

FORBIDDEN_TOKENS = (
    "/Users/z/Desktop/private_hospital_data",
    "private_hospital_data",
    "CSICU_300_CRS1_Dataset",
    "CSICU_300",
    "atorvastatin",
    "acetazolamide",
    "Nature Communications",
    "npj Digital Medicine",
    "zero-leakage",
    "pure-frozen",
    "fair comparator",
    "spontaneous recovery",
    "9-variable benchmark",
    "stable/low-risk",
    "stable / low-risk",
    "persistent stage 3",
    "100% 6-window",
    "center-level",
)


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found")
    return found


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine_v5"))
    args = ap.parse_args(argv)
    outdir = Path(args.outdir).resolve()
    master = outdir / "v5_master_numbers.json"
    fig_dir = outdir / "figures"
    if not master.is_file():
        raise FileNotFoundError(f"Run build_v5_master_and_tables.py first: {master}")

    cmd = [find_rscript(), str(R_SCRIPT), "--master-json", str(master), "--outdir", str(fig_dir)]
    rc = subprocess.run(cmd, cwd=REPO_ROOT, check=False).returncode
    if rc != 0:
        raise RuntimeError(f"render_v5_figures.R failed with exit code {rc}")

    fig_qa: list[dict[str, Any]] = []
    for stem in EXPECTED_FIG_STEMS:
        pdf_p = fig_dir / f"{stem}.pdf"
        png_p = fig_dir / f"{stem}.png"
        if not pdf_p.is_file() or pdf_p.stat().st_size < 10_000:
            raise AssertionError(f"Missing or tiny PDF: {pdf_p}")
        if not png_p.is_file() or png_p.stat().st_size < 30_000:
            raise AssertionError(f"Missing or tiny PNG: {png_p}")
        raw_pdf = pdf_p.read_bytes().decode("latin-1", errors="ignore").lower()
        hits = [t for t in FORBIDDEN_TOKENS if t.lower() in raw_pdf]
        if hits:
            raise AssertionError(f"Forbidden token(s) in {pdf_p.name}: {hits}")
        fig_qa.append({"stem": stem, "pdf_bytes": pdf_p.stat().st_size, "png_bytes": png_p.stat().st_size, "forbidden_hits": 0})

    qa_out = outdir / "_v5_figures_qa.json"
    qa_out.write_text(json.dumps({
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_figures": len(fig_qa),
        "all_figures_pass": True,
        "figures": fig_qa,
    }, indent=2), encoding="utf-8")
    print(f"[v5-Fig] All 4 PDF+PNG figures rendered & scanned -> {fig_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
