#!/usr/bin/env python3
"""render_v6_figures.py — Wrapper & automated QA verifier for all 4 v6 publication figures."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
from src.eclinmed.v4_final.v4_common import find_rscript  # noqa: E402

R_RENDERER = Path(__file__).resolve().parent / "render_v6_figures.R"
EXPECTED_STEMS = [
    "Figure_1_Cohort_Flow_and_RiskSets_v6",
    "Figure_2_PreKRT_Trajectories_v6",
    "Figure_3_Stage3_Standardisation_and_Physiology_v6",
    "Figure_4_Stage3_Prediction_Calibration_and_Review_v6",
]
FORBIDDEN_PDF_TOKENS = (
    b"private_hospital_data",
    b"CSICU_300",
    b"atorvastatin",
    b"acetazolamide",
    b"Nature Communications",
    b"npj Digital Medicine",
    b"m_raw_all",
    b"m0_rt72",
    b"forensics",
)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine_v6"))
    args = ap.parse_args(argv)
    outdir = Path(args.outdir).resolve()
    master_json = outdir / "v6_master_numbers.json"
    fig_dir = outdir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    if not master_json.is_file():
        raise FileNotFoundError(f"Run build_v6_master_and_tables.py first: missing {master_json}")

    cmd = [find_rscript(), str(R_RENDERER), "--master-json", str(master_json), "--outdir", str(fig_dir)]
    rc = subprocess.run(cmd, cwd=REPO_ROOT, text=True, check=False).returncode
    if rc != 0:
        raise RuntimeError(f"render_v6_figures.R failed with exit code {rc}")

    qa_rows = []
    for stem in EXPECTED_STEMS:
        pdf_p = fig_dir / f"{stem}.pdf"
        png_p = fig_dir / f"{stem}.png"
        if not pdf_p.is_file() or pdf_p.stat().st_size < 10_000:
            raise RuntimeError(f"Missing or empty PDF: {pdf_p}")
        if not png_p.is_file() or png_p.stat().st_size < 20_000:
            raise RuntimeError(f"Missing or empty PNG: {png_p}")
        raw_pdf = pdf_p.read_bytes()
        hits = [tok.decode() for tok in FORBIDDEN_PDF_TOKENS if tok.lower() in raw_pdf.lower()]
        if hits:
            raise AssertionError(f"Forbidden tokens found in {pdf_p.name}: {hits}")
        qa_rows.append({
            "stem": stem,
            "pdf_bytes": pdf_p.stat().st_size,
            "png_bytes": png_p.stat().st_size,
            "forbidden_hits": hits,
            "pass": True,
        })

    qa = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_figures": len(qa_rows),
        "all_figures_pass": all(r["pass"] for r in qa_rows),
        "figures": qa_rows,
    }
    (outdir / "_v6_figures_qa.json").write_text(json.dumps(qa, indent=2), encoding="utf-8")
    print(f"[v6-Fig-QA] ALL {len(qa_rows)}/4 FIGURES PASSED PDF+PNG & ZERO-JARGON CHECKS -> {fig_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
