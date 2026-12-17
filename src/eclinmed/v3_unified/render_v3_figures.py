#!/usr/bin/env python3
"""render_v3_figures.py

Stage B-1 (Tasks 2 & 3) — Wrapper to render the 4 v3 publication-grade figures
via `render_v3_figures.R` and emit the unified automated QA & privacy verification
report `submission_eclinicalmedicine_v3/v3_stage_b1_qa.json`.

Usage:
  .venv/bin/python src/eclinmed/v3_unified/render_v3_figures.py
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import openpyxl

REPO_ROOT = Path(__file__).resolve().parents[3]
R_SCRIPT = Path(__file__).resolve().parent / "render_v3_figures.R"

EXPECTED_FIG_STEMS = [
    "Figure_1_Cohort_Flow_and_Timeline_v3",
    "Figure_2_Trajectories_Ablation_and_Drift_v3",
    "Figure_3_KDIGO72_Physiology_and_KRT_v3",
    "Figure_4_Strict48_FairEval_and_CenterCal_v3",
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
)


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found")
    return found


def scan_forbidden_in_dir(root: Path) -> list[dict[str, str]]:
    hits: list[dict[str, str]] = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.name.startswith("_"):
            continue
        suf = p.suffix.lower()
        if suf in (".json", ".csv", ".txt", ".md"):
            txt = p.read_text(encoding="utf-8", errors="ignore")
            for tok in FORBIDDEN_TOKENS:
                if tok.lower() in txt.lower():
                    hits.append({"file": str(p.relative_to(root)), "token": tok})
        elif suf == ".xlsx":
            wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
            for sname in wb.sheetnames:
                ws = wb[sname]
                for r in ws.iter_rows(values_only=True):
                    line = " ".join(str(v) for v in r if v is not None)
                    for tok in FORBIDDEN_TOKENS:
                        if tok.lower() in line.lower():
                            hits.append({"file": f"{p.relative_to(root)}::{sname}", "token": tok})
            wb.close()
        elif suf == ".pdf":
            raw = p.read_bytes().decode("latin-1", errors="ignore")
            for tok in FORBIDDEN_TOKENS[:4]:
                if tok.lower() in raw.lower():
                    hits.append({"file": str(p.relative_to(root)), "token": tok})
    return hits


def scan_us_small_cells_in_master(master: dict[str, Any]) -> list[tuple[str, int]]:
    """Verify zero unmasked 1-9 integer counts in MIMIC/eICU `*_masked` keys of v3_master_numbers.json."""
    bad: list[tuple[str, int]] = []

    def _walk(node: Any, path: str, in_renji: bool) -> None:
        if isinstance(node, dict):
            for k, v in node.items():
                kl = k.lower()
                renji_here = in_renji or ("renji" in kl) or ("csicu" in kl)
                p_next = f"{path}.{k}" if path else k
                if (not renji_here) and ("_masked" in kl) and isinstance(v, int) and (0 < v < 10):
                    bad.append((p_next, v))
                _walk(v, p_next, renji_here)
        elif isinstance(node, list):
            for i, el in enumerate(node):
                _walk(el, f"{path}[{i}]", in_renji)

    _walk(master, "", False)
    return bad


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine_v3"))
    args = ap.parse_args(argv)

    outdir = Path(args.outdir).resolve()
    master_json = outdir / "v3_master_numbers.json"
    partial_qa_path = outdir / "_tables_qa_partial.json"
    qa_out = outdir / "v3_stage_b1_qa.json"
    fig_dir = outdir / "figures"

    if not master_json.is_file() or (not partial_qa_path.is_file() and not qa_out.is_file()):
        raise FileNotFoundError("Run build_v3_master_and_tables.py before render_v3_figures.py.")

    cmd = [find_rscript(), str(R_SCRIPT), "--master-json", str(master_json), "--outdir", str(fig_dir)]
    print(f"[v3-Fig-Wrap] Running {R_SCRIPT.name}...")
    res = subprocess.run(cmd, cwd=REPO_ROOT, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"render_v3_figures.R failed with exit code {res.returncode}")

    # Verify all 4 PDFs + 4 PNGs exist with healthy file sizes
    fig_checks: list[dict[str, Any]] = []
    all_figs_ok = True
    for stem in EXPECTED_FIG_STEMS:
        pdf_p = fig_dir / f"{stem}.pdf"
        png_p = fig_dir / f"{stem}.png"
        pdf_b = pdf_p.stat().st_size if pdf_p.is_file() else 0
        png_b = png_p.stat().st_size if png_p.is_file() else 0
        ok = (pdf_b > 5_000) and (png_b > 50_000)
        if not ok:
            all_figs_ok = False
        fig_checks.append({
            "figure": stem,
            "pdf_exists": pdf_p.is_file(),
            "pdf_bytes": pdf_b,
            "png_exists": png_p.is_file(),
            "png_bytes": png_b,
            "healthy_pass": ok,
        })

    if partial_qa_path.is_file():
        partial_qa = json.loads(partial_qa_path.read_text(encoding="utf-8"))
        zero_silent_ok = bool(partial_qa["zero_silent_fallback_verified"])
        leak_inv_ok = bool(partial_qa["v3_03_leakage_invariance_test_pass"])
        v3_04_priv_ok = (partial_qa["v3_04_privacy_audit_status"] == "PASS")
    else:
        prev_qa = json.loads(qa_out.read_text(encoding="utf-8"))
        partial_qa = {
            "master_json": prev_qa["master_json"],
            "supplementary_tables_xlsx": prev_qa["supplementary_tables_xlsx"],
            "source_data_xlsx": prev_qa["source_data_xlsx"],
        }
        zero_silent_ok = bool(prev_qa["gates"]["zero_silent_fallback_verified"])
        leak_inv_ok = bool(prev_qa["gates"]["v3_03_leakage_invariance_test_pass"])
        v3_04_priv_ok = bool(prev_qa["gates"]["v3_04_privacy_audit_pass"])

    master = json.loads(master_json.read_text(encoding="utf-8"))
    forbidden_hits = scan_forbidden_in_dir(outdir)
    us_small_hits = scan_us_small_cells_in_master(master)

    supp_ok = (
        partial_qa["supplementary_tables_xlsx"]["n_sheets"] == 10
        and all(s["non_empty_pass"] for s in partial_qa["supplementary_tables_xlsx"]["sheets"])
    )
    src_ok = (
        partial_qa["source_data_xlsx"]["n_sheets"] == 4
        and all(s["non_empty_pass"] for s in partial_qa["source_data_xlsx"]["sheets"])
    )
    priv_ok = (len(forbidden_hits) == 0) and (len(us_small_hits) == 0) and v3_04_priv_ok
    overall = "PASS" if (all_figs_ok and supp_ok and src_ok and priv_ok and zero_silent_ok and leak_inv_ok) else "FAIL"

    qa_final = {
        "qa_report_id": "v3_stage_b1_qa",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "overall_status": overall,
        "gates": {
            "zero_silent_fallback_verified": zero_silent_ok,
            "v3_03_leakage_invariance_test_pass": leak_inv_ok,
            "v3_04_privacy_audit_pass": v3_04_priv_ok,
            "supplementary_10_sheets_all_nonempty": supp_ok,
            "source_data_4_sheets_all_nonempty": src_ok,
            "all_4_figures_pdf_and_png_healthy": all_figs_ok,
            "global_privacy_and_dua_small_cell_pass": priv_ok,
        },
        "master_json": partial_qa["master_json"],
        "supplementary_tables_xlsx": partial_qa["supplementary_tables_xlsx"],
        "source_data_xlsx": partial_qa["source_data_xlsx"],
        "figures": fig_checks,
        "privacy_and_scope_scan": {
            "forbidden_token_hits": forbidden_hits,
            "unmasked_us_small_cell_hits": [{"path": p, "value": v} for p, v in us_small_hits],
        },
    }

    qa_out.write_text(json.dumps(qa_final, indent=2, ensure_ascii=False), encoding="utf-8")
    partial_qa_path.unlink(missing_ok=True)
    print(f"[v3-Fig-Wrap] QA overall_status={overall} -> {qa_out}")
    if overall != "PASS":
        raise RuntimeError(f"Stage B-1 QA FAILED! Inspect {qa_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
