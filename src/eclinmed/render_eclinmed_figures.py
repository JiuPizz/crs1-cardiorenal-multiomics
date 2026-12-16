#!/usr/bin/env python3
"""CLI entrypoint for rendering the 4 publication-grade eClinicalMedicine figures.

Dispatches cleanly to the project's ggplot2 + patchwork vector rendering engine
(`src/eclinmed/render_eclinmed_figures.R`), producing both vector PDF and 300 dpi
PNG in `submission_eclinicalmedicine/figures/` from `eclinmed_master_numbers.json`.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
R_RENDERER = REPO_ROOT / "src" / "eclinmed" / "render_eclinmed_figures.R"


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found.")
    return found


def main() -> int:
    ap = argparse.ArgumentParser(description="Render 4 eClinicalMedicine publication figures (PDF + 300 dpi PNG).")
    ap.add_argument("--master-json", default=str(REPO_ROOT / "submission_eclinicalmedicine" / "eclinmed_master_numbers.json"))
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine" / "figures"))
    args = ap.parse_args()

    cmd = [
        find_rscript(),
        str(R_RENDERER),
        "--master-json", str(Path(args.master_json).resolve()),
        "--outdir", str(Path(args.outdir).resolve()),
    ]
    res = subprocess.run(cmd, check=False)
    return res.returncode


if __name__ == "__main__":
    raise SystemExit(main())
