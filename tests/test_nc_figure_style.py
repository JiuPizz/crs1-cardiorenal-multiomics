"""Style, layout and clipping checks for the Nature Communications figure set (Figures 1-6, Supplementary Figures 1-2)."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import re

import numpy as np
from PIL import Image
import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PKG_ROOT = PROJECT_ROOT / "Manuscript_Tables_and_Figures"
R_SCRIPT = PROJECT_ROOT / "src" / "r" / "manuscript" / "render_nc_figures.R"
RENDER_LOG = PROJECT_ROOT / "outputs" / "figure_render_logs" / "render_nc_figures.log"

MASTER_PALETTE = {
    "#A9D18E", "#2F6B22",  # Class 1 / protective
    "#F6C09B", "#B8561B",  # Class 2 / early resolving
    "#FF6565", "#B91C1C",  # Class 3 / pathogenic
    "#B4C7E7", "#2B548E",  # MIMIC-IV / downregulated
    "#FBE5D6", "#A94E2E",  # eICU-CRD / Pillar I
    "#FFE699", "#9A6700",  # Highlight / sentinel
    "#FFF6DD", "#8C6D1F",  # Multi-omics Pillar II
    "#F2F2F2", "#52606D",  # Neutral / healthy reference
}
AUXILIARY = {"#1E293B", "#334155", "#E2E8F0", "#F8FAFC", "#FFFFFF"}

EXPECTED_PX = {
    "02_Main_Figures/Figure_1_Study_Overview_and_CONSORT_Flow.png": (8400, 5400),
    "02_Main_Figures/Figure_2_72h_Cardiorenal_Trajectories_and_Landmark_CIF.png": (8400, 6120),
    "02_Main_Figures/Figure_3_Atorvastatin_TTE_NCO_and_Active_Comparator.png": (8400, 6840),
    "02_Main_Figures/Figure_4_HMGCR_Genetic_Falsification_and_Coloc.png": (8400, 4320),
    "02_Main_Figures/Figure_5_Proteome_Wide_MR_and_Regional_Coloc.png": (8400, 5760),
    "02_Main_Figures/Figure_6_GTEx_Origin_and_Heart_Kidney_scRNA_Receptor_Axis.png": (8400, 7200),
    "02_Main_Figures/Figure_7_Incremental_Value_Early_Prediction_and_CA_Bridge.png": (8400, 5280),
    "03_Supplementary_Materials/Figure_S1_Full_Period_Competing_Risk_CIF.png": (6900, 4440),
    "03_Supplementary_Materials/Figure_S2_Causal_Forest_CATE_Quantiles.png": (6900, 3480),
}


def _load_exporter():
    spec = importlib.util.spec_from_file_location("export_manuscript_package", PROJECT_ROOT / "src" / "python" / "export_manuscript_package.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_r_code_uses_only_master_palette_and_nc_conventions() -> None:
    exporter = _load_exporter()
    code = exporter.R_FIGURE_CODE
    assert code and code == R_SCRIPT.read_text(encoding="utf-8")

    hexes = {h.upper() for h in re.findall(r"#[0-9A-Fa-f]{6}\b", code)}
    stray = hexes - MASTER_PALETTE - AUXILIARY
    assert not stray, f"Colour literals outside the dual-tone master palette: {sorted(stray)}"
    assert MASTER_PALETTE <= hexes, "Every master palette colour should be declared in the renderer"

    assert "theme_bw(" not in code
    assert "theme_nc_clean" in code
    assert re.search(r'tag_levels\s*=\s*if \(tags\) "a"', code)
    assert not re.search(r"(?<![.\w])(sub)?title\s*=", code), "In-figure titles/subtitles must be removed"
    assert all(ord(ch) < 128 for ch in code), "Renderer must be ASCII-only for clean PDF font encoding"


@pytest.mark.skipif(not PKG_ROOT.exists(), reason="Manuscript_Tables_and_Figures/ absent in mock clone")
def test_figure_canvas_dpi_and_zero_edge_clipping() -> None:
    exporter = _load_exporter()
    for rel, (w_exp, h_exp) in EXPECTED_PX.items():
        png = PKG_ROOT / rel
        pdf = png.with_suffix(".pdf")
        assert png.is_file() and pdf.is_file(), f"Missing {rel}"
        assert pdf.read_bytes()[:5] == b"%PDF-"
        w_px, h_px, dpi = exporter.inspect_png_dimensions_and_dpi(png)
        assert (w_px, h_px) == (w_exp, h_exp), f"{rel}: {w_px}x{h_px} != {w_exp}x{h_exp}"
        assert dpi >= 595

        arr = np.asarray(Image.open(png).convert("RGB"))
        band_x = max(4, int(round(w_px * 0.004)))
        band_y = max(4, int(round(h_px * 0.004)))
        edges = np.concatenate([
            arr[:band_y].reshape(-1, 3), arr[-band_y:].reshape(-1, 3),
            arr[:, :band_x].reshape(-1, 3), arr[:, -band_x:].reshape(-1, 3),
        ])
        assert edges.min() >= 250, f"{rel}: ink touches the canvas edge (possible clipped text)"


@pytest.mark.skipif(not RENDER_LOG.exists(), reason="Figure render log not generated yet")
def test_render_log_has_no_dropped_data_or_font_warnings() -> None:
    log = RENDER_LOG.read_text(encoding="utf-8")
    assert log.startswith("exit_code=0")
    for pat in (r"Removed \d+ rows", r"font family", r"conversion failure", r"not found in PostScript font database"):
        assert not re.search(pat, log, flags=re.IGNORECASE), f"Render log contains warning matching '{pat}'"
