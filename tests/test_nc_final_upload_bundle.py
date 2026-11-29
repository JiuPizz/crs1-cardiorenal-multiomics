"""Automated verification suite for `NC_Final_Upload_Bundle/` (Nature Communications final submission bundle)."""

from __future__ import annotations

import json
from pathlib import Path
import re

from docx import Document
from docx.oxml.ns import qn
import openpyxl
from pypdf import PdfReader
import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
BUNDLE_ROOT = PROJECT_ROOT / "NC_Final_Upload_Bundle"

pytestmark = pytest.mark.skipif(
    not BUNDLE_ROOT.exists(),
    reason="NC_Final_Upload_Bundle/ is absent in standalone credential-free mock clone.",
)


def test_bundle_inventory_and_dua_zero_violation_certificate() -> None:
    cert_path = BUNDLE_ROOT / "Upload_Bundle_Manifest_and_DUA_Audit.json"
    assert cert_path.is_file()
    cert = json.loads(cert_path.read_text(encoding="utf-8"))
    assert cert["overall_status"] == "PASS", f"Audit violations: {cert['violations']}"
    assert cert["violations_count"] == 0
    assert cert["bundle_files_count"] == 12

    expected_files = [
        "Main_Manuscript_NC.docx",
        "Cover_Letter_NC.docx",
        "Supplementary_Information.pdf",
        "Supplementary_Data_1_to_8.xlsx",
        "Source_Data.xlsx",
        "Figure_1.pdf",
        "Figure_2.pdf",
        "Figure_3.pdf",
        "Figure_4.pdf",
        "Figure_5.pdf",
        "Figure_6.pdf",
        "Figure_7.pdf",
    ]
    for fn in expected_files:
        p = BUNDLE_ROOT / fn
        assert p.is_file() and p.stat().st_size > 5_000, f"Missing or undersized bundle file: {fn}"


def test_main_manuscript_and_cover_letter_docx_formatting_and_three_line_tables() -> None:
    ms_doc = Document(str(BUNDLE_ROOT / "Main_Manuscript_NC.docx"))
    cl_doc = Document(str(BUNDLE_ROOT / "Cover_Letter_NC.docx"))

    # Verify Times New Roman 11pt & 1.5 line spacing on Normal style and body paragraphs
    for d in (ms_doc, cl_doc):
        normal = d.styles["Normal"]
        assert normal.font.name == "Times New Roman"
        assert round(normal.font.size.pt, 1) == 11.0
        assert round(float(normal.paragraph_format.line_spacing), 2) == 1.5

    ms_text = "\n".join(p.text for p in ms_doc.paragraphs)
    assert "Abstract" in ms_text
    assert "Introduction" in ms_text
    assert "Results" in ms_text
    assert "Discussion" in ms_text
    assert "Methods" in ms_text
    assert "References" in ms_text
    assert "Figure Legends" in ms_text

    # Verify Abstract word count <= 150 words
    paras = [p.text.strip() for p in ms_doc.paragraphs if p.text.strip()]
    abs_idx = paras.index("Abstract")
    abs_body = paras[abs_idx + 1]
    assert len(abs_body.split()) <= 150, f"Abstract exceeds 150 words ({len(abs_body.split())}): {abs_body}"

    # References [1] through [36] present
    for k in range(1, 37):
        assert f"[{k}]" in ms_text, f"Missing Reference [{k}]"

    # Mandatory Source Data sentence in all 7 Figure Legends (+ Data availability)
    mandatory = "Source data are provided as a Source Data file."
    assert ms_text.count(mandatory) >= 7

    # Strict NC nomenclature (no Figure S1 / Table S1) and synchronized 12-word title & 1-decimal percentages
    assert not re.search(r"\b(?:Figure|Fig\.|Table)\s+S[1-9]\b", ms_text)
    assert "Dynamic cardiorenal subphenotyping and multi-omics triangulation in acute heart failure and shock" in ms_text
    assert "Lei Zhao" in ms_text
    assert "86.5%" in ms_text and "86.6%" not in ms_text
    for pct_str in ("58.7%", "65.4%", "56.5%", "56.8%"):
        assert pct_str in ms_text, f"Missing exact hemodynamic percentage {pct_str} in Main_Manuscript_NC.docx"
    assert "centered near zero" not in ms_text and "clustered near zero" not in ms_text
    assert "ION449" not in ms_text and "LPGN-101" not in ms_text and "Lipisense (A24110He)" in ms_text
    assert "at risk for CRS-1" in ms_text
    assert "Lin, J." in ms_text and "Rasooly, D." in ms_text
    assert "pharmacovigilance" in ms_text.lower()
    assert "Supplementary Fig. 1" in ms_text and "Supplementary Fig. 2" in ms_text and "Supplementary Fig. 3" not in ms_text
    assert "Fig. 7" in ms_text and "Figure 7 |" in ms_text
    assert "Supplementary Data 1" in ms_text and "Supplementary Data 8" in ms_text
    assert "absence of colocalization" not in ms_text and "limited colocalization support" in ms_text
    assert "strict hepatocyte-restricted" not in ms_text and "liver-enriched transcription consistent with hepatocyte origin" in ms_text
    assert "is consistent with residual healthy-initiator" in ms_text
    cl_text = "\n".join(p.text for p in cl_doc.paragraphs)
    assert "natriures" not in ms_text.lower() and "natriures" not in cl_text.lower()
    assert "post-initiation diuresis (subsequent urine output)" in cl_text

    # Verify dynamic Supplementary_Data_8 q-value alignment in Results & Figure 6 Legend
    for q_tok in (
        "q = 0.071",
        "q = 0.100",
        "q = 0.112",
        "q = 0.126",
        "q = 0.166",
        "q = 0.251",
        "q = 0.285",
        "q = 0.314",
        "q = 0.012",
        "q = 0.049",
    ):
        assert q_tok in ms_text, f"Missing S8-synchronized FDR token {q_tok} in Main_Manuscript_NC.docx"

    # 1. Verify all Level-2 subheadings (bold + italic 11pt) are <= 60 chars, zero commas/punctuation, + Sex and gender
    h2_titles = [
        p.text.strip()
        for p in ms_doc.paragraphs
        if p.text.strip()
        and not p.text.strip().startswith("Running title:")
        and not p.text.strip().startswith("Display items:")
        and len(p.runs) == 1
        and bool(p.runs[0].bold)
        and bool(p.runs[0].italic)
    ]
    expected_results_h2 = [
        "Dual-ICU cohorts and dynamic 72-hour subphenotypes",
        "Landmark competing-risk prognosis and early prediction",
        "Target trial emulation and statin bias evaluation",
        "Genetic evaluation of HMGCR across cardiorenal traits",
        "Proteome-wide Mendelian randomization and colocalization",
        "Systemic tissue origin and donor-level receptor mapping",
    ]
    assert h2_titles[:6] == expected_results_h2
    assert "Sex and gender considerations" in h2_titles
    assert len(h2_titles) == 15
    for h in h2_titles:
        assert len(h) <= 60 and "," not in h and not any(ch in h for ch in ",.;:?!()/"), f"Invalid H2 subheading: {h!r}"

    # 2. Verify strict first-appearance citation numbering [1]..[36] in main text before References
    cite_re = re.compile(r"\[(\d+(?:\s*[,\-–]\s*\d+)*)\]")
    seen_cites: list[int] = []
    for p in ms_doc.paragraphs:
        if p.text.strip() == "References":
            break
        for m in cite_re.finditer(p.text):
            for tok in m.group(1).split(","):
                t = tok.strip()
                if "–" in t or "-" in t:
                    sep = "–" if "–" in t else "-"
                    pieces = [x.strip() for x in t.split(sep)]
                    if len(pieces) == 2 and pieces[0].isdigit() and pieces[1].isdigit() and 1 <= int(pieces[0]) <= int(pieces[1]) <= 36:
                        for n in range(int(pieces[0]), int(pieces[1]) + 1):
                            if n not in seen_cites:
                                seen_cites.append(n)
                elif t.isdigit() and 1 <= int(t) <= 36:
                    n = int(t)
                    if n not in seen_cites:
                        seen_cites.append(n)
    assert seen_cites == list(range(1, 37)), f"Out-of-order citations: {seen_cites}"

    # 3. Verify calibrated causal tone, exact covariates, and aligned numbers across prose + embedded tables
    all_tbl_text = "\n".join(cell.text for tbl in ms_doc.tables for row in tbl.rows for cell in row.cells)
    full_docx_blob = ms_text + "\n" + all_tbl_text
    for forbidden_phrase in (
        "refuted a causal renoprotective effect",
        "jointly refuted direct statin",
        "zero protective effect",
        "zero protection",
        "vanished completely",
        "was removed via active-comparator",
        "four prespecified internal checks",
        "Because ICU alive discharge",
        "< 6.0 GB disk ceiling",
        "765,348",
        "n = 2,373 and n = 950",
        "RR = 2.28",
        "METHOCARBAMOL",
        "POLMACOXIB",
        "| Auto:",
    ):
        assert forbidden_phrase not in full_docx_blob, f"Residual phrase/error still present: {forbidden_phrase!r}"

    for required_phrase in (
        "three prespecified internal checks",
        "Because alive hospital discharge competes with in-hospital death",
        "impaired fluid clearance",
        "age, sex, baseline non-dialysis CKD, admission non-renal SOFA",
        "baseline lactate, and lactate missingness indicator",
        "n = 427,465",
        "n = 5,463 among 72-h landmark survivors",
        "n = 3,544 among 72-h landmark survivors",
        "maximum weighted |SMD| = 0.028",
        "adjusted RR = 2.27 and 3.26",
        "n = 2,373 and n = 949",
        "4,787 male (55.6%) and 3,825 female (44.4%)",
        "4,928 male (53.5%) and 4,288 female (46.5%)",
        "Baseline non-dialysis CKD, n (%)",
        "Baseline SCr missing / unclassified (0-24h), n (%)",
        "Primary / cNRI P Value",
        "Golgi Membrane Endo-Mannosidase",
        "tractable small-molecule / biologic modulation",
        "Intracellular Kinase (Cytoplasm / Nucleus)",
        "Lipisense (A24110He)",
        "HF-concordant (eGFR platform-specific)",
    ):
        assert required_phrase in full_docx_blob, f"Missing required phrase/number: {required_phrase!r}"

    # Verify 3 embedded academic three-line tables (top & bottom single borders, insideV=none, Table 3 = 11 cols)
    assert len(ms_doc.tables) == 3
    assert len(ms_doc.tables[2].rows[0].cells) == 11
    expected_min_rows = [30, 25, 12]
    for idx, (tbl, min_r) in enumerate(zip(ms_doc.tables, expected_min_rows, strict=True), start=1):
        assert len(tbl.rows) >= min_r, f"Embedded Table {idx} too short: {len(tbl.rows)} rows"
        borders = tbl._tbl.tblPr.find(qn("w:tblBorders"))
        assert borders is not None, f"Table {idx} missing w:tblBorders"
        top_b = borders.find(qn("w:top"))
        bot_b = borders.find(qn("w:bottom"))
        inv_b = borders.find(qn("w:insideV"))
        inh_b = borders.find(qn("w:insideH"))
        assert top_b is not None and top_b.get(qn("w:val")) == "single"
        assert bot_b is not None and bot_b.get(qn("w:val")) == "single"
        assert inv_b is not None and inv_b.get(qn("w:val")) == "none"
        assert inh_b is not None and inh_b.get(qn("w:val")) == "none"


def test_supplementary_information_pdf_and_supplementary_data_xlsx() -> None:
    si_pdf = BUNDLE_ROOT / "Supplementary_Information.pdf"
    reader = PdfReader(str(si_pdf))
    assert len(reader.pages) >= 4
    full_pdf_text = re.sub(r"\s+", " ", "\n".join((pg.extract_text() or "") for pg in reader.pages))

    assert "Dynamic cardiorenal subphenotyping and multi-omics triangulation in acute heart failure and shock" in full_pdf_text
    assert "prior to active-comparator evaluation" in full_pdf_text
    assert "Lei Zhao" in full_pdf_text
    assert "Supplementary Figure 1" in full_pdf_text
    assert "Supplementary Figure 2" in full_pdf_text
    assert "Supplementary Figure 3" not in full_pdf_text
    assert "natriures" not in full_pdf_text.lower()
    assert "Description of Additional Supplementary Files" in full_pdf_text
    assert "differential heterogeneity calibration P = 0.22" in full_pdf_text
    assert "centered near zero" not in full_pdf_text
    for i in range(1, 9):
        assert f"Supplementary Data {i}" in full_pdf_text
    assert full_pdf_text.count("Source data are provided as a Source Data file.") >= 2
    assert not re.search(r"\b(?:Figure|Fig\.|Table)\s+S[1-9]\b", full_pdf_text)

    # Verify Supplementary_Data_1_to_8.xlsx sheet names and banner standardization
    sd_xlsx = BUNDLE_ROOT / "Supplementary_Data_1_to_8.xlsx"
    wb = openpyxl.load_workbook(sd_xlsx, read_only=True, data_only=True)
    assert wb.sheetnames == [f"Supplementary_Data_{i}" for i in range(1, 9)]
    for i, s_name in enumerate(wb.sheetnames, start=1):
        ws = wb[s_name]
        first_row = next(ws.iter_rows(min_row=1, max_row=1, values_only=True))
        assert str(first_row[0]).startswith(f"Supplementary Data {i}."), (
            f"Worksheet {s_name} banner was not updated: {first_row[0]}"
        )
    wb.close()


def test_bundle_three_way_title_parity_and_zero_legacy_terms() -> None:
    expected_title = (
        "Dynamic cardiorenal subphenotyping and multi-omics triangulation in acute heart failure and shock"
    )
    forbidden_re = re.compile(r"falsif|refut|natriuresis|ION449|LPGN-101", re.IGNORECASE)

    # (a) Exact 3-way title parity across Main_Manuscript_NC.docx, Cover_Letter_NC.docx, and Supplementary_Information.pdf
    ms_doc = Document(str(BUNDLE_ROOT / "Main_Manuscript_NC.docx"))
    ms_non_empty = [p.text.strip() for p in ms_doc.paragraphs if p.text.strip()]
    ms_title = ms_non_empty[0]

    cl_doc = Document(str(BUNDLE_ROOT / "Cover_Letter_NC.docx"))
    cl_full = "\n".join(p.text for p in cl_doc.paragraphs)
    m_cl = re.search(r'Article entitled "([^"]+)"', cl_full)
    assert m_cl is not None, "Could not locate quoted manuscript title in Cover_Letter_NC.docx"
    cl_title = m_cl.group(1)

    si_reader = PdfReader(str(BUNDLE_ROOT / "Supplementary_Information.pdf"))
    pg1_lines = [ln.strip() for ln in (si_reader.pages[0].extract_text() or "").splitlines() if ln.strip()]
    idx_banner = pg1_lines.index("Supplementary Information")
    idx_authors = next(i for i, ln in enumerate(pg1_lines) if ln.startswith("Authors:"))
    si_title = re.sub(r"\s+", " ", " ".join(pg1_lines[idx_banner + 1 : idx_authors])).strip()

    assert ms_title == cl_title == si_title == expected_title, (
        f"Title mismatch across bundle: ms={ms_title!r}, cl={cl_title!r}, si={si_title!r}"
    )

    # (b) Zero matches for `falsif|refut|natriuresis|ION449|LPGN-101` across all .docx, .pdf, and .xlsx files
    hits: list[str] = []

    for docx_name in ("Main_Manuscript_NC.docx", "Cover_Letter_NC.docx"):
        d_obj = Document(str(BUNDLE_ROOT / docx_name))
        blocks = [p.text for p in d_obj.paragraphs]
        for tbl in d_obj.tables:
            for row in tbl.rows:
                blocks.extend(cell.text for cell in row.cells)
        for m in forbidden_re.finditer("\n".join(blocks)):
            hits.append(f"{docx_name}: {m.group(0)!r}")

    pdf_files = [f"Figure_{i}.pdf" for i in range(1, 8)] + ["Supplementary_Information.pdf"]
    for pdf_name in pdf_files:
        reader = PdfReader(str(BUNDLE_ROOT / pdf_name))
        meta_blob = str(reader.metadata or "")
        for m in forbidden_re.finditer(meta_blob):
            hits.append(f"{pdf_name}[metadata]: {m.group(0)!r}")
        for pg_idx, pg in enumerate(reader.pages, start=1):
            pg_txt = pg.extract_text() or ""
            for m in forbidden_re.finditer(pg_txt):
                hits.append(f"{pdf_name}[p.{pg_idx}]: {m.group(0)!r}")

    for xlsx_name in ("Source_Data.xlsx", "Supplementary_Data_1_to_8.xlsx"):
        wb = openpyxl.load_workbook(BUNDLE_ROOT / xlsx_name, read_only=True, data_only=True)
        for s_name in wb.sheetnames:
            for m in forbidden_re.finditer(s_name):
                hits.append(f"{xlsx_name}[sheet={s_name}]: {m.group(0)!r}")
            ws = wb[s_name]
            for r_i, row_vals in enumerate(ws.iter_rows(values_only=True), start=1):
                for c_i, val in enumerate(row_vals, start=1):
                    if val is not None:
                        for m in forbidden_re.finditer(str(val)):
                            hits.append(f"{xlsx_name}::{s_name} R{r_i}C{c_i}: {m.group(0)!r}")
        wb.close()

    assert len(hits) == 0, f"Detected {len(hits)} residual legacy term match(es): {hits}"

    # Verify Figure 1 explicitly contains the updated Stage 1-2A evaluation card title
    fig1_txt = "\n".join((pg.extract_text() or "") for pg in PdfReader(str(BUNDLE_ROOT / "Figure_1.pdf")).pages)
    assert "HMGCR genetic statin evaluation" in fig1_txt

    # (c) Verify DUA & upload manifest status PASS with zero violations
    cert = json.loads((BUNDLE_ROOT / "Upload_Bundle_Manifest_and_DUA_Audit.json").read_text(encoding="utf-8"))
    assert cert["overall_status"] == "PASS"
    assert cert["violations_count"] == 0

