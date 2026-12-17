"""Word (.docx), Decimal(ROUND_HALF_UP), and Vancouver sequential renumbering utilities
for `build_v4_manuscript_and_pack.py`."""

from __future__ import annotations

import hashlib
import json
import re
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from typing import Any

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Cm, Pt, RGBColor


def load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Required JSON not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def req(obj: Any, *keys: str) -> Any:
    cur = obj
    trail: list[str] = []
    for k in keys:
        trail.append(str(k))
        if not isinstance(cur, dict) or k not in cur:
            raise KeyError(f"Missing required key: {' -> '.join(trail)}")
        cur = cur[k]
    return cur


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def round_hu(val: float, nd: int) -> Decimal:
    q = Decimal("1") if nd == 0 else Decimal("1." + "0" * nd)
    return Decimal(str(float(val))).quantize(q, rounding=ROUND_HALF_UP)


def fmt_num(val: float, nd: int = 2, comma: bool = False, signed: bool = False) -> str:
    d = round_hu(float(val), nd)
    if d == 0:
        d = Decimal("0") if nd == 0 else Decimal("0." + "0" * nd)
    s = f"{abs(d):,.{nd}f}" if comma else f"{abs(d):.{nd}f}"
    if d < 0:
        return f"-{s}"
    if signed and d > 0:
        return f"+{s}"
    return s


def f0(val: float, comma: bool = False, signed: bool = False) -> str:
    return fmt_num(val, 0, comma, signed)


def f1(val: float, comma: bool = False, signed: bool = False) -> str:
    return fmt_num(val, 1, comma, signed)


def f2(val: float, comma: bool = False, signed: bool = False) -> str:
    return fmt_num(val, 2, comma, signed)


def f3(val: float, comma: bool = False, signed: bool = False) -> str:
    return fmt_num(val, 3, comma, signed)


def f4(val: float, comma: bool = False, signed: bool = False) -> str:
    return fmt_num(val, 4, comma, signed)


def fmt_int(v: Any) -> str:
    if isinstance(v, str):
        if v.startswith("<"):
            return v
        return f"{int(round_hu(float(v.replace(',', '')), 0)):,}"
    return f"{int(round_hu(float(v), 0)):,}"


def fmt_p(p: Any) -> str:
    if p is None or p == "":
        return "NA"
    pv = min(1.0, float(p))
    if pv < 0.001:
        return "<0.001"
    return f"{round_hu(pv, 3)}"


def fmt_ci(est: Any, lo: Any, hi: Any, nd: int = 2, signed: bool = False, sep: str = "–") -> str:
    if est is None:
        return "Not estimable"
    e_s = fmt_num(est, nd, signed=signed)
    if lo is None or hi is None:
        return e_s
    return f"{e_s} ({fmt_num(lo, nd, signed=signed)}{sep}{fmt_num(hi, nd, signed=signed)})"


def fmt_ci_to(est: Any, lo: Any, hi: Any, nd: int = 2, signed: bool = False) -> str:
    if est is None:
        return "Not estimable"
    e_s = fmt_num(est, nd, signed=signed)
    if lo is None or hi is None:
        return e_s
    return f"{e_s} ({fmt_num(lo, nd, signed=signed)} to {fmt_num(hi, nd, signed=signed)})"


def fmt_med_iqr_obj(obj: dict[str, Any], nd: int = 1, multiline: bool = False) -> str:
    m = fmt_num(obj["median"], nd=nd, comma=True)
    q1 = fmt_num(obj["q25"], nd=nd, comma=True)
    q3 = fmt_num(obj["q75"], nd=nd, comma=True)
    return f"{m}\n[{q1}, {q3}]" if multiline else f"{m} [{q1}, {q3}]"


def reformat_med_iqr(s: str, nd: int = 1, multiline: bool = False) -> str:
    sc = str(s).replace("·", ".").strip()
    m = re.match(
        r"^\s*(-?\d+(?:,\d+)*(?:\.\d+)?)\s*\[\s*(-?\d+(?:,\d+)*(?:\.\d+)?)\s*,\s*(-?\d+(?:,\d+)*(?:\.\d+)?)\s*\]\s*$",
        sc,
    )
    if not m:
        return sc
    med = fmt_num(float(m.group(1).replace(",", "")), nd=nd, comma=True)
    q1 = fmt_num(float(m.group(2).replace(",", "")), nd=nd, comma=True)
    q3 = fmt_num(float(m.group(3).replace(",", "")), nd=nd, comma=True)
    return f"{med}\n[{q1}, {q3}]" if multiline else f"{med} [{q1}, {q3}]"


def reformat_npct(s: str, multiline: bool = False) -> str:
    sc = str(s).replace("·", ".").strip()
    m = re.match(r"^(<?\d+(?:,\d+)*)\s*\(\s*([0-9.]+)%\s*\)$", sc)
    if not m:
        return sc
    c_raw, pct = m.group(1), f1(float(m.group(2)))
    c_fmt = c_raw if c_raw.startswith("<") else f"{int(c_raw.replace(',', '')):,}"
    return f"{c_fmt}\n({pct}%)" if multiline else f"{c_fmt} ({pct}%)"


def count_words(text: str) -> int:
    return len(re.sub(r"\^\{[^}]+\}", "", text).split())


# ---- Vancouver automatic sequential renumbering -----------------------------
def expand_citation_ordered(tok: str) -> list[int]:
    out: list[int] = []
    for part in tok.split(","):
        part = part.strip()
        if not part:
            continue
        if "–" in part or "-" in part:
            a, b = re.split(r"[–-]", part, maxsplit=1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def compress_citation_nums(nums: list[int]) -> str:
    uniq = sorted(set(nums))
    if not uniq:
        return ""
    parts: list[str] = []
    start = prev = uniq[0]
    for n in uniq[1:]:
        if n == prev + 1:
            prev = n
        else:
            parts.append(f"{start}–{prev}" if prev - start >= 2 else (f"{start},{prev}" if prev == start + 1 else str(start)))
            start = prev = n
    parts.append(f"{start}–{prev}" if prev - start >= 2 else (f"{start},{prev}" if prev == start + 1 else str(start)))
    return ",".join(parts)


def apply_vancouver_renumbering(
    intro_paras: list[str],
    methods_subsections: list[tuple[str, list[str]]],
    results_subsections: list[tuple[str, list[str]]],
    discussion_paras: list[str],
    ric_sections: list[tuple[str, str]],
    verified_refs: list[dict[str, Any]],
) -> tuple[
    list[str],
    list[tuple[str, list[str]]],
    list[tuple[str, list[str]]],
    list[str],
    list[tuple[str, str]],
    list[dict[str, Any]],
    dict[int, int],
]:
    cit_re = re.compile(r"\^\{(\d+(?:[,–-]\d+)*)\}")
    old_to_new: dict[int, int] = {}
    ordered_main: list[str] = list(intro_paras)
    for _, ps in methods_subsections:
        ordered_main.extend(ps)
    for _, ps in results_subsections:
        ordered_main.extend(ps)
    ordered_main.extend(discussion_paras)

    for txt in ordered_main:
        for m in cit_re.finditer(txt):
            for old_n in expand_citation_ordered(m.group(1)):
                if old_n not in old_to_new:
                    old_to_new[old_n] = len(old_to_new) + 1

    expected_old = {int(r["num"]) for r in verified_refs}
    if set(old_to_new.keys()) != expected_old:
        missing = sorted(expected_old - set(old_to_new.keys()))
        extra = sorted(set(old_to_new.keys()) - expected_old)
        raise RuntimeError(f"Vancouver renumbering mismatch! Missing in main text: {missing}; extra: {extra}")

    def remap(s: str) -> str:
        return cit_re.sub(lambda m: "^{" + compress_citation_nums([old_to_new[n] for n in expand_citation_ordered(m.group(1))]) + "}", s)

    ref_by_old = {int(r["num"]): dict(r) for r in verified_refs}
    new_refs: list[dict[str, Any]] = []
    for old_n, new_n in sorted(old_to_new.items(), key=lambda kv: kv[1]):
        rec = ref_by_old[old_n]
        rec["orig_num"] = old_n
        rec["num"] = new_n
        new_refs.append(rec)

    return (
        [remap(p) for p in intro_paras],
        [(h, [remap(p) for p in ps]) for h, ps in methods_subsections],
        [(h, [remap(p) for p in ps]) for h, ps in results_subsections],
        [remap(p) for p in discussion_paras],
        [(h, remap(b)) for h, b in ric_sections],
        new_refs,
        old_to_new,
    )


# ---- Word document XML / styling helpers (Portrait A4, ZERO header) ---------
def clear_all_headers(section) -> None:
    section.different_first_page_header_footer = False
    for hdr in (section.header, section.first_page_header, section.even_page_header):
        hdr.is_linked_to_previous = False
        for p in hdr.paragraphs:
            p.text = ""
            pPr = p._p.find(qn("w:pPr"))
            if pPr is not None:
                pBdr = pPr.find(qn("w:pBdr"))
                if pBdr is not None:
                    pPr.remove(pBdr)


def add_page_number_footer(section) -> None:
    footer = section.footer
    footer.is_linked_to_previous = False
    p = footer.paragraphs[0]
    p.text = ""
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r1 = p.add_run("Page ")
    r1.font.name = "Calibri"
    r1.font.size = Pt(9.5)
    r1.font.color.rgb = RGBColor(0x55, 0x55, 0x55)
    p._p.append(parse_xml(r'<w:fldSimple %s w:instr="PAGE"/>' % nsdecls("w")))


def setup_portrait_a4(doc: Document) -> None:
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.PORTRAIT
    sec.page_width = Cm(21.0)
    sec.page_height = Cm(29.7)
    sec.top_margin = Cm(2.54)
    sec.bottom_margin = Cm(2.54)
    sec.left_margin = Cm(2.54)
    sec.right_margin = Cm(2.54)
    clear_all_headers(sec)
    add_page_number_footer(sec)


def set_cell_shading(cell, hex_color: str) -> None:
    cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{hex_color}"/>'))


def set_cell_margins(cell, top=46, bottom=46, left=50, right=50) -> None:
    tcMar = OxmlElement("w:tcMar")
    for m, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        n = OxmlElement(f"w:{m}")
        n.set(qn("w:w"), str(val))
        n.set(qn("w:type"), "dxa")
        tcMar.append(n)
    cell._tc.get_or_add_tcPr().append(tcMar)


def set_cell_borders(cell, top=None, bottom=None, left=None, right=None) -> None:
    tcBorders = OxmlElement("w:tcBorders")
    for side, spec in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        b = OxmlElement(f"w:{side}")
        if spec is None:
            b.set(qn("w:val"), "nil")
        else:
            b.set(qn("w:val"), spec[0])
            b.set(qn("w:sz"), str(spec[1]))
            b.set(qn("w:space"), "0")
            b.set(qn("w:color"), spec[2])
        tcBorders.append(b)
    cell._tc.get_or_add_tcPr().append(tcBorders)


def set_row_cant_split(row) -> None:
    row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))


def set_row_header(row) -> None:
    row._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))


def add_rich_runs(p, text: str, font_size: float = 11.0, color: RGBColor = RGBColor(0x11, 0x11, 0x11), italic: bool = False, bold: bool = False) -> None:
    pos = 0
    for m in re.finditer(r"\^\{([^}]+)\}", text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()])
            r.font.name = "Calibri"
            r.font.size = Pt(font_size)
            r.font.italic = italic
            r.font.bold = bold
            r.font.color.rgb = color
        rs = p.add_run(m.group(1))
        rs.font.name = "Calibri"
        rs.font.size = Pt(font_size)
        rs.font.italic = italic
        rs.font.bold = bold
        rs.font.superscript = True
        rs.font.color.rgb = color
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        r.font.name = "Calibri"
        r.font.size = Pt(font_size)
        r.font.italic = italic
        r.font.bold = bold
        r.font.color.rgb = color


def add_heading_1(doc: Document, title: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(12)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(title)
    r.font.name = "Calibri"
    r.font.size = Pt(13)
    r.font.bold = True
    r.font.color.rgb = RGBColor(0x14, 0x36, 0x5D)


def add_heading_2(doc: Document, title: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(8)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(title)
    r.font.name = "Calibri"
    r.font.size = Pt(11.5)
    r.font.bold = True
    r.font.color.rgb = RGBColor(0x1F, 0x4E, 0x79)


def add_body_p(doc: Document, text: str, bold_prefix: str = "", space_after: float = 5.0, line_spacing: float = 1.45, font_size: float = 11.0, color: RGBColor = RGBColor(0x11, 0x11, 0x11)) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line_spacing
    if bold_prefix:
        rb = p.add_run(bold_prefix)
        rb.font.name = "Calibri"
        rb.font.size = Pt(font_size)
        rb.font.bold = True
        rb.font.color.rgb = color
    add_rich_runs(p, text, font_size=font_size, color=color)


def add_research_in_context_panel(doc: Document, sections: list[tuple[str, str]]) -> None:
    tbl = doc.add_table(rows=1, cols=1)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    cell = tbl.cell(0, 0)
    cell.width = Cm(15.9)
    set_cell_shading(cell, "F3F6FA")
    set_cell_margins(cell, top=110, bottom=110, left=140, right=140)
    b_spec = ("single", 6, "1F4E79")
    set_cell_borders(cell, top=b_spec, bottom=b_spec, left=b_spec, right=b_spec)
    p0 = cell.paragraphs[0]
    p0.paragraph_format.space_before = Pt(0)
    p0.paragraph_format.space_after = Pt(5)
    r0 = p0.add_run("Panel: Research in context")
    r0.font.name = "Calibri"
    r0.font.size = Pt(11.5)
    r0.font.bold = True
    r0.font.color.rgb = RGBColor(0x14, 0x36, 0x5D)
    for idx, (sub_h, body) in enumerate(sections):
        ps = cell.add_paragraph()
        ps.paragraph_format.space_before = Pt(4 if idx > 0 else 1)
        ps.paragraph_format.space_after = Pt(1.5)
        rs = ps.add_run(sub_h)
        rs.font.name = "Calibri"
        rs.font.size = Pt(10.5)
        rs.font.bold = True
        rs.font.color.rgb = RGBColor(0x14, 0x36, 0x5D)
        pb = cell.add_paragraph()
        pb.paragraph_format.space_before = Pt(0)
        pb.paragraph_format.space_after = Pt(3.5 if idx < len(sections) - 1 else 0)
        pb.paragraph_format.line_spacing = 1.25
        add_rich_runs(pb, body, font_size=10.0, color=RGBColor(0x1A, 0x1A, 0x1A))


def add_three_line_table(doc: Document, title: str, headers: list[str], rows: list[list[str]], col_widths_cm: list[float], footnote: str, font_pt: float = 8.0) -> None:
    pt = doc.add_paragraph()
    pt.paragraph_format.space_before = Pt(8)
    pt.paragraph_format.space_after = Pt(3.5)
    pt.paragraph_format.keep_with_next = True
    rt = pt.add_run(title)
    rt.font.name = "Calibri"
    rt.font.size = Pt(10.2)
    rt.font.bold = True
    rt.font.color.rgb = RGBColor(0x14, 0x36, 0x5D)

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    hdr_row = tbl.rows[0]
    set_row_header(hdr_row)
    set_row_cant_split(hdr_row)
    for j, htxt in enumerate(headers):
        cell = hdr_row.cells[j]
        cell.width = Cm(col_widths_cm[j])
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        set_cell_shading(cell, "EEF3F8")
        set_cell_margins(cell, top=52, bottom=52, left=40, right=40)
        set_cell_borders(cell, top=("single", 12, "14365D"), bottom=("single", 8, "14365D"))
        p = cell.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1.06
        r = p.add_run(htxt)
        r.font.name = "Calibri"
        r.font.size = Pt(font_pt)
        r.font.bold = True
        r.font.color.rgb = RGBColor(0x11, 0x11, 0x11)

    for i, rdata in enumerate(rows):
        row = tbl.rows[i + 1]
        set_row_cant_split(row)
        is_last = i == len(rows) - 1
        is_subhdr = all(x == "" for x in rdata[1:])
        for j, val in enumerate(rdata):
            cell = row.cells[j]
            cell.width = Cm(col_widths_cm[j])
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            set_cell_margins(cell, top=38, bottom=38, left=40, right=40)
            if is_subhdr:
                set_cell_shading(cell, "F4F7FA")
                set_cell_borders(cell, top=("single", 4, "B8C6D8"), bottom=("single", 4, "B8C6D8"))
            else:
                set_cell_borders(cell, bottom=("single", 12, "14365D") if is_last else ("single", 2, "E4E8EE"))
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.06
            r = p.add_run(str(val))
            r.font.name = "Calibri"
            r.font.size = Pt(font_pt)
            r.font.bold = is_subhdr or (j == 0 and str(val).startswith(("MIMIC-IV", "eICU-CRD", "Renji CSICU", "c: 8-var")))
            r.font.color.rgb = RGBColor(0x14, 0x36, 0x5D) if is_subhdr else RGBColor(0x1A, 0x1A, 0x1A)

    pf = doc.add_paragraph()
    pf.paragraph_format.space_before = Pt(3)
    pf.paragraph_format.space_after = Pt(8)
    pf.paragraph_format.line_spacing = 1.15
    rf = pf.add_run(footnote)
    rf.font.name = "Calibri"
    rf.font.size = Pt(8.2)
    rf.font.color.rgb = RGBColor(0x44, 0x44, 0x44)
