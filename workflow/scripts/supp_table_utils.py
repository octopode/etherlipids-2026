from __future__ import annotations

import math
from pathlib import Path
from typing import Iterable

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

LIPID_CODE_ORDER = [
    "POPE-DAG",
    "POPE-AEG",
    "POPE-DEG",
    "SOPE-DAG",
    "SOPE-APG",
    "POPC-DAG",
    "POPC-AEG",
    "SOPC-DAG",
    "SOPC-APG",
]

MANUSCRIPT_LIPID_ID = {
    "DOPE-DAG": "diacyl DOPE",
    "SOPE-DAG": "diacyl SOPE",
    "SOPE-APG": "plasmenyl SOPE",
    "POPE-DAG": "diacyl POPE",
    "POPE-AEG": "monoalkyl POPE",
    "POPE-DEG": "dialkyl POPE",
    "SOPC-DAG": "diacyl SOPC",
    "SOPC-APG": "plasmenyl SOPC",
    "POPC-DAG": "diacyl POPC",
    "POPC-AEG": "monoalkyl POPC",
    "POPS-DAG": "diacyl POPS",
}


def round_to_uncertainty(value: float, uncertainty: float, uncertainty_sig_figs: int = 2) -> tuple[float, float, int]:
    if uncertainty <= 0 or not math.isfinite(uncertainty):
        return value, uncertainty, 6
    uncertainty_exponent = int(math.floor(math.log10(abs(uncertainty))))
    decimals = -(uncertainty_exponent - (uncertainty_sig_figs - 1))
    rounded_uncertainty = round(uncertainty, decimals)
    rounded_value = round(value, decimals)
    return rounded_value, rounded_uncertainty, decimals


def _count_sig_figs_from_rounded(value: float) -> int:
    if value == 0:
        return 1
    text = f"{value:.15g}"
    if "e" in text or "E" in text:
        mantissa = text.split("e")[0].split("E")[0]
        digits = [ch for ch in mantissa if ch.isdigit()]
        return max(1, len(digits))
    if "." in text:
        if text.startswith("-0."):
            frac = text[3:].lstrip("0")
            return max(1, len(frac))
        if text.startswith("0."):
            frac = text[2:].lstrip("0")
            return max(1, len(frac))
        digits = text.replace(".", "").replace("-", "")
        return max(1, len(digits))
    digits = text.lstrip("-").lstrip("0")
    return max(1, len(digits))


def format_machine_sci(value: float, uncertainty: float | None = None, uncertainty_sig_figs: int = 2, default_sig_figs: int = 4) -> str:
    if value == 0:
        return "0.0E+00"
    if uncertainty is not None and uncertainty > 0 and math.isfinite(uncertainty):
        rounded_value, rounded_uncertainty, decimals = round_to_uncertainty(value, uncertainty, uncertainty_sig_figs)
        ref_value = rounded_value if rounded_value != 0 else rounded_uncertainty
        exponent = int(math.floor(math.log10(abs(ref_value)))) if ref_value != 0 else 0
        sig_figs = max(1, decimals + exponent + 1)
        return f"{rounded_value:.{max(0, sig_figs - 1)}E}"
    return f"{value:.{max(0, default_sig_figs - 1)}E}"


def format_docx_number(value: float, sig_figs: int = 4, sci_threshold_low: float = 1e-3, sci_threshold_high: float = 1e4) -> str:
    if value == 0:
        return "0"
    abs_value = abs(value)
    if abs_value < sci_threshold_low or abs_value >= sci_threshold_high:
        exponent = int(math.floor(math.log10(abs_value)))
        mantissa = value / (10 ** exponent)
        mantissa_text = f"{mantissa:.{sig_figs - 1}f}".rstrip("0").rstrip(".")
        return f"{mantissa_text}<i>×</i>10<sup>{exponent}</sup>"
    return f"{value:.{sig_figs}g}"


def format_docx_value_and_se(value: float, uncertainty: float, uncertainty_sig_figs: int = 2) -> tuple[str, str, str, str]:
    rounded_value, rounded_uncertainty, _ = round_to_uncertainty(value, uncertainty, uncertainty_sig_figs)
    value_sig_figs = _count_sig_figs_from_rounded(rounded_value)
    se_sig_figs = _count_sig_figs_from_rounded(rounded_uncertainty)
    value_docx = format_docx_number(rounded_value, sig_figs=value_sig_figs)
    se_docx = format_docx_number(rounded_uncertainty, sig_figs=se_sig_figs)
    value_machine = format_machine_sci(value, uncertainty=uncertainty, uncertainty_sig_figs=uncertainty_sig_figs)
    se_machine = format_machine_sci(uncertainty, uncertainty=uncertainty, uncertainty_sig_figs=uncertainty_sig_figs, default_sig_figs=uncertainty_sig_figs)
    return value_docx, se_docx, value_machine, se_machine


def ensure_parent(path: str | Path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)


def lipid_code_rank(code: str) -> int:
    try:
        return LIPID_CODE_ORDER.index(code)
    except ValueError:
        return len(LIPID_CODE_ORDER) + 1


def lipid_label_rank(label: str) -> int:
    for code, manuscript_label in MANUSCRIPT_LIPID_ID.items():
        if manuscript_label in label:
            return lipid_code_rank(code)
    for code in LIPID_CODE_ORDER:
        if code in label:
            return lipid_code_rank(code)
    return len(LIPID_CODE_ORDER) + 1


def make_document(title: str) -> Document:
    document = Document()
    section = document.sections[0]
    section.top_margin = Inches(0.6)
    section.bottom_margin = Inches(0.6)
    section.left_margin = Inches(0.7)
    section.right_margin = Inches(0.7)
    normal = document.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(9)
    heading = document.add_paragraph()
    heading.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = heading.add_run(title)
    run.bold = True
    run.font.size = Pt(11)
    return document


def add_caption(document: Document, text: str) -> None:
    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.LEFT
    run = paragraph.add_run(text)
    run.italic = True
    run.font.size = Pt(8)


def add_table(document: Document, headers: list[str], rows: Iterable[Iterable[str]]):
    rows = list(rows)
    table = document.add_table(rows=len(rows) + 1, cols=len(headers))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.style = "Table Grid"
    table.autofit = True
    hdr_cells = table.rows[0].cells
    for i, header in enumerate(headers):
        set_cell_markup(hdr_cells[i], header, bold=True)
    for row_index, row in enumerate(rows, start=1):
        cells = table.rows[row_index].cells
        for col_index, value in enumerate(row):
            set_cell_markup(cells[col_index], value)
    return table


def set_cell_text(cell, text: str, bold: bool = False) -> None:
    set_cell_markup(cell, text, bold=bold)


def set_cell_markup(cell, markup: str, bold: bool = False) -> None:
    cell.text = ""
    paragraph = cell.paragraphs[0]
    paragraph.alignment = WD_ALIGN_PARAGRAPH.LEFT
    append_markup_runs(paragraph, "" if markup is None else str(markup), bold=bold)
    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER


def append_markup_runs(paragraph, markup: str, bold: bool = False) -> None:
    text = markup
    italic = False
    subscript = False
    superscript = False
    buffer = ""
    i = 0
    while i < len(text):
        if text.startswith("<i>", i):
            _flush_run(paragraph, buffer, bold, italic, subscript, superscript)
            buffer = ""
            italic = True
            i += 3
            continue
        if text.startswith("</i>", i):
            _flush_run(paragraph, buffer, bold, italic, subscript, superscript)
            buffer = ""
            italic = False
            i += 4
            continue
        if text.startswith("<sub>", i):
            _flush_run(paragraph, buffer, bold, italic, subscript, superscript)
            buffer = ""
            subscript = True
            i += 5
            continue
        if text.startswith("</sub>", i):
            _flush_run(paragraph, buffer, bold, italic, subscript, superscript)
            buffer = ""
            subscript = False
            i += 6
            continue
        if text.startswith("<sup>", i):
            _flush_run(paragraph, buffer, bold, italic, subscript, superscript)
            buffer = ""
            superscript = True
            i += 5
            continue
        if text.startswith("</sup>", i):
            _flush_run(paragraph, buffer, bold, italic, subscript, superscript)
            buffer = ""
            superscript = False
            i += 6
            continue
        buffer += text[i]
        i += 1
    _flush_run(paragraph, buffer, bold, italic, subscript, superscript)


def _flush_run(paragraph, text: str, bold: bool, italic: bool, subscript: bool, superscript: bool) -> None:
    if not text:
        return
    run = paragraph.add_run(text)
    run.bold = bold
    run.italic = italic
    run.font.name = "Arial"
    run.font.size = Pt(8.5)
    run.font.subscript = subscript
    run.font.superscript = superscript


def merge_vertical_runs(table, col_idx: int, start_row: int = 1) -> None:
    run_start = start_row
    prev_text = table.cell(start_row, col_idx).text
    for row_idx in range(start_row + 1, len(table.rows)):
        text = table.cell(row_idx, col_idx).text
        if text != prev_text:
            if row_idx - run_start > 1:
                merge_cells_vertically(table, col_idx, run_start, row_idx - 1)
            run_start = row_idx
            prev_text = text
    if len(table.rows) - run_start > 1:
        merge_cells_vertically(table, col_idx, run_start, len(table.rows) - 1)


def merge_cells_vertically(table, col_idx: int, row_start: int, row_end: int) -> None:
    top_cell = table.cell(row_start, col_idx)
    original = top_cell.text
    for row_idx in range(row_start + 1, row_end + 1):
        top_cell = top_cell.merge(table.cell(row_idx, col_idx))
    set_cell_markup(top_cell, original)


def set_repeat_table_header(table) -> None:
    tr_pr = table.rows[0]._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def save_document(document: Document, path: str | Path) -> None:
    ensure_parent(path)
    document.save(str(path))
