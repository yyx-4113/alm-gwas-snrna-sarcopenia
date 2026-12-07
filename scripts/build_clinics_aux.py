"""Generic Markdown -> DOCX converter for Clinics auxiliary files.

Handles # / ## / ### headings, **bold**, *italic*, `code`, <sup>/<sub>,
- bullet lists, and | markdown tables. No figure embedding.
"""
import io, re
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

ROOT = Path("D:/2026.9/骨骼肌·肌少症,纯生信")
OUT = ROOT / "Clinics"

NAVY = RGBColor(0x1F, 0x3A, 0x5F)
FONT = "Times New Roman"

TOKEN_RE = re.compile(
    r"(\*\*[^*\n]+?\*\*)"
    r"|(`[^`\n]+?`)"
    r"|(\*[^*\n]+?\*)"
    r"|(<sup>[^<\n]+?</sup>)"
    r"|(<sub>[^<\n]+?</sub>)"
)


def set_eastasia(run):
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    rFonts.set(qn("w:eastAsia"), FONT)


def inline_runs(paragraph, text):
    for part in TOKEN_RE.split(text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**") and len(part) > 4:
            r = paragraph.add_run(part[2:-2]); r.bold = True
        elif part.startswith("`") and part.endswith("`"):
            r = paragraph.add_run(part[1:-1]); r.font.name = "Consolas"; r.font.size = Pt(10)
        elif part.startswith("*") and part.endswith("*") and len(part) > 2:
            r = paragraph.add_run(part[1:-1]); r.italic = True
        elif part.startswith("<sup>") and part.endswith("</sup>"):
            r = paragraph.add_run(part[5:-6]); r.font.superscript = True; r.font.size = Pt(8)
        elif part.startswith("<sub>") and part.endswith("</sub>"):
            r = paragraph.add_run(part[5:-6]); r.font.subscript = True; r.font.size = Pt(8)
        else:
            r = paragraph.add_run(part)
        r.font.name = FONT
        set_eastasia(r)


def convert(md_path, docx_path, center_title=True):
    text = io.open(md_path, encoding="utf-8").read()
    lines = text.split("\n")
    doc = Document()
    style = doc.styles["Normal"]
    style.font.name = FONT; style.font.size = Pt(11)
    for sec in doc.sections:
        sec.page_height = Cm(29.7); sec.page_width = Cm(21.0)
        sec.left_margin = Cm(2.5); sec.right_margin = Cm(2.5)
        sec.top_margin = Cm(2.5); sec.bottom_margin = Cm(2.5)

    i, n = 0, len(lines)
    while i < n:
        ln = lines[i].rstrip()
        if not ln.strip():
            i += 1; continue
        if ln.startswith("```"):
            i += 1; continue
        if ln.startswith("# "):
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER if center_title else WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.space_after = Pt(10)
            r = p.add_run(ln[2:].strip()); r.bold = True; r.font.size = Pt(15); r.font.name = FONT
            set_eastasia(r)
        elif ln.startswith("## "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(8); p.paragraph_format.space_after = Pt(4)
            r = p.add_run(ln[3:].strip()); r.bold = True; r.font.size = Pt(13); r.font.name = FONT
            set_eastasia(r)
        elif ln.startswith("### "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(6); p.paragraph_format.space_after = Pt(2)
            r = p.add_run(ln[4:].strip()); r.bold = True; r.italic = True
            r.font.size = Pt(11); r.font.name = FONT
            set_eastasia(r)
        elif ln.strip().startswith("|") and ln.strip().endswith("|"):
            tbl_rows = []
            while i < n and lines[i].strip().startswith("|") and lines[i].strip().endswith("|"):
                tbl_rows.append(lines[i].strip()); i += 1
            rows = [ [c.strip() for c in r.strip().strip("|").split("|")] for r in tbl_rows ]
            if len(rows) >= 2 and all(set(c) <= set("-:") for c in rows[1]):
                rows = [rows[0]] + rows[2:]
            if rows:
                t = doc.add_table(rows=len(rows), cols=len(rows[0]))
                t.style = "Light Grid Accent 1"
                for ri, row in enumerate(rows):
                    for ci, c in enumerate(row):
                        cp = t.cell(ri, ci).paragraphs[0]
                        inline_runs(cp, c)
                        for r in cp.runs:
                            r.font.size = Pt(9.5); r.font.name = FONT
                            if ri == 0: r.bold = True
                doc.add_paragraph()
            continue
        elif ln.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            inline_runs(p, ln[2:].strip())
            for r in p.runs:
                r.font.size = Pt(11); r.font.name = FONT
        else:
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(6)
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            inline_runs(p, ln.strip())
            for r in p.runs:
                r.font.size = Pt(11); r.font.name = FONT
        i += 1

    doc.save(str(docx_path))
    print(f"Wrote: {docx_path.name} ({docx_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    convert(OUT / "TitlePage_Clinics_ALM肌少症.md", OUT / "TitlePage_Clinics_ALM肌少症.docx")
    convert(OUT / "CoverLetter_Clinics_ALM肌少症.md", OUT / "CoverLetter_Clinics_ALM肌少症.docx")
    convert(OUT / "DeclarationOfInterest_Clinics.md", OUT / "DeclarationOfInterest_Clinics.docx")
    convert(OUT / "Highlights_Clinics.md", OUT / "Highlights_Clinics.docx")
    convert(OUT / "Supplementary_Methods_Clinics.md", OUT / "Supplementary_Methods_Clinics.docx")
    convert(OUT / "Supplementary_Results_Clinics.md", OUT / "Supplementary_Results_Clinics.docx")
