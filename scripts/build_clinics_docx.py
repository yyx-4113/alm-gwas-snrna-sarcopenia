"""Convert Clinics/Manuscript_Clinics.md → Clinics/Manuscript_Clinics.docx.

Clinics (São Paulo) submission build: Times New Roman 11pt body, figures
embedded at the right paragraphs, numbered Vancouver references, title/
abstract/keywords on page 1, A4 with 2.5 cm margins.
"""
from pathlib import Path
import re
from docx import Document
from docx.shared import Pt, Inches, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.style import WD_STYLE_TYPE
from docx.oxml.ns import qn, nsmap
from docx.oxml import OxmlElement
from PIL import Image

ROOT = Path("D:/2026.9/骨骼肌·肌少症,纯生信")
MD = ROOT / "Clinics" / "Manuscript_Clinics.md"
DOCX_OUT = ROOT / "Clinics" / "Manuscript_Clinics.docx"
FIGS = ROOT / "figures_assembly"

# Figure map: subsection marker (prefix substring of the section title) → image path.
# v3 embeds Figures 1-6 as captioned panels inside Results 3.1-3.6; Results
# 3.7-3.9 (deterministic coloc, ChIP-seq, S-LDSC) have no in-text figure call
# and therefore no figure is force-appended there.
FIG_PREFIX_MAP = [
    ("3.1 A Nine-Population", FIGS / "Fig1.png"),
    ("3.2 Exploratory Between-Arm", FIGS / "Fig2.png"),
    ("3.3 Candidate SASP", FIGS / "Fig3.png"),
    ("3.4 A Nominal, Small-Event", FIGS / "Fig4.png"),
    ("3.5 Cross-Platform Transfer", FIGS / "Fig5.png"),
    ("3.6 The ALM GWAS Signal", FIGS / "Fig6.png"),
]

# Also map Figure N. caption text -> image (fallback for any section without prefix match)
CAPTION_TO_FIG = {
    "Figure 1.": FIGS / "Fig1.png",
    "Figure 2.": FIGS / "Fig2.png",
    "Figure 3.": FIGS / "Fig3.png",
    "Figure 4.": FIGS / "Fig4.png",
    "Figure 5.": FIGS / "Fig5.png",
    "Figure 6.": FIGS / "Fig6.png",
}


def figure_for_section(title):
    for prefix, p in FIG_PREFIX_MAP:
        if title.startswith(prefix):
            return p
    return None

# ----- Inline MD formatting -----
INLINE_PATTERNS = [
    (re.compile(r"\*\*([^*\n]+?)\*\*"), r"<BOLD>\1</BOLD>"),
    (re.compile(r"(?<!\*)\*([^*\n]+?)\*(?!\*)"), r"<ITA>\1</ITA>"),
    (re.compile(r"`([^`\n]+?)`"), r"<CODE>\1</CODE>"),
]


def md_inline_to_runs(paragraph, text):
    """Convert inline markdown (**bold**, *italic*, `code`, <sup>, <sub>) to docx runs."""
    # Tokenize using a regex that captures all known markup tokens.
    token_re = re.compile(
        r"(\*\*[^*\n]+?\*\*)"
        r"|(`[^`\n]+?`)"
        r"|(\*[^*\n]+?\*)"
        r"|(<sup>[^<\n]+?</sup>)"
        r"|(<sub>[^<\n]+?</sub>)"
    )
    parts = token_re.split(text)
    for part in parts:
        if not part:
            continue
        if part.startswith("**") and part.endswith("**") and len(part) > 4:
            r = paragraph.add_run(part[2:-2])
            r.bold = True
        elif part.startswith("`") and part.endswith("`"):
            r = paragraph.add_run(part[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(10)
        elif part.startswith("*") and part.endswith("*") and len(part) > 2:
            r = paragraph.add_run(part[1:-1])
            r.italic = True
        elif part.startswith("<sup>") and part.endswith("</sup>"):
            r = paragraph.add_run(part[5:-6].replace("\\*", "*"))
            r.font.superscript = True
            r.font.size = Pt(8)
        elif part.startswith("<sub>") and part.endswith("</sub>"):
            r = paragraph.add_run(part[5:-6])
            r.font.subscript = True
            r.font.size = Pt(8)
        else:
            paragraph.add_run(part)


def _add_author_line(paragraph, text):
    """Render one author/affiliation/correspondence line with inline **bold** and <sup>."""
    text = text.replace("\\*", "*")  # unescape corresponding-author asterisk
    token_re = re.compile(
        r"(\*\*[^*\n]+?\*\*)"
        r"|(<sup>[^<\n]+?</sup>)"
    )
    parts = token_re.split(text)
    for part in parts:
        if not part:
            continue
        if part.startswith("**") and part.endswith("**") and len(part) > 4:
            r = paragraph.add_run(part[2:-2])
            r.bold = True
        elif part.startswith("<sup>") and part.endswith("</sup>"):
            r = paragraph.add_run(part[5:-6])
            r.font.superscript = True
            r.font.size = Pt(8)
        else:
            r = paragraph.add_run(part)
        r.font.size = Pt(11)
        r.font.name = "Times New Roman"


def add_heading(doc, text, level, outline_level=None):
    """Add a numbered-style heading using Heading 1/2 built-in styles."""
    if level == 1:
        p = doc.add_paragraph()
        p.style = doc.styles["Heading 1"]
        run = p.add_run(text)
        run.bold = True
        run.font.size = Pt(16)
        run.font.name = "Times New Roman"
        for r in p.runs:
            r.font.color.rgb = RGBColor(0x1F, 0x3A, 0x5F)
        return p
    elif level == 2:
        p = doc.add_paragraph()
        p.style = doc.styles["Heading 2"]
        run = p.add_run(text)
        run.bold = True
        run.font.size = Pt(13)
        run.font.name = "Times New Roman"
        for r in p.runs:
            r.font.color.rgb = RGBColor(0x1F, 0x3A, 0x5F)
        return p
    else:
        p = doc.add_paragraph()
        run = p.add_run(text)
        run.bold = True
        run.italic = True
        run.font.size = Pt(11)
        run.font.name = "Times New Roman"
        return p


def add_body_paragraph(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.line_spacing = 1.5
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    md_inline_to_runs(p, text)
    for r in p.runs:
        r.font.name = "Times New Roman"
        r.font.size = Pt(11)
        # Set East Asian font fallback so Chinese-style ligatures render
        rPr = r._element.get_or_add_rPr()
        rFonts = rPr.find(qn("w:rFonts"))
        if rFonts is None:
            rFonts = OxmlElement("w:rFonts")
            rPr.insert(0, rFonts)
        rFonts.set(qn("w:eastAsia"), "Times New Roman")
    return p


def add_image(doc, image_path, width_inches=6.5, caption=None):
    """Embed image, optionally scale to width and add caption below."""
    if not image_path.exists():
        return None
    with Image.open(image_path) as im:
        w, h = im.size
    aspect = h / w
    fig_w = width_inches
    fig_h = fig_w * aspect
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    run.add_picture(str(image_path), width=Inches(fig_w))
    if caption:
        cap = doc.add_paragraph()
        cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        cap.paragraph_format.space_before = Pt(2)
        cap.paragraph_format.space_after = Pt(10)
        cap_run = cap.add_run(caption)
        cap_run.bold = True
        cap_run.font.name = "Times New Roman"
        cap_run.font.size = Pt(10)
    return p


def setup_styles(doc):
    """Set default Times New Roman 11pt body and adjust heading sizes."""
    style = doc.styles["Normal"]
    style.font.name = "Times New Roman"
    style.font.size = Pt(11)
    # East Asian font fallback (so any CJK glyph fallback still looks neutral)
    rPr = style.element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    rFonts.set(qn("w:eastAsia"), "Times New Roman")


# ----- Parse markdown -----
text = MD.read_text(encoding="utf-8")
lines = text.split("\n")

# Identify section boundaries by ## (Heading 1) and ### (Heading 2)
sections = []  # list of (level, title, body_lines)
current = None
buf = []
i = 0
n = len(lines)
while i < n:
    ln = lines[i]
    if ln.startswith("# ") and not ln.startswith("## "):
        if current:
            current[2] = buf
            sections.append(current)
        title = ln[2:].strip()
        buf = []
        current = [1, title, buf]
        i += 1
        continue
    if ln.startswith("## "):
        if current:
            current[2] = buf
            sections.append(current)
        title = ln[3:].strip()
        buf = []
        current = [1, title, buf]
        i += 1
        continue
    if ln.startswith("### "):
        if current:
            current[2] = buf
            sections.append(current)
        title = ln[4:].strip()
        buf = []
        current = [2, title, buf]
        i += 1
        continue
    buf.append(ln)
    i += 1
if current:
    current[2] = buf
    sections.append(current)

# Merge consecutive markdown table rows into one block per table, so that the
# table renderer below receives a multi-line string (Abbreviations table in v3).
for sec in sections:
    merged = []
    for ln in sec[2]:
        if ln.strip().startswith("|") and merged and merged[-1].strip().startswith("|"):
            merged[-1] = merged[-1] + "\n" + ln
        else:
            merged.append(ln)
    sec[2] = merged



# ----- Build docx -----
doc = Document()
setup_styles(doc)

# Page setup A4 + 2.5cm margins (MDPI-default for biomedical papers)
for section in doc.sections:
    section.page_height = Cm(29.7)
    section.page_width = Cm(21.0)
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.5)
    section.top_margin = Cm(2.5)
    section.bottom_margin = Cm(2.5)

# Title (top-of-first-page heading)
title_section = sections[0]
title_text = title_section[1]

# Title — centered, bold, larger
tp = doc.add_paragraph()
tp.alignment = WD_ALIGN_PARAGRAPH.CENTER
tp.paragraph_format.space_after = Pt(18)
title_run = tp.add_run(title_text)
title_run.bold = True
title_run.font.size = Pt(15)
title_run.font.name = "Times New Roman"

# Author / affiliation / correspondence block (centered, inline-processed, line-broken)
ap = doc.add_paragraph()
ap.alignment = WD_ALIGN_PARAGRAPH.CENTER
ap.paragraph_format.space_after = Pt(8)
ap.paragraph_format.line_spacing = 1.4
first_author_line = True
abstract_started = False
kw_started = False
lay_started = False
cn_started = False
abstract_lines = []
kw_text = ""
lay_text = ""
cn_text = ""
for raw in title_section[2]:
    line = raw.strip()
    if not line:
        continue
    if line.startswith("**Abstract**"):
        abstract_started = True
        continue
    if line.startswith("**Keywords:**"):
        kw_started = True
        kw_text = line.replace("**Keywords:**", "").strip()
        continue
    if line.startswith("**Lay summary:**") or line.startswith("**Lay Summary:**"):
        lay_started = True
        kw_started = False
        lay_text = line.replace("**Lay summary:**", "").replace("**Lay Summary:**", "").strip()
        continue
    if line.startswith("**中文摘要**") or line.startswith("**中文概要**"):
        cn_started = True
        lay_started = False
        for pre in ("**中文摘要：**", "**中文摘要:**", "**中文摘要**", "**中文概要：**", "**中文概要:**", "**中文概要**"):
            if line.startswith(pre):
                cn_text = line[len(pre):].strip()
                break
        continue
    if abstract_started and not kw_started and not lay_started and not cn_started:
        abstract_lines.append(line)
        continue
    if kw_started:
        if line == "---":
            kw_started = False
            continue
        kw_text += " " + line
        continue
    if lay_started:
        lay_text += " " + line
        continue
    if cn_started:
        cn_text += " " + line
        continue
    # author / affiliation / correspondence line
    if not first_author_line:
        ap.add_run().add_break()
    first_author_line = False
    _add_author_line(ap, line)

# Abstract heading + justified body
if abstract_lines:
    h = doc.add_paragraph()
    h.paragraph_format.space_before = Pt(6)
    hr = h.add_run("Abstract")
    hr.bold = True
    hr.font.size = Pt(12)
    hr.font.name = "Times New Roman"
    for al in abstract_lines:
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.5
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.space_after = Pt(6)
        md_inline_to_runs(p, al)
        for r in p.runs:
            r.font.name = "Times New Roman"
            r.font.size = Pt(11)
            rPr = r._element.get_or_add_rPr()
            rFonts = rPr.find(qn("w:rFonts"))
            if rFonts is None:
                rFonts = OxmlElement("w:rFonts")
                rPr.insert(0, rFonts)
            rFonts.set(qn("w:eastAsia"), "Times New Roman")

# Keywords line
if kw_text:
    kp = doc.add_paragraph()
    kp.paragraph_format.space_after = Pt(6)
    kr1 = kp.add_run("Keywords: ")
    kr1.bold = True
    kr1.font.size = Pt(11)
    kr1.font.name = "Times New Roman"
    kr2 = kp.add_run(kw_text)
    kr2.font.size = Pt(11)
    kr2.font.name = "Times New Roman"

if lay_text:
    lp = doc.add_paragraph()
    lp.paragraph_format.space_after = Pt(6)
    lr = lp.add_run("Lay summary: ")
    lr.bold = True
    lr.font.size = Pt(11)
    lr.font.name = "Times New Roman"
    lr2 = lp.add_run(lay_text)
    lr2.font.size = Pt(11)
    lr2.font.name = "Times New Roman"

if cn_text:
    cp = doc.add_paragraph()
    cp.paragraph_format.space_after = Pt(12)
    cr = cp.add_run("中文摘要")
    cr.bold = True
    cr.font.size = Pt(11)
    cr.font.name = "Times New Roman"
    cr2 = cp.add_run(cn_text)
    cr2.font.size = Pt(11)
    cr2.font.name = "Times New Roman"
    rPr = cr2._element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    rFonts.set(qn("w:eastAsia"), "宋体")

# Iterate remaining sections
for level, sec_title, sec_lines in sections[1:]:
    add_heading(doc, sec_title, level)
    # Each subsection's body text
    fig_inserted = False
    fig_path = figure_for_section(sec_title)

    for raw in sec_lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith("|") and line.endswith("|"):
            # Render as a basic table
            tbl_rows = [r for r in line.split("\n") if r.strip().startswith("|")]
            rows = []
            for r in tbl_rows:
                cells = [c.strip() for c in r.strip().strip("|").split("|")]
                rows.append(cells)
            if len(rows) >= 2 and all(set(c) <= set("-:") for c in rows[1]):
                rows = [rows[0]] + rows[2:]
            tbl = doc.add_table(rows=len(rows), cols=len(rows[0]))
            tbl.style = "Light Grid Accent 1"
            for ri, row in enumerate(rows):
                for ci, cell_text in enumerate(row):
                    cell = tbl.cell(ri, ci)
                    cell.text = ""
                    cp = cell.paragraphs[0]
                    md_inline_to_runs(cp, cell_text)
                    for r in cp.runs:
                        r.font.size = Pt(9.5)
                        r.font.name = "Times New Roman"
                        if ri == 0:
                            r.bold = True
            doc.add_paragraph()
            continue
        # Skip list markers that are actually enumeration within prose
        if line.startswith("- "):
            lp = doc.add_paragraph(style="List Bullet")
            md_inline_to_runs(lp, line[2:])
            for r in lp.runs:
                r.font.name = "Times New Roman"
                r.font.size = Pt(11)
            continue
        # Render figure caption before figure
        if line.startswith("**Figure "):
            cap_text = line.replace("**", "")
            # Use caption-based lookup as primary, prefix-based as fallback
            cap_match = None
            for tag, p in CAPTION_TO_FIG.items():
                if cap_text.startswith(tag):
                    cap_match = p
                    break
            target_fig = cap_match if not fig_inserted and not (fig_path and fig_inserted == False) else (cap_match or fig_path)
            if not fig_inserted and (cap_match or fig_path):
                add_image(doc, target_fig, width_inches=6.4, caption=cap_text)
                fig_inserted = True
            else:
                cp = doc.add_paragraph()
                cp.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                cr = cp.add_run(cap_text)
                cr.bold = True
                cr.font.size = Pt(10)
                cr.font.name = "Times New Roman"
            continue
        add_body_paragraph(doc, line)

    # If section didn't contain its own Figure line, embed here at end
    if not fig_inserted and fig_path:
        add_image(doc, fig_path, width_inches=6.4)

import time as _time
_out_path = DOCX_OUT
for _attempt in range(1, 6):
    try:
        doc.save(str(_out_path))
        break
    except PermissionError:
        if _attempt == 5:
            # Original path is locked by a viewer; fall back to a clearly named file.
            _out_path = ROOT / (DOCX_OUT.stem + "_修正" + DOCX_OUT.suffix)
            try:
                doc.save(str(_out_path))
            except PermissionError:
                raise
        else:
            _time.sleep(1.0)
print(f"Wrote: {_out_path} ({_out_path.stat().st_size:,} bytes)")