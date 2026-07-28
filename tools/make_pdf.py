#!/usr/bin/env python
"""Render the markdown review to a paginated PDF with reportlab.

Handles the subset of markdown the report uses: ATX headings, bold/italic inline,
bullet lists, ordered lists, pipe tables, images via {{artifact:VID}} markers,
horizontal rules and blockquote-free paragraphs.
"""
import re
import sys

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import LETTER
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (BaseDocTemplate, Frame, Image, KeepTogether,
                                ListFlowable, ListItem, PageBreak, PageTemplate,
                                Paragraph, Spacer, Table, TableStyle)
from PIL import Image as PILImage

MARGIN = 0.78 * inch
PAGE_W, PAGE_H = LETTER
AVAIL_W = PAGE_W - 2 * MARGIN

ss = getSampleStyleSheet()
S = {
    "h1": ParagraphStyle("h1", parent=ss["Heading1"], fontSize=17, leading=21,
                         spaceBefore=16, spaceAfter=9, textColor=colors.HexColor("#111111")),
    "h2": ParagraphStyle("h2", parent=ss["Heading2"], fontSize=13, leading=16.5,
                         spaceBefore=14, spaceAfter=7, textColor=colors.HexColor("#1a1a1a")),
    "h3": ParagraphStyle("h3", parent=ss["Heading3"], fontSize=11, leading=14,
                         spaceBefore=11, spaceAfter=5, textColor=colors.HexColor("#222222")),
    "body": ParagraphStyle("body", parent=ss["BodyText"], fontSize=9.3, leading=13.2,
                           alignment=TA_LEFT, spaceAfter=6),
    "small": ParagraphStyle("small", parent=ss["BodyText"], fontSize=8.0, leading=11.0,
                            textColor=colors.HexColor("#333333"), spaceAfter=4),
    "cap": ParagraphStyle("cap", parent=ss["BodyText"], fontSize=8.2, leading=11.2,
                          textColor=colors.HexColor("#444444"), spaceBefore=3, spaceAfter=10),
    "cell": ParagraphStyle("cell", parent=ss["BodyText"], fontSize=7.3, leading=9.4,
                           spaceAfter=0),
    "cellh": ParagraphStyle("cellh", parent=ss["BodyText"], fontSize=7.3, leading=9.4,
                            spaceAfter=0, textColor=colors.white),
    "ref": ParagraphStyle("ref", parent=ss["BodyText"], fontSize=7.6, leading=10.2,
                          spaceAfter=2.5),
}


def inline(t):
    """Markdown inline -> reportlab markup. Escapes XML first."""
    t = t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    t = re.sub(r"`([^`]+)`", r'<font face="Courier">\1</font>', t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"(?<!\*)\*([^*\n]+)\*(?!\*)", r"<i>\1</i>", t)
    t = re.sub(r"~~([^~]+)~~", r"<strike>\1</strike>", t)
    return t


def scaled_image(path, max_w, max_h=8.4 * inch):
    with PILImage.open(path) as im:
        w, h = im.size
    ar = h / w
    dw = min(max_w, 6.9 * inch)
    dh = dw * ar
    if dh > max_h:
        dh = max_h
        dw = dh / ar
    return Image(path, width=dw, height=dh)


def build_table(rows):
    """rows: list of list of raw cell strings; first row is header."""
    if not rows:
        return None
    ncol = max(len(r) for r in rows)
    rows = [r + [""] * (ncol - len(r)) for r in rows]
    data = []
    for i, r in enumerate(rows):
        st = S["cellh"] if i == 0 else S["cell"]
        data.append([Paragraph(inline(c), st) for c in r])
    # width heuristic: proportional to max content length, clamped
    widths = []
    for j in range(ncol):
        L = max(len(rows[i][j]) for i in range(len(rows)))
        widths.append(max(0.55, min(3.0, 0.085 * L + 0.45)))
    tot = sum(widths)
    widths = [w / tot * AVAIL_W for w in widths]
    t = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#3a3a3a")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#BBBBBB")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1),
         [colors.white, colors.HexColor("#F5F5F3")]),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.5),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
    ]))
    return t


def parse(md, img_resolver):
    """Markdown -> flowables."""
    flow = []
    lines = md.split("\n")
    i = 0
    para, bullets, ordered, table = [], [], [], []

    def flush_para():
        nonlocal para
        if para:
            flow.append(Paragraph(inline(" ".join(para)), S["body"]))
            para = []

    def flush_bullets():
        nonlocal bullets
        if bullets:
            flow.append(ListFlowable(
                [ListItem(Paragraph(inline(b), S["body"]), leftIndent=14) for b in bullets],
                bulletType="bullet", bulletFontSize=6, leftIndent=13, spaceAfter=6))
            bullets = []

    def flush_ordered():
        nonlocal ordered
        if ordered:
            flow.append(ListFlowable(
                [ListItem(Paragraph(inline(b), S["body"]), leftIndent=16) for b in ordered],
                bulletType="1", bulletFontSize=8.5, leftIndent=15, spaceAfter=6))
            ordered = []

    def flush_table():
        nonlocal table
        if table:
            t = build_table(table)
            if t is not None:
                flow.append(Spacer(1, 3))
                flow.append(t)
                flow.append(Spacer(1, 8))
            table = []

    def flush_all():
        flush_para(); flush_bullets(); flush_ordered(); flush_table()

    while i < len(lines):
        ln = lines[i]
        s = ln.strip()

        # image
        m = re.match(r"^!\[([^\]]*)\]\(\{\{artifact:([^}]+)\}\}\)\s*$", s)
        if m:
            flush_all()
            p = img_resolver(m.group(2))
            if p:
                flow.append(Spacer(1, 4))
                flow.append(scaled_image(p, AVAIL_W))
            i += 1
            continue

        # table
        if s.startswith("|") and s.endswith("|"):
            cells = [c.strip() for c in s.strip("|").split("|")]
            if all(re.fullmatch(r":?-{2,}:?", c) for c in cells if c):
                i += 1
                continue
            flush_para(); flush_bullets(); flush_ordered()
            table.append(cells)
            i += 1
            continue
        else:
            flush_table()

        if not s:
            flush_para(); flush_bullets(); flush_ordered()
            i += 1
            continue

        if s in ("---", "***", "___"):
            flush_all()
            flow.append(Spacer(1, 5))
            flow.append(Table([[""]], colWidths=[AVAIL_W], rowHeights=[0.6],
                              style=TableStyle([("BACKGROUND", (0, 0), (-1, -1),
                                                colors.HexColor("#CCCCCC"))])))
            flow.append(Spacer(1, 7))
            i += 1
            continue

        m = re.match(r"^(#{1,4})\s+(.*)$", s)
        if m:
            flush_all()
            lvl = len(m.group(1))
            key = "h1" if lvl == 1 else ("h2" if lvl == 2 else "h3")
            flow.append(Paragraph(inline(m.group(2)), S[key]))
            i += 1
            continue

        # caption paragraph (starts with **Figure N.**)
        if re.match(r"^\*\*(Figure|Table)\s", s):
            flush_all()
            flow.append(Paragraph(inline(s), S["cap"]))
            i += 1
            continue

        # reference entry
        if re.match(r"^\*\*\d+\.\*\*\s", s):
            flush_para(); flush_bullets(); flush_ordered()
            flow.append(Paragraph(inline(s.rstrip()), S["ref"]))
            i += 1
            continue

        m = re.match(r"^[-*]\s+(.*)$", s)
        if m:
            flush_para(); flush_ordered()
            bullets.append(m.group(1))
            i += 1
            continue

        m = re.match(r"^\d+\.\s+(.*)$", s)
        if m:
            flush_para(); flush_bullets()
            ordered.append(m.group(1))
            i += 1
            continue

        flush_bullets(); flush_ordered()
        para.append(s)
        i += 1

    flush_all()
    return flow


def render(md_path, out_path, img_resolver, title="Report"):
    doc = BaseDocTemplate(out_path, pagesize=LETTER,
                          leftMargin=MARGIN, rightMargin=MARGIN,
                          topMargin=MARGIN, bottomMargin=MARGIN,
                          title=title, author="Claude Science")
    frame = Frame(MARGIN, MARGIN, AVAIL_W, PAGE_H - 2 * MARGIN, id="body")

    def footer(canvas, d):
        canvas.saveState()
        canvas.setFont("Helvetica", 7.5)
        canvas.setFillColor(colors.HexColor("#777777"))
        canvas.drawRightString(PAGE_W - MARGIN, MARGIN * 0.55, f"{d.page}")
        canvas.drawString(MARGIN, MARGIN * 0.55,
                          "Assembly-to-reference alignment: failure modes and a calibrated-confidence programme")
        canvas.restoreState()

    doc.addPageTemplates([PageTemplate(id="main", frames=[frame], onPage=footer)])
    md = open(md_path).read()
    doc.build(parse(md, img_resolver))
    return out_path


if __name__ == "__main__":
    print(render(sys.argv[1], sys.argv[2], lambda v: None))
