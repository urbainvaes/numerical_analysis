#!/usr/bin/env python3
"""Write proposed marks as PDF annotations on scanned copies (editable in Okular).

    python annotate.py SCANS_DIR GRADES_DIR OUT_DIR

For each `SCANS_DIR/<student>.pdf` with a matching `GRADES_DIR/<student>.json`,
writes `OUT_DIR/<student>.pdf`:
- pages are normalised to an upright orientation (no /Rotate), so that
  annotations are not displayed upside down;
- page 1: summary of the proposed marks (FreeText annotation);
- first page of each question: score and comment (FreeText, top margin);
- pinpoint remarks: sticky notes (Text annotations) in the right margin.
All annotations are standard PDF annotations: in Okular, double-click to edit
them, or delete them from the Annotations panel (F6).

Grades JSON: {"questions": {"Q1": {"score", "max", "bonus"?, "comment"}, ...},
              "notes": [{"page", "y", "text"}]}
Requires PyMuPDF (available in the .venv of the grading folder).
"""

import json
import sys
import textwrap
from pathlib import Path

import pymupdf

# First page (1-based) of each question in the 12-page copy, in exam order
QUESTION_PAGES = {"Q1": 2, "I1": 3, "Q2": 4, "Q3": 5, "I2": 6,
                  "Q4": 7, "Q5": 9, "I3": 10, "Q6": 12}
NAMES = {"Q": "Question", "I": "Implementation exercise"}
RED = (0.75, 0.05, 0.05)
FONTSIZE = 8.5
AUTHOR = "Proposed grading"


def label(qid):
    return f"{NAMES[qid[0]]} {qid[1:]}"


def upright_copy(src):
    """Copy of `src` with each page drawn upright on a page without /Rotate."""
    out = pymupdf.open()
    for page in src:
        r = page.rect                       # displayed (rotated) dimensions
        new = out.new_page(width=r.width, height=r.height)
        new.show_pdf_page(new.rect, src, page.number, rotate=-page.rotation)
    return out


def freetext(page, x0, y0, width, text, fontsize=FONTSIZE, fontname="helv"):
    lines = []
    for para in text.split("\n"):
        lines += textwrap.wrap(para, width=int(width / ((0.6 if fontname == "cour" else 0.48) * fontsize))) or [""]
    height = (len(lines) + 0.8) * fontsize * 1.25
    rect = pymupdf.Rect(x0, y0, x0 + width, y0 + height)
    annot = page.add_freetext_annot(
        rect, "\n".join(lines), fontsize=fontsize, fontname=fontname,
        text_color=RED, fill_color=(1, 1, 0.92), border_width=0.6)
    annot.set_info(title=AUTHOR)
    annot.update()
    return rect


def fmt(x):
    return f"{x:g}"


def annotate(scan_pdf, grades, out_pdf):
    src = pymupdf.open(scan_pdf)
    doc = upright_copy(src)
    qs = grades["questions"]

    # Summary on the cover page
    total = sum(q["score"] for k, q in qs.items() if k != "Q6")
    bonus = qs.get("Q6", {}).get("score", 0) + qs.get("Q1", {}).get("bonus", 0)
    rows = [f"{label(k):<26} {fmt(qs[k]['score']):>4} / {qs[k]['max']}"
            + (f"  (+{fmt(qs[k]['bonus'])} bonus B1/B2)" if qs[k].get("bonus") else "")
            for k in QUESTION_PAGES if k in qs]
    summary = ("PROPOSED MARKS (to be reviewed)\n" + "\n".join(rows)
               + f"\nTotal: {fmt(total)} / 70   Bonus: +{fmt(bonus)}"
               + f"\nGrade: {fmt(total + bonus)} / 70")
    page = doc[0]
    freetext(page, 285, 30, 290, summary, fontsize=7.5, fontname="cour")

    # Score and comment at the top of each question
    for qid, pno in QUESTION_PAGES.items():
        if qid not in qs or pno > doc.page_count:
            continue
        q = qs[qid]
        head = f"{label(qid)}: {fmt(q['score'])} / {q['max']}"
        if q.get("bonus"):
            head += f"   (bonus B1/B2: +{fmt(q['bonus'])})"
        text = head + ("\n" + q["comment"] if q.get("comment") else "")
        freetext(doc[pno - 1], 30, 4, doc[pno - 1].rect.width - 60, text)

    # Pinpoint remarks: sticky notes in the right margin
    for note in grades.get("notes", []):
        pno = int(note["page"])
        if not 1 <= pno <= doc.page_count:
            continue
        page = doc[pno - 1]
        y = min(max(float(note["y"]), 0.02), 0.97) * page.rect.height
        annot = page.add_text_annot((page.rect.width - 28, y), note["text"],
                                    icon="Comment")
        annot.set_colors(stroke=RED)
        annot.set_info(title=AUTHOR)
        annot.update()

    doc.save(out_pdf, garbage=3, deflate=True)


def main():
    scans, grades_dir, out = map(Path, sys.argv[1:4])
    out.mkdir(parents=True, exist_ok=True)
    for pdf in sorted(scans.glob("*.pdf")):
        g = grades_dir / (pdf.stem + ".json")
        if not g.exists():
            print(f"  (no grades for {pdf.stem}, skipped)")
            continue
        annotate(pdf, json.loads(g.read_text()), out / pdf.name)
        print(f"  {out / pdf.name}")


if __name__ == "__main__":
    main()
