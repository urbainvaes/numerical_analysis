"""Export des copies annotées : notes et commentaires du correcteur en PDF.

Appelé par serve.py (bouton « Exporter les PDF annotés ») ou en ligne de
commande :

    python export_pdf.py --data out/<session>

Pour chaque élève, écrit `out/<session>/export_pdf/<NN>_<Nom>_<Prénom>.pdf` :
- pages redressées (sans /Rotate), pour que les annotations s'affichent à
  l'endroit ;
- page 1 : récapitulatif des notes (annotation FreeText) ;
- en tête de chaque question (d'après regions.json) : note, détail des
  sous-questions, réponses vrai/faux incorrectes et commentaires (FreeText).
Ce sont des annotations PDF standard, modifiables dans Okular (double-clic)
ou supprimables depuis le panneau Annotations (F6).
"""

import argparse
import json
import re
import textwrap
from pathlib import Path

import pymupdf

HERE = Path(__file__).resolve().parent
RED = (0.75, 0.05, 0.05)
FILL = (1, 1, 0.92)
AUTHOR = "Grader"


def _fmt(x):
    return "–" if x is None else f"{x:g}"


def _slug(text):
    s = re.sub(r"[^\w\-]+", "_", text.strip(), flags=re.UNICODE)
    return re.sub(r"_+", "_", s).strip("_")


def _upright_copy(src):
    """Copie de `src` dont chaque page est dessinée à l'endroit sans /Rotate."""
    out = pymupdf.open()
    for page in src:
        new = out.new_page(width=page.rect.width, height=page.rect.height)
        new.show_pdf_page(new.rect, src, page.number, rotate=-page.rotation)
    return out


def _wrap(text, width, fontsize, mono=False):
    chars = int(width / ((0.6 if mono else 0.5) * fontsize))
    lines = []
    for para in text.split("\n"):
        lines += textwrap.wrap(para, width=chars) or [""]
    return lines


def _freetext(page, x0, y0, width, lines, fontsize, mono=False):
    height = (len(lines) + 0.8) * fontsize * 1.25
    y0 = max(2.0, min(y0, page.rect.height - height - 2))
    rect = pymupdf.Rect(x0, y0, x0 + width, y0 + height)
    annot = page.add_freetext_annot(
        rect, "\n".join(lines), fontsize=fontsize,
        fontname="cour" if mono else "helv",
        text_color=RED, fill_color=FILL, border_width=0.6)
    annot.set_info(title=AUTHOR)
    annot.update()


def _exercises(data):
    """Exercices avec leurs feuilles (sous-questions, ou l'exercice lui-même)."""
    out = []
    for part in data["parts"]:
        for ex in part["exercises"]:
            leaves = [{**leaf, "bonus": bool(ex.get("bonus") or leaf.get("bonus"))}
                      for leaf in (ex.get("subs") or [ex])]
            out.append({**ex, "leaves": leaves, "has_subs": bool(ex.get("subs"))})
    return out


def _tf_wrong(leaf, answers):
    tf = leaf.get("truefalse")
    if not tf or not answers:
        return None
    return [item for item, sol in zip(tf["items"], tf["solutions"])
            if answers.get(item, "") != sol]


def _short(label):
    """« Question 2 — statement 1 » → « statement 1 »."""
    return label.split(" — ", 1)[-1]


def _ex_score(ex, g):
    """(score hors bonus ou None si incomplet, bonus, nb de feuilles notées)."""
    base, bonus, missing, graded = 0.0, 0.0, False, 0
    for leaf in ex["leaves"]:
        v = g.get(leaf["id"])
        if v is not None:
            graded += 1
        if leaf["bonus"]:
            bonus += v or 0
        elif v is None:
            missing = True
        else:
            base += v
    return (None if missing else base), bonus, graded


def export(data_dir, tool_dir=HERE):
    data_dir = Path(data_dir)
    data = json.loads((data_dir / "data.json").read_text(encoding="utf-8"))
    gdoc = json.loads((data_dir / "grades.json").read_text(encoding="utf-8"))
    regions = json.loads((Path(tool_dir) / "regions.json")
                         .read_text(encoding="utf-8"))["regions"]
    exercises = _exercises(data)
    grades = gdoc.get("grades", {})
    comments = gdoc.get("comments", {})
    tf_answers = gdoc.get("tf_answers", {})
    total_max = data["total_max"]

    out_dir = data_dir / "export_pdf"
    out_dir.mkdir(exist_ok=True)
    files = []
    for stu in data["students"]:
        sid = stu["id"]
        g = grades.get(sid, {})
        com = comments.get(sid, {})
        tfa = tf_answers.get(sid, {})
        src = pymupdf.open(str(data_dir / stu["pdf"]))
        doc = _upright_copy(src)
        src.close()

        # Récapitulatif sur la première page
        width_label = min(max(len(ex["label"]) for ex in exercises), 60)
        rows, base_total, bonus_total, incomplete = [], 0.0, 0.0, 0
        for ex in exercises:
            base, bonus, _ = _ex_score(ex, g)
            ex_bonus = all(l["bonus"] for l in ex["leaves"])
            if ex_bonus:
                bonus_total += bonus
                val = f"{_fmt(bonus if any(g.get(l['id']) is not None for l in ex['leaves']) else None):>5} / {_fmt(ex['max'])}  (bonus)"
            else:
                if base is None:
                    incomplete += 1
                else:
                    base_total += base
                bonus_total += bonus
                val = f"{_fmt(base):>5} / {_fmt(ex['max'])}"
                if bonus:
                    val += f"  + {bonus:g} bonus"
            rows.append(f"{ex['label'][:width_label]:<{width_label}} {val}")
        total = f"Total: {base_total:g} / {total_max:g}"
        if bonus_total:
            total += f" + {bonus_total:g} bonus = {base_total + bonus_total:g}"
        if incomplete:
            total += f"   ({incomplete} question(s) not fully graded)"
        page = doc[0]
        _freetext(page, 20, 20, page.rect.width - 40,
                  ["MARKS", *rows, "", total], 7, mono=True)

        # En tête de chaque question : note, détail des sous-questions,
        # réponses vrai/faux incorrectes, commentaires
        for ex in exercises:
            first = ex["leaves"][0]
            segs = regions.get(first["id"], {}).get("student") or []
            if not segs or not 0 <= segs[0]["page"] - 1 < doc.page_count:
                continue
            base, bonus, graded = _ex_score(ex, g)
            has_comment = any(com.get(l["id"], "").strip() for l in ex["leaves"])
            if not graded and not has_comment:
                continue          # question pas encore corrigée
            all_bonus = all(l["bonus"] for l in ex["leaves"])
            head = (f"{ex['label']}: {_fmt(bonus)} / {_fmt(ex['max'])} (bonus)"
                    if all_bonus else
                    f"{ex['label']}: {_fmt(base)} / {_fmt(ex['max'])}"
                    + (f"  + {bonus:g} bonus" if bonus else ""))
            lines = [head]
            for leaf in ex["leaves"]:
                v = g.get(leaf["id"])
                comment = com.get(leaf["id"], "").strip()
                wrong = _tf_wrong(leaf, tfa.get(leaf["id"]))
                detail = []
                if wrong is not None:
                    detail.append("incorrect or missing: " + ", ".join(wrong)
                                  if wrong else "all answers correct")
                if comment:
                    detail.append(comment)
                if not ex["has_subs"]:
                    lines += detail
                elif v is not None or detail:
                    lines.append(f"- {_short(leaf['label'])}: {_fmt(v)} / {_fmt(leaf['max'])}"
                                 + (" (bonus)" if leaf["bonus"] and not all_bonus else "")
                                 + (". " + ". ".join(detail) if detail else ""))
            page = doc[segs[0]["page"] - 1]
            width = page.rect.width - 60
            wrapped = _wrap("\n".join(lines), width, 8.5)
            height = (len(wrapped) + 0.8) * 8.5 * 1.25
            y_head = segs[0]["y0"] * page.rect.height
            _freetext(page, 30, y_head - height - 1, width, wrapped, 8.5)

        name = _slug(f"{stu['index'] + 1:02d}_{stu['last_name']}_{stu['first_name']}")
        path = out_dir / f"{name}.pdf"
        doc.save(str(path), garbage=3, deflate=True)
        doc.close()
        files.append(path.name)
    return out_dir, files


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="répertoire de session")
    args = ap.parse_args()
    out_dir, files = export(args.data)
    print(f"{len(files)} PDF annotés → {out_dir}")


if __name__ == "__main__":
    main()
