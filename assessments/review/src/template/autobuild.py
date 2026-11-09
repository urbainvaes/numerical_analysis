"""Construction automatique de exam.json et regions.json à partir des PDF.

Le formulaire et le corrigé sont des PDF vectoriels propres : leur structure
logique (titres de parties, d'exercices, de sous-questions, et annotations de
points « [N pts] ») est lisible par PyMuPDF. On en déduit :

- exam.json : parties → exercices → sous-questions, avec barème (points) ;
  l'éventuel QCM est détecté par analyse d'image (grille de cases) et ses
  solutions lues sur le corrigé ;
- regions.json : pour chaque feuille, la zone de réponse va de son titre au
  titre suivant (multi-segments si elle déborde sur la page d'après), côté
  élève d'après le formulaire vierge, côté corrigé d'après le corrigé (les
  paginations peuvent différer). Les zones sont volontairement généreuses
  (marge `pad`) pour capter les débordements de réponse.

Tout est portable Linux/Windows (PyMuPDF, pathlib, aucune commande shell).
"""

import re
import sys

import fitz  # PyMuPDF
import numpy as np

import qcm
from common import render_pdf_page, pdf_page_count

# Seuils de taille de police (en points) observés sur des PDF générés
# proprement. Réglables si la mise en page diffère.
SIZE_PART = 13.8        # « Partie N – … »
SIZE_EXERCISE = 11.8    # « Exercice N.M – … »
SIZE_SUB = 10.0         # « (a) », « (b) », …

REGION_PAD = 0.012      # marge généreuse autour des découpes (fraction de h)

_RE_PART = re.compile(r"^\s*Partie\s+([0-9]+)\b\s*[–\-:.]?\s*(.*)$", re.I)
_RE_EXO = re.compile(r"^\s*Exercice\s+([0-9]+(?:\.[0-9]+)?)\b\s*[–\-:.]?\s*(.*)$",
                     re.I)
# Titres des examens de numerical_analysis (Typst) : « Question N », « Implementation
# exercise N », précédés d'une icône (caractère non alphanumérique) et
# éventuellement suivis de « (bonus) ». Identifiants « QN » et « IN ».
_RE_EXO_EN = re.compile(r"^\W*(Question|Implementation exercise)\s+([0-9]+)\b"
                        r"\s*(\(bonus\))?\s*(.*)$", re.I)
_RE_SUB = re.compile(r"^\s*\(([a-z])\)")   # préfixe « (a) … » (gras + [pts])
_RE_PTS = re.compile(r"\[\s*([0-9]+(?:[.,][0-9]+)?)\s*(?:pts?|points?)\s*\]"
                     # badge « N marks » / « N bonus marks » seul sur sa ligne
                     r"|^\s*([0-9]+(?:[.,][0-9]+)?)\s+(?:bonus\s+)?marks\s*$", re.I)


def _pts_value(text):
    m = _RE_PTS.search(text)
    return float((m.group(1) or m.group(2)).replace(",", "."))
_BOLD = 1 << 4   # bit « gras » des flags PyMuPDF
_RE_FOOTER = re.compile(r"^\s*[0-9]+\s*/\s*[0-9]+\s*$")
_RE_QCM = re.compile(r"choix\s+multiples|\bQCM\b", re.I)


# ═══════════════════════════════════════════════════════════════════════
# Analyse de structure du PDF
# ═══════════════════════════════════════════════════════════════════════

def _iter_lines(pdf_path):
    """Itère les lignes : (page1based, y_frac, size, bold, text)."""
    doc = fitz.open(str(pdf_path))
    try:
        for pno in range(doc.page_count):
            page = doc[pno]
            h = page.rect.height or 1.0
            d = page.get_text("dict")
            for block in d.get("blocks", []):
                for line in block.get("lines", []):
                    spans = line.get("spans", [])
                    text = "".join(s["text"] for s in spans).strip()
                    if not text:
                        continue
                    size = max((s["size"] for s in spans), default=0.0)
                    bold = any(s["flags"] & _BOLD for s in spans)
                    y = line["bbox"][1] / h
                    yield pno + 1, y, size, bold, text
    finally:
        doc.close()


def extract_headings(pdf_path):
    """Liste ordonnée des titres : dicts {kind, num, letter, label, max,
    page, y}. kind ∈ {part, exercise, sub}. max = points si « [N pts] »."""
    lines = list(_iter_lines(pdf_path))
    headings = []
    for i, (page, y, size, bold, text) in enumerate(lines):
        if _RE_FOOTER.match(text):
            continue
        kind = num = letter = None
        label = text
        bonus = False
        m = _RE_PART.match(text)
        m_en = _RE_EXO_EN.match(text)
        if m and size >= SIZE_PART - 1.5:
            kind, num, label = "part", m.group(1), text
        elif m_en and size >= SIZE_EXERCISE - 1.0:
            kind = "exercise"
            num = m_en.group(1)[0].upper() + m_en.group(2)
            bonus = bool(m_en.group(3))
            label = re.sub(r"^\W*", "", text)
        else:
            m = _RE_EXO.match(text)
            if m and size >= SIZE_EXERCISE - 1.0:
                kind, num, label = "exercise", m.group(1), text
            else:
                m = _RE_SUB.match(text)
                # sous-question : « (a) … » EN GRAS et suivi d'un « [N pts] »
                # (le corps de texte, non gras, partage la même taille).
                if m and bold and _next_is_pts(lines, i):
                    kind, letter, label = "sub", m.group(1), text
        if kind is None:
            continue
        # Fusionne les lignes de continuation du titre (même taille, ni
        # nouvelle rubrique ni marqueur de points) — ex. « … avec » + « shift »
        j = i + 1
        while j < len(lines):
            p2, y2, s2, b2, t2 = lines[j]
            if p2 != page or abs(s2 - size) > 0.6:
                break
            if (_RE_PART.match(t2) or _RE_EXO.match(t2) or _RE_EXO_EN.match(t2)
                    or _RE_PTS.search(t2) or _RE_FOOTER.match(t2)
                    or (kind == "sub" and _RE_SUB.match(t2))):
                break
            label += " " + t2
            j += 1
        headings.append({"kind": kind, "num": num, "letter": letter,
                         "label": label.strip(), "max": None, "bonus": bonus,
                         "page": page, "y": y})
    _attach_points(pdf_path, headings)
    return headings


def _next_is_pts(lines, i):
    """Vrai si un marqueur « [N pts] » suit de près la ligne i (même page)."""
    page, y0 = lines[i][0], lines[i][1]
    for page2, y2, _s, _b, text in lines[i + 1:i + 4]:
        if page2 != page or y2 - y0 > 0.04:
            break
        if _RE_PTS.search(text):
            return True
    return False


def _attach_points(pdf_path, headings):
    """Rattache chaque « [N pts] » au titre qui le précède immédiatement."""
    marks = [(page, y, _pts_value(text))
             for page, y, _size, _bold, text in _iter_lines(pdf_path)
             if _RE_PTS.search(text)]
    for page, y, pts in marks:
        best, best_d = None, 1e9
        for hd in headings:
            if hd["page"] != page:
                continue
            d = y - hd["y"]
            if -0.01 <= d < best_d:   # le titre est juste au-dessus du marqueur
                best, best_d = hd, d
        if best is not None and best_d < 0.06:
            best["max"] = pts if pts != int(pts) else int(pts)


# ═══════════════════════════════════════════════════════════════════════
# Détection automatique du QCM (grille de cases)
# ═══════════════════════════════════════════════════════════════════════

def _qcm_band(form_pdf, page):
    """Bande verticale [y0, y1] de la grille QCM sur `page`, bornée par le
    titre de la partie QCM et le titre suivant (fractions de hauteur)."""
    headings = [hd for hd in extract_headings(form_pdf) if hd["page"] == page]
    headings.sort(key=lambda hd: hd["y"])
    y0, y1 = 0.04, 0.98
    for i, hd in enumerate(headings):
        if hd["kind"] == "part" and _RE_QCM.search(hd["label"]):
            y0 = hd["y"] + 0.03
            nxt = [h["y"] for h in headings[i + 1:] if h["y"] > hd["y"]]
            y1 = (min(nxt) - 0.01) if nxt else 0.98
            break
    return [max(0.0, y0), min(1.0, y1)]


def _detect_rows(blank, band, columns, min_w, max_w):
    """Détecte les rangées de cases dans la bande, en exigeant ≥ 2×colonnes
    segments par ligne (rejette le bruit). Retourne (per_row, pairs) où
    per_row = [(cy, [cellules par colonne])] et pairs = [(top, bot)]."""
    h, w = blank.shape
    need = 2 * columns
    line_ys = [y for y in range(int(band[0] * h), int(band[1] * h))
               if len(qcm._box_edge_runs(blank[y, :], min_w, max_w)) >= need]
    if not line_ys:
        return None, None
    groups = []
    for y in line_ys:
        if groups and y - groups[-1][-1] <= 3:
            groups[-1].append(y)
        else:
            groups.append([y])
    border_ys = [int(np.mean(g)) for g in groups]
    if len(border_ys) < 2 or len(border_ys) % 2:
        return None, None
    pairs = [(border_ys[2 * k], border_ys[2 * k + 1])
             for k in range(len(border_ys) // 2)]
    heights = [b - t for t, b in pairs]
    med = sorted(heights)[len(heights) // 2]
    if any(abs(hh - med) > 10 for hh in heights):   # rangées incohérentes
        return None, None
    per_row = []
    for top, bot in pairs:
        cy = (top + bot) // 2
        runs = sorted(set(qcm._box_edge_runs(blank[top, :], min_w, max_w)
                          + qcm._box_edge_runs(blank[bot, :], min_w, max_w)))
        merged = []
        for c in runs:
            if merged and c - merged[-1] <= 6:
                merged[-1] = (merged[-1] + c) // 2
            else:
                merged.append(c)
        by_col = [[] for _ in range(columns)]
        for c in merged:                              # même découpe que calibrate
            by_col[min(columns - 1, c * columns // w)].append(c)
        if any(len(cell) == 0 for cell in by_col):    # colonne vide → invalide
            return None, None
        per_row.append((cy, by_col))
    return per_row, pairs


def autodetect_qcm(form_pdf, corrige_pdf, page, dpi=300, pixel_thresh=210):
    """Détecte la grille QCM sur la page `page` du formulaire vierge et lit
    les solutions sur le corrigé. Retourne (cfg, ok, total) ou (None, 0, 0).

    Cherche le nombre de colonnes ; pour chacun, détecte les rangées dans la
    bande issue de la structure, déduit les types, calibre et vérifie sur le
    corrigé. Retient la configuration au meilleur score.
    """
    blank = render_pdf_page(form_pdf, page, dpi)
    band = _qcm_band(form_pdf, page)
    min_w, max_w = 28, 52
    corr_img, fb = qcm.align_scan(render_pdf_page(corrige_pdf, page, dpi), blank)
    if fb:
        print("  ⚠ alignement du corrigé en repli (resize)")

    best = None  # (ok, n, cfg)
    for columns in (2, 1, 3, 4):
        per_row, pairs = _detect_rows(blank, band, columns, min_w, max_w)
        if not per_row:
            continue
        types = []
        for col in range(columns):
            for cy, by_col in per_row:
                nb = len(by_col[col])
                types.append("vf" if nb == 2 else nb)
        n = len(types)
        tops = [t for t, _ in pairs]
        bots = [b for _, b in pairs]
        y_band = [max(0.0, min(tops) / blank.shape[0] - 0.02),
                  min(1.0, max(bots) / blank.shape[0] + 0.02)]
        bw = [max(20, min(b - t for t, b in pairs) - 6),
              max(b - t for t, b in pairs) + 8]
        cfg = {"page": page, "dpi": dpi, "types": types,
               "solutions": ["V" if t == "vf" else "a" for t in types],
               "grid": {"columns": columns, "y_band": y_band, "box_width": bw}}
        try:
            calib = qcm.calibrate(blank, cfg, pixel_thresh=pixel_thresh,
                                  verbose=False)
        except RuntimeError:
            continue
        solutions, undecided = [], []
        for q in range(1, n + 1):
            fills = {opt: qcm._roi_fill(corr_img, b["cx"], b["cy"], pixel_thresh)
                     for opt, b in calib["positions"][str(q)].items()}
            opt, top_fill = max(fills.items(), key=lambda kv: kv[1])
            other = max((f for o, f in fills.items() if o != opt), default=0.0)
            solutions.append(opt)
            if not (top_fill > 0.20 and top_fill > 2 * other):
                undecided.append(q)
        cfg["solutions"] = solutions
        ok = qcm.verify(calib, corr_img, cfg)
        if best is None or ok > best[0]:
            best = (ok, n, cfg, undecided)

    if best is None:
        print("  (aucune grille QCM exploitable détectée)")
        return None, 0, 0
    ok, n, cfg, undecided = best
    if ok < 0.6 * n:
        print(f"  ⚠ QCM peu fiable ({ok}/{n} vérifiées) — vérifier exam.json")
    if undecided:
        print(f"  ⚠ QCM : solution(s) ambiguë(s) à vérifier dans exam.json : "
              f"{undecided}")
    return cfg, ok, n


# ═══════════════════════════════════════════════════════════════════════
# Construction de exam.json
# ═══════════════════════════════════════════════════════════════════════

def _slug_label(text):
    return re.sub(r"\s+", " ", text).strip()


def build_exam(corrige_pdf, form_pdf, session, title,
               scale=None, dpi=300):
    """Assemble le dict exam.json depuis la structure du corrigé ; détecte
    et insère le QCM s'il y en a un."""
    default_scale = scale is None
    scale = scale or {"max": 20, "rounding": 0.25}
    headings = extract_headings(corrige_pdf)
    if not headings:
        sys.exit("Aucun titre détecté dans le corrigé : structure illisible.")

    parts, cur_part, cur_ex = [], None, None
    for hd in headings:
        if hd["kind"] == "part":
            cur_part = {"title": hd["label"], "exercises": [],
                        "_qcm": bool(_RE_QCM.search(hd["label"])),
                        "_page": hd["page"]}
            parts.append(cur_part)
            cur_ex = None
        elif hd["kind"] == "exercise":
            if cur_part is None:
                cur_part = {"title": "Partie", "exercises": [], "_qcm": False,
                            "_page": hd["page"]}
                parts.append(cur_part)
            cur_ex = {"id": hd["num"], "label": _slug_label(hd["label"]),
                      "max": hd["max"], "bareme": "", "subs": []}
            if hd.get("bonus"):
                cur_ex["bonus"] = True
            cur_part["exercises"].append(cur_ex)
        elif hd["kind"] == "sub":
            if cur_ex is None:
                continue
            sid = f"{cur_ex['id']}{hd['letter']}"
            cur_ex["subs"].append({"id": sid, "label": _slug_label(hd["label"]),
                                   "max": hd["max"] or 0, "bareme": ""})

    # Finalise les exercices : somme des sous-questions, nettoyage
    for part in parts:
        for ex in part["exercises"]:
            if ex["subs"]:
                ex["max"] = sum(s["max"] for s in ex["subs"])
            else:
                ex.pop("subs")
                if not ex["max"]:
                    ex["max"] = 1
                    print(f"  ⚠ {ex['id']} : points absents, max=1 par défaut "
                          f"(à corriger dans exam.json)")

    # QCM : partie marquée « choix multiples » (ou 1ʳᵉ partie sans exercices)
    qcm_part = next((p for p in parts if p["_qcm"]), None)
    if qcm_part is None:
        qcm_part = next((p for p in parts if not p["exercises"]), None)
    if qcm_part is not None:
        cfg, ok, n = autodetect_qcm(form_pdf, corrige_pdf, qcm_part["_page"], dpi)
        if cfg:
            print(f"  QCM détecté p.{qcm_part['_page']} : {n} questions, "
                  f"{cfg['grid']['columns']} colonnes, "
                  f"vérification corrigé {ok}/{n}")
            qcm_part["exercises"].insert(0, {
                "id": "qcm", "label": _slug_label(qcm_part["title"]),
                "max": n, "bareme": "+1 bonne réponse · 0 absence ou multiple · "
                "−1/(N−1) mauvaise réponse", "qcm": cfg})

    # Retire les parties vides + champs internes
    parts = [p for p in parts if p["exercises"]]
    for p in parts:
        p.pop("_qcm", None)
        p.pop("_page", None)

    if default_scale:
        # Note finale sur le total des points hors bonus (ex. /70)
        scale["max"] = sum(ex["max"] for p in parts for ex in p["exercises"]
                           if not ex.get("bonus")) or 20
    return {"session": session, "title": title, "scale": scale, "parts": parts}


# ═══════════════════════════════════════════════════════════════════════
# Construction de regions.json (zones généreuses, multi-pages)
# ═══════════════════════════════════════════════════════════════════════

def _leaf_segments(headings, leaf_idx, n_pages, pad_top=0.006):
    """Segments {page, y0, y1} du titre `leaf_idx` au titre suivant."""
    cur = headings[leaf_idx]
    nxt = headings[leaf_idx + 1] if leaf_idx + 1 < len(headings) else None
    y0 = max(0.0, cur["y"] - pad_top)
    if nxt is None:
        return [{"page": cur["page"], "y0": round(y0, 4), "y1": 1.0}]
    if nxt["page"] == cur["page"]:
        return [{"page": cur["page"], "y0": round(y0, 4),
                 "y1": round(nxt["y"], 4)}]
    segs = [{"page": cur["page"], "y0": round(y0, 4), "y1": 1.0}]
    for p in range(cur["page"] + 1, nxt["page"]):
        segs.append({"page": p, "y0": 0.0, "y1": 1.0})
    if nxt["y"] > 0.01:
        segs.append({"page": nxt["page"], "y0": 0.0, "y1": round(nxt["y"], 4)})
    return segs


def _side_regions(pdf_path):
    """{leaf_id: [segments]} pour un côté (formulaire ou corrigé)."""
    headings = extract_headings(pdf_path)
    n_pages = pdf_page_count(pdf_path)
    # id de feuille pour chaque titre (None si non feuille : part, ou exercice
    # ayant des sous-questions)
    leaf_id = [None] * len(headings)
    cur_ex_num, ex_has_sub = None, {}
    # 1ʳᵉ passe : repère les exercices ayant des sous-questions
    for hd in headings:
        if hd["kind"] == "exercise":
            cur_ex_num = hd["num"]
            ex_has_sub[cur_ex_num] = False
        elif hd["kind"] == "sub" and cur_ex_num is not None:
            ex_has_sub[cur_ex_num] = True
    # 2ᵉ passe : attribue les ids de feuille
    cur_ex_num = None
    for i, hd in enumerate(headings):
        if hd["kind"] == "exercise":
            cur_ex_num = hd["num"]
            if not ex_has_sub.get(cur_ex_num) and not _RE_QCM.search(hd["label"]):
                leaf_id[i] = cur_ex_num
        elif hd["kind"] == "sub" and cur_ex_num is not None:
            leaf_id[i] = f"{cur_ex_num}{hd['letter']}"
    regions = {}
    for i, lid in enumerate(leaf_id):
        if lid is not None:
            regions[lid] = _leaf_segments(headings, i, n_pages)
    return regions


def build_regions(form_pdf, corrige_pdf, region_ids):
    """regions.json : {schema, pad, regions:{id:{student, corrige}}}."""
    student = _side_regions(form_pdf)
    corrige = _side_regions(corrige_pdf)
    full = [{"page": 1, "y0": 0.0, "y1": 1.0}]
    regions = {}
    for rid in region_ids:
        s = student.get(rid)
        c = corrige.get(rid)
        if s is None:
            print(f"  ⚠ région « {rid} » introuvable côté formulaire "
                  f"→ page entière (à ajuster)")
            s = full
        if c is None:
            print(f"  ⚠ région « {rid} » introuvable côté corrigé "
                  f"→ page entière (à ajuster)")
            c = full
        regions[rid] = {"student": s, "corrige": c}
    return {"schema": 1, "pad": REGION_PAD, "regions": regions}
