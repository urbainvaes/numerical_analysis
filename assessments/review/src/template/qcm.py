"""Moteur autonome de correction automatique de QCM par cases à cocher.

Entièrement paramétré par la section "qcm" d'un exercice de exam.json :

  "qcm": {
    "page": 1,                # page du formulaire portant la grille (1-based)
    "dpi": 300,               # résolution de travail
    "types": ["vf", 3, …],    # par question : "vf" ou nombre de choix (a, b…)
    "solutions": ["V", "b", …],
    "grid": {
      "columns": 2,           # questions réparties également en N colonnes
      "y_band": [0.15, 0.62], # bande verticale de la grille (fractions de h)
      "box_width": [35, 45]   # largeur des cases en pixels au dpi de travail
    }
  }

Principe :
- calibrate() détecte les cases sur le formulaire VIERGE par balayage de
  lignes (segments sombres de la largeur d'une case = bords horizontaux des
  carrés), robuste au moteur de rendu PDF ;
- verify() contrôle la calibration sur le formulaire corrigé (la case de la
  bonne réponse doit être nettement la plus remplie) ;
- extract_answers() lit un scan aligné (soustraction du fond du formulaire
  vierge, détection des réponses multiples) ;
- grade() applique le barème : +1 bonne réponse, −1/(N−1) mauvaise,
  0 absence ou réponse multiple.
"""

import cv2
import numpy as np

PIXEL_THRESH = 210  # seuil de pixel « sombre » (0-255)


def opt_labels(qtype):
    if qtype == "vf":
        return ["V", "F"]
    return [chr(ord("a") + i) for i in range(qtype)]


def n_choices(qtype):
    return 2 if qtype == "vf" else qtype


# ═══════════════════════════════════════════════════════════════════════
# Alignement d'un scan sur la page de référence
# ═══════════════════════════════════════════════════════════════════════

def _plausible(H, scan_shape, ref_shape, max_shift=0.08):
    """Vrai si la transformation H (scan → référence) déplace peu les coins
    de la page : un scanner ne déforme pas une page de plus de quelques %."""
    sh, sw = scan_shape
    rh, rw = ref_shape
    src = np.float32([[0, 0], [sw, 0], [sw, sh], [0, sh]]).reshape(-1, 1, 2)
    dst = np.float32([[0, 0], [rw, 0], [rw, rh], [0, rh]])
    warped = cv2.perspectiveTransform(src, H).reshape(-1, 2)
    shift = np.linalg.norm(warped - dst, axis=1).max() / np.hypot(rw, rh)
    area = cv2.contourArea(warped) / (rw * rh)
    return shift <= max_shift and 0.9 <= area <= 1.1


def _align_ecc(scan, ref, scale=0.25):
    """Recalage rigide (rotation + translation) par corrélation (ECC), sur des
    images réduites, en partant de l'identité. Pour les pages où l'appariement
    de points échoue (pages surtout manuscrites). None en cas d'échec."""
    ref_h, ref_w = ref.shape
    resized = cv2.resize(scan, (ref_w, ref_h))
    small_ref = cv2.resize(ref, None, fx=scale, fy=scale).astype(np.float32)
    small_scan = cv2.resize(resized, None, fx=scale, fy=scale).astype(np.float32)
    W = np.eye(2, 3, dtype=np.float32)
    try:
        _, W = cv2.findTransformECC(small_ref, small_scan, W, cv2.MOTION_EUCLIDEAN,
                                    (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 100, 1e-5),
                                    None, 5)
    except cv2.error:
        return None
    W[:, 2] /= scale
    H = np.vstack([W, [0, 0, 1]])
    if not _plausible(np.linalg.inv(H), ref.shape, ref.shape):
        return None
    return cv2.warpAffine(resized, W, (ref_w, ref_h),
                          flags=cv2.INTER_LINEAR + cv2.WARP_INVERSE_MAP,
                          borderValue=255)


def align_scan(scan, ref):
    """Recale un scan sur la référence (ORB + homographie RANSAC).

    L'homographie n'est retenue que si elle est plausible (assez de points
    concordants, coins de la page peu déplacés) ; sinon recalage rigide par
    corrélation (ECC), et en dernier recours simple redimensionnement.
    Retourne (image alignée, repli) où repli=True si l'homographie a été
    écartée.
    """
    ref_h, ref_w = ref.shape

    def fallback():
        aligned = _align_ecc(scan, ref)
        if aligned is None:
            aligned = cv2.resize(scan, (ref_w, ref_h))
        return aligned, True

    orb = cv2.ORB_create(nfeatures=2000)
    kp1, des1 = orb.detectAndCompute(ref, None)
    kp2, des2 = orb.detectAndCompute(scan, None)
    if des1 is None or des2 is None or len(kp1) < 10 or len(kp2) < 10:
        return fallback()
    matches = cv2.BFMatcher(cv2.NORM_HAMMING, crossCheck=True).match(des1, des2)
    good = [m for m in matches if m.distance < 70]
    if len(good) < 8:
        return fallback()
    src = np.float32([kp2[m.trainIdx].pt for m in good]).reshape(-1, 1, 2)
    dst = np.float32([kp1[m.queryIdx].pt for m in good]).reshape(-1, 1, 2)
    H, mask = cv2.findHomography(src, dst, cv2.RANSAC, 5.0)
    if H is None or mask is None or int(mask.sum()) < 30 \
            or not _plausible(H, scan.shape, ref.shape):
        return fallback()
    return cv2.warpPerspective(scan, H, (ref_w, ref_h),
                               borderValue=255), False


# ═══════════════════════════════════════════════════════════════════════
# Calibration sur le formulaire vierge
# ═══════════════════════════════════════════════════════════════════════

def _box_edge_runs(row, min_w, max_w):
    """Centres x des segments sombres de largeur ~case sur une ligne."""
    dark = np.where(row < 100)[0]
    if len(dark) < 2:
        return []
    centers = []
    start = dark[0]
    for i in range(1, len(dark)):
        if dark[i] - dark[i - 1] > 3:
            if min_w <= dark[i - 1] - start + 1 <= max_w:
                centers.append(int((start + dark[i - 1]) // 2))
            start = dark[i]
    if min_w <= dark[-1] - start + 1 <= max_w:
        centers.append(int((start + dark[-1]) // 2))
    return centers


def _roi_fill(img, cx, cy, pixel_thresh, half=9):
    x1, y1 = max(0, cx - half), max(0, cy - half)
    x2 = min(img.shape[1], cx + half)
    y2 = min(img.shape[0], cy + half)
    roi = img[y1:y2, x1:x2]
    return float(np.sum(roi < pixel_thresh) / roi.size) if roi.size else 0.0


def calibrate(blank, cfg, pixel_thresh=PIXEL_THRESH, verbose=True):
    """Détecte les positions des cases sur la page VIERGE rendue au dpi
    de travail. Retourne le dictionnaire de calibration."""
    types = cfg["types"]
    n = len(types)
    grid = cfg.get("grid", {})
    cols_n = grid.get("columns", 2)
    y0f, y1f = grid.get("y_band", [0.10, 0.90])
    min_w, max_w = grid.get("box_width", [35, 45])
    rows_n = n // cols_n
    h, w = blank.shape

    # Lignes de pixels contenant des bords de cases : au moins 2 segments
    # par colonne (écarte les bandes d'en-tête)
    line_ys = [y for y in range(int(y0f * h), int(y1f * h))
               if len(_box_edge_runs(blank[y, :], min_w, max_w)) >= 2 * cols_n]
    groups = []
    for y in line_ys:
        if groups and y - groups[-1][-1] <= 3:
            groups[-1].append(y)
        else:
            groups.append([y])
    border_ys = [int(np.mean(g)) for g in groups]
    if len(border_ys) != 2 * rows_n:
        raise RuntimeError(
            f"Calibration : {len(border_ys)} lignes de bords détectées, "
            f"attendu {2 * rows_n} (haut+bas × {rows_n} lignes). Ajuster "
            f"grid.y_band / grid.box_width dans exam.json ?")

    rows = []  # par ligne de la grille : (cy, [cases de chaque colonne])
    for k in range(rows_n):
        top, bot = border_ys[2 * k], border_ys[2 * k + 1]
        if not min_w - 5 <= bot - top <= max_w + 5:
            raise RuntimeError(f"Calibration : paire de bords incohérente "
                               f"(y={top}/{bot}) à la ligne {k + 1}")
        cy = (top + bot) // 2
        runs = sorted(set(_box_edge_runs(blank[top, :], min_w, max_w)
                          + _box_edge_runs(blank[bot, :], min_w, max_w)))
        merged = []
        for c in runs:  # fusionne les centres quasi identiques haut/bas
            if merged and c - merged[-1] <= 5:
                merged[-1] = (merged[-1] + c) // 2
            else:
                merged.append(c)
        by_col = [[] for _ in range(cols_n)]
        for c in merged:
            by_col[min(cols_n - 1, c * cols_n // w)].append(c)
        rows.append((cy, by_col))
        if verbose:
            print(f"  Ligne {k + 1}: y={cy}, colonnes={by_col}")

    positions, blank_fills = {}, {}
    for q in range(1, n + 1):
        col = (q - 1) // rows_n           # questions réparties par colonne
        cy, by_col = rows[(q - 1) % rows_n]
        cols = by_col[col]
        opts = opt_labels(types[q - 1])
        if len(cols) != len(opts):
            raise RuntimeError(f"Calibration : Q{q} attend {len(opts)} cases "
                               f"({types[q-1]!r}), {len(cols)} détectées "
                               f"({cols}). exam.json et formulaire "
                               f"correspondent-ils ?")
        positions[str(q)] = {
            opt: {"cx": cols[i], "cy": cy, "w": 40, "h": 40}
            for i, opt in enumerate(opts)}
        blank_fills[str(q)] = {
            opt: _roi_fill(blank, cols[i], cy, pixel_thresh)
            for i, opt in enumerate(opts)}

    return {"positions": positions, "blank_fills": blank_fills,
            "image_shape": {"w": w, "h": h}, "pixel_thresh": pixel_thresh}


def verify(calib, corrige_aligned, cfg):
    """Vérifie la calibration sur le corrigé DÉJÀ ALIGNÉ sur le vierge.
    Retourne le nombre de questions validées (case correcte nettement la
    plus remplie)."""
    pixel_thresh = calib["pixel_thresh"]
    sols = cfg["solutions"]
    ok = 0
    for q in range(1, len(sols) + 1):
        correct = sols[q - 1]
        fills = {opt: _roi_fill(corrige_aligned, b["cx"], b["cy"], pixel_thresh)
                 for opt, b in calib["positions"][str(q)].items()}
        unchecked = max(f for o, f in fills.items() if o != correct)
        if fills[correct] > 0.20 and fills[correct] > 2 * unchecked:
            ok += 1
        else:
            print(f"  ⚠ Q{q}: case {correct} remplie à {fills[correct]:.3f} "
                  f"vs max non cochée {unchecked:.3f}")
    return ok


# ═══════════════════════════════════════════════════════════════════════
# Lecture d'un scan et notation
# ═══════════════════════════════════════════════════════════════════════

def _box_fill_search(scan, box, half=9, search=3, pixel_thresh=PIXEL_THRESH):
    """Remplissage max dans une petite fenêtre autour du centre nominal
    (tolère les marques décentrées). Retourne (fill, dx, dy)."""
    best, bdx, bdy = 0.0, 0, 0
    for dx in range(-search, search + 1, 3):
        for dy in range(-search, search + 1, 3):
            f = _roi_fill(scan, box["cx"] + dx, box["cy"] + dy,
                          pixel_thresh, half)
            if f > best:
                best, bdx, bdy = f, dx, dy
    return best, bdx, bdy


def _vicinity_ink(scan, blank, boxes, pixel_thresh,
                  band_half=28, margin=140, box_half=26, dilate_px=7,
                  wide_labels=None, wide_half=55):
    """Encre ajoutée par l'élève AUTOUR des cases d'une question (bande
    horizontale couvrant la ligne de cases, cases elles-mêmes neutralisées).

    Les pixels sombres du scan situés à proximité (± dilate_px/2) d'un trait
    imprimé du formulaire vierge sont ignorés : robuste aux petits décalages
    et épaississements résiduels du réalignement. Une zone élargie est
    neutralisée autour des cases de wide_labels (cases clairement marquées) :
    une marque qui déborde un peu reste une réponse valide.
    Retourne le NOMBRE de pixels d'encre « nouvelle » dans la bande.
    """
    wide_labels = wide_labels or ()
    h, w = scan.shape
    cys = [b["cy"] for b in boxes.values()]
    cxs = [b["cx"] for b in boxes.values()]
    cy = int(np.mean(cys))
    y1, y2 = max(0, cy - band_half), min(h, cy + band_half)
    x1 = max(0, min(cxs) - margin)
    x2 = min(w, max(cxs) + margin)
    if y2 <= y1 or x2 <= x1:
        return 0
    s = scan[y1:y2, x1:x2].copy()
    b = blank[y1:y2, x1:x2].copy()
    for label, box in boxes.items():  # neutralise les cases (croix légitimes)
        half = wide_half if label in wide_labels else box_half
        bx1 = max(0, box["cx"] - half - x1)
        bx2 = min(x2 - x1, box["cx"] + half - x1)
        by1 = max(0, box["cy"] - half - y1)
        by2 = min(y2 - y1, box["cy"] + half - y1)
        s[by1:by2, bx1:bx2] = 255
        b[by1:by2, bx1:bx2] = 255
    printed = cv2.dilate((b < pixel_thresh).astype(np.uint8),
                         np.ones((dilate_px, dilate_px), np.uint8))
    return int(np.sum((s < pixel_thresh) & (printed == 0)))


def extract_answers(scan_aligned, calib, cfg, blank_img,
                    min_delta=0.04, min_gap=0.03, search=3,
                    vicinity_min_px=40, multi_uniform_ratio=0.55):
    """Réponses {n° question → label | "" | "MULTI"} d'un scan aligné.

    Retourne (answers, decidable) où decidable est un dict {q: True/False}
    indiquant si la réponse est automatiquement décidable.

    Principe de précaution : plutôt indécidable qu'une note fausse.
    Sont déclarés indécidables (le correcteur tranche sur l'image) :
    - plusieurs cases marquées de façon DISPARATE (l'une griffonnée/raturée,
      l'autre cochée proprement : probable annulation) — en revanche des
      cases marquées de la même façon sont un MULTI assumé, décidable
      (0 pt) ;
    - toute inscription DANS LA BANDE autour des cases mais hors cases
      (croix à côté, réponse écrite en marge, rature) ;
    - des marques trop faibles ou sans écart net entre cases.
    Une case unique très remplie reste une réponse valide (certains élèves
    noircissent la case au lieu de la cocher) ; une marque qui déborde un
    peu de sa case reste une réponse valide.
    """
    pixel_thresh = calib["pixel_thresh"]
    types = cfg["types"]
    answers = {}
    decidable = {}
    for q in range(1, len(types) + 1):
        labels = opt_labels(types[q - 1])
        boxes = {label: calib["positions"][str(q)][label] for label in labels}
        deltas = {}
        for label in labels:
            box = boxes[label]
            f_test, dx, dy = _box_fill_search(scan_aligned, box,
                                              search=search,
                                              pixel_thresh=pixel_thresh)
            # fond mesuré à la MÊME position : les bords de case s'annulent
            f_blank = _roi_fill(blank_img, box["cx"] + dx, box["cy"] + dy,
                                pixel_thresh)
            deltas[label] = f_test - f_blank
        marked = [o for o, d in deltas.items() if d > min_delta]
        if len(marked) > 1:
            answers[q] = "MULTI"
            # Cases marquées de façon homogène = réponse multiple assumée
            # (0 pt, décidable) ; remplissages disparates = probable
            # annulation (case griffonnée vs cochée) → le correcteur tranche
            fm = [float(deltas[o]) for o in marked]
            uniform = min(fm) >= multi_uniform_ratio * max(fm)
            decidable[q] = bool(uniform and _vicinity_ink(
                scan_aligned, blank_img, boxes, pixel_thresh,
                wide_labels=set(marked)) <= vicinity_min_px)
            continue
        # Inscription autour des cases (hors cases) → le correcteur tranche.
        # Si une seule case est marquée, son voisinage immédiat est toléré
        # (croix qui déborde un peu = réponse valide).
        wide = {marked[0]} if len(marked) == 1 else None
        if _vicinity_ink(scan_aligned, blank_img, boxes, pixel_thresh,
                         wide_labels=wide) > vicinity_min_px:
            answers[q] = ""
            decidable[q] = False
            continue
        ranked = sorted(deltas.items(), key=lambda kv: -kv[1])
        best_label, best_d = ranked[0]
        second_d = ranked[1][1] if len(ranked) > 1 else 0.0
        if best_d > min_delta and (best_d - second_d) > min_gap:
            answers[q] = best_label
            decidable[q] = True
        elif best_d <= min_delta / 2:
            # zone vraiment vide : aucune case cochée → 0, décidable
            answers[q] = ""
            decidable[q] = True
        else:
            # marques faibles ou ambiguës : à trancher visuellement
            answers[q] = ""
            decidable[q] = False
    return answers, decidable


def grade(answers, cfg):
    """Applique le barème (+1 / −1/(N−1) / 0) et construit le détail.

    Retourne {"weighted", "raw", "detail": [{q, type, n, given, expected,
    points, status}, …]}.
    """
    types, sols = cfg["types"], cfg["solutions"]
    total, raw, detail = 0.0, 0, []
    for q in range(1, len(types) + 1):
        ans = answers.get(q, "")
        expected = sols[q - 1]
        N = n_choices(types[q - 1])
        if ans == expected and ans not in ("", "MULTI"):
            pt, status = 1.0, "✓"
            raw += 1
        elif ans in ("", "MULTI"):
            pt, status = 0.0, ("—" if ans == "" else "M")
        else:
            pt, status = -1.0 / (N - 1), "✗"
        total += pt
        detail.append({
            "q": q,
            "type": "VF" if types[q - 1] == "vf" else str(types[q - 1]),
            "n": N,
            "given": ans,
            "expected": expected,
            "points": round(pt, 2),
            "status": status,
        })
    return {"weighted": round(total, 2), "raw": raw, "detail": detail}
