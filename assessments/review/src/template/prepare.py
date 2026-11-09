#!/usr/bin/env python3
"""Phase A de l'outil de correction générique : préparation des données pour
le synoptique web (serve.py). L'examen est décrit dans exam.json.

Sous-commandes :
    autobuild         génère exam.json + regions.json depuis les PDF de réf.
    check             valide exam.json et les fichiers de référence
    calibrate         calibration des cases du QCM (si l'examen en a un)
    rulers            pages de référence avec règle graduée (réglage régions)
    init-regions      squelette de regions.json (si absent)
    preview-regions   applique regions.json au formulaire vierge + corrigé
    make-demo         fabrique un PDF de scans synthétiques (3 faux étudiants)
    run               pipeline complet → out/<session>/ (images, data.json,
                      grades.json)

Exemple (jour J) :
    python prepare.py run --students students.csv --scans scans.pdf --out out/session
    python serve.py --data out/session
"""

import argparse
import csv
import datetime
import sys
from pathlib import Path

import cv2
import fitz
import numpy as np

from common import (HERE, REF_DIR, REF_FORM_PDF, REF_CORRIGE_PDF,
                    REF_EXAM_PDF, REF_DETCORR_PDF, CALIB_FILE,
                    REGIONS_FILE, EXAM_FILE, PAGE_DPI, render_pdf_page,
                    pdf_page_count, atomic_write_json, read_json, imwrite,
                    imread_gray)
import exam_config
import qcm

JPEG_QUALITY = 85


# ═══════════════════════════════════════════════════════════════════════
# Helpers
# ═══════════════════════════════════════════════════════════════════════

def load_exam(args):
    return exam_config.load_exam(args.exam or EXAM_FILE)


def check_refs(args):
    form = Path(args.ref_form or REF_FORM_PDF)
    corrige = Path(args.ref_corrige or REF_CORRIGE_PDF)
    for p, what in ((form, "formulaire vierge"), (corrige, "formulaire corrigé")):
        if not p.exists():
            sys.exit(f"PDF de référence manquant ({what}) : {p}\n"
                     f"  → le déposer dans ref/ ou le passer via "
                     f"--ref-form / --ref-corrige")
    return form, corrige


def render_doc_page(doc, page_index0, dpi):
    pix = doc[page_index0].get_pixmap(
        matrix=fitz.Matrix(dpi / 72, dpi / 72), colorspace=fitz.csGRAY)
    arr = np.frombuffer(pix.samples, dtype=np.uint8)
    return arr.reshape(pix.height, pix.stride)[:, :pix.width].copy()


def crop_segments(pages, segments, pad):
    """Empile verticalement les segments {page, y0, y1} (fractions de h)."""
    parts = []
    for seg in segments:
        img = pages[seg["page"]]
        h = img.shape[0]
        y0 = max(0, int(round((seg["y0"] - pad) * h)))
        y1 = min(h, int(round((seg["y1"] + pad) * h)))
        if y1 <= y0:
            raise ValueError(f"segment vide : {seg}")
        parts.append(img[y0:y1, :])
    if len(parts) == 1:
        return parts[0]
    w = max(p.shape[1] for p in parts)
    parts = [cv2.copyMakeBorder(p, 0, 0, 0, w - p.shape[1],
                                cv2.BORDER_CONSTANT, value=255)
             if p.shape[1] < w else p for p in parts]
    sep = np.full((8, w), 180, np.uint8)
    stacked = []
    for i, p in enumerate(parts):
        if i:
            stacked.append(sep)
        stacked.append(p)
    return np.vstack(stacked)


EMPTY_INK_MAX_PX = 150  # en dessous : zone considérée comme vierge


def region_ink(student_pages, ref_pages, segments, pad,
               pixel_thresh=210, mask_thresh=245, dilate_px=9, inset=25,
               max_shift=30):
    """Encre ajoutée par l'élève dans une zone (segments {page, y0, y1}).

    Compte les pixels sombres du scan aligné qui ne sont pas à proximité
    d'un trait imprimé du formulaire vierge. Robustesse :
    - recalage local fin du crop par corrélation de phase (les pages pauvres
      en points ORB peuvent rester localement décalées après alignement) ;
    - masque de TOUT l'imprimé, même gris clair (mask_thresh), dilaté de
      ± dilate_px/2 : un trait clair assombri par le rééchantillonnage ne
      compte pas comme de l'encre élève ;
    - bords du crop ignorés (inset) : artefacts de numérisation.
    """
    total = 0
    for seg in segments:
        def fcrop(img):
            h = img.shape[0]
            y0 = max(0, int(round((seg["y0"] - pad) * h)))
            y1 = min(h, int(round((seg["y1"] + pad) * h)))
            return img[y0:y1, :]
        s = fcrop(student_pages[seg["page"]])
        b = fcrop(ref_pages[seg["page"]])
        if s.shape != b.shape:
            s = cv2.resize(s, (b.shape[1], b.shape[0]))
        # recalage local fin (translation estimée par corrélation de phase)
        (dx, dy), _ = cv2.phaseCorrelate(b.astype(np.float32),
                                         s.astype(np.float32))
        if abs(dx) <= max_shift and abs(dy) <= max_shift:
            m = np.float32([[1, 0, -dx], [0, 1, -dy]])
            s = cv2.warpAffine(s, m, (s.shape[1], s.shape[0]),
                               borderValue=255)
        if s.shape[0] <= 2 * inset or s.shape[1] <= 2 * inset:
            continue
        s = s[inset:-inset, inset:-inset]
        b = b[inset:-inset, inset:-inset]
        printed = cv2.dilate((b < mask_thresh).astype(np.uint8),
                             np.ones((dilate_px, dilate_px), np.uint8))
        total += int(np.sum((s < pixel_thresh) & (printed == 0)))
    return total


def parse_students(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        required = {"id", "first_name", "last_name", "email"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            sys.exit(f"CSV étudiants : en-tête attendu contenant "
                     f"{sorted(required)}, trouvé {reader.fieldnames}")
        students = [{k: (row.get(k) or "").strip() for k in required}
                    for row in reader]
    ids = [s["id"] for s in students]
    if len(set(ids)) != len(ids):
        dup = sorted({i for i in ids if ids.count(i) > 1})
        sys.exit(f"CSV étudiants : ids dupliqués : {dup}")
    if not students:
        sys.exit("CSV étudiants vide")
    return students


def serialize_parts(exam):
    """Parties/exercices pour data.json (sans la config QCM, trop lourde)."""
    parts = []
    for part in exam["parts"]:
        exercises = []
        for ex in part["exercises"]:
            out = {k: ex[k] for k in ("id", "label", "max") if k in ex}
            out["bareme"] = ex.get("bareme", "")
            out["subs"] = ex.get("subs")
            out["is_qcm"] = bool(ex.get("qcm"))
            if ex.get("bonus"):
                out["bonus"] = True
            if ex.get("truefalse"):
                # Vrai/faux saisi à la main : {"items", "solutions", "points"}
                out["truefalse"] = ex["truefalse"]
            exercises.append(out)
        parts.append({"title": part["title"], "exercises": exercises})
    return parts


# ═══════════════════════════════════════════════════════════════════════
# autobuild : génération de exam.json + regions.json depuis les PDF
# ═══════════════════════════════════════════════════════════════════════

def cmd_autobuild(args):
    import autobuild
    form, corrige = check_refs(args)
    if EXAM_FILE.exists() and not args.force:
        sys.exit(f"{EXAM_FILE} existe déjà (utiliser --force pour régénérer).")
    session = args.session or HERE.name
    title = args.title or session
    print(f"Analyse de la structure du corrigé : {corrige}")
    exam = autobuild.build_exam(corrige, form, session, title)
    exam_config.validate_exam(exam)         # garde-fou
    atomic_write_json(EXAM_FILE, exam)
    print(f"  → {EXAM_FILE}")
    print(f"Construction des zones de découpe (formulaire ↔ corrigé)")
    regions = autobuild.build_regions(form, corrige,
                                      exam_config.region_ids(exam))
    atomic_write_json(REGIONS_FILE, regions)
    print(f"  → {REGIONS_FILE} ({len(regions['regions'])} zones)")
    print("Brouillon généré. Ajustez si besoin exam.json / regions.json "
          "(voir `rulers` et `preview-regions`).")


# ═══════════════════════════════════════════════════════════════════════
# check / calibrate
# ═══════════════════════════════════════════════════════════════════════

def cmd_check(args):
    exam = load_exam(args)
    form, corrige = check_refs(args)
    print(f"  formulaire vierge : {form} ({pdf_page_count(form)} pages)")
    print(f"  formulaire corrigé : {corrige} ({pdf_page_count(corrige)} pages)")
    missing = [rid for rid in exam_config.region_ids(exam)
               if not REGIONS_FILE.exists()
               or rid not in read_json(REGIONS_FILE).get("regions", {})]
    if missing:
        print(f"  ⚠ zones de découpe manquantes dans regions.json : {missing}")
    else:
        print("  regions.json : toutes les zones sont définies")
    qex = exam_config.qcm_exercise(exam)
    if qex:
        print(f"  QCM « {qex['id']} » : {len(qex['qcm']['types'])} questions, "
              f"calibration {'présente' if CALIB_FILE.exists() else 'À FAIRE '
              '(python prepare.py calibrate)'}")
    else:
        print("  pas de QCM dans cet examen (correction 100 % manuelle)")


def cmd_calibrate(args):
    exam = load_exam(args)
    form, corrige = check_refs(args)
    qex = exam_config.qcm_exercise(exam)
    if qex is None:
        print("Pas d'exercice QCM dans exam.json : calibration inutile.")
        return
    cfg = qex["qcm"]
    dpi = cfg.get("dpi", 300)
    blank = render_pdf_page(form, cfg["page"], dpi)
    print(f"  Formulaire vierge p.{cfg['page']} : "
          f"{blank.shape[1]}x{blank.shape[0]} @{dpi} dpi")
    calib = qcm.calibrate(blank, cfg, pixel_thresh=args.pixel_thresh)
    REF_DIR.mkdir(exist_ok=True)
    atomic_write_json(CALIB_FILE, calib)
    n_pos = sum(len(v) for v in calib["positions"].values())
    print(f"  {n_pos} cases / {len(calib['positions'])} questions "
          f"→ {CALIB_FILE}")
    corr_img, fb = qcm.align_scan(render_pdf_page(corrige, cfg["page"], dpi),
                                  blank)
    if fb:
        print("  ⚠ alignement du corrigé en repli (resize)")
    ok = qcm.verify(calib, corr_img, cfg)
    n = len(cfg["types"])
    print(f"  Vérification contre le corrigé : {ok}/{n}")
    if ok != n:
        sys.exit("Calibration non validée par le corrigé — vérifier que "
                 "types/solutions de exam.json correspondent au formulaire.")


# ═══════════════════════════════════════════════════════════════════════
# rulers / init-regions / preview-regions
# ═══════════════════════════════════════════════════════════════════════

def cmd_rulers(args):
    load_exam(args)
    form, corrige = check_refs(args)
    for name, pdf in (("form", form), ("corrige", corrige)):
        out_dir = REF_DIR / "rulers" / name
        out_dir.mkdir(parents=True, exist_ok=True)
        n = pdf_page_count(pdf)
        for p in range(1, n + 1):
            gray = render_pdf_page(pdf, p, PAGE_DPI)
            img = cv2.cvtColor(gray, cv2.COLOR_GRAY2BGR)
            h, w = gray.shape
            for k in range(1, 100):
                frac = k / 100
                y = int(round(frac * h))
                if k % 5 == 0:
                    cv2.line(img, (0, y), (w, y), (0, 0, 255), 2)
                    cv2.putText(img, f"{frac:.2f}", (8, y - 6),
                                cv2.FONT_HERSHEY_SIMPLEX, 1.0, (0, 0, 255), 2)
                    cv2.putText(img, f"{frac:.2f}", (w - 130, y - 6),
                                cv2.FONT_HERSHEY_SIMPLEX, 1.0, (0, 0, 255), 2)
                else:
                    cv2.line(img, (0, y), (w, y), (200, 200, 255), 1)
            imwrite(out_dir / f"page{p}.png", img)
        print(f"  {name}: {n} pages → {out_dir}")


def cmd_init_regions(args):
    exam = load_exam(args)
    if REGIONS_FILE.exists() and not args.force:
        print(f"{REGIONS_FILE} existe déjà (utiliser --force pour écraser)")
        return
    regions = {rid: {"student": [{"page": 1, "y0": 0.0, "y1": 1.0}],
                     "corrige": [{"page": 1, "y0": 0.0, "y1": 1.0}]}
               for rid in exam_config.region_ids(exam)}
    atomic_write_json(REGIONS_FILE, {"schema": 1, "pad": 0.005,
                                     "regions": regions})
    print(f"Squelette écrit : {REGIONS_FILE} (à ajuster avec `rulers` + "
          f"`preview-regions`)")


def cmd_preview_regions(args):
    exam = load_exam(args)
    form, corrige = check_refs(args)
    spec = read_json(REGIONS_FILE)
    pad = spec.get("pad", 0.0)
    out_dir = REF_DIR / "preview"
    out_dir.mkdir(parents=True, exist_ok=True)
    pages = {
        "student": {p: render_pdf_page(form, p, PAGE_DPI)
                    for p in range(1, pdf_page_count(form) + 1)},
        "corrige": {p: render_pdf_page(corrige, p, PAGE_DPI)
                    for p in range(1, pdf_page_count(corrige) + 1)},
    }
    for rid in exam_config.region_ids(exam):
        reg = spec["regions"].get(rid)
        if reg is None:
            print(f"  ⚠ {rid}: absent de regions.json")
            continue
        for side in ("student", "corrige"):
            crop = crop_segments(pages[side], reg[side], pad)
            imwrite(out_dir / f"{rid}_{side}.png", crop)
    print(f"Aperçus écrits dans {out_dir}")


# ═══════════════════════════════════════════════════════════════════════
# make-demo
# ═══════════════════════════════════════════════════════════════════════

def _rotate(gray, angle_deg, shift_px):
    h, w = gray.shape
    m = cv2.getRotationMatrix2D((w / 2, h / 2), angle_deg, 1.0)
    m[0, 2] += shift_px
    m[1, 2] += shift_px / 2
    return cv2.warpAffine(gray, m, (w, h), borderValue=255)


def _scribble(gray, seed, label):
    img = gray.copy()
    rng = np.random.default_rng(seed)
    h, w = img.shape
    for _ in range(6):
        y = int(rng.uniform(0.15, 0.9) * h)
        x = int(rng.uniform(0.1, 0.5) * w)
        cv2.putText(img, f"reponse {label}", (x, y),
                    cv2.FONT_HERSHEY_SCRIPT_SIMPLEX, 1.4, 60, 3)
    return img


def _draw_cross(img, box, r=11):
    cx, cy = box["cx"], box["cy"]
    cv2.line(img, (cx - r, cy - r), (cx + r, cy + r), 60, 3)
    cv2.line(img, (cx - r, cy + r), (cx + r, cy - r), 60, 3)


def _demo_answers(cfg, student_idx):
    """Plan de réponses synthétiques : étudiant 0 = tout juste,
    1 = mélange (faux / sans réponse / MULTI), 2 = copie blanche."""
    sols = cfg["solutions"]
    types = cfg["types"]
    plan = {}
    for q in range(1, len(sols) + 1):
        if student_idx == 0:
            plan[q] = sols[q - 1]
        elif student_idx == 1:
            if q % 5 == 0:
                plan[q] = ""
            elif q % 7 == 0:
                plan[q] = "MULTI"
            elif q % 2 == 0:
                labels = qcm.opt_labels(types[q - 1])
                wrong = [l for l in labels if l != sols[q - 1]]
                plan[q] = wrong[0]
            else:
                plan[q] = sols[q - 1]
        else:
            plan[q] = ""
    return plan


def cmd_make_demo(args):
    exam = load_exam(args)
    form, _ = check_refs(args)
    work = HERE / "demo" / "work"
    work.mkdir(parents=True, exist_ok=True)
    n_pages = pdf_page_count(form)
    qex = exam_config.qcm_exercise(exam)

    qcm_page, calib, cfg, blank_q = None, None, None, None
    if qex:
        cfg = qex["qcm"]
        qcm_page = cfg["page"]
        blank_q = render_pdf_page(form, qcm_page, cfg.get("dpi", 300))
        calib = qcm.calibrate(blank_q, cfg, verbose=False)

    out = fitz.open()
    a4 = fitz.paper_rect("a4")
    expected = {}
    for i in range(3):
        for p in range(1, n_pages + 1):
            if qex and p == qcm_page:
                gray = blank_q.copy()
                plan = _demo_answers(cfg, i)
                for q, ans in plan.items():
                    boxes = calib["positions"][str(q)]
                    if ans == "MULTI":
                        labels = list(boxes)
                        _draw_cross(gray, boxes[labels[0]])
                        _draw_cross(gray, boxes[labels[1]])
                    elif ans:
                        _draw_cross(gray, boxes[ans])
                expected[i] = qcm.grade(plan, cfg)["weighted"]
            else:
                gray = render_pdf_page(form, p, PAGE_DPI)
                if i < 2:
                    gray = _scribble(gray, seed=100 * i + p,
                                     label=f"E{i + 1} p{p}")
            angle = (-1) ** i * 0.6 * (1 if p % 2 else 0.5)
            gray = _rotate(gray, angle, shift_px=6 + 3 * i)
            ok, buf = cv2.imencode(".png", gray)
            page = out.new_page(width=a4.width, height=a4.height)
            page.insert_image(page.rect, stream=buf.tobytes())
    dest = work / "all_scans_demo.pdf"
    out.save(str(dest))
    out.close()
    print(f"Scans de démo ({3 * n_pages} pages) : {dest}")
    if qex:
        for i, w in expected.items():
            print(f"  étudiant {i + 1} : score QCM attendu {w:.2f} / "
                  f"{len(cfg['types'])}")


# ═══════════════════════════════════════════════════════════════════════
# run
# ═══════════════════════════════════════════════════════════════════════

def cmd_run(args):
    exam = load_exam(args)
    form, corrige = check_refs(args)
    if not REGIONS_FILE.exists():
        sys.exit(f"{REGIONS_FILE} absent : lancer `python prepare.py "
                 f"init-regions` puis l'ajuster (rulers / preview-regions)")
    spec = read_json(REGIONS_FILE)
    pad = spec.get("pad", 0.0)
    missing = [rid for rid in exam_config.region_ids(exam)
               if rid not in spec.get("regions", {})]
    if missing:
        sys.exit(f"Zones manquantes dans regions.json : {missing}")

    qex = exam_config.qcm_exercise(exam)
    calib = cfg = None
    if qex:
        if not CALIB_FILE.exists():
            sys.exit(f"Calibration QCM absente ({CALIB_FILE}) : lancer "
                     f"`python prepare.py calibrate` d'abord")
        calib = read_json(CALIB_FILE)
        cfg = qex["qcm"]

    students = parse_students(args.students)
    P = args.pages_per_student or pdf_page_count(form)
    scans = fitz.open(str(args.scans))
    expected_pages = P * len(students)
    if scans.page_count != expected_pages:
        sys.exit(f"Le PDF de scans contient {scans.page_count} pages, "
                 f"attendu {expected_pages} ({len(students)} étudiants × {P} "
                 f"pages). Vérifier l'ordre/le nombre de copies ou utiliser "
                 f"--pages-per-student.")

    out_dir = Path(args.out)
    img_root = out_dir / "images"
    img_root.mkdir(parents=True, exist_ok=True)

    ref_pages = {p: render_pdf_page(form, p, PAGE_DPI)
                 for p in range(1, P + 1)}
    qcm_dpi = cfg.get("dpi", 300) if qex else None
    ref_qcm = render_pdf_page(form, cfg["page"], qcm_dpi) if qex else None

    # ── Corrigé : pages + extraits (rendu direct, pas d'alignement) ────
    cor_dir = img_root / "corrige"
    cor_dir.mkdir(exist_ok=True)
    n_cor = pdf_page_count(corrige)
    cor_pages = {p: render_pdf_page(corrige, p, PAGE_DPI)
                 for p in range(1, n_cor + 1)}
    cor_page_files = []
    for p in range(1, n_cor + 1):
        imwrite(cor_dir / f"page{p}.jpg", cor_pages[p], JPEG_QUALITY)
        cor_page_files.append(f"images/corrige/page{p}.jpg")
    cor_crops = {}
    for rid in exam_config.region_ids(exam):
        crop = crop_segments(cor_pages, spec["regions"][rid]["corrige"], pad)
        imwrite(cor_dir / f"crop_{rid}.jpg", crop, JPEG_QUALITY)
        cor_crops[rid] = f"images/corrige/crop_{rid}.jpg"

    # ── Étudiants ──────────────────────────────────────────────────────
    students_out = []
    warnings = []
    for i, stu in enumerate(students):
        sdir = img_root / f"s{i:03d}"
        sdir.mkdir(exist_ok=True)
        label = f"{stu['last_name']} {stu['first_name']}"
        print(f"[{i + 1}/{len(students)}] {label}")

        pages = {}
        qcm_result = None

        if qex:  # page QCM au dpi de la calibration
            scan_q = render_doc_page(scans, P * i + cfg["page"] - 1, qcm_dpi)
            aligned_q, fb = qcm.align_scan(scan_q, ref_qcm)
            if fb:
                warnings.append(f"{label} : alignement page QCM en repli")
                print("   ⚠ alignement page QCM : repli resize")
            answers, decidable = qcm.extract_answers(aligned_q, calib, cfg,
                                                     blank_img=ref_qcm)
            qcm_result = qcm.grade(answers, cfg)
            # Ajoute l'info de certitude dans chaque détail de question
            for d in qcm_result["detail"]:
                d["decidable"] = decidable.get(d["q"], False)
            # Sauvegarde l'image du QCM alignée au PAGE_DPI pour affichage
            scale = PAGE_DPI / qcm_dpi
            scaled_q = cv2.resize(aligned_q, None, fx=scale, fy=scale,
                                  interpolation=cv2.INTER_AREA)
            imwrite(sdir / f"qcm.jpg", scaled_q, JPEG_QUALITY)
            # Convertit les keys entières en strings pour JSON
            qcm_result["raw_answers"] = {str(q): ans for q, ans in answers.items()}
            print(f"   QCM : {qcm_result['weighted']:.2f} / "
                  f"{len(cfg['types'])} pondéré "
                  f"({qcm_result['raw']}/{len(cfg['types'])} brut)")
            pages[cfg["page"]] = scaled_q

        for p in range(1, P + 1):
            if p in pages:
                continue
            scanp = render_doc_page(scans, P * i + p - 1, PAGE_DPI)
            alignedp, fb = qcm.align_scan(scanp, ref_pages[p])
            if fb:
                warnings.append(f"{label} : alignement page {p} en repli")
                print(f"   ⚠ alignement page {p} : repli resize")
            pages[p] = alignedp

        page_files = []
        for p in range(1, P + 1):
            imwrite(sdir / f"page{p}.jpg", pages[p], JPEG_QUALITY)
            page_files.append(f"images/s{i:03d}/page{p}.jpg")

        crops = {}
        for rid in exam_config.region_ids(exam):
            crop = crop_segments(pages, spec["regions"][rid]["student"], pad)
            imwrite(sdir / f"crop_{rid}.jpg", crop, JPEG_QUALITY)
            crops[rid] = f"images/s{i:03d}/crop_{rid}.jpg"

        # Zones strictement vierges → 0 prérempli (modifiable ensuite)
        empty_regions = [rid for rid in exam_config.region_ids(exam)
                         if region_ink(pages, ref_pages,
                                       spec["regions"][rid]["student"], pad)
                         <= EMPTY_INK_MAX_PX]
        if empty_regions:
            print(f"   zones vierges (0 prérempli) : "
                  f"{', '.join(empty_regions)}")

        # PDF complet du rendu de l'élève (pages d'origine extraites du scan)
        copie = fitz.open()
        copie.insert_pdf(scans, from_page=P * i, to_page=P * i + P - 1)
        copie.save(str(sdir / "copie.pdf"))
        copie.close()

        stu_data = {
            **stu,
            "index": i,
            "pages": page_files,
            "pdf": f"images/s{i:03d}/copie.pdf",
            "crops": crops,
            "empty_regions": empty_regions,
            "qcm": qcm_result,
        }
        # Ajoute le chemin de l'image QCM si présente
        if qex:
            stu_data["qcm_image"] = f"images/s{i:03d}/qcm.jpg"
        students_out.append(stu_data)
    scans.close()

    # ── Documents facultatifs (énoncé / corrigé détaillé) ───────────────
    docs = {"exam": None, "detailed": None}
    docs_dir = img_root / "docs"
    for key, src in (("exam", REF_EXAM_PDF), ("detailed", REF_DETCORR_PDF)):
        if Path(src).exists():
            docs_dir.mkdir(exist_ok=True)
            dest = docs_dir / Path(src).name
            dest.write_bytes(Path(src).read_bytes())
            docs[key] = f"images/docs/{Path(src).name}"

    # ── data.json ──────────────────────────────────────────────────────
    data = {
        "session": args.session or exam["session"],
        "title": exam["title"],
        "generated": datetime.datetime.now().isoformat(timespec="seconds"),
        "scale": exam["scale"],
        "total_max": exam_config.total_max(exam),
        "qcm_id": qex["id"] if qex else None,
        "qcm_config": cfg if qex else None,  # config QCM pour le frontend
        "pages_per_student": P,
        "parts": serialize_parts(exam),
        "corrige": {"pages": cor_page_files, "crops": cor_crops},
        "docs": docs,
        "students": students_out,
    }
    atomic_write_json(out_dir / "data.json", data)

    # ── grades.json : initialisation sans écrasement ───────────────────
    grades_file = out_dir / "grades.json"
    old_doc = read_json(grades_file) if grades_file.exists() else {}
    grades = old_doc.get("grades", {})
    qcm_answers = old_doc.get("qcm_answers", {})  # corrections manuelles
    correction_formula = old_doc.get("correction_formula", "")  # formule note
    comments = old_doc.get("comments", {})        # commentaires par question
    tf_answers = old_doc.get("tf_answers", {})    # réponses vrai/faux saisies
    proposed = old_doc.get("proposed", {})        # notes proposées à vérifier
    lids = exam_config.leaf_ids(exam)
    # Retire les notes de questions qui n'existent plus (sinon le serveur
    # refuserait toute sauvegarde) ; prévient si une note est perdue
    for sid, g in grades.items():
        for lid in [l for l in g if l not in lids]:
            if g[lid] is not None:
                print(f"  ⚠ note retirée (question inconnue) : {sid}/{lid} = {g[lid]}")
            del g[lid]
    for key, obj in (("comments", comments), ("tf_answers", tf_answers),
                     ("proposed", proposed)):
        for sid, per in obj.items():
            for lid in [l for l in per if l not in lids]:
                print(f"  ⚠ {key} retiré (question inconnue) : {sid}/{lid}")
                del per[lid]
    for stu in students_out:
        g = grades.setdefault(stu["id"], {})
        for lid in lids:
            if qex and lid == qex["id"] and stu["qcm"]:
                prefill = stu["qcm"]["weighted"]
            elif lid in stu["empty_regions"]:
                prefill = 0  # zone vierge : 0 par défaut, modifiable
            else:
                prefill = None
            g.setdefault(lid, prefill)
    atomic_write_json(grades_file, {
        "version": 1,
        "updated": datetime.datetime.now().isoformat(timespec="seconds"),
        "grades": grades,
        "qcm_answers": qcm_answers,
        "correction_formula": correction_formula,
        "comments": comments,
        "tf_answers": tf_answers,
        "proposed": proposed,
    })

    print(f"\n{len(students_out)} étudiants traités → {out_dir}")
    if warnings:
        print(f"{len(warnings)} avertissement(s) d'alignement :")
        for w in warnings:
            print(f"  ⚠ {w}")
    print(f"\nLancer ensuite :  python serve.py --data {out_dir}")


# ═══════════════════════════════════════════════════════════════════════
# main
# ═══════════════════════════════════════════════════════════════════════

def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--exam", help=f"fichier d'examen (défaut : {EXAM_FILE})")
    parser.add_argument("--ref-form",
                        help=f"PDF du formulaire vierge (défaut : {REF_FORM_PDF})")
    parser.add_argument("--ref-corrige",
                        help=f"PDF du formulaire corrigé (défaut : {REF_CORRIGE_PDF})")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("autobuild",
                       help="génère exam.json + regions.json depuis les PDF")
    p.add_argument("--force", action="store_true",
                   help="régénérer même si exam.json existe")
    p.add_argument("--session", help="nom de session (défaut : nom du dossier)")
    p.add_argument("--title", help="titre affiché (défaut : session)")
    p.set_defaults(func=cmd_autobuild)

    p = sub.add_parser("check", help="valide exam.json et les références")
    p.set_defaults(func=cmd_check)

    p = sub.add_parser("calibrate", help="calibration des cases du QCM")
    p.add_argument("--pixel-thresh", type=int, default=qcm.PIXEL_THRESH)
    p.set_defaults(func=cmd_calibrate)

    p = sub.add_parser("rulers", help="pages avec règle graduée")
    p.set_defaults(func=cmd_rulers)

    p = sub.add_parser("init-regions", help="squelette de regions.json")
    p.add_argument("--force", action="store_true")
    p.set_defaults(func=cmd_init_regions)

    p = sub.add_parser("preview-regions",
                       help="aperçu des découpes sur les références")
    p.set_defaults(func=cmd_preview_regions)

    p = sub.add_parser("make-demo", help="PDF de scans synthétiques")
    p.set_defaults(func=cmd_make_demo)

    p = sub.add_parser("run", help="pipeline complet")
    p.add_argument("--students", required=True,
                   help="CSV id,first_name,last_name,email")
    p.add_argument("--scans", required=True,
                   help="PDF de tous les formulaires scannés")
    p.add_argument("--out", required=True, help="répertoire de sortie")
    p.add_argument("--session", help="nom de session (défaut : exam.json)")
    p.add_argument("--pages-per-student", type=int,
                   help="forcer le nombre de pages par étudiant")
    p.set_defaults(func=cmd_run)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
