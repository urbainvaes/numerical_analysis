"""Helpers partagés : rendu PDF (PyMuPDF), E/S portables Linux/Windows."""

import json
import os
from pathlib import Path

import cv2
import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent

REF_DIR = HERE / "ref"
REF_FORM_PDF = REF_DIR / "formulaire.pdf"
REF_CORRIGE_PDF = REF_DIR / "corrige_formulaire.pdf"
REF_EXAM_PDF = REF_DIR / "exam.pdf"                  # énoncé (facultatif)
REF_DETCORR_PDF = REF_DIR / "detailed_correction.pdf"  # corrigé détaillé (facultatif)
CALIB_FILE = REF_DIR / "qcm_calibration.json"
REGIONS_FILE = HERE / "regions.json"
EXAM_FILE = HERE / "exam.json"

PAGE_DPI = 200  # dpi de travail pour les pages et extraits affichés


def render_pdf_page(pdf_path, page=1, dpi=PAGE_DPI):
    """Rend une page PDF (1-based) en niveaux de gris (np.ndarray uint8)."""
    doc = fitz.open(str(pdf_path))
    try:
        pix = doc[page - 1].get_pixmap(
            matrix=fitz.Matrix(dpi / 72, dpi / 72), colorspace=fitz.csGRAY)
        arr = np.frombuffer(pix.samples, dtype=np.uint8)
        # stride peut dépasser width (alignement mémoire) : reshape + slice
        return arr.reshape(pix.height, pix.stride)[:, :pix.width].copy()
    finally:
        doc.close()


def pdf_page_count(pdf_path):
    doc = fitz.open(str(pdf_path))
    try:
        return doc.page_count
    finally:
        doc.close()


def atomic_write_json(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    os.replace(tmp, path)


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def imwrite(path, img, jpeg_quality=None):
    """Écriture d'image insensible à l'encodage des chemins (Windows)."""
    path = Path(path)
    params = ([cv2.IMWRITE_JPEG_QUALITY, jpeg_quality]
              if jpeg_quality is not None else [])
    ok, buf = cv2.imencode(path.suffix, img, params)
    if not ok:
        raise RuntimeError(f"imencode a échoué pour {path}")
    path.write_bytes(buf.tobytes())


def imread_gray(path):
    data = np.fromfile(str(path), dtype=np.uint8)
    img = cv2.imdecode(data, cv2.IMREAD_GRAYSCALE)
    if img is None:
        raise RuntimeError(f"image illisible : {path}")
    return img
