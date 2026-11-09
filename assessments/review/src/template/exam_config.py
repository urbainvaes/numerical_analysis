"""Chargement et validation du fichier de description d'examen (exam.json).

Schéma attendu :
{
  "session": "casc-2026",                 # nom court (dossiers, export CSV)
  "title":   "…",                          # titre affiché dans l'interface
  "scale":   {"max": 20, "rounding": 0.25},  # note finale et pas d'arrondi
  "parts": [                               # une entrée par partie d'examen
    {"title": "Partie 1 — …",
     "exercises": [
        {"id": "qcm", "label": "…", "max": 30, "bareme": "…",
         "qcm": { ... voir qcm.py ... }},  # exercice corrigé automatiquement
        {"id": "2.1", "label": "…", "max": 5, "bareme": "…"},
        {"id": "3.3", "label": "…", "max": 13,
         "subs": [ {"id": "3.3a", "label": "…", "max": 4, "bareme": "…"}, … ]}
     ]}
  ]
}

Les « feuilles » (cases de note saisies par le correcteur) sont : les
exercices sans sous-questions, et les sous-questions sinon. Toute feuille
qui n'est pas un QCM doit avoir une entrée dans regions.json.
"""

import json
import sys
from pathlib import Path


def _fail(msg):
    sys.exit(f"exam.json invalide : {msg}")


def load_exam(path):
    path = Path(path)
    if not path.exists():
        sys.exit(f"Fichier d'examen introuvable : {path}")
    try:
        exam = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        sys.exit(f"exam.json mal formé (JSON invalide) : {e}")
    validate_exam(exam)
    return exam


def iter_exercises(exam):
    for part in exam["parts"]:
        for ex in part["exercises"]:
            yield ex


def leaves(exam):
    """Feuilles notables : exercice sans sous-questions, ou sous-questions."""
    out = []
    for ex in iter_exercises(exam):
        if ex.get("subs"):
            out.extend(ex["subs"])
        else:
            out.append(ex)
    return out


def leaf_ids(exam):
    return [leaf["id"] for leaf in leaves(exam)]


def region_ids(exam):
    """Feuilles ayant une zone de découpe (toutes sauf les QCM)."""
    out = []
    for ex in iter_exercises(exam):
        if ex.get("qcm"):
            continue
        if ex.get("subs"):
            out.extend(s["id"] for s in ex["subs"])
        else:
            out.append(ex["id"])
    return out


def qcm_exercise(exam):
    """L'exercice QCM (corrigé automatiquement), ou None s'il n'y en a pas."""
    found = [ex for ex in iter_exercises(exam) if ex.get("qcm")]
    return found[0] if found else None


def total_max(exam):
    # Les exercices « bonus » ne comptent pas dans le total (points en plus)
    return sum(leaf["max"] for leaf in leaves(exam) if not leaf.get("bonus"))


def validate_exam(exam):
    for key in ("session", "title", "scale", "parts"):
        if key not in exam:
            _fail(f"champ « {key} » manquant")
    scale = exam["scale"]
    if not (isinstance(scale.get("max"), (int, float)) and scale["max"] > 0):
        _fail("scale.max doit être un nombre > 0 (ex. 20)")
    if not (isinstance(scale.get("rounding"), (int, float))
            and scale["rounding"] > 0):
        _fail("scale.rounding doit être un nombre > 0 (ex. 0.25)")
    if not exam["parts"]:
        _fail("« parts » est vide")

    seen = set()
    for part in exam["parts"]:
        if "title" not in part or "exercises" not in part:
            _fail("chaque partie doit avoir « title » et « exercises »")
        for ex in part["exercises"]:
            _check_item(ex, seen, "exercice")
            if ex.get("subs"):
                if ex.get("qcm"):
                    _fail(f"{ex['id']} : un QCM ne peut pas avoir de "
                          f"sous-questions")
                # Les sous-questions « bonus » s'ajoutent au max de l'exercice
                s = sum(sub["max"] for sub in ex["subs"] if not sub.get("bonus"))
                if s != ex["max"]:
                    _fail(f"{ex['id']} : la somme des sous-questions ({s}) "
                          f"diffère de max ({ex['max']})")
                for sub in ex["subs"]:
                    _check_item(sub, seen, f"sous-question de {ex['id']}")
            if ex.get("qcm"):
                _check_qcm(ex)

    qcms = [ex for ex in iter_exercises(exam) if ex.get("qcm")]
    if len(qcms) > 1:
        _fail("un seul exercice QCM est géré (plusieurs trouvés : "
              + ", ".join(ex["id"] for ex in qcms) + ")")

    total = total_max(exam)
    print(f"  exam.json : {len(leaf_ids(exam))} cases de note, "
          f"total {total} pts → note /{scale['max']} "
          f"(arrondi {scale['rounding']})")


def _check_item(item, seen, what):
    for key in ("id", "label", "max"):
        if key not in item:
            _fail(f"{what} sans champ « {key} » : {item}")
    if item["id"] in seen:
        _fail(f"id en double : {item['id']}")
    seen.add(item["id"])
    if not (isinstance(item["max"], (int, float)) and item["max"] > 0):
        _fail(f"{item['id']} : « max » doit être un nombre > 0")


def _check_qcm(ex):
    cfg = ex["qcm"]
    for key in ("page", "types", "solutions"):
        if key not in cfg:
            _fail(f"{ex['id']} : section qcm sans champ « {key} »")
    types, sols = cfg["types"], cfg["solutions"]
    if len(types) != len(sols):
        _fail(f"{ex['id']} : {len(types)} types mais {len(sols)} solutions")
    if not types:
        _fail(f"{ex['id']} : aucune question")
    for i, (t, s) in enumerate(zip(types, sols), start=1):
        if t == "vf":
            labels = ["V", "F"]
        elif isinstance(t, int) and 2 <= t <= 26:
            labels = [chr(ord("a") + k) for k in range(t)]
        else:
            _fail(f"{ex['id']} Q{i} : type invalide {t!r} "
                  f"(attendu \"vf\" ou un entier ≥ 2)")
        if s not in labels:
            _fail(f"{ex['id']} Q{i} : solution {s!r} hors des choix {labels}")
    cols = cfg.get("grid", {}).get("columns", 2)
    if len(types) % cols:
        _fail(f"{ex['id']} : {len(types)} questions non divisibles par "
              f"{cols} colonnes")
    if ex["max"] != len(types):
        print(f"  ⚠ {ex['id']} : max = {ex['max']} mais {len(types)} "
              f"questions — le score pondéré est sur {len(types)}")
