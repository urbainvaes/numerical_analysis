#!/usr/bin/env python3
"""review.pyz — préparation automatique d'un poste de correction d'examen.

Usage :
    python review.pyz --form formulaire.pdf --corr corrige_formulaire.pdf \\
        --students students.csv --scans scans.pdf \\
        [--exam exam.pdf] [--detcorr detailed_correction.pdf] [-o dossier]

À partir du formulaire vierge, du corrigé, de la liste d'étudiants (CSV) et du
PDF de tous les rendus scannés, l'outil :
  1. déploie un dossier de correction autonome (scripts inclus) ;
  2. génère automatiquement exam.json (parties/exercices/barème, QCM détecté)
     et un découpage initial regions.json ;
  3. calibre le QCM (s'il y en a un) et exécute toute la préparation ;
  4. laisse le dossier prêt pour la correction (serve.py) — re-réglable.

Stdlib uniquement (aucune dépendance pour le lancement). Les bibliothèques de
traitement (OpenCV, NumPy, PyMuPDF) sont utilisées dans une étape ultérieure :
si l'interpréteur courant les possède, elles sont réutilisées ; sinon un
environnement virtuel dédié est créé dans le dossier et les installe.
Fonctionne sous Linux et Windows.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

REQUIRED_DEPS = ("cv2", "fitz", "numpy")


def _slug(text):
    s = re.sub(r"[^\w\-]+", "_", text.strip(), flags=re.UNICODE).strip("_")
    return s or "examen"


def deploy_template(dest):
    """Déploie le toolset embarqué (template/) dans `dest`."""
    here = Path(__file__).resolve().parent
    fs_template = here / "template"
    if fs_template.is_dir():                      # exécution depuis les sources
        for src in fs_template.rglob("*"):
            if src.is_file():
                rel = src.relative_to(fs_template)
                target = dest / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, target)
        return
    archive = getattr(getattr(sys.modules["__main__"], "__loader__", None),
                      "archive", None)           # exécution depuis le .pyz
    if not archive:
        sys.exit("Impossible de localiser le toolset embarqué (ni sources ni "
                 "archive .pyz).")
    with zipfile.ZipFile(archive) as z:
        for name in z.namelist():
            if name.startswith("template/") and not name.endswith("/"):
                rel = name[len("template/"):]
                target = dest / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(z.read(name))


def deps_present(python):
    """Vrai si `python` peut importer OpenCV + PyMuPDF + NumPy."""
    code = "import " + ", ".join(REQUIRED_DEPS)
    return subprocess.run([python, "-c", code],
                          capture_output=True).returncode == 0


def venv_python(venv_dir):
    sub = "Scripts" if os.name == "nt" else "bin"
    exe = "python.exe" if os.name == "nt" else "python"
    return venv_dir / sub / exe


def resolve_python(folder):
    """Mode hybride : interpréteur courant si équipé, sinon venv dédié."""
    if deps_present(sys.executable):
        print("  dépendances présentes dans l'interpréteur courant.")
        return sys.executable
    venv_dir = folder / ".venv"
    print(f"  création de l'environnement virtuel {venv_dir} …")
    subprocess.run([sys.executable, "-m", "venv", str(venv_dir)], check=True)
    py = str(venv_python(venv_dir))
    req = folder / "requirements.txt"
    print("  installation des dépendances (OpenCV, NumPy, PyMuPDF) …")
    subprocess.run([py, "-m", "pip", "install", "--upgrade", "pip"],
                   check=True)
    subprocess.run([py, "-m", "pip", "install", "-r", str(req)], check=True)
    return py


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    ap = argparse.ArgumentParser(
        prog="review.pyz", description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--form", required=True, help="PDF du formulaire vierge")
    ap.add_argument("--corr", required=True, help="PDF du formulaire corrigé")
    ap.add_argument("--students", required=True,
                    help="CSV id,first_name,last_name,email")
    ap.add_argument("--scans", required=True,
                    help="PDF de tous les rendus scannés")
    ap.add_argument("--exam", help="PDF de l'énoncé (facultatif)")
    ap.add_argument("--detcorr",
                    help="PDF du corrigé détaillé (facultatif)")
    ap.add_argument("-o", "--out", help="dossier de correction à créer "
                    "(défaut : nom du PDF d'énoncé, sinon du corrigé)")
    args = ap.parse_args()

    for label, path in (("--form", args.form), ("--corr", args.corr),
                        ("--students", args.students), ("--scans", args.scans),
                        ("--exam", args.exam), ("--detcorr", args.detcorr)):
        if path and not Path(path).exists():
            sys.exit(f"Fichier {label} introuvable : {path}")

    # Dossier cible + nom de session
    if args.out:
        folder = Path(args.out).resolve()
    else:
        base = args.exam or args.corr
        folder = Path(_slug(Path(base).stem)).resolve()
    session = _slug(folder.name)
    if folder.exists() and any(folder.iterdir()):
        sys.exit(f"Le dossier {folder} existe déjà et n'est pas vide. "
                 f"Choisir un autre nom avec -o.")
    folder.mkdir(parents=True, exist_ok=True)
    print(f"Dossier de correction : {folder}")

    # 1. Déploiement du toolset + dépôt des fichiers d'entrée
    deploy_template(folder)
    ref = folder / "ref"
    ref.mkdir(exist_ok=True)
    shutil.copy2(args.form, ref / "formulaire.pdf")
    shutil.copy2(args.corr, ref / "corrige_formulaire.pdf")
    if args.exam:
        shutil.copy2(args.exam, ref / "exam.pdf")
    if args.detcorr:
        shutil.copy2(args.detcorr, ref / "detailed_correction.pdf")
    shutil.copy2(args.students, folder / "students.csv")
    shutil.copy2(args.scans, folder / "scans.pdf")

    # 2. Interpréteur Python pour les étapes de traitement
    py = resolve_python(folder)

    # 3. Préparation : exam.json + regions.json, calibration, pipeline
    def step(*cmd):
        subprocess.run([py, "prepare.py", *cmd], cwd=str(folder), check=True)

    out_rel = os.path.join("out", session)
    print("\n[1/3] Génération de exam.json + regions.json")
    step("autobuild", "--session", session, "--title", session)
    print("\n[2/3] Calibration du QCM (le cas échéant)")
    step("calibrate")
    print("\n[3/3] Préparation des copies")
    step("run", "--students", "students.csv", "--scans", "scans.pdf",
         "--out", out_rel)

    # 4. Récapitulatif
    serve_py = "serve.py"
    print("\n" + "=" * 64)
    print("Préparation terminée.")
    print(f"  Corriger :   cd {folder}")
    print(f"               {py} {serve_py} --data {out_rel}")
    print(f"  Réajuster :  éditer exam.json / regions.json, puis")
    print(f"               {py} prepare.py preview-regions")
    print(f"               {py} prepare.py run --students students.csv "
          f"--scans scans.pdf --out {out_rel}")
    print("=" * 64)


if __name__ == "__main__":
    main()
