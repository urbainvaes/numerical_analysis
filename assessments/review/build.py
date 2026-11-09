#!/usr/bin/env python3
"""Construit l'exécutable autonome review.pyz à partir de src/.

    python build.py [-o review.pyz]

Le .pyz est une archive ZIP exécutable (module standard `zipapp`) : aucune
dépendance de construction. Elle embarque le bootstrap (src/__main__.py) et
tout le toolset de correction (src/template/). Lancement :

    python review.pyz --form ... --corr ... --students ... --scans ... [-o dossier]
"""

import argparse
import zipapp
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _filter(path):
    # Exclut les artefacts de développement de l'archive.
    parts = path.parts
    if "__pycache__" in parts or path.name.endswith(".pyc"):
        return False
    if ".venv" in parts or path.name == ".DS_Store":
        return False
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--out", default=str(HERE / "review.pyz"),
                    help="chemin de sortie (défaut : review.pyz)")
    args = ap.parse_args()
    src = HERE / "src"
    out = Path(args.out)
    # Pas de main= : src/__main__.py est le point d'entrée (il appelle main()).
    zipapp.create_archive(src, out, interpreter="/usr/bin/env python3",
                          filter=_filter)
    print(f"Construit : {out}")
    print("Lancer :   python " + out.name + " --form formulaire.pdf "
          "--corr corrige_formulaire.pdf --students students.csv "
          "--scans scans.pdf [--exam exam.pdf --detcorr detailed_correction.pdf] "
          "-o dossier")


if __name__ == "__main__":
    main()
