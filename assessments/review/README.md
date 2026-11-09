# Grading the midterm (numerical_analysis)

Copy of `casc_private_codeberg/exams/review_auto`, adapted to the Typst exams
in `assessments/midterms/`: it recognises the headings "Question N" and
"Implementation exercise N" (ids `QN` and `IN`), reads the marks from the
"N marks" badges, and does not count "(bonus)" questions in the total.
The final grade is out of the total of the non-bonus marks (70 for Fall 2026).
Each question is graded as a whole, next to the corresponding part of the solutions.

## Usage

Inputs (all in `assessments/midterms/build/` except the scans and the class list):

- `2026-fall-typst.pdf`: the blank exam (`typst compile 2026-fall.typ build/2026-fall-typst.pdf`);
- `2026-fall_solutions-typst.pdf`: the version with solutions;
- `students.csv`: `id,first_name,last_name,email`, in the order of the scanned copies;
- `scans.pdf`: all copies in one PDF, 12 pages per student, in the order of `students.csv`.

Prepare the grading folder (the first run creates a `.venv` in it and installs
OpenCV, NumPy and PyMuPDF, which requires network access):

```bash
cd assessments/review
python src/__main__.py \
    --form ../midterms/build/2026-fall-typst.pdf \
    --corr ../midterms/build/2026-fall_solutions-typst.pdf \
    --exam ../midterms/build/2026-fall-typst.pdf \
    --students students.csv --scans scans.pdf \
    -o grading/midterm-2026
```

Launch the grading server (opens the browser on http://127.0.0.1:8765):

```bash
cd grading/midterm-2026
.venv/bin/python serve.py --data out/midterm-2026
```

(If your system Python already has OpenCV, NumPy and PyMuPDF, no `.venv` is
created: use `python serve.py …` instead. The exact command is printed at the
end of the preparation step.)

Grades are saved on disk as you type (`out/midterm-2026/grades.json`), and
the summary table has a CSV export. `grading/` is gitignored.

Additions to the original tool:

- **Comments**: each question has a comment box under the score; comments are
  saved in `grades.json` (`comments`).
- **True/false questions**: an exercise of `exam.json` may have
  `"truefalse": {"items": ["1", …], "solutions": ["T", "F", …], "points": 1}`.
  Its page then shows one selector per item (answers stored in `grades.json`,
  `tf_answers`); changing one recomputes the score, which can still be typed by hand.
- **Annotated PDFs**: the button "Exporter les PDF annotés" on the summary page
  (or `python export_pdf.py --data out/midterm-2026`) writes one PDF per student
  to `out/midterm-2026/export_pdf/`, with a summary of the marks on the cover and,
  above each question, its score, the incorrect true/false items and the comment.
  These are standard PDF annotations, editable in Okular.
- **Sub-questions**: `grading/midterm-2026/split_subquestions.py` splits Q1
  (statements 1–15, bonus B1, bonus B2), I1 (5 tasks × 2), Q2 (4 × 2.5),
  Q4 (5 × 2) and I3 (2 + 3 + 5) in `exam.json`, cutting `regions.json` at the
  statement numbers found in the PDFs. Sub-questions marked `"bonus": true`
  are not counted in the maximum of their question.

The original (French) documentation follows.

---

# review.pyz — correction d'examen sur formulaire, préparation automatisée

`review.pyz` est un **exécutable autonome** (archive Python `zipapp`) qui, à
partir des fichiers d'un examen, génère un **poste de correction** dans le
navigateur : tableau récapitulatif des notes, page de correction par étudiant
(extrait de la copie en regard de l'extrait du corrigé), correction
automatique du QCM, statistiques par colonne et formule de péréquation.

La nouveauté par rapport à l'outil générique : **toute la préparation est
automatique**. Le fichier de description `exam.json` (parties, exercices,
sous-questions, barème, QCM) et le découpage des zones de réponse
`regions.json` sont **déduits de la structure des PDF** (titres, sous-titres,
annotations `[N pts]`). Le QCM est détecté par lecture optique de la grille de
cases ; ses solutions sont lues sur le corrigé. Le résultat est un **brouillon
réajustable** : tout reste éditable avec les scripts livrés dans le dossier.

## Prérequis

- **Python 3.10+** ([python.org](https://www.python.org/downloads/) ; sous
  Windows, cocher *Add Python to PATH*).
- Les PDF **formulaire vierge** et **formulaire corrigé** doivent être des PDF
  **vectoriels** (générés par un traitement de texte / LaTeX / Typst, pas des
  scans) : la structure logique en est extraite par analyse du texte.
- Bibliothèques de traitement d'image : **OpenCV**, **NumPy**, **PyMuPDF**.
  Vous n'avez pas à les installer à la main — voir *Dépendances* ci-dessous.

## Fichiers d'entrée

| Option | Fichier | Obligatoire |
|--------|---------|-------------|
| `--form` | formulaire vierge (PDF) | oui |
| `--corr` | formulaire corrigé (PDF, pagination libre) | oui |
| `--students` | liste des étudiants, CSV `id,first_name,last_name,email`, dans l'ordre des copies | oui |
| `--scans` | un seul PDF contenant tous les rendus scannés, dans l'ordre du CSV | oui |
| `--exam` | énoncé de l'examen (PDF) — consultable depuis chaque copie | non |
| `--detcorr` | corrigé détaillé (PDF) — consultable depuis chaque copie | non |
| `-o/--out` | dossier de correction à créer | non (défaut : nom de `--exam`, sinon de `--corr`) |

## Utilisation

```bash
python review.pyz --form formulaire.pdf --corr corrige_formulaire.pdf \
    --students students.csv --scans scans.pdf \
    [--exam exam.pdf --detcorr detailed_correction.pdf] -o examen_2026
```

L'outil crée le dossier `examen_2026/`, **autonome** (il contient tous les
scripts), et y exécute la chaîne de préparation :

1. déploiement du toolset et dépôt des fichiers d'entrée (`ref/`) ;
2. `prepare.py autobuild` → génère `exam.json` + `regions.json` ;
3. `prepare.py calibrate` → calibre le QCM (ignoré s'il n'y en a pas) ;
4. `prepare.py run` → aligne les copies, lit le QCM, découpe les extraits,
   écrit la session dans `out/<session>/`.

À la fin, la commande à lancer pour corriger est affichée.

### Dépendances (mode hybride)

- Si l'interpréteur qui lance `review.pyz` possède déjà OpenCV, NumPy et
  PyMuPDF, ils sont **réutilisés** (aucune installation, fonctionne hors ligne).
- Sinon, un **environnement virtuel** `examen_2026/.venv` est créé et les
  installe automatiquement (nécessite une connexion réseau, une seule fois).

## Correction

```bash
cd examen_2026
python serve.py --data out/<session>      # (ou .venv/bin/python sous venv)
```

Le navigateur s'ouvre sur le **tableau récapitulatif** :

- une ligne par étudiant, une note éditable par exercice, total, note finale
  (ex. /20 arrondie au ¼ de point), note corrigée par formule de péréquation,
  moyenne et écart-type par colonne, export CSV ;
- la **page d'un étudiant** (clic sur son nom) affiche, par exercice,
  l'extrait de sa copie en regard du corrigé, avec saisie de note enregistrée
  immédiatement sur disque. En haut : **PDF de la copie** complète, et, s'ils
  ont été fournis, **Énoncé** et **Corrigé détaillé** ;
- le QCM est prérempli automatiquement (cases lues optiquement) ; chaque
  question reste modifiable, les cas ambigus sont signalés.

## Réajuster la préparation

Le brouillon automatique est rarement parfait — vérifiez puis corrigez :

- **Découpage des zones** : `python prepare.py preview-regions` écrit les
  extraits dans `ref/preview/` ; au besoin, `python prepare.py rulers` produit
  des pages avec une règle graduée pour relever les fractions, puis éditez
  `regions.json` (zones volontairement larges pour absorber les débordements).
- **Barème / structure / QCM** : éditez `exam.json` (points, libellés,
  sous-questions, types et solutions du QCM).
- Relancez ensuite `python prepare.py run --students students.csv
  --scans scans.pdf --out out/<session>` : **les notes déjà saisies sont
  préservées**.

Le format de `exam.json` et de `regions.json` est celui de l'outil générique
`review_generic` (mêmes scripts) — voir les commentaires en tête de
`exam_config.py` et `qcm.py`.

## Reconstruire l'exécutable

Le dépôt fournit les sources sous `src/` :

```
src/__main__.py     point d'entrée (bootstrap, stdlib uniquement)
src/template/       toolset déployé dans chaque dossier de correction
```

Pour (re)construire `review.pyz` après modification :

```bash
python build.py            # → review.pyz
```

`build.py` utilise le module standard `zipapp` ; aucune dépendance de build.

## Portabilité

Linux et Windows. Chemins gérés via `pathlib`, environnement virtuel localisé
automatiquement (`bin/` ou `Scripts\`), entrées/sorties d'images insensibles à
l'encodage des chemins, aucune commande shell externe (hormis `pip`/`venv` en
mode installation).
