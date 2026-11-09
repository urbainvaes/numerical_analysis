# Commodité Linux/macOS — sous Windows, lancer directement les commandes
# Python équivalentes (voir README.md).

PY := .venv/bin/python

# Exemple : références compilées depuis l'examen 2026 (adapter au besoin,
# ou déposer directement formulaire.pdf et corrige_formulaire.pdf dans ref/)
TYP := ../2026/version_finale

.PHONY: venv check refs calibrate rulers preview demo serve clean

venv:
	python3 -m venv .venv
	.venv/bin/pip install -r requirements.txt

refs:
	mkdir -p ref
	typst compile $(TYP)/formulaire.typ ref/formulaire.pdf
	typst compile $(TYP)/corrige_formulaire.typ ref/corrige_formulaire.pdf

check:
	$(PY) prepare.py check

calibrate:
	$(PY) prepare.py calibrate

rulers:
	$(PY) prepare.py rulers

preview:
	$(PY) prepare.py preview-regions

demo:
	$(PY) prepare.py make-demo
	$(PY) prepare.py run --students demo/students_demo.csv \
	    --scans demo/work/all_scans_demo.pdf --out out/demo
	@echo "→ $(PY) serve.py --data out/demo"

serve:
	$(PY) serve.py --data out/demo

clean:
	rm -rf ref/rulers ref/preview out demo/work
