# Typst version of the lecture notes: `make` builds ../build/notes/main.pdf
# and one PDF per chapter next to it.

.PHONY: all clean html

# Fonts: see README.md.
OUT := ../build/notes
SOURCES := $(wildcard *.typ */*.typ) $(wildcard csl/*.csl) references.bib

all: $(OUT)/main.pdf

$(OUT)/main.pdf: $(SOURCES)
	mkdir -p $(OUT)
	typst compile main.typ $@
	python3 split.py $@ $(OUT) main.typ

# HTML version (experimental HTML and bundle exports of Typst >= 0.15): static
# pages in ../build/notes/html, one per chapter, with the system fonts embedded
# in fonts.css (found with fc-match)
HTML := $(OUT)/html

html: $(SOURCES) html/notes.css html/widgets.js html/embed_fonts.py
	typst compile --features html,bundle --format bundle html.typ $(HTML)
	python3 html/embed_fonts.py $(HTML)/fonts.css

csl/fullcite.csl csl/number.csl: csl/trad-abbrv.csl csl/make_variants.py
	python3 csl/make_variants.py

clean:
	rm -rf $(OUT)
