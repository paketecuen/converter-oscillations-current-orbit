LUALATEX ?= lualatex
PYTHON ?= python3

FIGS = fig1_orbit fig2_returns fig3_areas fig4_invariants \
       figS1_bound figS2_tangent figS3_sweeps figS4_continuation figS5_weakgrid

.PHONY: figures check
figures: $(FIGS:%=figs/%.pdf)

# The point clouds of fig1_orbit and figS2_tangent exceed the memory of pdflatex.
figs/%.pdf: figs/src/%.tex figs/src/common.tex
	cd figs/src && $(LUALATEX) -interaction=nonstopmode -halt-on-error -output-directory=.. $*.tex

figs/fig3_areas.pdf: figs/data/fig3_areas.dat figs/data/fig3_guides.dat
figs/data/fig3_guides.dat: figs/data/fig3_areas.dat code/interpolate_fig3.py
	$(PYTHON) code/interpolate_fig3.py

# Digests of all files.
check:
	shasum -a 256 -c SHA256SUMS
