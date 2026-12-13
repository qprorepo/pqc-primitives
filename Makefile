# Reproduction targets. Run `make help`.
PY      ?= python3
FIGOUT  := $(CURDIR)/build/figures
CIRCOUT := $(CURDIR)/build/circuits
MAIN    := main_with_new_circuits_quantumreports

.PHONY: help figures circuits check paper clean
help:
	@echo "make figures   - regenerate Figures 8-13 (sim_code/fig8..13.py) into build/figures"
	@echo "make circuits  - regenerate circuit sources + verification report into build/circuits"
	@echo "make check     - figures + circuits, then compare with the files shipped in this repository"
	@echo "make paper     - compile the manuscript (needs the MDPI template in Definitions/, see README)"
	@echo "make clean     - remove build/ and LaTeX auxiliary files"

figures:
	cd sim_code && for n in 8 9 10 11 12 13; do PQC_FIG_OUT=$(FIGOUT) $(PY) fig$$n.py || exit 1; done

circuits:
	cd sim_code && PQC_CIRCUITS_OUT=$(CIRCOUT) $(PY) build_circuits.py

check: figures circuits
	$(PY) tools/compare_figures.py --new build/figures --ref .
	$(PY) tools/check_circuits.py --new build/circuits/verification_report.json --ref circuits/verification_report.json

paper:
	@test -f Definitions/mdpi.cls || (echo "Definitions/mdpi.cls missing: copy the official MDPI template files into Definitions/ (see README)"; exit 1)
	latexmk -pdf -interaction=nonstopmode $(MAIN).tex

clean:
	rm -rf build
	latexmk -C $(MAIN).tex >/dev/null 2>&1 || true
	rm -f $(MAIN).synctex.gz
