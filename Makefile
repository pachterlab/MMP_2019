PYTHON ?= python3
# Fix the PDF creation date for reproducible builds of the dated report.
export SOURCE_DATE_EPOCH := 1798416000
export MPLCONFIGDIR := $(CURDIR)/build/mpl
export XDG_CACHE_HOME := $(CURDIR)/build/cache
export OPENBLAS_NUM_THREADS := 1
export VECLIB_MAXIMUM_THREADS := 1
export OMP_NUM_THREADS := 1
.PHONY: check sources data legacy extract refit plots report

check:
	$(PYTHON) -m unittest discover -s tests -v
	$(PYTHON) reproduction/summary.py --check

sources:
	mkdir -p build
	$(PYTHON) reproduction/inputs.py

data: sources
	$(PYTHON) reproduction/archive.py --fetch
	Rscript --vanilla -e 'load("sources/TCGA2STAT/data/geneinfo.rda"); write.csv(geneinfo,"build/genes.csv",row.names=FALSE)'

legacy:
	mkdir -p build
	$(PYTHON) reproduction/inputs.py --legacy

extract: sources
	$(PYTHON) reproduction/compare.py

refit: data
	$(PYTHON) reproduction/sim.py
	$(PYTHON) reproduction/clinical.py
	$(PYTHON) reproduction/multi.py
	$(PYTHON) reproduction/source_test.py
	$(PYTHON) reproduction/gold.py
	$(PYTHON) reproduction/factor.py
	$(PYTHON) reproduction/grid.py
	$(PYTHON) reproduction/grid.py 14
	$(PYTHON) reproduction/validation.py
	$(PYTHON) reproduction/summary.py
	$(MAKE) check

plots:
	$(PYTHON) reproduction/projections.py > build/geometry.txt
	cp build/geometry.txt checks/geometry.txt
	$(PYTHON) reproduction/figures.py

report:
	mkdir -p build
	pdflatex -halt-on-error -interaction=batchmode -output-directory=build review/MMP_2019.tex
	pdflatex -halt-on-error -interaction=batchmode -output-directory=build review/MMP_2019.tex
	cp build/MMP_2019.pdf review/
