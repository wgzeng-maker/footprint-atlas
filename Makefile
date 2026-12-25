PYTHON ?= python3

.PHONY: demo check reproduce figures

demo:
	$(PYTHON) reliability/view.py example
	$(PYTHON) reliability/view.py network --window W13

check:
	$(PYTHON) reliability/run.py
	$(PYTHON) -m unittest discover -s reliability -q
	$(PYTHON) scripts/figures.py --check
	$(PYTHON) scripts/check_report.py

reproduce:
	$(PYTHON) reliability/run.py --replay --networks

figures:
	$(PYTHON) scripts/figures.py
