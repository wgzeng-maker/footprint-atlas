PYTHON ?= python3

.PHONY: demo check audit reproduce figures

demo:
	$(PYTHON) -S visibility/review.py
	$(PYTHON) -S visibility/review.py example
	$(PYTHON) -S visibility/review.py network R06

check:
	$(PYTHON) reliability/run.py
	$(PYTHON) -S visibility/run.py
	$(PYTHON) -m unittest discover -s reliability -q
	$(PYTHON) -m unittest discover -s visibility -q
	$(PYTHON) scripts/figures.py --check
	$(PYTHON) scripts/check_report.py

audit:
	$(PYTHON) visibility/run.py --crosscheck --replay

reproduce: audit
	$(PYTHON) reliability/run.py --replay --networks

figures:
	$(PYTHON) scripts/figures.py
