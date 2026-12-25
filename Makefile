PYTHON ?= python3

.PHONY: demo check audit replication human variants transfer hidden reproduce figures field workflow reference

demo:
	$(PYTHON) -S review.py masks R01-G922T
	$(PYTHON) -S review.py validation
	$(PYTHON) -S review.py edit R01-G922T --group HH --site 534
	$(PYTHON) -S review.py
	$(PYTHON) -S review.py hidden W13-G913T
	$(PYTHON) -S review.py edit R01-G922T
	$(PYTHON) -S review.py pattern 1-30

check: field reference
	$(PYTHON) -m unittest discover -s tests -q
	$(PYTHON) -m unittest discover -s field -q
	$(PYTHON) -m unittest discover -s orthogonal -q
	$(PYTHON) scripts/example.py --check
	$(PYTHON) reliability/run.py
	$(PYTHON) -S visibility/run.py
	$(PYTHON) -S replication/run.py --crosscheck
	$(PYTHON) fiber/run.py --reaggregate
	$(PYTHON) -m unittest discover -s reliability -q
	$(PYTHON) -m unittest discover -s visibility -q
	$(PYTHON) -m unittest discover -s replication -q
	$(PYTHON) -m unittest discover -s fiber -q
	$(PYTHON) -m unittest discover -s variants -q
	$(PYTHON) -m unittest discover -s transfer -q
	$(PYTHON) -m unittest discover -s hidden -q
	$(PYTHON) -S review.py hidden
	$(PYTHON) -S hidden/plots.py --check
	$(PYTHON) -S review.py detail
	$(PYTHON) -S review.py edit R01-G922T
	$(PYTHON) scripts/figures.py --check
	$(PYTHON) scripts/check_report.py

audit:
	$(PYTHON) visibility/run.py --crosscheck --replay

replication:
	$(PYTHON) replication/run.py --crosscheck --replay

human:
	$(PYTHON) fiber/run.py --reaggregate

variants:
	$(PYTHON) variants/scan.py
	$(PYTHON) variants/followup.py
	$(PYTHON) variants/detail.py
	$(PYTHON) variants/shrink.py

transfer:
	$(PYTHON) transfer/run.py
	$(PYTHON) transfer/verify.py
	$(PYTHON) transfer/balance.py

hidden:
	$(PYTHON) hidden/run.py
	$(PYTHON) -S hidden/audit.py

field:
	$(PYTHON) -S field/figure.py --check
	$(PYTHON) field/run.py
	$(PYTHON) field/locations.py
	$(PYTHON) -S field/recount.py
	$(PYTHON) field/neighbors.py
	$(PYTHON) field/context.py
	$(PYTHON) field/opportunity.py
	$(PYTHON) orthogonal/run.py

workflow:
	$(PYTHON) scripts/check_workflow.py --full
	$(PYTHON) scripts/example.py --check

reference:
	$(PYTHON) reference/pack.py
	$(PYTHON) reference/run.py
	$(PYTHON) reference/masks.py
	$(PYTHON) reference/spanning.py
	$(PYTHON) reference/repeat.py
	$(PYTHON) -S reference/flanks.py
	$(PYTHON) -S review.py masks

reproduce: audit replication human variants transfer hidden field reference workflow
	$(PYTHON) reliability/run.py --replay --networks

figures:
	$(PYTHON) -S field/figure.py
	$(PYTHON) scripts/example.py
	$(PYTHON) scripts/figures.py
	$(PYTHON) -S hidden/plots.py
