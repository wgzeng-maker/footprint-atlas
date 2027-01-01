PYTHON ?= python3

.PHONY: demo check audit replication human variants transfer hidden reproduce figures field workflow reference reporters reporter-check
.PHONY: pairing-check pairing pairing-trees
.PHONY: association-check association
.PHONY: shapes-check shapes
.PHONY: quartets-check quartets quartets-six triples-check triples triples-trees
.PHONY: resolution resolution-check resolution-kernel
.PHONY: ordering ordering-check ordering-edits ordering-reporters
.PHONY: patches patches-sources
.PHONY: combinations-check combinations combinations-recount
.PHONY: evidence-check evidence-reporters evidence-mouse evidence
.PHONY: changes-check changes
.PHONY: series-check series
.PHONY: letters-check letters triage-check triage
.PHONY: compact-check compact compact-recount compact-trees

demo:
	$(PYTHON) -S review.py compact story
	$(PYTHON) -S review.py letters R01-923
	$(PYTHON) -S review.py triage
	$(PYTHON) -S review.py swaps
	$(PYTHON) -S review.py recheck measured
	$(PYTHON) -S review.py combinations W04-C1211G+G1216A
	$(PYTHON) -S review.py patches links
	$(PYTHON) -S review.py order
	$(PYTHON) -S review.py resolution
	$(PYTHON) -S review.py triples
	$(PYTHON) -S review.py quartets W22-G850C
	$(PYTHON) -S review.py within R02-G1404T --joint 1768
	$(PYTHON) -S review.py versions
	$(PYTHON) -S review.py association
	$(PYTHON) -S review.py pairing
	$(PYTHON) -S review.py masks R01-G922T
	$(PYTHON) -S review.py validation
	$(PYTHON) -S review.py edit R01-G922T --group HH --site 534
	$(PYTHON) -S review.py
	$(PYTHON) -S review.py hidden W13-G913T
	$(PYTHON) -S review.py edit R01-G922T
	$(PYTHON) -S review.py pattern 1-30

check: field reference reporter-check pairing-check association-check shapes-check quartets-check triples-check resolution-check ordering-check patches combinations-check evidence-check changes-check series-check letters-check triage-check compact-check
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

compact-check:
	$(PYTHON) -S -m unittest -q compact.test_cover compact.test_information compact.test_originals compact.test_sides compact.test_depth
	$(PYTHON) -S -m compact.study
	$(PYTHON) -S -m compact.extra
	$(PYTHON) -S -m compact.ties
	$(PYTHON) -S -m compact.shortcuts
	$(PYTHON) -S -m compact.info
	$(PYTHON) -S -m compact.prediction
	$(PYTHON) -S -m compact.split
	$(PYTHON) -S -m compact.originals
	$(PYTHON) -S -m compact.sensitivity
	$(PYTHON) -S -m compact.span
	$(PYTHON) -S -m compact.control_scores
	$(PYTHON) -S -m compact.influence
	$(PYTHON) -S -m compact.list_scores
	$(PYTHON) -S -m compact.list_comparison
	$(PYTHON) -S -m compact.side_study
	$(PYTHON) -S -m compact.side_scores
	$(PYTHON) -S -m compact.reuse
	$(PYTHON) -S -m compact.spacing
	$(PYTHON) -S -m compact.depth
	$(PYTHON) -S -m compact.audit
	$(PYTHON) -S scripts/compact_figures.py
	$(PYTHON) -S review.py compact story
	$(PYTHON) -S review.py compact repeats
	$(PYTHON) -S review.py compact decision
	$(PYTHON) -S review.py compact R01-G922C --sides
	$(PYTHON) -S review.py compact R01-A923T --trio 882 916 1230
	$(PYTHON) -S review.py compact R01-A923T --compare
	$(PYTHON) -S review.py compact W24-C1249G --pair 1208 1402

compact: compact-check compact-recount

compact-recount compact-trees: export OPENBLAS_NUM_THREADS=1
compact-recount compact-trees: export OMP_NUM_THREADS=1
compact-recount compact-trees: export MKL_NUM_THREADS=1
compact-recount:
	$(PYTHON) -m unittest -q tests.test_compact
	$(PYTHON) -m compact.audit --rebuild
	$(PYTHON) -m compact.verify_sides
	$(PYTHON) -m compact.side_odds
	$(PYTHON) -m compact.side_geometry
	$(PYTHON) -m compact.verify_depth
	$(PYTHON) -m compact.check_split
	$(PYTHON) -m compact.verify_originals
	$(PYTHON) -m compact.control
	$(PYTHON) -m compact.verify_control
	$(PYTHON) -m compact.selection
	$(PYTHON) -m compact.verify

compact-trees:
	$(PYTHON) -m compact.trees
	$(PYTHON) -m compact.selection --trees

letters-check:
	$(PYTHON) -S -m unittest -q letters.test_noise
	$(PYTHON) -S -m letters.recount
	$(PYTHON) -S -m letters.reserve
	$(PYTHON) -S -m letters.noise
	$(PYTHON) -S -m letters.audit
	$(PYTHON) -S review.py letters
	$(PYTHON) -S review.py letters R01-923
	$(PYTHON) -S review.py letters R04-1107 --pair 1088 1228
	$(PYTHON) -S scripts/letter_figures.py

letters: letters-check
	$(PYTHON) -m unittest -q tests.test_letters
	$(PYTHON) -m letters.audit --rebuild
	$(PYTHON) -m letters.verify

triage-check:
	$(PYTHON) -S -m unittest -q triage.test_triage triage.test_delivery triage.test_sites
	$(PYTHON) -S -m triage.flags
	$(PYTHON) -S -m triage.study
	$(PYTHON) -S -m triage.direct
	$(PYTHON) -S -m triage.transfer
	$(PYTHON) -S -m triage.allocation
	$(PYTHON) -S -m triage.frontier
	$(PYTHON) -S -m triage.misses
	$(PYTHON) -S -m triage.limits
	$(PYTHON) -S -m triage.local
	$(PYTHON) -S -m triage.delivery
	$(PYTHON) -S -m triage.sites
	$(PYTHON) -S -m triage.anchors
	$(PYTHON) -S review.py triage
	$(PYTHON) -S review.py triage R02-A1392T

triage: triage-check
	$(PYTHON) -m unittest -q tests.test_budget
	$(PYTHON) -m triage.recount
	$(PYTHON) -m triage.check_sites
	$(PYTHON) -m footprint_atlas budget --archive --unit base --replay

series-check:
	$(PYTHON) -S -m unittest -q series.test_series.Ranks series.test_series.Holdout
	$(PYTHON) -S -m series.study
	$(PYTHON) -S -m series.sensitivity
	$(PYTHON) -S -m series.mouse
	$(PYTHON) -S -m series.audit
	$(PYTHON) -S -m series.findings
	$(PYTHON) -S scripts/series_figure.py
	$(PYTHON) -S review.py series
	$(PYTHON) -S review.py series B1-2
	$(PYTHON) -S review.py series W50-C1093A
	$(PYTHON) -S review.py series R00-A725C

series: series-check
	$(PYTHON) -m unittest -q series.test_series.Solver
	$(PYTHON) -m series.study --refit
	$(PYTHON) -m series.sensitivity --refit
	$(PYTHON) -m series.mouse --refit

changes-check:
	$(PYTHON) -S -m movement.audit
	$(PYTHON) -S -m movement.mouse --from-counts
	$(PYTHON) -S -m movement.reporters
	$(PYTHON) -S scripts/change_figures.py
	$(PYTHON) -S review.py changes
	$(PYTHON) -S review.py changes R04
	$(PYTHON) -S review.py changes W50-C1093A
	$(PYTHON) -S review.py changes reporters

changes: changes-check
	$(PYTHON) -m unittest -q tests.test_thresholds tests.test_changes
	$(PYTHON) -m movement.mouse

evidence-check:
	$(PYTHON) -S scripts/check_evidence.py
	$(PYTHON) -S review.py recheck
	$(PYTHON) -S review.py recheck measured
	$(PYTHON) -S review.py recheck R01-A976T
	$(PYTHON) -S review.py swaps
	$(PYTHON) -S review.py swaps time
	$(PYTHON) -S review.py swaps links
	$(PYTHON) -S review.py reuse
	$(PYTHON) -S scripts/swap_figures.py
	$(PYTHON) -S -m swaps.audit
	$(PYTHON) -S -m swaps.scores
	$(PYTHON) -S -m swaps.inside
	$(PYTHON) -S -m swaps.application --rebuild
	$(PYTHON) -S -m reuse.audit
	$(PYTHON) -S -m reuse.scores
	$(PYTHON) -S -m recheck.audit
	$(PYTHON) -S -m recheck.predict
	$(PYTHON) -S -m recheck.separate
	$(PYTHON) -S -m recheck.extra
	$(PYTHON) -S -m recheck.keep

evidence-reporters evidence-mouse: export OPENBLAS_NUM_THREADS=1
evidence-reporters evidence-mouse: export MKL_NUM_THREADS=1
evidence-reporters evidence-mouse: export OMP_NUM_THREADS=1
evidence-reporters:
	$(PYTHON) -m unittest -q swaps.test_study reuse.test_reuse
	$(PYTHON) -m reuse.analysis
	$(PYTHON) -m reuse.size
	$(PYTHON) -m swaps.forecast
	$(PYTHON) -m swaps.limits
	$(PYTHON) -m swaps.holdout
	$(PYTHON) -m swaps.course
	$(PYTHON) -S -m swaps.links
	$(PYTHON) -S -m swaps.depth
	$(PYTHON) -S -m swaps.baseline
	$(PYTHON) -S -m swaps.neighbors
	$(PYTHON) -m swaps.mix

evidence-mouse:
	$(PYTHON) -m unittest -q recheck.test_reference
	$(PYTHON) -m recheck.screen
	$(PYTHON) -m recheck.reference
	$(PYTHON) -m recheck.coverage
	$(PYTHON) -m recheck.witness
	$(PYTHON) -m recheck.same
	$(PYTHON) -m recheck.span

evidence: evidence-check evidence-mouse evidence-reporters

combinations-check:
	$(PYTHON) -S -m combinations.study
	$(PYTHON) -S scripts/check_combinations.py
	$(PYTHON) -S scripts/combination_figures.py
	$(PYTHON) -S review.py combinations W04-C1211G+G1216A

combinations: combinations-check
	$(PYTHON) -m combinations.source
	$(PYTHON) -m combinations.sensitivity
	$(PYTHON) -m combinations.balance

combinations-recount:
	$(PYTHON) -S -m combinations.audit

patches:
	$(PYTHON) -S -m patches.evaluate
	$(PYTHON) -S -m patches.within
	$(PYTHON) -S -m patches.compare
	$(PYTHON) -S scripts/check_patches.py
	$(PYTHON) -S scripts/patch_figures.py
	$(PYTHON) -S review.py patches 7-14
	$(PYTHON) -S review.py patches links
	$(PYTHON) -S -m footprint_atlas patch --demo --anchor 1 --exact --witness

patches-sources:
	@test -n "$(FIELD_CACHE)" -a -n "$(PROFILE_CACHE)" || { echo "Supply FIELD_CACHE and PROFILE_CACHE. See docs/reproduce.md"; exit 2; }
	$(PYTHON) -m patches.gather --field "$(FIELD_CACHE)" --profiles "$(PROFILE_CACHE)"
	$(PYTHON) -m patches.links --field "$(FIELD_CACHE)" --profiles "$(PROFILE_CACHE)"
	$(PYTHON) -m patches.proxy --profiles "$(PROFILE_CACHE)"
	$(PYTHON) scripts/audit_patches.py --field "$(FIELD_CACHE)" --profiles "$(PROFILE_CACHE)"

ordering ordering-edits ordering-reporters: export OPENBLAS_NUM_THREADS=1
ordering ordering-edits ordering-reporters: export MKL_NUM_THREADS=1
ordering ordering-edits ordering-reporters: export OMP_NUM_THREADS=1
ordering-check:
	$(PYTHON) -S scripts/check_order.py
	$(PYTHON) -S scripts/check_flanks.py
	$(PYTHON) -S scripts/check_labels.py
	$(PYTHON) -S scripts/order_figures.py
	$(PYTHON) -S review.py order R01-G922C --pair 882 956 --max-opposing 22
	$(PYTHON) -S review.py order reporters
	$(PYTHON) -S -m footprint_atlas order --demo --rule '1|2' --threshold 2 --targets .5 .8 --max-opposing 1
	$(PYTHON) -S scripts/check_order_panel.py

ordering-edits: ordering-check
	$(PYTHON) -m ordering.edits
	$(PYTHON) -m ordering.paired
	$(PYTHON) -m ordering.all_pairs
	$(PYTHON) -m ordering.observed
	$(PYTHON) -m ordering.application

ordering-reporters:
	$(PYTHON) -m unittest -q ordering.test_analysis
	$(PYTHON) -m ordering.source
	$(PYTHON) -m ordering.reporters
	$(PYTHON) -m ordering.edges
	$(PYTHON) -m ordering.levels
	$(PYTHON) -m ordering.flank_source
	$(PYTHON) -m ordering.flanks
	$(PYTHON) -m ordering.swap
	$(PYTHON) scripts/check_calibration.py

ordering: ordering-edits ordering-reporters

resolution resolution-check resolution-kernel: export OPENBLAS_NUM_THREADS=1
resolution resolution-check resolution-kernel: export MKL_NUM_THREADS=1
resolution resolution-check resolution-kernel: export OMP_NUM_THREADS=1
resolution-check:
	$(PYTHON) -S scripts/check_strain_triples.py
	$(PYTHON) -S scripts/check_resolution.py
	$(PYTHON) -S scripts/check_human_resolution.py
	$(PYTHON) -S scripts/resolution_figures.py
	$(PYTHON) -S review.py resolution 8-20
	$(PYTHON) -S review.py triples --filter room --filter repeated --limit 3
	$(PYTHON) -S -m footprint_atlas resolution --depth 12 12 --tests 742 --direction up
	$(PYTHON) -m unittest -q triples.test_margins triples.test_ordering resolution.test_terminal

resolution: resolution-check
	$(PYTHON) -m triples.strains
	$(PYTHON) -m resolution.mouse
	$(PYTHON) -m resolution.human

resolution-kernel:
	$(PYTHON) -m resolution.selection

quartets-check:
	$(PYTHON) -S -m quartets.check
	$(PYTHON) -S scripts/quartets_figures.py

quartets: quartets-check
	$(PYTHON) -S -m quartets.study

quartets-six:
	$(PYTHON) -S -m quartets.six

triples triples-check triples-trees: export OPENBLAS_NUM_THREADS=1
triples triples-check triples-trees: export MKL_NUM_THREADS=1
triples triples-check triples-trees: export OMP_NUM_THREADS=1
triples-check:
	$(PYTHON) -S scripts/check_triples.py
	$(PYTHON) -S scripts/triples_figures.py
	$(PYTHON) -S review.py triples W22-C937G --response right
	$(PYTHON) -m unittest -q triples.test_panel triples.test_changes triples.test_reserve
	$(PYTHON) scripts/check_triples_app.py

triples: triples-check
	$(PYTHON) -m triples.study
	$(PYTHON) -m triples.changes
	$(PYTHON) -m triples.reserve

triples-trees:
	$(PYTHON) -m triples.study --only-trees

shapes shapes-check: export OPENBLAS_NUM_THREADS=1
shapes shapes-check: export MKL_NUM_THREADS=1
shapes shapes-check: export OMP_NUM_THREADS=1
shapes-check:
	$(PYTHON) -S scripts/check_shapes.py
	$(PYTHON) -S scripts/check_transfer.py
	$(PYTHON) -S scripts/shapes_figures.py
	$(PYTHON) -S review.py shapes
	$(PYTHON) -S review.py within R02-G1404T --joint 1768
	$(PYTHON) -S review.py versions
	$(PYTHON) -m unittest -q shapes.test_location shapes.test_reserve shapes.test_transfer shapes.test_spacing
	$(PYTHON) scripts/check_shapes_app.py

shapes: shapes-check
	$(PYTHON) -m shapes.run
	$(PYTHON) -m shapes.location
	$(PYTHON) -m shapes.reserve
	$(PYTHON) -m shapes.original
	$(PYTHON) -m shapes.within
	$(PYTHON) -m shapes.groups
	$(PYTHON) -m shapes.transfer
	$(PYTHON) -m shapes.spacing

association-check:
	$(PYTHON) -S scripts/check_association.py
	$(PYTHON) -S scripts/association_figures.py
	$(PYTHON) -S review.py association W13-G913T --pair 604 1261
	$(PYTHON) -m unittest -q association.test_effects association.test_compare association.test_matched association.test_screen association.test_inventory

association: export OPENBLAS_NUM_THREADS=1
association: export MKL_NUM_THREADS=1
association: export OMP_NUM_THREADS=1
association: association-check
	$(PYTHON) -m association.design
	$(PYTHON) -m association.inventory
	$(PYTHON) -m association.run
	$(PYTHON) -m association.matched
	$(PYTHON) -m association.concentration
	$(PYTHON) -m association.screen
	$(PYTHON) -m association.cheap
	$(PYTHON) -m association.dense
	$(PYTHON) -m association.order
	$(PYTHON) -m association.panel

pairing-check:
	$(PYTHON) -S scripts/check_pairing.py
	$(PYTHON) -S -m pairing.proof
	$(PYTHON) -S -m pairing.reverse
	$(PYTHON) -S scripts/pairing_figures.py
	$(PYTHON) -S review.py pairing
	$(PYTHON) -S review.py links W00 --pair 849 1014
	$(PYTHON) -m unittest -q pairing.test_pairing pairing.test_links pairing.test_laws pairing.test_envelope pairing.test_repeat pairing.test_network

pairing pairing-trees: export OPENBLAS_NUM_THREADS=1
pairing pairing-trees: export MKL_NUM_THREADS=1
pairing pairing-trees: export OMP_NUM_THREADS=1
pairing: pairing-check
	$(PYTHON) -m pairing.study
	$(PYTHON) -m pairing.challenge
	$(PYTHON) -m pairing.recount
	$(PYTHON) -m pairing.strains
	$(PYTHON) -m pairing.links
	$(PYTHON) -m pairing.middle

# Refit the nonlinear regressors with the optional pairing/requirements.txt.
pairing-trees:
	$(PYTHON) -m pairing.trees
	$(PYTHON) -m pairing.nominate
	$(PYTHON) -m pairing.repeat

reporter-check:
	$(PYTHON) -S scripts/check_reporters.py
	$(PYTHON) -S scripts/check_exposure.py
	$(PYTHON) -S scripts/check_mixtures.py
	$(PYTHON) -S scripts/check_matched.py
	$(PYTHON) -S -m expression.bounds
	$(PYTHON) -S -m expression.check_transfer
	$(PYTHON) -S scripts/reporter_figures.py
	$(PYTHON) -S scripts/measurement_figures.py
	$(PYTHON) -S review.py reporters

# Keep SciPy optional for users of the main software. See activation/requirements.txt.
reporters: export OPENBLAS_NUM_THREADS=1
reporters: export MKL_NUM_THREADS=1
reporters: export OMP_NUM_THREADS=1
reporters: reporter-check evidence-mouse evidence-reporters
	$(PYTHON) -m unittest -q activation.test_activation expression.test_expression
	$(PYTHON) -m unittest -q exposure.test_exposure mixtures.test_geometry mixtures.test_spatial mixtures.test_response mixtures.test_matching mixtures.test_stability
	$(PYTHON) -m activation.run
	$(PYTHON) -m expression.polarity
	$(PYTHON) -m expression.run
	$(PYTHON) -m expression.geometry
	$(PYTHON) -m expression.regions
	$(PYTHON) -m expression.information
	$(PYTHON) -m expression.location
	$(PYTHON) -m exposure.run
	$(PYTHON) -m exposure.controls
	$(PYTHON) -m exposure.within
	$(PYTHON) -m exposure.spike
	$(PYTHON) -m exposure.local
	$(PYTHON) -m mixtures.select
	$(PYTHON) -m mixtures.validate
	$(PYTHON) -m mixtures.alternate
	$(PYTHON) -m mixtures.responses
	$(PYTHON) -m mixtures.placement
	$(PYTHON) -m mixtures.availability
	$(PYTHON) -m mixtures.probes
	$(PYTHON) -m mixtures.promoter
	$(PYTHON) -m mixtures.challenge
	$(PYTHON) -m mixtures.chemical
	$(PYTHON) -m mixtures.matched
	$(PYTHON) -m mixtures.consistent
	$(PYTHON) -m mixtures.stability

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

reproduce: audit replication human variants transfer hidden field reference workflow pairing association shapes quartets triples resolution ordering-edits patches
	$(PYTHON) reliability/run.py --replay --networks

figures:
	$(PYTHON) -S scripts/swap_figures.py --write
	$(PYTHON) -S scripts/patch_figures.py --write
	$(PYTHON) -S scripts/order_figures.py --write
	$(PYTHON) -m ordering.application --write
	$(PYTHON) -S scripts/resolution_figures.py --write
	$(PYTHON) -S scripts/quartets_figures.py --write
	$(PYTHON) -S scripts/triples_figures.py --write
	$(PYTHON) scripts/check_triples_app.py --write
	$(PYTHON) -S scripts/shapes_figures.py --write
	$(PYTHON) scripts/check_shapes_app.py --write
	$(PYTHON) -S scripts/association_figures.py --write
	$(PYTHON) -S scripts/pairing_figures.py --write
	$(PYTHON) -S scripts/reporter_figures.py --write
	$(PYTHON) -S scripts/measurement_figures.py --write
	$(PYTHON) -S field/figure.py
	$(PYTHON) scripts/example.py
	$(PYTHON) scripts/figures.py
	$(PYTHON) -S hidden/plots.py
