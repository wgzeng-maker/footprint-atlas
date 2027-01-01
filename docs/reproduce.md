# Reproduce the analysis

Use Python 3.12 from the project root. The default workflow uses saved mouse measurements, archived probabilities, model draws for 790 edits, additional draws for 102 of them and regional summaries from the GM12878 evaluations. It works offline on the CPU. The [user guide](../footprint_atlas/USAGE.md) covers installation, input formats and outputs. The optional [original human forecast benchmark](../fiber/DATA.md) fetches source files and model weights and scores individual molecules. The separate [shortlist evaluation](../field/DATA.md) uses measured molecules throughout and requires no model.

## Choose the level of verification

| Goal | Command | Dependencies |
| --- | --- | --- |
| Recount [compact maps and trios](#compact-maps-and-trios), check count identities, five figures and missing calls | `make compact-check` | Python standard library |
| Also rebuild the network, enumerate trios, verify integer optima and refit the linear comparisons | `make compact` | NumPy and SciPy |
| Refit the nonlinear comparisons on the measured originals | `make compact-trees` | [Pinned scientific packages](../pairing/requirements.txt) |
| Recount [replacement letters and cost](#replacement-letters-and-cost) from saved predictions, including failures | `make letters-check triage-check` | Python standard library |
| Also rebuild the map, verify 12,238 exact optima and exercise both commands from source | `make letters triage` | NumPy and SciPy |
| Replay the [cross-version comparisons](#several-versions-of-one-sequence), 5,610 certificates and held-out errors | `make series-check` | Python standard library |
| Also solve every cross-version optimization afresh and verify the results | `make series` | NumPy and SciPy |
| Verify the [shared readouts](#shared-readouts), exact matching, network and figures | `make changes-check` | Python standard library |
| Also rebuild the full prediction scan and test small exhaustive examples | `make changes` | NumPy |
| Check the [molecule-level evidence](#evidence-from-paired-readings), counts, reports and independent recounts | `make evidence-check` | Python standard library |
| Refit the mouse pairing forecasts and reconstruct worst cases with shared missing calls | `make evidence-mouse` | NumPy and SciPy |
| Recompute the reporter replacements, held-out scores and baseline comparisons | `make evidence-reporters` | NumPy and SciPy |
| Repeat all three checks above | `make evidence` | NumPy and SciPy |
| Rebuild the [two-edit screen](#two-edit-combinations) from saved predictions | `make combinations` | NumPy |
| Recount every pilot choice, original reading and tail bound independently | `make combinations-recount` | Standard library and C++17 |
| Recompute measured patch scores, exact follow-ups, calibration summaries and figures | `make patches` | Python standard library |
| Recount the 319 human regions and verify all rankings by independent arithmetic | `make patches-sources FIELD_CACHE=../atlas-field PROFILE_CACHE=../atlas-data` | Two original caches, scientific Python |
| Check the mouse label screen by matching, recount all 397,028 extra pairs and audit reporter projections and fits | `make ordering-check` | Python standard library |
| Refit the protection rules on all 742 simulated edits and compare the offline gallery | `make ordering-edits` | NumPy |
| Repeat the reporter tests and check 2,304 optima by linear programming | `make ordering-reporters` | [NumPy and SciPy](../activation/requirements.txt) |
| Replay both [protection rule studies](#protection-rules) | `make ordering` | NumPy and SciPy |
| Recount the measured three-site checks and inspect one region | `make resolution-check` | NumPy for tests, Python alone for the recount scripts |
| Recompute all saved resolution tables and strain likelihoods | `make resolution` | NumPy |
| Check the optimized search against small complete sweeps | `make resolution-kernel` | NumPy and a C++17 compiler |
| Read the examples | `make demo` | Python standard library |
| Recount [three-position choices](#three-position-patterns) and the exact alternatives | `python3 -S scripts/check_triples.py` and `make quartets-check` | Python standard library |
| Repeat the four-row search and the optional six-row extension | `make quartets` and `make quartets-six` | Python standard library |
| Check the three-site viewer, refit measured forecasts, repeat the mutation sweep and check extra draws | `make triples` | NumPy |
| Repeat the nonlinear comparison on measured triples | `make triples-trees` | [Optional dependencies](../pairing/requirements.txt) |
| Recount [group changes](#changes-inside-groups) and the strain comparison | `python3 -S scripts/check_shapes.py` and `python3 -S scripts/check_transfer.py` | Python standard library |
| Refit the full pattern, group and spacing analyses | `make shapes` | NumPy |
| Recount every [predicted pairing highlight](#changes-in-pairing) | `python3 -S scripts/check_association.py` | Python standard library |
| Refit association forecasts, run matched checks and compare review budgets | `make association` | NumPy |
| Review [pair forecasts, selection and conditional power](#paired-positions) | `python3 -S review.py pairing` or `python3 -S scripts/check_pairing.py` | Python standard library |
| Refit the linear forecasts and repeat the two conditional tests | `make pairing` | NumPy |
| Refit the stronger nonlinear controls, select pairs and rotate the nomination batch | `make pairing-trees` | [Optional dependencies](../pairing/requirements.txt) |
| Read the [reporter studies](#reporter-studies) and check the aggregate evidence | `make reporter-check` | Python standard library |
| Refit the promoter forecasts, motif classifiers, regional count models and the conditional checks | `make reporters` | [Optional dependencies](../activation/requirements.txt) |
| Inspect a group or the effect of missing calls | `python3 -S review.py edit R01-G922T --group HH --site 534` or `python3 -S review.py masks` | Python standard library |
| Review the human measurement results | `python3 -S review.py validation` or `python3 -S field/recount.py` | Python standard library |
| Recompute all [reference coverage and group bounds](../reference/README.md) from the saved draws and original measurements | `make reference` | NumPy |
| Count which decisions change when left and right protection labels are kept together on each molecule | `python3 -S reference/flanks.py` | Python standard library |
| Recompute the [human ranking and local tests](../field/README.md) and [DNase comparisons](../orthogonal/README.md) from the released ledgers | `make field` | NumPy |
| Rebuild the package's complete report and independently check positions, pairs, coverage, group profiles, graphs and the ten-edit excerpt | `make workflow` | NumPy |
| Review an [individual pair](../hidden/USAGE.md) | `python3 -S review.py hidden W17-C924G --pair 1068 1115` | Python standard library |
| Recompute the [all-site screen](../hidden/README.md), controls and bounds | `make hidden` | NumPy |
| Independently recount all 2,766,818 primary comparisons and the 102 deeper checks | `python3 -S hidden/audit.py` | Python standard library |
| Export the [mutation gallery](windows.md) as 110 SVG and GraphML pairs | `python3 -S variants/overview.py --out my_analysis/overviews` | Python standard library |
| Export all 83 measured maps in a new directory | `python3 -S fiber/networks.py --out my_analysis/regions` | Python standard library |
| Recreate both settings of the edit screen, cost estimates, spatial contrasts and chromosome check | `make variants` | NumPy |
| Export all 790 simulated maps with per-site tables | `python3 variants/scan.py --out my_analysis/archive --maps all` | NumPy |
| Rebuild the [human-to-mouse comparison](../transfer/README.md) and the coverage checks | `make transfer` | NumPy |
| Independently count mouse pair tables and compatible configurations | `python3 -S replication/run.py --crosscheck` | Python standard library |
| Rebuild all two-library and arrangement comparisons | `make replication` | NumPy |
| Verify aggregate human results and recompute the intervals from regional scores | `make human` | NumPy |
| Check the measurement audit and independently recount the main examples | `python3 -S visibility/run.py --crosscheck` | Python standard library |
| Rebuild 31 tables including the mutation inventory and four-site pilot | `make audit` | NumPy |
| Check the frozen protocol, dependencies and study files | `python3 reliability/run.py` | Python standard library |
| Check tests, figures, counts and links | `make check` | NumPy, h5py for HDF5 and a C++17 compiler for the optional mapping check |
| Rebuild the three network exports | `python3 reliability/run.py --networks` | NumPy |
| Run the offline replays together, including 63 earlier study files and three network exports | `make reproduce` | NumPy |
| Regenerate the diagrams, window graphs and both network galleries | `make figures` | NumPy |

The [Makefile](../Makefile) lists the Python commands for systems without Make. The examples are terminal friendly. The SVG generator has no plotting dependencies.

## Install the pinned packages

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r reliability/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
make check
```

The tests include small problems where every possible assignment of missing readings is checked directly. This tests the mathematical bounds against enumeration. The figures are regenerated in memory and compared byte for byte. The report check recounts the measured breaks and simulated comparisons and checks local document links.

## Compact maps and trios

```sh
python3 -S review.py compact story
python3 -S review.py compact repeats
python3 -S review.py compact decision
python3 -S review.py compact R01-G922C --sides
python3 -S review.py compact W24-C1249G --pair 1208 1402
python3 -m pip install -r pairing/requirements.txt
make compact compact-trees
```

Everything runs on the [saved predictions and original measurements](../hidden/DATA.md). No SMFNet inference or external downloads are needed after setup. The short reading commands use the standard library. The results distinguish extra draws from original measurements. The additional draws have different depths and exist for selected edits only.

* `make compact-check` is included in `make check`. It verifies the [map](../compact/METHODS.md), [missing-call analysis](../compact/ORIGINALS.md) and [trio search](../compact/TRIOS.md) from saved counts and forecasts. It checks small exhaustive examples and regenerates the five SVGs in memory. It also counts [overlapping readouts](../compact/DECISION.md), rechecks the CTCF profile and verifies [fresh sample budgets](../compact/DEPTH.md) with exact arithmetic.
* `make compact-recount` runs the slower half of `make compact`. It reconstructs the exported counts, recounts every eligible trio, refits the odds and linear controls, checks the formula averaging over prediction splits and independently solves the optimization problems. Its `python3 -m compact.verify_depth` step checks all 404 choices, the maximum sets of disjoint readouts and the planning thresholds by a second implementation. `make compact-trees` is separate because it requires scikit-learn. Refit with the pinned versions and one numerical thread to compare saved rounded forecasts.
* For the [installed program](../footprint_atlas/USAGE.md#build-a-compact-map), run `footprint-atlas compact --archive --out my_analysis/compact`, then `footprint-atlas verify my_analysis/compact`. Compare `network.graphml` with [the displayed network](../compact/network.graphml). The HTML contains compressed data and may differ byte for byte with another compressor.

With Node, Playwright and Chromium available, the following exercises both the offline archive and a small example with exclusions and missing calls. Set `ATLAS_CHROMIUM` to the Chromium executable if needed. Passing only the first HTML path checks the main network alone.

```sh
mkdir -p my_analysis
python3 -c 'from tests.test_compact import mixed,screen,store;from footprint_atlas.web import render;print(render(store.encode(screen(mixed())),"compact"))' > my_analysis/mixed.html
node scripts/check_compact.cjs compact/network.html my_analysis/mixed.html
```

## Replacement letters and cost

```sh
python3 -S review.py letters R01-923
python3 -S review.py triage R04-G1103A
make letters triage
```

The study starts from the [draw archive](../hidden/DATA.md), [candidate positions](../visibility/SELECTION.md) and the earlier motif scores. It uses zero-based offsets. No step generates new SMFNet predictions.

* `make letters-check` recomputes the [chosen readouts](../letters/PLAN.md), extra counts, noise limits and rank diagnostics. It compares the saved map with the independent recount and checks the three diagrams. `make letters` also rebuilds every packed count table in memory and checks the [four-version formula](../letters/PROOF.md) against rationally certified optima.
* `make triage-check` replays the [initial policy](../triage/PLAN.md), transfer controls, budget curves, failures, bounds, [two delivery options](../triage/PAIRS_PLAN.md) and [three-site shortcuts](../triage/SITES.md). `make triage` also checks the results using the array engine, enumerates all site triples in the flagged cases and runs the planner in retrospective mode. The failure of the first policy motivated later comparisons on the same draws.
* To check the standalone interface with Node, Playwright and Chromium installed, run `node scripts/check_letters.cjs`. Set `ATLAS_CHROMIUM` to an alternative Chromium executable if needed. The test opens the saved HTML offline, checks 195 selections and 195 manual pairs, moves through each available batch, exercises narrow screens and rejects external requests.

For a fresh report use the [letter command](../footprint_atlas/USAGE.md#compare-replacement-letters) and [planner](../footprint_atlas/USAGE.md#plan-a-limited-budget). The app exports raw counts per outcome and pair summaries. The separate research scripts reproduce the historical controls, policy comparisons and simulator noise analysis.

## Several versions of one sequence

`make series-check` verifies the [joint constraints](../series/PROOF.md), held-out outcomes, original library projections, controls and figure using exact certificates and Python alone. `make series` also needs the [scientific dependencies](../pairing/requirements.txt). It solves the optimization problems again with HiGHS and compares the results. Different optimal grids are allowed. The terms in the objective and the reported decisions must agree.

The [primary plan](../series/PLAN.md), [read sensitivity checks](../series/ADDITIONAL.md) and [mouse extension](../series/MOUSE.md) record the order of decisions. The complete local inputs are the existing reporter ledgers under `swaps/results`, the [pilot selection](../recheck/results/edits.csv.gz) and the [stored mouse draws](../variants/draws.csv.gz). No model weights or network connection are needed.

## Shared readouts

`make changes-check` verifies the [prediction map](../movement/README.md) using the packed archives, an independent agreement calculation and the published count tables. The same target rebuilds and compares the measured reporter checks, vector figures, GraphML and offline page. `make check` includes this step. `make changes` additionally scans the 790 prediction sets from scratch with the application code, verifies the numerical results, and runs the small-table and interface tests.

To check a full archive export, compare its `changes.html` and `changes.graphml` byte for byte with `movement/explore.html` and `movement/network.graphml`. These outputs use the default pair threshold and guard. The full `--sensitivity` option leaves them unchanged. For optional browser checks, use Playwright and set the local Chromium path.

```sh
ATLAS_CHROMIUM=/usr/bin/chromium node scripts/check_changes.cjs movement/explore.html
```

[Proof](../movement/PROOF.md) · [Selection and denominators](../movement/PLAN.md) · [Program options](../footprint_atlas/USAGE.md#compare-edits-that-share-a-pair)

## Evidence from paired readings

Run `make evidence-check` with the standard library to verify the archived answers, including both offline reporter networks, the second count of the mouse winners and the later prediction checks. `make check` includes this target. For a quick consistency check alone use `python3 -S scripts/check_evidence.py`. The commands use local files only.

`make evidence-mouse` repeats the screen, fits and optimization over shared missing calls. `make evidence-reporters` reruns the measured comparisons from aggregate counts. `make reporters` includes both of these targets. Use `make evidence` for all three related targets without the older studies. The mouse runs reuse existing predictions. The human reporter runs use actual measurements from another biological system.

* [Mouse selection and scores](../recheck/README.md) · [Missing calls and independent verification](../recheck/PROOF.md)
* [Human data, source retrieval and raw checks](../swaps/METHODS.md) · [Test definitions](../swaps/PROOF.md) · [Transfer across time points](../reuse/README.md)
* [Measured table format and commands](../footprint_atlas/USAGE.md#compare-links-in-measured-samples) · [Understanding the pair reports](../footprint_atlas/USAGE.md#how-much-of-a-pair-do-we-need)

For the optional offline browser checks, install Playwright and use the path of your Chromium executable.

```sh
ATLAS_CHROMIUM=/usr/bin/chromium node scripts/check_coupling.cjs swaps/network.html swaps/baseline.html
```

## Two-edit combinations

```sh
python3 -S review.py combinations W04-C1211G+G1216A
make combinations-check
make combinations
make combinations-recount
```

`make combinations-check` verifies the compressed study results, score and rank tables, embedded network, example graph and figures with the standard library. `make combinations` also reselects every group from [archived mouse calls](../reliability/DATA.md), compares every field of the export, repeats guard and tie checks, and recomputes equal-depth forecasts from ordered predictions. It takes about a minute on this CPU. All of these steps are offline. No model inference runs.

The independent recount compiles [a C++17 program](../combinations/recount.cpp) in a temporary directory using `c++`. The main search uses [pair disagreement counts](../footprint_atlas/combination_search.py). The independent program counts all relative patterns directly on 64-bit columns. [Python](../combinations/audit.py) also inspects every span, the measured original calls, all three groups of 64 predictions per single and the double follow-ups. It checks the bound via integer convolution.

To test the installed command, use a new directory. The last command is optional and requires Node, Playwright and Chromium. Use `ATLAS_CHROMIUM` for a system Chromium executable.

```sh
footprint-atlas combine --archive --out my_analysis/combinations
python3 -S scripts/check_combinations.py my_analysis/combinations
node scripts/check_combinations.cjs combinations/explore.html my_analysis/combinations/index.html
```

The archive includes the R and W prediction panels, the [released original mouse measurements](../footprint_atlas/mouse.csv.gz), [additional model rows](../hidden/extra.csv.gz) and [previous CTCF annotations](../hidden/results/primary.csv). An edit's letter coordinates are local offsets. No source molecule ID is needed in the output. The four compressed JSON parts under [results](../combinations/results) contain the full study records. The smaller HTML retains every status and the detailed counts for selected warnings and double checks. [Plans and assumptions](../combinations/METHODS.md)

## Protected stretches

From the project root, `make patches` recalculates the screen on stored aggregate counts, the conditional comparisons from their integer probability laws, the forecast summaries and decisions, and all three figures. No network, third-party dependencies or model are needed. This level cannot reselect from raw traces. Run `python3 -m unittest discover -s tests -p 'test_patch*.py'` with NumPy for exhaustive small examples and CLI tests.

To repeat the selection, follow [field retrieval](../field/DATA.md) and [profile retrieval](../fiber/DATA.md) to create the corresponding external caches. Creating the **profile cache** from scratch includes the upstream inference step. Reusing the completed caches never invokes that step. Supply the directories containing `fresh.json` and `cohort.json` respectively.

```sh
make patches-sources FIELD_CACHE=../atlas-field PROFILE_CACHE=../atlas-data
make patches
```

The first command repeats [pilot selection and model ranking](../patches/gather.py), [every conditional law and binary completion](../patches/links.py), and [all placement scores and training fits](../patches/proxy.py). The [independent audit](../scripts/audit_patches.py) checks the nominations by matching, bit operations and direct sliding sums. It re-evaluates the profile and shuffle probabilities using exact integer polynomials. With the caches already present this takes about two minutes on the development CPU. Human raw records, DNA, model files and genomic coordinates remain outside the release.

The [aggregate files](../patches/results/) encode a label by its number of successes, number of retained positions and whether success requires protection (`P`) or accessibility (`A`). A row tally starts with `n:definite:possible`. Each slash-delimited block contains the threshold, `@` and a histogram of `minimum:maximum:multiplicity` position counts. Columns are unordered inside blocks. The full increasing family keeps just its event counts. The two `within.csv.gz` tables per region contain anchor by high-label counts in 00, 01, 10, 11 order. The centered null laws encode the first possible shift followed by relative integer masses. A vertical bar separates distinct laws obtained over missing values. [Definitions and derivations](../patches/METHODS.md)

## Protection rules

The [label study](../ordering/README.md) uses the saved [mouse archive](../hidden/DATA.md) and [reporter counts](../ordering/REPORTERS.md). From a checkout, `make ordering-check` uses Python alone. It independently reconstructs every winning definition, the number of unresolved original reads, all deeper pair tests, every four-probe histogram's edge counts and every fitted model's optimality conditions. `make reproduce` includes `make ordering-edits`. The separate reporter replay needs SciPy. From the repository root the combined run takes several CPU minutes. No model inference or network access is needed.

```sh
python3 -m pip install -r activation/requirements.txt
make ordering
python3 -m footprint_atlas labels --archive --out my_analysis/labels
python3 -S scripts/check_labels.py my_analysis/labels
python3 -S -m footprint_atlas show my_analysis/labels R01-G922C --explain sites
```

The optional full export audit verifies the network edges for every region and compares the decoded offline data to the public example. With Node, Playwright and Chromium available, run `node scripts/check_labels.cjs ordering/explore.html my_analysis/labels/index.html`. Set `ATLAS_CHROMIUM` to the Chromium executable when using a system installation. The browser check covers local-only loading, filtering, all imputation limits with an observed direction, example controls and narrow displays.

**Optional raw recount.** Use `data/doughty.zip` and `data/opJS45.amplicon.fa` from the [reporter instructions](#reporter-studies). The first command recounts joint annotations from Table 4. The second downloads the eight two-hour and eight-hour paired libraries in the [ledger](../mixtures/time_libraries.csv) unless a valid per-library count cache is present. To use previously downloaded FASTQs add `--directory data/reads`. A complete network recount of 3,356,835 read pairs took about nine minutes here. Allow longer on a slower connection. Use an empty cache for a completely fresh audit. Both commands verify results against the saved aggregates without changing them.

```sh
python3 -m ordering.source --archive data/doughty.zip --fasta data/opJS45.amplicon.fa
python3 -m ordering.flank_source --fasta data/opJS45.amplicon.fa --cache data/four-counts
```

## What can the counts resolve?

[Study and conclusions](../resolution/README.md) · [Statistical assumptions](../resolution/METHODS.md) · [Matched strain study](../triples/STRAIN_RESULTS.md)

```sh
python3 -S review.py resolution 8-20
python3 -S review.py triples --filter room --filter repeated
python3 -S -m footprint_atlas resolution --depth 12 12 --tests 742 --direction up
make resolution
make resolution-kernel
```

`make resolution` takes about one minute on the reference CPU. It includes an independent recount of the [mouse readouts](../visibility/DATA.md#hybrid-mouse-data), the restricted version forecasts and the [human summaries](../resolution/results). It recomputes the mouse sweeps, exact strain likelihoods, human tests, intervals and paired chromosome bootstrap. No network access, model fitting or GPU is required. `make check` runs the independent checks and tests. `make reproduce` includes the recomputation. `make resolution-kernel` separately tests the optimized pilot screen on small examples. It compiles a temporary binary using `c++` with C++17 and native CPU optimization.

The public human summaries include all six choices per region (three rules and two distance bands) and the eight-cell counts on each sample. They permit exact refitting of the tests. They do not contain the other per-molecule calls used to select sites. To **repeat the full search**, first build the [public Fiber-seq measurement cache](../field/DATA.md) through `field/run.py`, including the pinned decoder and dependencies in that guide. Reuse that cache without moving raw reads into the repository. Once prepared, the following replay used about two CPU minutes in this environment.

```sh
python3 -m resolution.gather --cache ../atlas-field
python3 -m resolution.human
```

The reader verifies the existing selection, split, region coverage, per-window digest and absence of cross-region molecule reuse. It checks the optimized sweep against a nine-position direct search in each region. The selector receives only the pilot positions and their call masks. The code recounts the chosen histograms from reads and compares both nominations and test results to the published tables. Commands check outputs by default. Use `--write` only when intentionally rebuilding derived files, in order `triples.strains`, `resolution.mouse`, `resolution.gather`, `resolution.human`. The [figure script](../scripts/resolution_figures.py) takes the same flag.

## Three-position patterns

All calculations use the existing [predictions and original calls](../hidden/DATA.md). None run the neural network. The four-row search is small. The six-row extension can take about five CPU minutes. Allow roughly ten CPU minutes for the measured and edited sweeps combined on the reference machine. The nonlinear comparison can reuse the measured run by invoking `python3 -m triples.study --trees` in place of `python3 -m triples.study`. Use one OpenMP, OpenBLAS and MKL thread for direct invocations as the Make targets do.

```sh
make quartets
make quartets-six
make triples
make triples-trees
```

`make check` verifies saved evidence, the two portable viewers, the W22 graph and the tests. `make reproduce` also repeats the four-row and NumPy analyses. The six-row search and scikit-learn fit are separate. Read the [proof](../quartets/METHODS.md), [split and scoring](../triples/METHODS.md) and [limits on interpretation](../triples/README.md).

To verify that the installed CLI independently selects the archived examples, run the following from the checkout. The optional last line uses Node, Playwright and a local Chromium installation. Set `ATLAS_CHROMIUM` to the executable if needed.

```sh
footprint-atlas triples --archive --out my_analysis/check-triples
footprint-atlas verify my_analysis/check-triples
python3 scripts/check_triples_app.py --directory my_analysis/check-triples
node scripts/check_triples.cjs triples/explore.html quartets/compare.html my_analysis/check-triples/report.html
```

The [independent recount](../scripts/check_triples.py) uses standard-library bit operations on the packed archive to verify all selected tables and the missing-call counts. The CLI and scientific sweep share the selection algorithm. Cross-checking the exports verifies their agreement, without constituting a second independent search.

## Changes inside groups

The [window and conditional analyses](../shapes/README.md) start from the saved mouse predictions, the supplemental draws and measured unedited molecules described in [input provenance](../hidden/DATA.md). The held experiment uses the existing [B6 and CAST pilot](../visibility/DATA.md#the-four-position-pilot).

```sh
python3 -S review.py shapes
python3 -S review.py within R02-G1404T --joint 1768
python3 -S review.py versions
python3 -S scripts/check_shapes.py
python3 -S scripts/check_transfer.py
python3 -S scripts/shapes_figures.py
make shapes
```

`make shapes-check` runs the counts, command-line examples, study tests, illustrations, and software-to-table comparisons. The integer recount builds the ordered pilot choices again, checks both prediction depths and compares the weighted signal with sums from distinct seed blocks. The strain recount uses a separate recursion over possible shared counts and rational odds from the saved pattern probabilities. `make shapes` also recomputes all the numerical tables. It takes about a minute on a small CPU. No GPU or new draws are used. The numerical runs need NumPy.

To rebuild the tables intentionally, run `python3 -m shapes.NAME --write` for `run`, `location`, `reserve`, `original`, `within`, `groups`, `transfer` and `spacing` in that order, replacing `NAME` each time. Then run `python3 scripts/check_shapes_app.py --write` and `python3 -S scripts/shapes_figures.py --write`. Omitting `--write` checks committed outputs. The example [GraphML](../shapes/R02.graphml) includes one full window. The [standalone report](../shapes/within.html) is a six-edit excerpt after ranking and adjusting all 742.

With Playwright and Chromium installed, the local check below exercises the search, group filters, slider and narrow-screen layouts. It fails on external requests.

```sh
node scripts/check_within.cjs shapes/within.html
```

Set `ATLAS_CHROMIUM` to an existing Chromium executable if necessary. [Command options, assumptions and data formats](../footprint_atlas/USAGE.md#look-inside-the-groups)

## Changes in pairing

The [association study](../association/README.md) uses the same original mouse reads and saved predictions. It requires no new SMFNet draws. To inspect the results or independently recount the 3,946 highlighted links with standard Python, run

```sh
python3 -S review.py association
python3 -S review.py association W13-G913T --pair 604 1261
python3 -S scripts/check_association.py
python3 -S scripts/association_figures.py
```

With NumPy installed, `make association-check` also checks the algebra and data handling. `make association` recomputes the screen, forecasts, matching, score-selection audit and all published changes from the original compact data. Results include numerical checks of every division of eight blocks and the comparison to direct enumeration. The standard implementation does not download data.

An optional full export check compares every integer pair table and every highlighted network edge. Allow about 200 MiB of free space and use a fresh output directory.

```sh
python3 -m footprint_atlas association --archive --out my_analysis/changes
python3 -m association.panel --report my_analysis/changes
```

The [motif assignment projection](../association/design.csv) was derived from the original selection manifests. Their checksums and the extraction function are in [design.py](../association/design.py). The default verification uses these released assignments. With the public [demo.fa](https://huggingface.co/datasets/kundajelab/smfnet-data-ont-mesc/blob/a96ada63892c4834156d5942abca198527293516/demo/demo.fa) from the [measurement audit](../visibility/DATA.md), `python3 -m association.inventory --fasta demo.fa` also verifies the four upstream searches that extend outside the local DNA crop.

## Paired positions

These checks start from the archived [original DNA measurements and simulated draws](../hidden/DATA.md) and the [hybrid mouse panel](../visibility/DATA.md#the-four-position-pilot). No new SMFNet inference, downloads or GPU are required after installing dependencies. The first six commands use the standard library alone.

```sh
python3 -S review.py pairing
python3 -S review.py links W00 --pair 849 1014
python3 -S -m pairing.network W00 --out my_analysis/W00.graphml
python3 -S scripts/check_pairing.py
python3 -S -m pairing.proof
python3 -S -m pairing.reverse
make pairing-check
make pairing
python3 -m pip install -r pairing/requirements.txt
make pairing-trees
```

`make pairing-check` verifies the charts, counts, tests and integer limits. It is part of `make check`. The [independent checker](../scripts/check_pairing.py) recounts all nine cells of each nominated pair from the compressed calls. `make pairing` also refits both directional ridge models, scrambles pair inputs, reconstructs the primary comparisons using bitsets and direct least squares and computes the numerical conditional distributions. It reuses the saved nonlinear nominations. Allow roughly two minutes on one CPU thread.

`make pairing-trees` rebuilds the nonlinear models, both 192-draw shortlists, the 64-draw block analysis, nearby matches and error decomposition. Allow roughly three more minutes. It uses scikit-learn 1.8.0. Training is single threaded. Each command compares with the release tables by default. The `--write` options on research modules are for regenerating those tables in dependency order. Do not use them to check a result. The [plans](../pairing/PLAN.md) and [scope of the certificates](../pairing/POWER.md) distinguish the two experiments. These checks can validate the calculations on the supplied summaries but cannot reconstruct the historical collection of model draws.

## Reporter studies

These are research analyses in the source checkout. `python3 -S review.py reporters` gives a plain-text overview. Use `time`, `matched`, `spacing`, `exposure`, `activation`, `expression`, `dose` or `challenge` in place of `reporters` to focus on one question. The installed [response command](../footprint_atlas/USAGE.md#test-a-fixed-response-across-samples) also uses SciPy.

**Offline.** The [first checker](../scripts/check_reporters.py) recomputes errors from frozen predictions, checks molecule counts, reweights dose groups and checks the network. The [chemical checker](../scripts/check_exposure.py) and [mixture checker](../scripts/check_mixtures.py) independently recompute ranks, control comparisons, available positions and transferred bounds using only Python's standard library. The [matching checker](../scripts/check_matched.py) recovers the complete-call tables from the partial data, verifies 48 focal bounds, reconstructs both signs for the same reads and checks a concrete change to 15 promoter marks. The optional fit command rebuilds the smaller models and all matching tables from aggregate counts. Allow roughly three minutes of CPU time on a small Linux machine. The two tests specific to raw alignment also need the optional packages in `exposure/requirements.txt`.

```sh
make reporter-check
python3 -m pip install -r activation/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
make reporters
```

**Original public files.** Optional. Run in the same environment from the repository root. The two downloads occupy about 620 MiB together. The `data` folder is excluded from Git. The first check recounts the calls in Table 4 and verifies the ledger against Table 3. The second reads the workbooks and flow table. [Doughty methods and checksum](../activation/METHODS.md)

```sh
mkdir -p data
curl -fL -o data/doughty.zip 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08219-w/MediaObjects/41586_2024_8219_MOESM4_ESM.zip'
python3 -S activation/extract.py data/doughty.zip
python3 -m activation.inventory data/doughty.zip
```

For Costa, the first command fetches missing files from GEO and checks all 97 hashes. With the files already saved in one directory under the original names, omit `--download` and use the existing directory. The next commands independently verify the matrix summaries, orientation and regional histograms from the public files. [Methods](../expression/METHODS.md) · [Manifest](../expression/manifest.csv)

```sh
python3 -m expression.reproduce --directory data/costa --download --inputs-only
python3 -m expression.source --directory data/costa
python3 -m expression.polarity --directory data/costa
python3 -m expression.regions --directory data/costa
```

**Expensive optional refits.** The broad classifiers require complete, unaggregated patterns from the source matrices. The aggregate release supports checking their results and sample sizes offline. To refit, allow about 8 minutes for deduplicated matrices and 25 minutes for full matrices on a single CPU core, depending on hardware. The second check reuses the same measurements with different counting. Run them sequentially on a machine with several GB of RAM. Neither downloads weights nor runs SMFNet.

```sh
python3 -m expression.reproduce --directory data/costa --mode dedup
python3 -m expression.reproduce --directory data/costa --mode full
```

Each refit checks the intervening count, wider baselines, all pairs on the reporter and all pairs on control DNA. For the final cross-dose test with fixed training, budget about another 4 minutes for deduplicated rows and 10 minutes for full rows.

```sh
python3 -m expression.transfer --directory data/costa --mode dedup
python3 -m expression.transfer --directory data/costa --mode full
python3 -S -m expression.check_transfer
```

To check the promoter coordinates against the source references, use the GEO file above and the pinned [Greenleaf Lab example](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/example_files/opJS45.amplicon.fa). The script verifies both hashes and the strand and offset. `make reporters` repeats the [region and size comparisons](../expression/METHODS.md#locating-the-11-positions) offline from the aggregate counts.

```sh
curl -fL -o data/opJS45.amplicon.fa 'https://raw.githubusercontent.com/GreenleafLab/amplicon-smf/3f31d39bb1395fb7f9acf047680017836a005a2c/example_files/opJS45.amplicon.fa'
python3 -m expression.location --references data/costa/GSE345733_pJS082.amplicon.fa.gz data/opJS45.amplicon.fa
```

Numeric checks allow small solver rounding differences. These commands preserve the released tables. `python3 -S scripts/reporter_figures.py` verifies the first five SVGs and GraphML offline. `python3 -S scripts/measurement_figures.py` checks the four newer figures. Add `--write` to regenerate figures from tables.

### Additional reporter inputs

The [fixed-response study](../mixtures/METHODS.md) and [chemical check](../exposure/METHODS.md) use the same archive and references as above. These optional source checks include ENA metadata lookups. Use the pinned Python environment. For Table 4 allow several minutes of CPU time. Run the following from the root after preparing `data/doughty.zip`, `data/costa` and the pinned `data/opJS45.amplicon.fa` above.

```sh
python3 -m pip install -r exposure/requirements.txt
python3 -m exposure.source data/doughty.zip
python3 -m exposure.anchors data/doughty.zip
python3 -m exposure.panel data/doughty.zip
python3 -m exposure.costa
python3 -m exposure.spike_source --directory data/costa
python3 -m mixtures.source data/doughty.zip
python3 -m mixtures.availability_source data/doughty.zip --fasta data/opJS45.amplicon.fa
python3 -m mixtures.time_source data/doughty.zip
python3 -m mixtures.probe_source --directory data/costa
```

### Optional paired-read audit

This stage processes public FASTQ files. Across the [first set](../exposure/libraries.csv), [other pools](../exposure/extra.csv), [sorted libraries](../exposure/sorted_libraries.csv) and [harvest times](../mixtures/time_libraries.csv) there are 54 distinct runs, about 3.34 GB of compressed reads. The commands below fetch several runs more than once, about 5.1 GB total if every transfer succeeds on the first attempt. Each verifies byte counts and MD5 checksums before processing. Expect tens of minutes of CPU time and potentially hours of network time. Start with a single run, for example `python3 -m mixtures.time_reads --download --run SRR27838900`. No GPU or model inference is involved.

```sh
python3 -m exposure.recount --download
python3 -m exposure.panel_reads --download
python3 -m exposure.spike_raw --download
python3 -m mixtures.time_reads --download
python3 -m mixtures.partial --download
make reporters
```

Alternatively use `--directory data/reads` in place of `--download`. Place the paired files under the basenames from the ledgers, together with `opJS45.amplicon.fa` and `GSE345733_pJS082.amplicon.fa.gz` in that directory. The five commands each support `--run` for one accession in the corresponding ledger. If the public mirror fails, retry or use this local mode. The commands compare all rebuilt counts with the archived counts by default. The aggregate analysis and figure checks work without these downloads. Do not commit the source reads.

The last two commands read the same twelve libraries. The second preserves incomplete calls. A single-library check with saved files is `python3 -m mixtures.partial --directory data/reads --run SRR27838900`. To recompute the [matching study](../mixtures/READING.md) without downloads, run `python3 -m mixtures.matched`, `python3 -m mixtures.consistent` and `python3 -m mixtures.stability` in order. Each command verifies the saved results by default.

## Rebuild the application report

```sh
python3 -m pip install --no-deps .
footprint-atlas pilot --archive --out my_analysis/pilot
footprint-atlas run --archive --sensitivity --resume my_analysis/pilot --out my_analysis/full
footprint-atlas verify my_analysis/full
python3 scripts/check_workflow.py my_analysis/full --full
```

The default report needs about 170 MB on disk. Leave at least 250 MB available. The report and independent checks together take roughly a minute on a small CPU machine. `make workflow` uses a temporary folder instead. Expect 719 supported group maps, 228,288 group-by-position comparisons, 2,766,818 tested edit–pair combinations and 416,587 original measurement pair tables across the 110 windows.

The portable [example](example.html) carries the same selected records and full-panel rankings, without the download links for local exports. Check it with `python3 scripts/example.py --check`. The optional browser test needs Node, Playwright and Chromium. With Playwright installed for Node, run the following from the repository root.

```sh
node scripts/check_browser.cjs docs/example.html my_analysis/full/report.html
```

Use `ATLAS_CHROMIUM` to point to a local Chromium executable if needed. The test checks keyboard navigation, group switching, every tab, filters, export links, small-screen layouts and unexpected network requests. To capture the two README screenshots, set `ATLAS_SCREENSHOT` and `ATLAS_MASK_SCREENSHOT` to new PNG paths. The screenshots can differ with fonts and browser versions. Programmatic checks compare the underlying data and interface behavior.

To test distribution packaging, build a source archive with Hatchling, build a wheel from that archive, install it into a fresh Python 3.12 environment and run the `footprint-atlas` commands from outside the source checkout. The wheel includes the offline mouse inputs, the relevant analysis routines and the report assets. Whole-study replay scripts and human study summaries live in the repository.

## Rebuild the evidence

For the [mouse measurement audit](../visibility/README.md), run `make audit`. Allow one to three minutes. The audit starts from the bundled tables and existing model draws. Its [data notes](../visibility/DATA.md) describe additional checks using the published reference and locally staged alignments. The default workflow never downloads raw reads.

Run `make reproduce` for all the offline studies together. Allow about 15–20 minutes on a small CPU instance, depending on the machine. For the earlier study alone, run the following command.

```sh
python3 reliability/run.py --replay --networks
```

Allow about 10–13 minutes on two CPU cores. Use `--workers 1` on a single core. The replay writes to a temporary directory and leaves the supplied evidence untouched. Adding `--out outputs` keeps the 63 study files in a new directory. To retain fresh network exports separately, choose new paths.

```sh
python3 reliability/branches.py --out my_networks
python3 reliability/branch_check.py --verify-scan --out my_networks/checks.csv
```

The replay compares file contents exactly and checks decompressed bytes separately if a gzip encoder differs. The [file guide](../reliability/FILES.md) describes each table. The [protocol](../reliability/PLAN.md) and [secondary checks](../reliability/FOLLOWUP.md) are preserved with their original hash inventory. The repository packages a curated study snapshot. The frozen hashes identify those files and do not independently certify the date of the protocol.

## Where the replay starts

**Original mouse labels.** [Reference checks](../reference/METHODS.md#reproduction) verify the compact table against the original grids, count coverage both by gap lengths and by scanning starts, check the minimum group discrepancy by direct flow matching and recalculate the comparison with additional draws.

**Additional human regions.** The [shortlist check](../field/DATA.md) starts at regional scores, pilot nominations, strand-specific counts and histograms. `make field` also starts the [separate DNase check](../orthogonal/README.md#reproduce) at per-file counts. Rebuilding the upstream tables needs public data, private local storage and additional dependencies. These optional source checks never enter the default replay.

**Human data.** The offline check starts at the [per-region scores](../fiber/results/) and covers forecast comparisons, ranking, spatial resolution, group counts and compression. It checks the aggregate measurement ledgers, extreme examples and randomization precision. To re-create all 43 tables including extraction, permutations and model inference, use the [pinned upstream code and public inputs](../fiber/DATA.md). The public repository contains no individual human molecules. The [mouse transfer check](../transfer/README.md) starts at the learned human coefficients and reads the included mouse grids.

**Two mouse libraries.** The [pair comparison](../replication/README.md) starts at the two-enzyme grids and four-site predictions already verified in the measurement audit. Two different counting algorithms cross-check the pair statistics and full-pattern enumeration. The [external network exporter](../replication/USAGE.md) accepts new observed libraries.

**Measured molecules.** The archive includes derived calls from public mouse embryonic stem cell data. To check the conversion against your own copies of the four [specified source files](../reliability/DATA.md), run `python3 reliability/run.py --source /path/to/demo`. Optionally, `python3 reliability/run.py --fetch` downloads the public demonstration files for the comparison. This is the only mouse replay option that requires network access. Both checks need h5py.

**Simulated edits.** The [batch replay](../variants/USAGE.md#provenance-and-replay) starts at the saved binary draws. It compares two site selection rules, scores the earlier and later draws and rechecks the group-specific spatial contrasts using a second calculation. The initial variant search and original model inference are outside the replay. The historical records in [support](../support/) document selection, software versions and data provenance. Some refer to the earlier working archive. The current commands use [the 900 sequence versions](../variants/draws.csv.gz) and compact inputs under [reliability/inputs](../reliability/inputs/).

**All-site analysis.** The [pair screen](../hidden/USAGE.md) uses the same 900 sequence versions plus [a compact archive of extra predictions](../hidden/extra.csv.gz). It uses original mouse measurements for coverage and the JASPAR CTCF matrix as a baseline. [Provenance and independent checks](../hidden/DATA.md)

**New data.** See [the pilot and pair exporter](../hidden/USAGE.md), [the group scanner](../variants/USAGE.md) for new model draws, [the measurement scanner](../reliability/USAGE.md) for external HDF5 samples and [the alignment example](../whole/INPUT.md) for edits that change which sites can be measured.
