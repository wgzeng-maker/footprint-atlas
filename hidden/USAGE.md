# Check a mutation screen

[Quick review](README.md) · [Interpret the results](RESULTS.md) · [Input provenance](DATA.md) · [Full replay](../docs/reproduce.md)

## Read the saved results without installing anything

From the repository root with Python 3.12, run

```sh
python3 -S review.py hidden
python3 -S review.py hidden W13-G913T
python3 -S review.py hidden W17-C924G --pair 1068 1071
python3 -S review.py hidden R01-G922C --pair 800 1086
```

Choose any ID from [primary.csv](results/primary.csv). Each table counts the four patterns on the same molecule. For instance, `01` is accessible at the first site and protected at the second. The last column shows the **change in agreement** (00 or 11) in percentage points. Only the bottom section is measured. It covers original DNA.

If you omit `--pair`, the viewer prefers the first repeating link with two quiet endpoints. Otherwise it shows the largest repeating shift on the two checking halves if available, then the pilot choice. The heading identifies the selection method. Enter any two different assay positions outside the five-base buffer to inspect another pair. Positions are zero based on the 2,048-base input. The [position table](results/positions.csv.gz) lists the possible positions, the retained flag, counts for the 128 checking draws and original read coverage.

## Start a screen on saved predictions

Use [the project installation instructions](../docs/reproduce.md#install-the-pinned-packages). The following commands need only NumPy in addition to Python. They read existing predictions, run on CPU and neither load SMFNet nor generate mutated sequences.

### First pass with 64 draws

```sh
python3 hidden/triage.py --demo
python3 hidden/triage.py --archive --out my_analysis/pilot.csv
python3 hidden/triage.py --input my_predictions.json --out my_analysis/pilot_new.csv
```

Choose **one** of the three input modes. Output files must be new. Use the same [aligned JSON format](../whole/INPUT.md#json-format) as the [existing map generator](../variants/USAGE.md). For each window provide one WT and one or more edited DNA strings with model rows. Give the same output interval for all versions in a window. The program finds changed bases from the strings, so version names need not encode coordinates. For the supplied two-enzyme format, the DNA determines each version's expected grid. Multiple simultaneous substitutions are allowed. The comparisons require equal aligned lengths and the same grid.

The scores use **only rows 1–64**. Corresponding draws should be generated with matching random streams across versions, as in the archived data. The software can verify positions and counts. It cannot verify the sampling design of arbitrary input. The error behavior can change drastically when simulations are independent. [See the controls](RESULTS.md#4-how-reliable-are-the-flags).

| Decision | Meaning at the default settings |
| --- | --- |
| `site` | At least one site changes by more than 5 percentage points |
| `pair` | Every site is within 5 points but some pair's agreement changes by at least 10 |
| `audit` | A reproducible random selection of the remaining eligible edits |
| `defer` | Outside this budget. May still carry a meaningful effect |
| `unresolved` | Changed measurement grid, fewer than two comparable sites, fewer than 64 draws or missing calls on the retained grid |

The default audit selects 10% of the lower-priority edits, rounded up, with seed 8129. Adjust it with `--audit 0.25 --seed 93`. Use `--audit 0` to inspect the pure decision rule. Save the full list. The `mae` column supports a simple alternative ranking by mean absolute site change, and `peak` saves the largest absolute change. In the CSV, rates and changes are fractions. The arguments `--site-points 5 --pair-points 10` are percentage points. The guard excludes positions within five bases of any altered letter in the current edit. Use `--guard -1` for all sites or `--guard 10` for a wider exclusion. Guarding changes the question.

If buying additional predictions, retain the decisions before generating the next 128 draws. Use new seed blocks and keep later rows distinct. Include the audit sample to estimate what the rule would miss. Never treat an unresolved or deferred comparison as a negative measurement.

### Check both stages and export a network

```sh
python3 hidden/export_pairs.py --demo --out my_analysis/demo_pairs
python3 hidden/export_pairs.py --archive --out my_analysis/archived_pairs
python3 hidden/export_pairs.py --input my_predictions.json --out my_analysis/new_pairs
```

The exporter needs the first 192 model rows per sequence for a scored comparison. It checks all pairs on rows 1–64 and 65–192. In addition to the two individual site criteria at both stages, it requires a shift of sufficient size in the same direction on both samples. The guard and point options work as above. Set `--site-points 100` to inspect large agreement shifts regardless of either site's change. This can create many links. No silent grid projection or missing-call filling is performed.

* [edits.csv](networks/edits.csv) keeps every edit. `repeated` counts pairs passing the agreement rule before checking the two marginal changes. `links` counts those that also pass the endpoint criteria. `whole_quiet` asks whether every retained site met the individual criterion at both stages.
* [links.csv](networks/links.csv) contains every qualifying pair, signed changes and the four counts on each version for the second stage. A link indicates a descriptive change. Both stages were searched, so this list has no discovery-level significance guarantee.
* Each edit with a link receives an undirected GraphML file for network software such as Cytoscape. Nodes carry coordinates and protection changes. Edges carry signed agreement changes and counts. We also include the position with the largest individual checking change, even if isolated. Excluded positions, inactive links and missing calls are never represented as evidence for absence of binding.

The built-in example uses artificial predictions. Its `reverse` edit preserves all individual site averages while changing many relationships. `lost` changes the grid. `incomplete` has a missing call only in the later rows, so the first-pass decision is possible while the second stage is unresolved.

For existing group maps with counts inside and outside the flanks, see [the original batch tool](../variants/USAGE.md). The fixed buffer there is shared across all edits in a window, which can leave a different set of positions.

## Reproduce the analysis

```sh
make hidden
python3 -m unittest discover -s hidden -q
python3 -S hidden/plots.py --check
```

`make hidden` recomputes the tables, checks their exact CSV content after any decompression and then independently counts the primary comparisons from packed bits. To write a second copy use `python3 hidden/run.py --out my_analysis/replay`. The unit tests rebuild the network exports and compare them with [the originals](networks/). The [technical appendix](METHODS.md) describes the estimators, tests and unit-test examples.

### File guide

| Files in [results](results/) | Contents |
| --- | --- |
| `primary.csv`, `limits.csv`, `classifier.csv` | One row per edit, pilot selection, primary limits and whole-vector rule |
| `chosen.csv.gz`, `exceptions.csv` | Counts by sample slice for every pilot choice and retrospective exceptions. Here `whole` and `two` use the pilot direction. `role` identifies after-the-fact matches regardless of pilot direction |
| `cuts.csv.gz`, `summary.csv` | Seven annotations. Columns beginning with `two_` or `whole_` are exhaustive counts. `check_two` and `check_whole` refer only to pilot choices |
| `positions.csv.gz`, `triage.csv` | Per-site measurement support and first-pass decisions |
| `gates.csv`, `gates_summary.csv`, `rotations.csv.gz`, `stability.csv`, `budget.csv` | Early scores, later flags, rotation checks, budget comparisons and the cost of reusing references |
| `controls.csv`, `noise.csv`, `design.csv`, `count.csv` | Planted effects, relabeling diagnostics, detection limits and the separate bound on the count of possible effects |
| `diagnosis.csv`, `forecasts.csv`, `forecast_summary.csv` | Raw and smoothed changes, tests on extra draws and equal-margin forecast comparisons. `selected` marks pairs that passed the two later halves. Use it when filtering the additional results |
| `distance.csv.gz`, `guards.csv` | Widening the exclusion zone. `same_pair` and `replacement` distinguish survival of one link from choosing a different pair. A blank value indicates unavailable evidence |
