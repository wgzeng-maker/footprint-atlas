# Footprint Atlas 0.1.0

Compare saved single-molecule calls on aligned DNA versions. One run produces a standalone interactive report, text views, complete count tables and networks for inspection. The program runs offline on the CPU after installation. It consumes existing predictions or measurements. It never requests model draws.

[Project and examples](https://github.com/wgzeng-maker/footprint-atlas) · [Research decisions](https://github.com/wgzeng-maker/footprint-atlas/blob/main/PROGRESS.md) · [Methods and checks](https://github.com/wgzeng-maker/footprint-atlas/blob/main/docs/reproduce.md) · [Credits](https://github.com/wgzeng-maker/footprint-atlas/blob/main/NOTICE.md)

## Start with one result

Use Python 3.12. From the repository root, create a local environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install '.[hdf5]'
footprint-atlas run --archive --sensitivity --out my_analysis/mouse
footprint-atlas show my_analysis/mouse R01-G922T
footprint-atlas show my_analysis/mouse R01-G922T --group HH --site 534
footprint-atlas show my_analysis/mouse W17-C924G --pair 1068 1115
footprint-atlas show my_analysis/mouse R01-G922T --span 913 928
footprint-atlas show my_analysis/mouse --window W13
footprint-atlas verify my_analysis/mouse
```

Use `python3 -m pip install .` if you do not need HDF5. From a checkout with dependencies installed, `python3 -m footprint_atlas` also works. Reading saved results with `python3 -S -m footprint_atlas show` or `verify` needs only the Python standard library. Choose a new output directory each time. The default archive run takes roughly a minute or less on a small CPU instance. Allow about 250 MB of free space. The larger the number of positions, the more pairs and network edges there are.

Open `report.html` locally. The report has no external scripts or network dependencies. Keep the folder together for export links. To skip HTML, add `--no-html`. Use `--help` on any subcommand.

1. **Group map** compares the fractions of separate molecules in four groups. Below the map, choose a group under **Protection by position**. Select a position with the pointer or arrow keys. Changing the group keeps the position fixed.
2. **Site pairs** shows the joint calls on the same molecules. Agreement includes both accessible and both protected. A change in agreement can result from changing the individual frequencies. Use the exported table or `show --pair` to inspect any tested pair.
3. **Coverage** inventories all positions, including excluded ones. Move a 15, 30, 50 or 147 base interval along the sequence and compare no calls, one call and multiple calls. Having an eligible position cannot establish TF binding or nucleosome occupancy.
4. **Window** compares all supplied alternatives at this locus. Click an edit to open it. One original sample serves as the reference throughout the window.

To find differences that would be missed by keeping two percentages, select **Only paired flanks ≥10 pp**. Each flank gives one label per molecule. The filter selects cases where the minimum difference in the four group frequencies reaches ten percentage points while the minima for the left and right labels are both smaller. It uses the supplied calls. Expand **Does keeping the two sides paired help?** to compare this against the original read gaps where available. A pair of flank labels is a different summary from a pair of individual site calls in the Site pairs tab.

In `R01-C930A` the separate flank changes are 9.4 and 7.0 points, while the joint difference is 11.7. With gaps from the original reads the minimum drops to zero. Even with complete calls, 320 more saved predictions per version gave 9.7 points. The ten-point cutoff is a screening choice. It has no special biological or statistical meaning.

The archive includes measured **original mouse DNA only**. Measured counts appear separately. Predictions of edited DNA have no matched experimental measurements. Links describe frequencies or agreement. They have no time direction.

### How to read a pair

In **Site pairs**, expand **Do the two protected marks fall on the same molecule?** Or use `footprint-atlas show my_analysis/mouse W17-C924G --pair 1068 1115`. The first table counts 00, 01, 10 and 11 on individual molecules. The second comparison takes **two** molecules that differ at both positions. They can be 00 with 11 (together), or 01 with 10 (split). The fraction together is undefined without such a comparison. The two questions can give different answers.

In that example only 87 of 122 measured original molecules have both calls. Among informative comparisons 69.8% have both protected marks on one molecule, with a possible range of 35.2% to 87.9% if missing readings vary. The bounds hold reported calls fixed. Comparisons reuse molecules and do not supply extra experimental replication. No measured edited sample was available.

The [pairing benchmark](https://github.com/wgzeng-maker/footprint-atlas/blob/main/pairing/README.md) uses this summary to score forecasts on original DNA. The standard pilot and confirmation thresholds are unchanged.

### How much of a pair do we need?

Consider all molecules that look protected at the left position. How often does the right position look protected within this group? `show --pair` prints the possible changes in that fraction. First it keeps just the separate position totals, then restores the original pairings, then the pairings from both versions. Each range allows every assignment of missing calls. The ranges concern the rows in hand and exclude sampling uncertainty. A group that might be empty stays unresolved.

`run` compares every eligible pair against `--pair-points` (default 10 percentage points). For each question, `pair_evidence.csv` counts the first step at which the change is certain to reach the cutoff in one direction. Here `both` means the original pairs alone were insufficient. The edited pairs on their own might still suffice. The remaining categories separate small changes, uncertain changes and groups with too little support.

For complete predictions, `pair_repeat.csv` also locks one choice per question in the first 64 draws, then checks that very pair in each later block of 64. The choice must need paired data and meet the support and size thresholds. The `*_keep` fields check **both orders** of restoring paired calls. `sites` means the separate percentages suffice. `original` or `alternative` means only that version suffices on its own. `either` means either version works alone. Here `both` means that **neither version alone** works. `below` misses the cutoff and a blank lacks a choice or enough support. These checks describe reproducibility across saved predictions. [Mouse example and denominators](https://github.com/wgzeng-maker/footprint-atlas/tree/main/recheck)

## Build a compact map

Start with the [mouse example](../compact/README.md). From a checkout, `python3 -S review.py compact story` prints one result without any installation. Use `python3 -S review.py compact repeats` for all the choices that passed on additional predictions, or `python3 -S review.py compact decision` to see how often they reuse the same positions. To build and query the full map from the installed program, run

```sh
footprint-atlas compact --archive --edit R01-G922C --sides --out my_analysis/compact
footprint-atlas verify my_analysis/compact
footprint-atlas show my_analysis/compact --window R04
footprint-atlas show my_analysis/compact R01-G922C --sides
footprint-atlas show my_analysis/compact R01-A923T --trio 882 916 1230
footprint-atlas show my_analysis/compact R01-A923T --compare
footprint-atlas show my_analysis/compact W24-C1249G --pair 1208 1402
```

For your own predictions use `--input panel.json` or `--input samples.h5 --map labels.tsv` in place of `--archive`. Supply an original (`WT`) and aligned single substitutions in [JSON](#aligned-json) or [native HDF5](#native-smfnet-files). Each row is one molecule. Preserve column order, missing calls and the original draw order. The program sets aside multiple substitutions. Optional measured originals contribute coverage and comparisons. The screen requires predictions. Only the archive supplies designated additional prediction batches.

* **Rows.** By default, skip the first 64 predictions and use two consecutive batches of 64 per version. If you have only 128 rows, set `--skip 0 --batch-size 64`. The search sees both batches. A result that clears both has still been selected on them.
* **Positions.** The default `--guard 5` excludes positions up to and including five bases from the edit. Use `--guard -1` for no distance exclusion. A changed assay grid blocks the comparison unless you explicitly choose `--shared`. A readout lost after an edit cannot tell us whether the DNA became accessible.
* **Pairs.** Scan every retained pair for the same direction of change in agreement in both batches. The default `--points 10` requires at least ten percentage points even after filling gaps against the result. Choose a whole number from 1 to 100. A comparison that could cross the cutoff depending on missing calls stays unresolved. The short display keeps at least one passing example of every edit direction per window. The program marks a fallback display if it cannot certify the minimum. [Map and limits](../compact/METHODS.md)
* **Three positions.** Use `--sides` to see the strongest qualifying reversal for an edit. When the outer positions disagree, does the middle match the left or the right? The difference in counts divided by **all** draws must clear the cutoff in opposite directions on the two versions, twice. A trio with missing predicted calls is skipped. `--trio L M R` explores your own increasing coordinates. Original three-call counts are saved for nominated trios and for two displayed pairs that meet at the middle. Other manual queries can have predictions without a measured table. [What the counts recover](../compact/TRIOS.md)
* **Comparisons.** The `--compare` view also ranks pairs using the changes expected from separate site percentages under independence. It uses complete prediction tables for a candidate and, if measurements exist, requires 20 jointly readable originals. It takes up to the same number of columns as the compact display. When extra predictions are available it grades both lists on them. Check the row source before interpreting a comparison.

Choose one of `--edit` and `--window` for a close-up when building a report. Neither limits the saved scan. On reload use an edit ID directly. Use one of `--pair`, `--compare`, `--sides` and `--trio` at a time with that edit.

Open `network.html` offline or load `network.graphml` in a graph viewer. The GraphML has one node per single edit and one per displayed pair, including edits without links. In the archive this gives 742 edit nodes, 78 pair nodes and 214 links. The full report retains all 13,357 passing links and can retrieve pairs below the threshold.

| Export | What to look for |
| --- | --- |
| `windows.csv` and `edits.csv` | Counts, exclusions, status, unresolved comparisons and display size |
| `sites.csv.gz` | Position, exclusion reason, presence by version and missing-call counts per batch |
| `links.csv.gz` | Every passing link, whether shown, paired counts and possible changes from separate site totals |
| `comparison.csv.gz` | Display and site-ranked alternatives. Divide each signed `low` or `high` count by `size` for a fraction. `source` distinguishes search and extra rows |
| `trios.csv.gz` | One row per nominated method, edit, stage and version. `lead` and its limits are left-only minus right-only counts. Divide by `n` to compare with the fraction `independent_lead`. The left share uses only disagreements. A blank `repeat` has no extra check |
| `compact.json.gz` and `manifest.json` | Counts for reinspection and checksums. Keep the folder intact for `verify` and `show` |

## Compare replacement letters

Use `letters` to ask how G differs from T at the **same edited base**, with the original DNA shown alongside both. This is separate from comparing each edit to the original. The [worked example](../letters/README.md) needs no new predictions.

```sh
footprint-atlas letters --archive --window R01 --site 923 --out my_analysis/letters
footprint-atlas show my_analysis/letters --window R01 --site 923 --pair 889 912
footprint-atlas verify my_analysis/letters
```

For your own panel replace `--archive` with `--input panel.json` or `--input samples.h5 --map labels.tsv`. See the [formats](#use-your-own-data). Provide `WT` and distinct single-letter substitutions. The program groups them by window and zero-based edit position. A base with one alternative stays in the inventory. Versions with several substitutions are set aside. Use separate analyses for replicates of the same substitution.

* **Predictions** use three consecutive blocks of `--batch-size 64` rows per version, in file order. The first block fixes one pair of letters and one pair of readable positions per base. It maximizes the guaranteed difference in agreement over unknown calls. The comparison must reach `--points 10` in the same direction in all three blocks to repeat. The archive also has selective extra draws, kept separate from the grade.
* **Measurements** use `--source measured` and all available reads in one descriptive comparison. The program does not split measured rows into pretend replicates. Agreement includes both accessible and both protected. If calls are missing, the reported interval allows every completion of the missing calls at this pair. The shared-ranking check uses complete tables only.
* **Readout selection** excludes unverified border positions and any site within `--guard 5` bases of the edit. Use `--guard -1` to remove the distance restriction. A change of available assay positions blocks the comparison by default. `--shared` explicitly restricts all letters to common positions. A lost measurement position carries no negative evidence about protection.
* **Inspection** with `--window`, `--site` and `--pair` changes only the printed view. The report still covers the panel. A manual pair does not alter the chosen readout or receive the selected pair's extra draws.

Open `explore.html` locally, inspect the selected links in `outcomes.graphml` or read `positions.csv`. In `sites.csv.gz` each bit after `p` indicates presence in the listed version order. A present column can still contain missing calls. `calls.csv` includes the four known patterns and five incomplete ones for each chosen pair. Column labels use `0` for accessible, `1` for protected and `x` for missing. `letters.json.gz` stores counts for all retained pairs. Labels and derived counts appear in exports. Use nonidentifying names.

## Plan a limited budget

Use `budget` **before** committing to a large prediction run. It plans draws from existing predictions and never launches a model. Choose `--unit base` for a letter map. Use the default `--unit edit` when you just want to check individual substitutions against the original. The [cost comparison](../triage/README.md) explains the tradeoff.

```sh
footprint-atlas budget --archive --unit base --out my_analysis/plan
footprint-atlas show my_analysis/plan R04-G1103A
footprint-atlas budget --archive --resume my_analysis/plan --out my_analysis/funded
footprint-atlas show my_analysis/funded/letters --window R01 --site 923
footprint-atlas show my_analysis/funded/compact --window R04
footprint-atlas verify my_analysis/funded
footprint-atlas budget --archive --unit base --audit 15 --seed 8129 --replay
```

The archive defaults to the ten dense `R` regions. Use `--panel W` for the other 100. The two panels have different numbers of alternatives. `--replay` explicitly examines deferred outcomes too, when they exist. Even in a replay the nested map shows the funded comparisons only. To run prospectively on saved files, keep the pilot and follow-up in separate reports.

```sh
footprint-atlas budget --input pilot.json --unit base --percent 75 --out my_analysis/first
footprint-atlas budget --input extended.json --resume my_analysis/first --out my_analysis/later
footprint-atlas show my_analysis/later
```

1. Provide 16 trial predictions per version, using [aligned JSON](#aligned-json) or [native HDF5 with a map](#native-smfnet-files). The tool ranks by the largest absolute site change, breaking ties by the mean absolute change, window, numerical offset and version. In base mode, the strongest substitution determines the rank and the whole base must qualify. `--guard` and `--shared` have the same meaning as in `letters`. A missing pilot reading in a retained column, an unapproved grid change or insufficient data leaves the unit unresolved.
2. Inspect `decisions.csv`, `bases.csv` and `followup.csv` before any new computation. The cap includes 16 trial draws for every single substitution and original. Original draws are shared within a window. The planner takes a prefix of the ranking that fits. The default cap is 75% of full cost. An optional `--audit N` reserves room for a uniform sample of N eligible units from outside the priority list. Fix the seed and size before reading later results.
3. Keep all trial versions and all original trial rows unchanged. Append predictions only where requested. With `--unit base` each selected version needs 176 more, for 192 total. With `--unit edit` each needs 128 more, for 144 total. The edit baseline costs 128 per version because a full screen needs no trial. The historical edit replay uses rows 65–192 for the 128 checks to match the study. For supplied files the edit checks start at row 17.
4. Resume the verified plan. This recomputes the ranking and checks the pilot identities and options. Missing follow-up rows remain unresolved. `checks.csv` covers the edit comparisons and `audit.csv` gives exact intervals for flagged **units** in the nonpriority pool. Each interval has its own 95% coverage under uniform auditing. Unusable audits widen it. With base funding, the nested `letters` report also covers letter comparisons. Use a new output directory for each step.

After `--resume` or `--replay` with an output directory, both budget modes include a [compact map](#build-a-compact-map) of funded follow-up. Deferred edits remain visible as inventory. The map never uses their later rows, additional archive draws or the separate original forecast from the skipped prefix. Verify the map separately with `footprint-atlas verify my_analysis/funded/compact`.

The screen can miss a change that leaves individual site rates fixed. A zero-hit audit cannot generally rule out every missed effect. The counts refer to simulator flags under these definitions. They do not estimate how many substitutions affect binding in cells.

## Compare edits that share a pair

A complete prediction `run` also writes `changes.html`, `changes.graphml` and `changes.csv`. Open the HTML locally or use the same output folder in a terminal.

```sh
footprint-atlas show my_analysis/mouse --changes
footprint-atlas show my_analysis/mouse --changes --window R04
footprint-atlas show my_analysis/mouse W50-C1093A --changes
```

**Right among left** follows the conditional pair from the first block of predictions. **One-way shifts** makes a separate choice. At each site, allow the amount of protection to move in one direction of its own. Find the smallest fraction of the 64 draws that must break that rule in any hypothetical matching. The second search picks the largest positive magnitude in the first batch, breaking ties by position. We then check that same pair in the two later batches and with the batches crossed between DNA versions.

Switch to **Every edit** to see failures and exclusions. A line in the network records a choice. The pair node is shared within the same region across edits. The two questions can link an edit to the same pair, so retain parallel edges when importing GraphML. A demo case uses simulated inputs. Personal input files can have different positions and labels.

In `changes.csv` there is one row per edit and question. The `pilot`, `second` and `third` counts use `00|01|10|11`. A 1 means protected. Changes are fractions. Positive `exception` means that 00 and 11 increased and both mixed patterns decreased. Negative means the reverse. A zero means some one-way matching fits, even when the conditional fraction changed. See [a worked example](https://github.com/wgzeng-maker/footprint-atlas/tree/main/movement).

**Measured calls.** For every eligible measured pair, `run` writes `shift_status`, `shift_min` and `shift_max` in `pairs/*.csv.gz`. The last two are signed endpoints after varying all missing calls. `together` and `split` require a positive and a negative exception, respectively. `compatible` means every filling permits a one-way explanation. `unresolved` means a filling can erase or produce the exception. These bounds concern the counts alone. A zero or a small group does not establish absence of an effect in the population. Use `show --pair` with an edit for the numerical explanation.

## Compare links in measured samples

`coupling` asks if the association between two marks changes across DNA versions. A simultaneous rise in both positions can make the pair more common even when the association weakens. The optional baseline asks if the DNA contrast in log odds ratios itself differs between two conditions. From the repository root, try the public reporter tables.

```sh
python3 -S -m footprint_atlas coupling --table swaps/results/eight_hours.csv \
  --edit B1-8to9 --pair 570 591
python3 -S -m footprint_atlas coupling --table swaps/results/main_eight.csv \
  --baseline-table swaps/results/untreated.csv --out my_analysis/links
python3 -S -m footprint_atlas show my_analysis/links B1-4to5 --pair 496 517
python3 -S -m footprint_atlas verify my_analysis/links
```

Open `index.html` locally. Select an edge to see the counts by sample, changes on jointly readable molecules and ranges allowing missing calls. Compare the site totals, each version's pairs alone and both versions together. The extra fixed-total check allocates missing positives in proportion to each site's observed calls, rounded to the nearest integer. This is a sensitivity assumption. `links.csv` and `network.graphml` carry the decisions. `samples.csv.gz` and `coupling.json.gz` retain the evidence. Look for `omitted.csv` when a report lacks edits or pairs.

**Table input.** Supply one row per edit, sample and increasing position pair in CSV or CSV.gz. Use the following header, with an optional `source` column set to `measured`. Counts are nonnegative integers. Use 1 for the event of interest, 0 for its complement and x for a missing call. Each molecule contributes to exactly one cell per pair in its own version. Include partial readings and double blanks. Only compare positions where the assay can read both sequences.

The `samples.csv.gz` export also carries the [one-way shift limits](#compare-edits-that-share-a-pair). A comparison to baseline gives separate `base_shift_*` fields. An absent comparison or a sample with zero records has no range. This descriptive check keeps observed calls fixed regardless of the error allowance supplied to the odds-ratio test.

```text
edit,sample,left,right,wt00,wt01,wt10,wt11,wt0x,wt1x,wtx0,wtx1,wtxx,alt00,alt01,alt10,alt11,alt0x,alt1x,altx0,altx1,altxx
```

Use distinct files and matching sample labels for `--baseline-table`. Check sequence identity, coordinate alignment and coding yourself for CSV inputs. Use nonidentifying edit and sample labels. Begin with an ASCII letter or digit and continue with letters, digits, periods, underscores, plus signs or hyphens.

**Report input.** Alternatively supply `--reports run1 run2` with one measured `run` directory per sample. If using `--baseline-reports base1 base2`, match the replicate order. Use distinct directories. Rebuild older reports that lack partial counts or the DNA comparison hash. Matching hashes check sequence identity across reports. They do not anonymize DNA. The mouse archive lacks measured edited samples and cannot serve as a measured comparison.

**Decisions.** The family includes every distinct edit and pair supplied in either condition, even if a sample is missing. Set `--family-size` to include additional planned tests when necessary. Terminal filters `--edit` and `--pair` run after scoring. Use `--json` without filters for the full panel. A missing sample or unreadable table can leave a link unresolved. Inconclusive links can still have important effects.

The conditional tests assume independent reads within each comparison and require agreement across samples. They allow arbitrary blanks. `--error-rate 0.01` additionally allows up to one percent of rows per table to be wrong, rounded down. This affects the tests. The descriptive ranges keep all observed calls fixed. A passing link can be sensitive to very few errors. Results cannot establish protein identity, direction of influence or independence of experimental templates. [Reporter examples](https://github.com/wgzeng-maker/footprint-atlas/tree/main/swaps) · [Test derivation](https://github.com/wgzeng-maker/footprint-atlas/blob/main/swaps/PROOF.md)

## Combine two edits

Start with a region containing a reference and at least two single substitutions at different bases. A double prediction is optional. The software chooses a pattern from the singles and the original. It checks the pattern on later rows, then compares to a double if one exists.

```sh
footprint-atlas combine --demo
footprint-atlas combine --archive --combo W04-C1211G+G1216A
footprint-atlas combine --archive --window W04 --out my_analysis/edits
footprint-atlas show my_analysis/edits W04-C1211G+G1216A
footprint-atlas show my_analysis/edits W04-C1211G+G1216A --family short
footprint-atlas verify my_analysis/edits
```

For the entire saved panel omit `--window`. From the project root, `python3 -S review.py combinations` reads the published results without rerunning the scan. The [worked examples](https://github.com/wgzeng-maker/footprint-atlas/blob/main/combinations/README.md) include how to read a negative forecast and the uncertainty on measured molecules.

Supply [JSON or v2 HDF5](#use-your-own-data) with ordered model calls. One version must be `WT`. Provide 192 or more complete predictions per single and original on the retained grid. The first 64 rows choose the patterns. Rows 65–128 and 129–192 are two separate checks. Keep versions aligned by seed and row, or use independent rows. Later rows are ignored except for a separately labeled archive follow-up. An optional measured original may contain missing calls. Native HDF5 only records the output DNA. Changes outside it cannot be verified here.

```sh
footprint-atlas combine --input calls.json --short 21 3 --long 121 8 --fraction 2/3 --out my_analysis/custom
footprint-atlas combine --input samples.h5 --map regions.tsv --shared --guard 15 --out my_analysis/shared
```

* `--short WIDTH MIN_SITES` and `--long WIDTH MIN_SITES` default to 15 bases with 3 calls and 147 bases with 10. The threshold rounds `--fraction` times the site count up to an integer. The default is 1/2. A span cannot bridge excluded positions around any single edit. `--guard` defaults to 5 bases, inclusive.
* `--shared` explicitly intersects changed single-edit grids. A double must contain the entire retained grid to be evaluated. External doubles are matched by the actual alternate bases. Use just one version of each double. Coverage and the effect of changing the grid need separate interpretation.
* `--family site|pair|short|long|triangle` chooses the terminal focus. All five families run. `--window` and `--combo` filter the output while retaining the full candidate count for correction. Combination IDs list the edits by base offset. The first and second training columns follow version-name order, identified in the output.
* `index.html` is an offline network. Select an edge or matrix entry, change the readout, and use **Swap positions** to change the grouping. A selected group can contain more than one pattern. If there is no negative group in the pilot, the first eligible location is used for the separate forecast checks.
* `screen.csv.gz` includes a row per combination and family, including abstentions. Shortfalls are counts out of 64. `tables` contains three successive batches, each with original, first single and second single counts. Pair cells follow 00, 01, 10, 11 with one protected. `double_tables` has the two later double batches when usable. `positions.csv` inventories the grid. `graphs/` contains one undirected GraphML file per region. Each edge is a tested combination, regardless of strength. The full `combinations.json.gz` retains all counts and the forecast benchmarks.

The screen compares frequencies in model samples. A pass concerns a failure of adding changes on the probability scale. A nonpass does not guarantee an additive effect. Keep the thresholds fixed before checking new data. Changing them after looking at the outcome makes those checks exploratory. See the [bound and sampling assumptions](https://github.com/wgzeng-maker/footprint-atlas/blob/main/combinations/METHODS.md).

## Inspect a stretch

Use `patch` to ask how many molecules reach a threshold and how much of that answer could be inferred if only the separate position counts survived. A molecule is high when at least half the selected positions are protected by default. Set `--threshold` to choose the minimum **number** of protected positions.

```sh
footprint-atlas patch --demo --witness
footprint-atlas patch --totals 4 2 2 2 --threshold 2 --witness
footprint-atlas patch --table counts.csv --sites 10 14 21 --anchor 14 --exact
```

The second command describes four molecules with protection counts of two at each of three positions. Between one and three molecules can satisfy the label. Both endpoints are attainable. The example arrangements constructed by `--witness` serve as mathematical checks. They do not recover the missing observations.

For the last command, a file named `counts.csv` could contain

```csv
pattern,first,second
110,3,4
010,2,1
?01,2,0
111,1,2
000,2,3
```

Use `1` for protected, `0` for accessible and `?` for unknown. Supply counts from the same aligned positions and do not encode missing calls as zero. The recorded-row range allows either interpretation of missing marks on those molecules. The wider position-only range also discards which readings were linked. Neither is a sampling interval. The change is second minus first. Add `--json` for machine-readable output with the independent-shuffle expectation.

`--input` with `--edit` and optional `--sites` accepts the measured JSON or HDF5 inputs supported by `order`. Verify which sites are shared and outside the guard. Without `--sites` the measured adapter uses all shared retained positions, potentially spanning gaps. For CSV tables the default position names run from 1 to the width. The calculator never infers a protein or a continuous protected interval from the label.

**Optional tests use complete rows only** and assume independent samples in a single stratum. `--anchor` fixes the selected position's totals. `--exact` fixes every position total and the pooled histogram of patterns under the [additive version model](https://github.com/wgzeng-maker/footprint-atlas/blob/main/patches/METHODS.md#what-would-count-as-extra-evidence). Both give unadjusted two-sided p-values, twice the smaller inclusive tail capped at one. Pick sites and thresholds before looking at the test rows. For a complex design keep batches and orientations separate as in the research example.

The exact allocation problem can grow exponentially. The small-table CLI limits a nontrivial search to 96 encoded bits, 400 patterns and 4,096 complete rows in total. `--max-states` changes the default budget of two million visited states. Omit `--exact` for the threshold bounds alone. The [measured study](https://github.com/wgzeng-maker/footprint-atlas/blob/main/patches/README.md) uses separate checks, one-sided directions chosen earlier and an explicit missing-call analysis.

## Compare protection rules

**For saved predictions**, use `labels`. It checks every common eligible position for each single substitution. You can compare the best one-site definition, a minimum number of protected positions, a definition using up to two sites and any increasing rule. An increasing rule that is true stays true when more positions become protected. The last family can contain many alternative groups of positions. A close fit on the first draws is common. Use the later checks and the range across equally good definitions.

```sh
footprint-atlas labels --demo
footprint-atlas labels --archive --out my_analysis/labels
footprint-atlas verify my_analysis/labels
footprint-atlas show my_analysis/labels R01-G922C
footprint-atlas show my_analysis/labels R01-G922C --explain sites
footprint-atlas show my_analysis/labels W29-C918G --explain more
```

* Supply `--input` in place of `--archive` for [aligned JSON](#aligned-json) or [native HDF5](#native-smfnet-files) with `--map`. Keep prediction rows in acquisition order. Each version needs at least 192 full predictions on retained positions. The analysis uses the first 64 for selection and the next two blocks of 64 for crossed checks. It assumes independent seed blocks of 16 with the same boundaries for both versions. Arbitrarily reordered rows, a duplicated simulation or autocorrelated samples invalidate this sampling interpretation. Only the built-in archive uses the separately documented extra predictions.
* One common grid per region keeps positions farther than `--guard` bases from **every** single substitution there. The default is 5. `--shared` permits intersecting different grids. Eligibility uncertainty, a changed grid and proximity to an edit are recorded separately. Measured original calls may be incomplete. An empty grid stays unresolved.
* `--window R01` or `--edit R01-G922C` limits the displayed and exported cases. The correction still counts all single substitutions in the supplied collection. `--explain sites` lists the positions, exclusions and numbers of readings. `--explain more` and `--explain less` expand the selected rules in each direction. The terminal table's Unknown column counts original measurements that leave that rule undecided.
* `--out` writes a new directory with `screen.csv`, `rules.csv.gz`, `positions.csv`, `labels.json.gz`, per-window GraphML and a standalone `index.html`. An arrow goes from an edit to a definition and from there to the positions it uses. Pattern counts describe the two later checks pooled. “More” and “less” describe the early choice. The display and graph give signed changes as edited minus original. In the rule table `early`, `later`, `low`, `high` and `weakest` use the selected direction. The [study](https://github.com/wgzeng-maker/footprint-atlas/blob/main/ordering/README.md) distinguishes a change in frequency from a change in dependence.

**For measured calls or your own counts**, use `order`. This is an empirical comparison with no assumed sampling model. With a CSV the command needs only Python's standard library. The header is exact. Give each distinct pattern once and use nonnegative integer counts. Patterns are ordered from left to right and use `1` for protected, `0` for accessible and `?` for unknown.

```csv
pattern,first,second
00,26,14
01,12,3
10,6,23
11,5,8
1?,1,0
?0,0,2
```

```sh
footprint-atlas order --demo --rule '1|2' --threshold 2 --targets .5 .8
footprint-atlas order --table counts.csv --sites 882 956 --rule '882,956' --max-opposing 1
footprint-atlas order --table counts.csv --held later.csv --flip 1 --json
```

CSV positions are named 1, 2, … by default. `--sites` renames them in increasing order. With measured JSON or native HDF5 use `--input` and `--edit`. Here `--sites` selects shared verified offsets outside the guard around the chosen substitution or substitutions, and both versions must have measured rows. An optional `--held` file checks the same frozen definitions and also gives limits across ties. For counts files you are responsible for matching the order and meaning of the columns. In all cases use genuinely separate rows for a later check.

Use commas for AND and a vertical bar for OR, quoting the argument in a shell. `--rule '1,2|3'` accepts either positions 1 and 2 together or position 3 alone. `--threshold 2` requires any two positives. `--flip 1 4` makes an accessible call positive at 1 and 4, useful for a definition requiring open flanks. Missing calls stay missing. Set the definition before checking a new sample.

Guaranteed maximizes the minimum effect across possible fillings. Optimistic maximizes the maximum. For a supplied definition the effect is always second minus first. With exactly two sites `--max-opposing` limits how many incomplete rows may oppose the sign observed on complete rows. The command also reports how many would have to oppose it to erase that sign. With `--targets` give the two observed fractions to match with **one** score. For increasing scores the minimum worst error is exact. For arbitrary scores the result can be a lower bound. [Proof and limits](https://github.com/wgzeng-maker/footprint-atlas/blob/main/ordering/METHODS.md)

## Inspect three positions

Use `triples` with an ordered panel of saved predictions. The program searches all retained triples for each single substitution and keeps the strongest early choice in each of two distance categories. It checks those same positions on two later batches and shows original measurement gaps. The [study](https://github.com/wgzeng-maker/footprint-atlas/blob/main/triples/README.md) found no individual choice that passed both statistical checks.

```sh
footprint-atlas triples --archive --edit W22-C937G --response right
footprint-atlas triples --archive --out my_analysis/triples
footprint-atlas show my_analysis/triples W22-C937G --response right
footprint-atlas verify my_analysis/triples
footprint-atlas triples --archive --edit W22-G850C --sites 513 827 1228 --response right --joint 52
```

In the first example, `11` means protected calls at 918 and 974. The response is position 1034. Look at both how many molecules meet `11` and how many of those have the third protected call. Use `--response left`, `middle` (default) or `right` to regroup the same observations. The offline report lets you rotate the response and try different counts at `111`. The other seven counts adjust together to keep all **three local** pair tables fixed. A trial is a mathematical possibility. It does not change the data or the saved network.

* `--demo` gives a constructed example. `--input` accepts the aligned JSON or HDF5 layout below, with an HDF5 `--map` where needed. Each original and eligible edit requires at least 192 complete ordered draws. Use distinct seed blocks of 16 with matching order across versions. The first 64 choose positions, the next 64 and last 64 check them. Additional predictions are ignored here. Check seed provenance yourself. Counts cannot verify how rows were generated.
* Optional measured calls on the original can contain missing entries. The report shows the complete cases and separate worst-case ranges over all completions. No calls for the edited DNA are required. The test uses only simulated draws. It assumes independent rows within each crossed comparison. The demo repeats constructed rows and has no inferential interpretation.
* `--guard 5` excludes positions five bases or closer to **any** single edit in that window, including edits outside the requested subset. Identical assay grids are required by default. `--shared` takes their intersection. Short or empty grids remain visible as unresolved. Windows without a single edit do not enter this screen.
* `--separation 50` requires both gaps to span at least 50 bases. Other triples have their own descriptive results. `--window` or `--edit` limits review. The primary cutoff still counts all single edits in the input. Choices made after seeing outcomes, including changing the settings, need fresh evidence.
* `--sites` takes three increasing retained offsets and requires `--edit`. It bypasses selection. `--joint` with one edit changes the terminal illustration for the spaced or manual choice. Use the report to inspect the other distance category.

The new output directory contains `report.html`, `triples.json.gz`, `sites.csv`, `draws.csv`, `screen.csv`, `groups.csv`, `counts.csv`, `recorded.csv` and one GraphML per window under `networks/`. Edges connect an edit to a choice and then to the four groups for each of three possible responses. They organize counts. They do not represent molecular transitions. In `recorded.csv`, `x` denotes a missing call.

In `screen.csv` and the GraphML triple nodes, `support_1` and `support_2` count the possible numbers of triply protected edited draws in the two checks. Each check holds all pairs in each version and the combined three-site histogram fixed. A value of one means there is no choice. `resolution` describes what **could** pass, separately from the observed `status`. The study cutoff applies only to the primary spaced category. This diagnostic concerns simulated draws. The original measurement count describes a separate experiment.

From the repository, run `python3 -S review.py triples --filter room --filter repeated --limit 15`. Combine `all`, `fixed`, `limited`, `room`, `repeated`, `unrepeated` or `weak` (under 20 measured original rows with all three calls). For a window use `python3 -S review.py triples W22 --filter all`. The selected filters intersect. This list covers the primary spacing group. The offline HTML includes both groups.

## Can the molecules test this comparison?

Use `resolution` before choosing an experiment, or on an **independently chosen** comparison. A two-position check asks about association beyond each individual site. A three-position check asks about differences beyond all pairs. This check conditions on the combined distribution of complete patterns across the two DNA versions. [Theory, examples and limits](https://github.com/wgzeng-maker/footprint-atlas/blob/main/resolution/METHODS.md)

```sh
footprint-atlas resolution --depth 12 12 --order 3 --tests 742 --direction up
footprint-atlas resolution --counts 0,2,2,0,2,0,0,2 2,0,0,2,0,2,2,0
footprint-atlas resolution --counts 8,4,3,1 4,5,4,6 --counts 5,3,5,2 4,5,4,7 --json
```

* `--depth` takes counts of complete molecules on the reference and alternative. `--order` is the number of binary positions, 1 to 16, default 3. The minimum balanced depth is the smallest equal count **per version per stratum** that permits the threshold in a best case. Many measurements at that depth will have little power.
* `--counts` takes two complete histograms in binary order (`000` to `111` for three positions). In the first count example every pair agrees exactly, yet the all-protected count changes from 2 to 0. These are constructed examples. Choose `--direction up` or `down` only from independent information. Up means an excess of the all-protected pattern in the alternative **at fixed margins**. The default `both` doubles the smaller inclusive tail and caps it at one.
* `--tests` is the total planned family size, including choices with poor coverage. The cutoff is `--alpha` (default 0.05) divided by this number. The pass decision uses exact fractions. It does not account for choosing a pattern after looking at the same counts. Keep discovery and testing reads separate.
* Repeat the same source option for **independent** strata, for example two libraries with disjoint molecules. The test holds summaries fixed separately, uses the sum of all-protected counts and can miss effects with opposite signs. With `--json`, `observed_excess` is the observed sum minus the conditional expectation. `log_interval_95` is an unadjusted, central 95% interval for a common log odds contrast across strata. Its scale always refers to the alternative minus the reference. A null endpoint is unbounded. The interval remains 95% when the decision threshold changes.

For **measured versions** in the input formats below, substitute your own window label, version and eligible offsets.

```sh
footprint-atlas resolution --input library1.json --input library2.json --edit example-change --sites 125 186 298
footprint-atlas resolution --input calls.h5 --map mapping.tsv --edit example-change --sites 125 186 298 --json
```

Use the same aligned sequences, versions and assay in every file. Choose increasing shared positions outside the edit guard (default 5 bases, use `--guard 0` to exclude just the edited bases). Sites with uncertain eligibility are rejected. Rows with any missing call at these positions are omitted from the comparison and counted in the before/after totals. If a stratum has no complete molecules on one side, it supplies no evidence. Interpret the result for complete measurements only. Version-dependent missing calls or linked changes can distort biological interpretation. The command requires measured calls on **both** versions. The mouse prediction archive has measurements only on the reference.

## Check changes in pairing

Use this **separate prediction check** to see how the sign and size of a link change across model batches. It scans every retained pair before choosing highlights. It works on the archive, the demo and the aligned JSON or HDF5 predictions described below.

```sh
footprint-atlas association --archive --edit W13-G913T
footprint-atlas association --archive --window W13 --out my_analysis/pairing
footprint-atlas show my_analysis/pairing W13-G913T --pair 604 1261
footprint-atlas verify my_analysis/pairing
```

Take two molecules that differ at both positions. Pairing is the fraction of such comparisons with the two protected calls on one molecule. Each displayed number is the predicted change from original to edited DNA, in percentage points. A negative value indicates more split calls. The read count and missing-call range describe **measured original DNA only**, when supplied. Missing gaps can make a wide range possible. These results cannot identify binding, a time order or a causal interaction.

**Input assumptions.** Use ordered predictions from independent blocks of 16 draws, with any shared random numbers aligned across versions in the same block order. Different versions may reuse the same random numbers in a block. The input format cannot prove these assumptions. Avoid applying the statistic to shuffled rows, biological replicates or trajectories. The command uses the first 192 predictions per version. If there are fewer, it records the status and omits unsupported estimates. Missing predicted calls exclude that pair from the affected section. Edited measurements, if present, are outside this diagnostic. Run the standard measured workflow to inspect them.

* **Pilot** uses the first 64 draws to pick up to five disjoint pairs by the absolute association contrast, which accounts for support in both tables. **B** and **C** use the next two sets of 64 on the same pairs. **Later** pools products from all 35 divisions of the same 128 later draws into two sets of four blocks. It can differ from the average of B and C. A repeated sign is descriptive. The summary uses a weighted squared change and can be negative from sampling noise. [Calculation and tests](https://github.com/wgzeng-maker/footprint-atlas/blob/main/association/METHODS.md)
* `--separation 50` sets the minimum distance in bases for the summary and highlights. Shorter pairs remain in the ledger. `--links 5` limits the highlighted pairs, `--links 0` disables highlights. The default `--guard 5` omits sites at most five bases from each edited base. `--common` applies the exclusion around every edit in the window, including versions outside the selected edit. `--shared` permits a changed assay grid and compares only the intersection. Without it, a changed grid blocks comparison. Use both flags to keep a single position set across versions with changing grids.
* `--out` creates a new folder. `changes.csv` contains one record per edit. `sites.csv` preserves readout membership and counts at each coordinate. `links.csv` contains highlights when present. `networks/` contains one undirected GraphML network per edit with all candidate positions and highlighted edges. `--all-links` adds every retained pair to GraphML. Try it with a single edit first because this can make very large files. `pairs/` always contains every retained pair in a compressed CSV. `association.json.gz` and `manifest.json` support terminal review and integrity checks. A default full archive export took about 34 seconds and 156 MiB on one CPU setup. Performance will vary.

**Ledger fields.** The pilot, B and C columns `*_d` and `*_h` are integer numerators and weights for each section. Divide the first by the second only for positive weight. Divide `linear_sum` by twice `weight_sum` for the pooled later estimate. The ratio of summed `squared_sum` to summed `weight_sum` over complete pairs in scope times 10,000 gives the displayed squared estimate. Individual contributions use scale factors `24 × 16⁴` for the section and `35 × (24 × 16⁴)²` for the validation sums. Zero weight means an undefined comparison. Weight −1 marks missing predictions. The nine `recorded_*` cells refer to original reads with x for a missing call. All nine values are −1 when measurements are unavailable. A rank of zero means the pilot did not highlight the pair.

## Look inside the groups

The `within` command chooses one pair of readouts per single edit using the first 64 predicted molecules per DNA version. Its question is whether changing the fraction in each group would predict the wrong direction for the overall change. The [worked example](https://github.com/wgzeng-maker/footprint-atlas/blob/main/shapes/README.md) shows why a pair of measurements on one molecule can settle which group changed.

```sh
footprint-atlas within --demo
footprint-atlas within --archive --edit R02-G1404T --out my_analysis/groups
footprint-atlas verify my_analysis/groups
footprint-atlas show my_analysis/groups R02-G1404T --joint 1768
footprint-atlas show my_analysis/groups --window R02
```

**Read the two branches.** X is the first chosen event. Split the molecules by whether X occurred, then count the second event Y in each group. Either event can be an accessible or a protected call. Group membership has no biological time direction. A label such as `R02-G1404T` refers to a window, an original letter, a zero-based offset and a new letter. Site numbers use the same coordinate system. Open `report.html` locally to select another edit or move the slider. The slider and `--joint` change the number of edited molecules with both events while preserving both edited site totals. The test results and exports always describe the supplied data.

**Read the evidence.** The directional screen looks for an increase in X, a decrease in Y and positive association on the original DNA. “Signs only” means the directions repeated but the full rule did not pass. The test also checks whether the two separate frequencies by themselves allow stable rates at the observed proportions. A row candidate passes a multiple-comparison adjustment assuming independent row pairs. The separate block result allows arbitrary dependence within groups of 16. The conditional test asks about decreases within each group. A positive `row_bound` or `block_bound` gives a lower limit under that assumption. Failure to select or pass leaves the question open. All these tests concern simulation noise. Original-DNA coverage and the ranges for unknown calls address a separate source of uncertainty.

| Option | What changes |
| --- | --- |
| `--input panel.json` or `--input samples.h5 --map labels.tsv` | Use ordered predictions from the adapters below. Include WT measurements if available. The command only checks measurements on WT. |
| `--rows 192` | For supplied predictions, include this many rows starting at the beginning of every version. Use at least 192 and a multiple of 32. The first 64 are always reserved for selection. |
| `--base-only` | Use only the first 192 draws of each archived sequence. Retains the same five-depth correction for comparison. |
| `--guard 5` | Exclude all sites within this distance from any single substitution in the window, including the edited positions. Use 0 for just those positions. |
| `--shared` | Explicitly allow an intersection of unequal assay grids. Unverifiable edge positions are always removed. |
| `--min-group 5` | Minimum count in each X group for both pilot versions, from 1 to 32. |
| `--edit ID` or `--window NAME` | Focus the terminal and initial HTML display. Ranking and corrections still use the full supplied panel. |
| `--joint COUNT` | With one edit, inspect one possible pairing in the terminal. Out-of-range counts are rejected. |
| `--out FOLDER` | Save the full report into a new directory. Omit to print the review alone. |

Use corresponding rows across DNA versions, with prediction order preserved and separate random seeds for each 16-row block. The input format alone cannot prove that these assumptions hold. Do not apply the statistical interpretation to shuffled, sorted, repeated or unmatched draws. Use a fixed row count for external analyses. Varying thresholds after looking at the results makes these explorations descriptive. The supplied archive is retrospective.

**Output files.** `windows.csv` records the common grid and exclusions. `edits.csv` keeps all single edits, including abstentions. `groups.csv` reports the group rates, the possible ranges and the fixed-odds comparison. `original.csv` records measured counts for all nine combinations of two binary calls or missing values. `first_check.csv` holds the initial 128-row results when more draws were available. Empty tables are omitted. In count columns `w` denotes original and `t` edited. Each digit is an event indicator in X,Y order. An `x` in a measurement count means unknown. Fractions in the tables are on the 0 to 1 scale, while a difference of 0.01 means one percentage point.

The `networks` folder contains GraphML for each window with single edits. Follow each edit to the share of draws in each group, then to that group's response. An isolated edit means no pilot selection. The graph includes conditional ranges and measured support. `within.json.gz` supports offline terminal replay. `manifest.json` checks the bundle for changes. To examine every site or other pairs, use the main `run` workflow or the `association` command.

## Use your own data

Use descriptive nonidentifying window, version and interval labels. They appear in the report. Use a letter or digit first, followed by letters, digits or `_ . + -` without spaces. Names are case insensitive for uniqueness. The identifier becomes `window-version`. Sequences must be aligned, ungapped and of equal length, with one or more substitutions relative to `WT`. Windows can have multiple versions. Insertions, deletions, unaligned reads and ambiguous bases are unsupported.

### Aligned JSON

```sh
footprint-atlas example --out my_panel.json
footprint-atlas run --input my_panel.json --out my_analysis/check
footprint-atlas run --demo --shared --out my_analysis/common
```

The example uses synthetic predictions. The `test-reverse` edit changes the protection pattern within groups while all site averages stay fixed. Other examples include unchanged predictions, loss of a measurement position and missing calls.

A small, deliberately underpowered example of the measured input format follows. It illustrates how to represent a missing call. A two-site window cannot support a four-group map.

```json
{"windows":[{"name":"sample","interval":[0,8],"samples":{
  "WT":{"dna":"GCAAGCAA","positions":[1,5],"observed":["00","1?","11"]},
  "v1":{"dna":"GCTAGCAA","positions":[1,5],"observed":["10","11","?0"]}
}}]}
```

```sh
footprint-atlas run --input measured.json --source measured --guard -1 --out my_analysis/measured
```

* All coordinates are zero-based offsets in the supplied DNA. An interval includes the start and excludes the stop. By default the entire supplied sequence is scored. If flanks are supplied, eligibility uses the available sequence on either side of the interval.
* This adapter uses C in GC or CG, counting a shared C once. Each row string has one character per listed position in increasing order. Use `0` for accessible, `1` for protected and `?` for unknown. Omit `positions` for the full eligible grid. Omitted eligible columns are restored as unknown.
* Supply `model` for predicted rows and `observed` for measured molecules. `--source predicted` is the default. `--source measured` uses all observed rows. `--source both` produces separate comparisons. An absent measurement set remains unavailable. Assign each row to its actual DNA version. Never copy the original observations to simulate an edited sample.

### Native SMFNet files

Use a `.h5` or `.hdf5` file containing [smfnet.samples version 2](https://github.com/kundajelab/SMFNet/blob/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/src/smf_net/evaluation/sample_io.py) and a tab-separated mapping. Each file ID must appear exactly once, in one window and version. The mapping is explicit because file order cannot establish which version is the original.

```text
window	version	region_id
demo	WT	record01
demo	v1	record02
```

```sh
footprint-atlas run --input samples.h5 --map labels.tsv --source both --out my_analysis/native
```

The reader checks the index, sequence codes, origin and dimensions. It uses `predicted/smf` or `observed/smf` and the matching `positions`. Stored per-molecule values must be −1, 0 or 1. A mean profile alone is insufficient. An observed-only file with the same layout can be read in measured mode. The reader supports `cg_gc_accessibility` (assumed for an absent assay field), `gch_accessibility` with the upstream two-strand CpG exclusion, and `fiberseq_m6a` at A/T positions. Confirm the assay before using a legacy file.

Native positions are relative to the stored output DNA. Atlas adds `model_output_offset` to report offsets within the model input. For the mouse archive, the 1,024 output bases occupy `[512,1536)`. These offsets are local to the input sequence. A native file with only output DNA cannot establish substitutions outside that crop. Use aligned JSON with full flanks for such comparisons in the dual-enzyme assay. Border calls that require unavailable sequence context are flagged and withheld from comparisons.

### Name a region to inspect

Add `--targets intervals.tsv` to `run` with a tab-separated file. For the archived R01 window, for example, the interval below covers offsets 913 through 931.

```text
window	label	start	stop
R01	CTCF_candidate	913	932
```

A label is a hypothesis from the user. It adds coverage and count summaries to `targets.csv`. It does not train a classifier, override group definitions or certify a protein's identity. For upstream state callers see the [prior work comparison](https://github.com/wgzeng-maker/footprint-atlas/blob/main/reliability/PRIOR.md).

## Screen first and check later

```sh
footprint-atlas pilot --archive --out my_analysis/pilot
footprint-atlas show my_analysis/pilot
footprint-atlas run --archive --resume my_analysis/pilot --out my_analysis/replay
```

For a new panel, use `--input` instead of `--archive`. Provide the same windows, versions, grids, settings and initial 64 rows in the same row order when resuming. New draws follow the old rows. A predicted pilot can add `--source both`. The saved plan contains hashes of the pilot prefixes. The check rejects changed prefixes or settings. It cannot tell if an investigator inspected later rows before designing a panel.

* **Pilot** uses the first 64 complete predictions at retained positions per sequence. The default score is the average absolute change in site protection probability. `--rank pairs` averages absolute agreement changes. `window` takes the absolute change in the window mean. `peak_site` and `peak_pair` use the largest change. Tied scores sort by edit identifier. The software records all scores regardless of the chosen rank.
* **Budget** defaults to rounding up 287/790 of eligible edits. Set `--budget N` for a fixed number. `--audit 0.10 --seed 8129` samples 10% of the remainder without replacement, rounded up. The proposed cost reuses original predictions across selected edits in the same window. It counts model rows, without estimating wall time. The pilot computes all pairs, including when ranking by sites.
* **Later checks** use rows 65–192, numbered from one. Later rows beyond 192 are ignored in the standard run. In a full run, less than 192 on either version leaves the later comparison unscored. Missing calls on a tested prediction grid prevent a complete pair screen. Position counts, coverage and bounded group summaries remain available where supported. Every edit with sufficient draws is checked, including deferred edits.
* **Audit** reports an exact 95% range for the number of later flags in the whole nonpriority pool, including audited edits. It inverts both tails of sampling without replacement. Missing audit outcomes widen the range. This requires a genuine uniform random audit and fixed potential outcomes. It cannot bound biological discoveries, outcomes in ineligible edits, or future panels.

The retrospective mouse plan kept all 118 later pair flags in 287 priority slots and reserved 51 additional edits for audit. An audit of 51 with zero flags by itself allows 0–33 flags among the 503 nonpriority edits. The archive happens to contain later draws for all 503, so we can verify the true count here is zero. The budget projects 111,488 draws versus 172,800 for completing everything. Different ranking and audit rules in the [earlier study](https://github.com/wgzeng-maker/footprint-atlas/blob/main/hidden/RESULTS.md) give different costs. The original model runs shared random seeds between versions. Check seed pairing before transferring these descriptive thresholds.

## Set the assumptions

| Option | Default | Interpretation |
| --- | ---: | --- |
| `--guard` | 5 | Exclude sites up to and including this many bases from substitutions. Set −1 to remove the buffer. Other exclusions still apply. |
| `--radius` | 192 | Width of each flank. The left side ends just before the center. The right side includes the center. |
| `--threshold` | 50 | Percentage of protected positions required to call a flank high. |
| `--min-sites` | 5 | Minimum sites in each flank and outside in total. With insufficient outside support the map can still show flank labels. |
| `--pair-points` | 10 | Size threshold for a change in the frequency of agreement, in percentage points. |
| `--site-points` | 5 | Largest change for a quiet endpoint, in percentage points. |
| `--shared` | off | Explore a changed grid by comparing shared positions. Version-specific measurements stay in the ledgers. |
| `--sensitivity` | off | Vary one group setting at a time. Guards −1, 5, 10. Radii 64, 128, 192. High cutoffs 35%, 50%, 65%. |

The pair comparison uses this edit's changes. A group map uses the union of changes in the **whole window**, with center halfway between the first and last changes rounded down. Adding an edit can therefore change all group definitions in that window. In shared mode, group labels require positions common to every version. By default a changed grid blocks comparison with that version. Raw counts are retained.

**Pair flags.** A large predicted shift repeats at the same pair, in the same direction and at or above the threshold in the two later blocks of 64. The separate quiet-endpoint flag compares the first 64 with the pooled later 128 and also requires both individual sites to stay quiet in each sample. A measured pair needs at least five co-read rows per version and must clear the threshold in one direction under all completions of missing calls. A flag is descriptive. Many comparisons can yield large shifts by chance.

**Group uncertainty.** LL, LH, HL and HH describe the left and right sides. For example, LH is low on the left and high on the right. Missing positions can allow several labels. The bounds for a group share or position consider all completions. Proportions inside a group need five definite members per version. The per-group spread is the sample standard deviation across molecules of their outside protection fractions, shown only for fixed membership and known values. A change within a group can result from different molecules entering that group.

**Measurement sensitivity.** The reference check uses measured original patterns of missing calls where available. It never affects pilot ranks. The group distance is total variation across four shares. The all-mask and bracketed ranges let missing labels vary freely after each predicted draw is paired with each available original mask. The subset needs at least 20 original masks with a call beyond each flank. Both filters use a fixed ten-point distance threshold, independent of the pair rule. The ranges address missingness only. [Proof, assumptions and examples](https://github.com/wgzeng-maker/footprint-atlas/blob/main/reference/README.md)

## Check a prediction on measurements

`--source both --confirm` is optional. Use it only for independently measured molecules from the corresponding versions in **one exchangeable stratum** with independent rows, trustworthy allele assignments and an appropriate missingness process. The code catches some obvious duplicates. It cannot establish independence, training separation or freedom from technical artifacts. Repeated cultures, orientation differences, lineage structure, paired observations or outcome-dependent missingness require a study-specific analysis.

The pilot fixes three directional questions per edit. One tests a site's protection rate. Another tests agreement at a pair. The third tests whether the odds ratio changes after allowing individual rates to vary. The last pair is chosen by the largest excess of the absolute agreement shift over the sum of absolute endpoint shifts. Ties prefer greater absolute agreement change, then ascending coordinates. Exact conditional tails use only jointly known measured rows and are multiplied by three times the number of attempted edits. Missing tests remain in the family. The smallest attainable p-value helps distinguish a weak result from an uninformative design. The [human benchmark](https://github.com/wgzeng-maker/footprint-atlas/blob/main/field/METHODS.md) stratifies by orientation and uses measured pilot rows. It is a separate analysis.

## Compare two mixtures

For two samples split into the same set of mutually exclusive patterns, ask how much of a difference in means lies **within shared patterns**. The command works on counts and means. It only needs the Python standard library from a source checkout.

```sh
python3 -S -m footprint_atlas mixture exposure/results/example.csv
footprint-atlas mixture exposure/results/example.csv --min-count 30 --json
```

Use a CSV with exactly this header. Give each pattern a unique name and use integer counts and means from zero through one. Leave the mean empty if its count is zero. Each sample must have positive total count. A row with no calls is different from a row with an observed mean of zero.

```csv
pattern,first_n,first_mean,second_n,second_mean
low,20,0.10,60,0.05
high,80,0.75,40,0.60
```

The example file compares downstream marking between a control and an inhibitor on one reporter. The program gives each pattern the smaller of its two sample fractions as weight, then sums the weighted differences of the means. It also reports the remainder and how much the result could change if either sample has too few observations for a pattern (default 10). A separate calculation uses only pattern counts and the two overall means. It gives the range of possible first means if the same response probabilities generated both samples while matching the second mean exactly. These are empirical checks, without sampling uncertainty. [Worked comparison](../exposure/README.md) · [Equations](../exposure/WITHIN.md)

## Match partially observed patterns

Use `match` to compare a binary outcome between two collections while requiring the same recorded pattern. Imagine drawing one early read and one late read independently, keeping the pair if its patterns agree. The result is the difference in the positive outcome fractions among these matches, late minus early. Common patterns on both sides get the most weight. Use `mixture` above if you want the smaller pattern fraction as the weight.

```sh
footprint-atlas match mixtures/results/matched_example.csv
footprint-atlas match mixtures/results/matched_example.csv --consistent --json
```

The example lives in the [repository](https://github.com/wgzeng-maker/footprint-atlas/blob/main/mixtures/results/matched_example.csv). For another comparison use the following columns. Read `pattern` as text to preserve leading zeros. Keep exactly one row per pattern and outcome, with nonnegative integer frequencies in each sample.

```csv
pattern,outcome,early,late
011,0,31,16
011,1,10,27
0?1,1,4,0
110,?,3,5
```

Use `0` and `1` for known calls and `?` for a missing bit. Use the same features, order and meaning on both sides. A missing bit can take either value, even if another missing bit on that row is filled. The outcome must be free to vary separately from the pattern given the observed calls. For instance, use three disjoint promoter probes for the outcome and motif edges for the pattern. This cannot handle mutually exclusive labels or an outcome computed from those same incomplete pattern bits. A site removed by a DNA edit is structurally absent. Remove it from both patterns before comparing, and record the change in eligibility separately.

* The default command gives conservative lower and upper limits allowing every possible match to count separately. If no match is guaranteed, it reports an unresolved result. `complete` here means the supplied pattern and outcome are both determined, even if a raw probe was missing.
* `--consistent` keeps one assignment per observation. It tightens the limits and constructs actual examples near each end. When two examples have opposite signs, both directions are possible. A limit alone crossing zero can be inconclusive. The tighter method enumerates compatible labels for each row and limits the expansion to control memory. For highly ambiguous tables use the default command.
* The example is the main 2-to-48-hour comparison from replicate 2 under the primary mapping. Requiring seven indicators to match gives +8.41 points among resolved patterns and outcomes. The tighter limits are +3.20 to +13.84 points across all permitted fillings. The [report](../mixtures/README.md#what-counts-as-the-same-pattern) also includes the other replicate and a second mapping. Its +2.61 is the weakest lower limit across all four.

The limits concern the supplied records. They do not include sampling uncertainty or errors at known positions. `log_e_lower` is a separate one-sided technical score under independent sampling, in natural log units. The [proof and example](../mixtures/READING.md) explain the assumptions. The number of matched pairs can be much larger than the number of reads.

## Test a fixed response across samples

Suppose every molecular pattern has its own probability of an outcome. Can these probabilities stay fixed as the mixture of patterns changes? Use at least two samples. The optional solver needs NumPy and SciPy.

```sh
python3 -m pip install '.[response]'
footprint-atlas response mixtures/results/first.csv --held mixtures/results/second.csv
```

Use `sample,mean` followed by one column per pattern. Each row needs a unique sample name, a mean between 0 and 1, nonnegative integer counts and a positive total. Supply the same labels in both tables, with zeros for absent categories. The order of rows and pattern columns may change. Labels must mean the same thing across samples. For example, a simple two-pattern file could contain

```csv
sample,mean,low,high
early,0.10,80,20
middle,0.35,50,50
late,0.60,20,80
```

The first result is the smallest possible worst absolute error over samples. With `--held`, the weights learned from the first table give a lower bound in the second, even allowing a new set of response probabilities. Add `--json` to see those weights and the signed bound. Zero means the test has left that explanation open. Separate histograms cannot prove it correct. In the supplied eight-site example, the pattern columns count the number of TF sites called occupied. The errors are 6.936 points in the first table and at least 4.443 points in the second. [Assumptions and limitations](../mixtures/METHODS.md#a-fixed-probability-per-pattern)

## Find the evidence

Values in CSV files are generally fractions or integer counts. Multiply a difference of fractions by 100 for percentage points. Signs in this package consistently use alternative minus original. The historical studies retain their original conventions. Optional tables appear when applicable.

| Output | Contents |
| --- | --- |
| `plan.json`, `decisions.csv`, `audit.csv` | Settings, pilot signatures, ranks, audit membership, missing outcomes and range |
| `scores.csv` | One row per comparison and source, support status, pair totals, group distances, within-group decomposition and file links |
| `sites.csv.gz` | All eligible positions on either version, known counts and an explanation of inclusion or exclusion for each map |
| `pairs/*.csv.gz` | Every tested pair. Counts in order 00, 01, 10, 11. The first bit refers to the left coordinate. The three prediction delta fields are differences in **counts** per 64 draws. Divide by 64 for proportions. |
| Partial cells in measured pair files | Each of `wt` and `alt` also has `0x`, `1x`, `x0`, `x1` and `xx` counts. An x indicates an unknown call. Rebuild older measured reports to recover these columns. Predicted tables retain their prior format. |
| `pair_evidence.csv` | Counts by the first sufficient level of information for each question. [Reading the levels](#how-much-of-a-pair-do-we-need) |
| `pair_repeat.csv` | Choices made in the first block of complete predictions and follow-up checks. The `*_keep` fields try either version on its own. |
| Extra fields on agreement edges in per-edit GraphML | `paired_wt_*` and `paired_alt_*` give `same`, `split`, `q` (fraction together), `low`, `high` and `guaranteed` (defined for every completion). Undefined fractions are omitted. A graph only displays selected edges. The pair files retain every comparison. |
| `groups.csv`, `profiles.csv.gz`, `outside.csv.gz` | Group totals, conditional ranges and site counts among definite members. `can_zero` and `can_one` count additional possible members compatible with each value at that position. |
| `coverage.csv`, `placements.csv.gz`, `targets.csv` | Sequence opportunities, observed counts for runs of starts `[first_start,stop_start)`, and any named spans |
| `original.csv`, `original/*.csv.gz` | Experimental original group support, and every original pair table once per window. Only for the archive or `both` with original measurements. |
| `context.csv`, `sensitivity.csv`, `confirmation.csv` | Changes at a pilot-selected position and neighboring bands, alternative group rules and optional measured tests |
| `networks/*.graphml`, `groups.graphml` | Per-edit group frequencies, every supported within-group outside position and flagged agreement edges. The combined map shares one original per window and source. The networks are undirected. |
| `report.html`, `report.json.gz`, `manifest.json` | Portable viewer, numeric summaries and SHA-256 integrity checks. `verify` checks the files against this manifest. It does not authenticate an untrusted sender. |

In `scores.csv` the prefixes `group_`, `mask_` and `bracketed_` refer to supplied calls, all original masks and the subset with calls beyond both flanks. For each prefix, `left_min` and `right_min` are the smallest possible absolute differences in the fraction labeled high. `pairing_gain` is the joint minimum minus the larger of the two separate minima. `pairing_crosses_10` marks a change in the ten-point decision. A blank means unavailable. [Mathematical derivation](https://github.com/wgzeng-maker/footprint-atlas/blob/main/reference/METHODS.md)

The overall outside change on complete maps is split into a within-group component and a remainder. Each supported group contributes its change in mean outside protection times the smaller of its two shares. The remainder includes excess shares and groups with insufficient support. It cannot be interpreted as a pure causal change in composition.

**Privacy.** Store sensitive inputs and results outside version control. The report omits raw sequences, read identifiers and native file IDs but retains supplied labels, offsets, count summaries, pilot fingerprints and, for measured comparisons, a DNA comparison hash. Counts in small groups may be sensitive. Review all outputs before sharing.
