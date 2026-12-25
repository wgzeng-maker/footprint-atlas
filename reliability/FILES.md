# Files and definitions

Use [the one-page summary](brief.txt) for the main finding and [the guide](USAGE.md) to scan a region. The [report](REPORT.md) explains the scientific limits. All coordinates inside the supplied crop are zero-based positions within the model input. See [the sources](DATA.md) for the mapping, two binary data files, two region ledgers and two compressed archives of model draws.

## Reading a network

The scanner writes optional CSV files. A pair links two positions on one molecule. The count for a given pair summarizes rows. A break can affect many pairs. The pair rows are dependent and the endpoints are not necessarily two different proteins. Counts refer to the selected source, site list, row filters and protected length thresholds shown in the export. Empty numeric fields indicate an undefined or inapplicable value. Binary flags in the CSV use 0 and 1. Rates are fractions unless the displayed heading uses percent.

| Field | Definition |
| --- | --- |
| `region, source, grid, cutoff, border` | Input identifier, data source, listed or expanded sites, long and edge thresholds in bases |
| `left, right, span, interior` | Anchor coordinates, right minus left, number of strictly interior sites |
| `longest_gap_bp, warning_bp, gap_warning` | Maximum intervening bases without a listed site, requested warning length, whether the gap reaches that length |
| `rows, endpoints_recorded, endpoints_protected, continuous_coverage` | All rows, rows with two calls, rows with two protected calls, rows with all listed sites between and including anchors recorded |
| `proposed_join, proposed_split, no_proposal` | Counts of the two proposals and all other rows. See [proposal rule](USAGE.md). |
| `certified_join, certified_split, held_for_review` | Proposals invariant to all fills and count of other proposals. A held link is unresolved. |
| `bracketed_split, one_break` | Locally fully recorded, bracketed separations and the subset with exactly one accessible interior mark |
| `top_break_site, top_break_count` | Most frequent such single separator and its count, earliest position in a tie |
| `proposed_fraction` | Proposed joins divided by all proposals |
| `cohort, cohort_rows` | All rows or directly protected rows for the completion analysis |
| `same_min/max, split_min/max, both_min/max` | Minimum and maximum counts of joins, separations or any two long labels over allowed completions. Extrema can require different fillings. |
| `low, high, may_be_empty, majority` | Attainable limits on the share joined **among the double-long rows** when defined, possible empty denominator and strict majority classification. Check emptiness separately. |
| `site, accessible, protected, missing` | One coordinate and its three raw counts on the site export |
| `reads_with_single_break, pair_occurrences, gap_if_removed` | Distinct rows where that coordinate is a sole break in a scanned bracketed pair, number of such row–pair occurrences, and gap length between neighboring sites if it is removed. The last field is blank at the edges. |

The [scanner](screen.py) gets its counts from [readout.py](readout.py) and uses [the published caller](../support/vendor/call_states.py) through [the project adapter](project.py). `--fast` skips the population fields. Screening all pairs includes adjacent anchors. The benchmark deliberately uses a more restricted distance range. Exact intervals apply separately to one pair at a time. [Whole-read analysis](WHOLE_READ.md) treats all breaks on a row together.

## The 63 reproducible tables in `results/`

For each of `active` and `background` there are 29 files. Replace `G` below with a group name. CSV files ending in `.gz` use gzip compression. In the regional tables each row usually represents one region, analysis mode and optional subgroup. Counts can be sums over many read–pair combinations. `reads_*` counts use individual rows. A case file contains selected examples, never a prevalence denominator.

### Primary challenge and repeat tests

| Names | What is inside |
| --- | --- |
| `G.csv.gz`, `G_cases.csv.gz` | [Benchmark](benchmark.py) counts of proposals, acceptances, errors, interval widths and sample cases. One case per retained region, mode and available selection reason at most. |
| `G_totals.json`, `G_rates.csv` | [Sums, exclusions and rates](summaries.py), including the original cohort ledger |
| `G_distance.csv.gz`, `G_errors.csv.gz`, `G_more_rates.csv` | [Decision results](decisions.py) split by span and [estimator losses](followup.py) on the reference cohort. `n` is the number of eligible pairs in a stratum. `*_ae`, `*_bias` and `*_outside` accumulate absolute errors, signed errors and counts outside the exact range. `*_n` counts defined estimates. `common` permits a paired comparison. |
| `G_repeat.csv.gz`, `G_repeats.csv` | Pick a pair on one half of the incomplete rows, then check it on the other. `select_*` and `test_*` apply to distinct rows. `too_few` records attrition. See the [secondary protocol](FOLLOWUP.md). |
| `G_visible.csv.gz`, `G_visible_cases.csv.gz`, `G_visible_rates.csv` | [Directly observed protected endpoints](visible.py) in the incomplete data, after masking and with the further condition that the donor retains at least half its calls |

`native` uses unmodified incomplete rows. `donor` hides marks using a different row's missing positions. `context` in the primary test masks some cytosines while keeping their positions. `paper` is the project proposal using the published labels. `row85`, `observed_inside`, `separator` and `two_flanks` apply increasingly local checks. `twice` checks extreme fills, `sharp` tests all completions exactly. `*_wrong` counts disagreements with a locally complete recording. Native errors are unknown. The names are defined in [the calculation](logic.py) and [the protocol](PLAN.md).

`parent` or `both` counts the double-long group, `same` counts joined and `split` counts separate. `ref_double` and `ref_join` are the corresponding original counts in the scored references. `ordered` and `gap` are conservative methods. `two` uses only two outcomes per row. `ext_low/high` uses two global fills. `lo/hi` gives the exact range. See [the comparison](METHODS.md) for why these differ. `gain_*` is width reduction and `majority_*` counts strict majorities added by the exact procedure.

In all `*_rates.csv` summaries, `total/base` gives the pooled result. The named numerator and denominator refer to the contributing regional counts or sums. `mean` weights each eligible region equally. Here `low/high` are the 2.5th and 97.5th percentiles of 2,000 region resamples, a different quantity from a link's possible range. `equal_chrom` averages chromosome means. `loo_min/max` is the range over leaving one chromosome out. These describe sensitivity to the available regions. They do not represent independent biological replicates.

### Changing the site list and counting breaks

| Names | What is inside |
| --- | --- |
| `G_thinned.csv.gz`, `G_lost.csv.gz`, `G_skipped.csv`, `G_grid_rates.csv` | [Grid removal](gaps.py) by sequence context or equal-count random thinning. Compare recorded claims, filtered claims, errors, and claims when restoring omitted sites as unknown (`padded_*`). `lost` gives example rows. `skipped` logs insufficient grids. |
| `G_gaps.csv.gz`, `G_gap_totals.csv` | [Gap and threshold checks](tally.py) on the selected pairs. `fits_*` counts gaps of at least the given length. |
| `G_one.csv.gz`, `G_one_cases.csv.gz`, `G_one_rates.csv` | [Single-site deletions](one_site.py) creating the widest or narrowest gap. `uniform` averages over possible interior deletions. |
| `G_controls.csv.gz`, `G_control_rates.csv`, `G_geometry_rates.csv` | [Matched and read-weighted controls](deletion_controls.py) with [spacing baselines](geometry.py). `called` uses the length rule. `raw` uses observed marks. `both_possible` checks that either location can give two long runs. |
| `G_boundaries.csv.gz`, `G_boundary_cases.csv.gz`, `G_boundary_rates.csv` | [Count each break once](boundaries.py). `single` counts breaks with one accessible mark. `with_single` counts rows. `dependent` counts the overlapping pairs separated by those marks. |
| `G_supports.csv.gz`, `G_whole_read.csv` | [Dynamic program](whole_read.py). `options` in the compressed file lists attainable single- and multi-mark counts as `s+m` for rows with identical possibilities. `reads` gives multiplicity. `observed_s/m` are complete local counts. `low_s/m` and `high_s/m` jointly attain the two ratio limits. `zero` and `one` are global fills, `loose_*` independent extremes. |

### Five shared files for the archived predictions

* [edit_links.csv](results/edit_links.csv) and [edit_sites.csv.gz](results/edit_sites.csv.gz) hold the [selected links and position checks](edit_check.py). `x/nx` and `y/ny` are original and edited fractions. `delta` is edited minus original. `holm_p` comes from the previous analysis. `minimum` counts the fewest hidden marks allowing a tie or reversal with positive denominators. `conditional` tests direction if defined. `certified` also rules out empty groups. `shortened` measures change after actual column removal.
* [edit_witness.csv](results/edit_witness.csv) gives [one adverse completion](witness.py) per comparison. `subsets/total` is the fraction of subsets of exactly that size permitting loss of direction. `wt_*` and `alt_*` use one-based row indices within each allele's 128 evaluation draws. The listed original values were flipped in the witness.
* [loss_sites.csv.gz](results/loss_sites.csv.gz) and [loss_links.csv](results/loss_links.csv) contain [random-loss checks](site_loss.py) at every non-anchor position and maxima by comparison. `visible_rows` counts measured rows with both anchor readings available. `q_visible` and `q_all` are measured missing fractions at this additional position. `loss_visible, loss_all, loss_10, loss_25` are probabilities that the model direction could disappear under the [specified masking rules](SITE_LOSS.md). `min_site` is the earliest position attaining the minimum count. `site_visible` maximizes the first probability. Repeated links often share a position, a measured sample or model draws.

## Reproducibility

The separate [edit network](branches.py) and [denominator checks](branch_check.py) are commands on the supplied inputs. Their three exports are outside the 63 main results. The [comparison guide](USAGE.md) documents the [summary](exports/summary.csv) and [all pair rows](exports/links.csv.gz). In [the additional checks](exports/checks.csv), the fields through `score` describe the full 128-draw search. The fields beginning at `mode` describe the pair chosen on the selection block for that mode and counts in the evaluation block. In the two split modes these can be different coordinates. The `additional` mode changes only the evaluation threshold, keeping the full selection at 70 bases. [The study notes](DENOMINATORS.md) include the historical sample checks and how to recreate them.

[run.py](run.py) checks [frozen files](freeze.sha256), [pinned dependencies](dependencies.sha256), [historical references](references.sha256) and [release contents](release.sha256). [release.py](release.py) packages this directory and the necessary earlier code and references. The archive runs the complete reliability analysis. The [reproduction boundary](DATA.md) covers the original grid preparation and the use of existing simulations. [The search ledger](literature.tsv) is a dated snapshot, outside the numerical replay.
