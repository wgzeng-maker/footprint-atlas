# When two percentages tell different stories

A measured or simulated row can have two long labels. That group can grow or shrink after an edit. Among *all* rows, how often are the two positions in one long run? Among *only rows where both have long labels*, how often do they share a run? An increase in the first percentage can coincide with a decrease in the second. The previous [pair table](../support/results/pairs.csv) already contained counts and both changes on one selected pair per edit. Earlier analyses also compared raw patterns inside selected groups. This extension displays both denominators on every pair, identifies disagreements robust to missing values and checks the consequences of choosing an extreme example.

## Retrospective test plan

We have already looked at the 32 original model comparisons and the strongest opposing changes across all their pairs, including the recurrent pair 882–956 in R01. There are 80,968 edit–pair rows and 507 have opposing changes of at least ten percentage points each. Five edits have additional draws, all from R01. The original-sequence readout is incomplete even in that region. The following tests are exploratory. The extra runs have been used in the wider project for other purposes. There is no sealed biological test set.

* Keep all 32 previously selected variants and the original 128 evaluation draws per sequence. The [scanner](branches.py) keeps every pair, including adjacent anchors. With uncertain data a direction is fixed only if every completion agrees and both conditional denominators are positive under every fill. On the complete archive compare against direct counting from the published labels, including the products used to distinguish exact ties.
* An opposing pair is one for which the two fractions change strictly in opposite directions. Use the smaller absolute change as the ranking score. Select the highest score per variant. For exact ties use the first pair in left-to-right order. The 10-point line is an illustration chosen while studying the archived data. Give sensitivity to smaller and larger cutoffs. Count unique windows and variants in addition to overlapping rows.
* Choose the top pair **again on the first 64 evaluation rows alone**, then check its two directions and 10-point criterion on the remaining 64. Report empty or undefined cases separately. Repeat the exercise requiring at least 12 double-long draws per sequence at selection, and count attrition. A variant may fail this criterion at its original maximum. These halves were already used to select the variants on other pairs. They cannot estimate generalization to new variants.
* For the five with further saved samples, fix the winner of the full 128-row search, and apply that pair to every additional matched row from the shorter archive for that variant, starting at zero-based index 192. Report denominators, both changes and whether both signs recur. Test sensitivity to redefining long using 60 or 80 bases with the 50-base border. The coordinate pair stays fixed at all thresholds. Compare the actual original measured grid at that location separately. No edited molecules were measured.
* Keep code, extra compact calls and small summaries for replication. A joint screen can be rich in reversals from sampling noise alone. A shared original, repeated positions and prior model selection make the examples dependent. These diagnostics are descriptions of the selected model draws. No biological discovery count, independent replication count or new claim of method priority is justified.

## Results

On **all 80,968 pair comparisons** across 32 selected edits, 9,266 moved in opposite directions. Requiring both changes to reach 1, 5, 10, 15 or 20 percentage points reduced that count to 6,167, 1,628, 507, 131 and 21. The 507 came from 24 edits in ten windows. Small conditional groups, multiple comparisons and the same read contributing to many links can all inflate these counts. These are coupled measurements of the same predictions. No biological discovery total follows.

The earlier selection criterion targeted the conditional change alone and used a different screen. Of the 32 **previously selected** links, 29 had the same direction, two had opposite directions, and one (W44 G913A) had an unchanged overall share. In the latter case 17 of 128 model rows contained the joined run in each sample. The count with two long endpoints rose from 38 to 55. The percentage conditional on two long labels fell from 44.7% to 30.9%. The same joined count can therefore produce an apparently large decrease.

| Selection on the first half | Chosen / defined again | Same two signs again | At least ten points each on first half | Both signs and sizes repeated |
| --- | ---: | ---: | ---: | ---: |
| At least one double-long row in each group | 32 / 32 | 20 | 24 | 10 of 24 |
| At least 12 in each | 32 / 32 | 20 | 18 | 2 of 18 |

The second rule reselects the best pair. It can change the selected position as well as the population of contrasts. This comparison is a check on dependence on selection. It cannot tell us whether a group size threshold causes a change in predictive accuracy.

### A concrete example with more draws

All five R01 edits with additional draws had the same top pair, positions 882 and 956. At the standard 70-base threshold, the results on the additional draws were as follows. Original draws are reused. For example, C917G and G922A share the same 832 original samples. Within each comparison the original and edited sample sizes are equal.

| Edited sequence | Draws per sequence | Original joined / both long | Edited joined / both long | Overall change in points | Conditional change in points |
| --- | ---: | ---: | ---: | ---: | ---: |
| C917G | 832 | 91 / 99 | 304 / 362 | +25.6 | −7.9 |
| C917T | 320 | 40 / 43 | 119 / 146 | +24.7 | −11.5 |
| G922A | 832 | 91 / 99 | 346 / 405 | +30.6 | −6.5 |
| G922T | 320 | 40 / 43 | 131 / 155 | +28.4 | −8.5 |
| G924A | 320 | 40 / 43 | 92 / 113 | +16.2 | −11.6 |

All five directions recurred under thresholds of 60, 70 and 80 bases. Two of the five reached ten points in both directions at 70. These examples are all from one selected region. In the original mouse measurements there, both endpoints had observed protection and long labels on 16 of 146 rows. The recorded proposal joined them on 14 of the 16. Allowing all unknown readings on the full 146-row table gives a possible conditional share of 22.2% to 95.7%. This weakly constrains the original baseline. No mutant readout exists here.

**Decision.** Show both counts, their denominators and the measurement status together whenever presenting an edit link. Avoid ranking biological effects solely by the most extreme percentage. A follow-up study could use the two fractions as predeclared separate outcomes on independently measured variants. There is no validated direction of a biological mutation effect in these examples.

## Reproduce

From the folder containing `reliability/` run

```sh
python3 reliability/branches.py --window W44 --edit G913A --selected
python3 reliability/branches.py --window R01 --edit G922T --additional --pair 882 956
python3 reliability/screen.py --region chr16:91022621-91024735 --pair 882 956
python3 reliability/branch_check.py --verify-scan --out checks.csv
```

The final command recomputes the table above, checks every archive pair against direct counts and optionally records all winners, half-sample checks and extra draws. Allow around 15–25 seconds on one CPU. The command is separate from the fixed main replay. The [terminal guide](USAGE.md) explains external inputs, empty groups and exports. The [sources](DATA.md) identify the original and additional draws.
