# How much do we lose when we average over molecules?

[Project](../README.md) · [Decisions](../PROGRESS.md) · [Methods](METHODS.md) · [Recount the data](../docs/reproduce.md#protected-stretches) · [Run the calculator](../footprint_atlas/USAGE.md#inspect-a-stretch)

**Keep the molecule records. Use simple summaries for the first screen.** We measured how often fewer than half the readable positions in a 15-base stretch showed protection. In 39 human regions the average was **13.5%**. Mixing the marks across molecules while keeping every position total gives **6.0%**. Individual protection percentages miss much of this less common group.

![Four illustrative molecules can have identical per-position counts and different numbers of low labels. Separately, the low group averages 13.5 percent on measured human molecules and 6.0 percent after mixing.](marks.svg)

The upper example is invented. The lower comparison uses actual [GM12878 Fiber-seq data](../fiber/DATA.md). The shuffled value is an exact expectation under independent column permutations, calculated without randomly shuffling anything. We kept the two DNA versions and two read orientations separate. [How we averaged](PROXY_PLAN.md)

**What this means biologically.** Calls along a DNA segment often occur together on the same molecule. This can change the size of a group a scientist might want to study. A low label could reflect accessible DNA, differences in labeling, cell states or other effects. Neither label identifies the protein present. The regions were selected near pooled accessible peaks. The percentage is specific to the rule and these samples.

## Did reading a whole stretch reveal additional DNA differences?

**No additional regions passed this screen.** In 236 other regions we chose the strongest apparent difference in a small sample, then applied the frozen rule to separate molecules. The alternative and reference sequences occur naturally. Nothing was edited. These 236 comparisons used measurements only.

| Rule | Average early change | Average check change | Regions flagged |
| --- | ---: | ---: | ---: |
| One position | 43.5 | 1.57 to 1.68 | 3 |
| Up to two positions | 63.2 | 0.86 to 1.06 | 3 |
| 15 bases | 38.1 | 1.48 to 1.56 | 1 |
| 147 bases | 14.1 | 0.57 to 0.59 | 0 |
| 15 bases with accessible flanks | 23.4 | 1.09 to 1.22 | 0 |
| Number of protected positions in the window | 27.9 | 1.07 to 1.86 | 0 |
| Any increasing rule | 99.9 | 0.09 to 0.33 | 0 |

Numbers are percentage points in the direction chosen early. Intervals allow both outcomes for every missing call. The later changes can be negative in individual regions. A flag requires evidence across both orientations and adjustment over all 1,652 choices. Seven flags fell in just three regions. **An increasing rule can gain positive labels when more positions become protected, but cannot lose them.** The most flexible such rule nearly separated the DNA versions at first and did very little on other molecules.

The main comparison was the 15-base rule against one position. The conservative difference on this sample ranged from −0.20 to −0.01 points. The descriptive chromosome resampling interval spans **−1.54 to +1.33 points**. This comparison cannot establish that the two methods perform equally well. In 191 of 236 regions several 15-base starts tied for the early lead. Different starts sometimes included the same positions. [Scores](results/field.csv) · [Summary](results/summary.csv) · [Comparisons](results/comparisons.csv) · [Selection rules](PLAN.md)

### Why a strong result can be redundant

In **14-11**, a stretch counted as high when at least two of four positions were protected. Its high group grew from 8 of 31 to 29 of 31 molecules. If you knew the call at +43 you would assign the same label on 61 of those 62 molecules. So this was a large difference and an almost perfect copy of one position.

![Reading position +43 and reading the four-site stretch disagree on just one reference molecule.](anchor.svg)

### When the full molecule changes the conclusion

Suppose a lab kept every position total and discarded which marks were on the same molecule. We can calculate the exact range of stretch counts by arranging the same marks in every feasible way.

![The same 14-11 counts still force an increase of at least 44.2 points. In 7-14 the observed change is minus 38 points but the position totals alone also permit a positive change.](rangeplot.svg)

In **7-14**, a molecule needed three protected positions out of five. The high count fell from 42 of 51 molecules to 22 of 48. The graph weights the two read orientations equally, which explains the small difference from subtracting the pooled percentages. The 15-base result had an adjusted p of 0.15. The **single position** passed the screen. The sign ambiguity concerns what the averages hide, separate from the evidence for a population difference.

Among 236 early choices, 133 short labels still pointed in the predicted direction on later molecules even under adverse missing calls. For only **two** of them did the separate position counts alone force that direction. The ability to rearrange the marks is a fact about the summary. It cannot by itself establish that a DNA change altered the relationships between marks.

## Can SMFNet tell us where to look?

We used **existing one-pass SMFNet predictions for human DNA** on two separate sets of 44 and 39 regions. The model gave a protection score at each target. Our first approximation treated these scores as independent to pick the 15-base span with the largest predicted change. We measured whether the high group changed in the predicted direction there and at a corresponding location across the variant.

| Choice | Regions | Change at chosen span | Advantage over opposite side |
| --- | ---: | ---: | ---: |
| Threshold with independence | 44 | 4.63 to 4.92 | 2.85 to 3.27 |
| Same rule | 39 | 1.83 to 1.96 | −0.16 to 0.07 |
| Mean predicted change | 44 | 5.47 to 5.56 | 3.58 to 3.79 |
| Same rule | 39 | 2.26 to 2.30 | 1.09 to 1.21 |

These are descriptive averages in percentage points, with missing calls allowed. Different sequence contexts remain on the two sides. The first ranking rule lost its clear advantage in the additional panel. The simpler rule remains interesting. All regions in both panels have been used for earlier analyses. Neither result validates a screening algorithm on unseen experiments. [Locations](results/locations.csv) · [All choices and controls](results/forecast.csv)

### What survived a stricter test?

We checked each selected 15-base pattern twice, once after matching molecules at the strongest position inside the span and once after allowing individual changes at **every** position. The second test can detect a particular excess of high molecules beyond an additive change in the log odds of version membership. Its shared baseline can already contain strong associations between marks. It does not assume independent protection.

* No individual region passed either follow-up after adjusting for 638 tests. Only **31 of 319** regions could have passed the all-position test at the observed complete-row margins. In 14-11 the answer was completely fixed once we kept all position totals and pooled molecule patterns.
* Across the initial 44 regions the short label carried a directional signal within groups defined by one position. The worst one-sided p over every completion of missing marks was 0.0016. In the additional 39 regions it was 0.38. None of the three panels showed a clear signal after accounting for all positions.
* The analysis includes 30,985 check molecules. Of these, 123 lacked at least one call in the nominated span. We checked every possible completion. These conclusions are unchanged.

[Plan](LINK_PLAN.md) · [Individual tests](results/residuals.csv) · [Panel tests and testability](results/panels.csv) · [Conditional model and assumptions](METHODS.md#what-would-count-as-extra-evidence)

## Why the shortcut can miss a group

The two forecast panels also let us test **every eligible stretch** and diagnose the calculation. In the 39 additional regions, the measured low group averaged 13.44–13.48%. It fell to 6.02–6.05% after shuffling the measured marks. Starting from the model's individual scores and imposing the same independence assumption gave 4.63%. In this comparison much of the discrepancy arises even when we start with the correct measured position counts.

Next we let marks on a molecule share a random percentile some of the time. We learned one mixing weight per scale on the 44 initial regions. Every single-position probability remains the same. We compared the forecasts across 35,501 short and 26,013 long placements in the 39 additional regions. Each region has equal weight. Overlapping spans share information.

| 15-base forecast | Error in how common the high group is | Error in change between versions |
| --- | ---: | ---: |
| Independent positions | 13.62 | 6.09 |
| Mix shared and independent marks | 8.47 | 6.00 |
| Linear adjustment to the mean score | 8.57 | 6.01 |
| Predict the training average and zero change | 15.97 | 6.23 |

Root mean squared errors are in percentage points. The midpoint of the possible labels is used for display. Comparisons allow all missing labels. **The improvement in frequency prediction does not carry over at the same scale to predicting changes.** The simple adjusted mean came close for frequencies, and the advantage over it reversed under a chromosome deletion. In 147-base stretches even a forecast of zero difference did slightly better on average than the mixture. No forecast cleared all [decision checks](PROXY_PLAN.md). This evaluates shortcuts from position scores. It leaves the accuracy of full SMFNet samples open.

[Measured gaps](results/gaps.csv) · [Weights](results/coefficients.csv) · [All controls](results/performance.csv) · [Region errors](results/losses.csv)

## Try it without a browser

```sh
python3 -S review.py patches
python3 -S review.py patches links
python3 -S review.py patches 14-11
python3 -S review.py patches 7-14
python3 -S review.py patches model
python3 -S -m footprint_atlas patch --demo --witness
```

Use any study code from the [236 measured regions](results/field.csv) or [83 profile regions](results/forecast.csv). All were measured in one cell line in one study. The natural DNA comparisons cannot establish causality or validate the [simulated mouse mutations](../ordering/README.md).
