# What repeated, and what could still be missed?

[Quick review](README.md) · [All edits](results/primary.csv) · [Confidence calculations](METHODS.md) · [Reproduce](USAGE.md)

## 1. Looking for hidden changes

A large change here means at least ten percentage points of agreement between two calls on a molecule. A quiet site changes by at most five points. We chose these working thresholds before this screen. They do not establish biological importance. [Plan](PLAN.md) · [Counts by panel and annotation](results/summary.csv)

| Search in 790 simulated edits | Both sites quiet | Every retained site quiet |
| --- | ---: | ---: |
| Any pair in the first 64 draws | 168 | 7 |
| Any pair in the next 128 draws | 75 | 1 |
| Same pair and direction in both samples | 5 | **0** |
| Same pair and direction in all three 64-draw batches | 1 | **0** |
| Pair picked on the first 64, passing on the next 128 in the chosen direction | 0 | **0** |

Counts are edits, even when several pairs qualify. Each row answers a separate question. The first four rows allow us to search millions of combinations after seeing the values. The last row fixes one choice per edit before scoring. The R series had 439 single and 40 double edits, W had 303 single and eight double edits. The five repeating cases were W singles, across five windows. Their [six links](networks/links.csv) changed all four cells in the expected directions. No case passed the whole-profile rule.

**The early favorite failed.** For W78-G597T the pilot chose sites 621 and 986. Agreement fell 12.5 points. The largest single-site shift was 4.7 points. In the next 128 draws the agreement change shrank to −4.7 points and protection at 621 rose by 13.3 points. The one window with quiet sites and a large pair change in the 128-draw check was W42-C1443G. Neither of its two candidate pairs met the early requirement. [All choices](results/chosen.csv.gz) · [Retrospective cases](results/exceptions.csv)

The W17 pairs shown in the [network example](README.md#why-two-links-can-tell-the-same-story) have a shared endpoint and almost identical other endpoints. Replacing position 1068 by 1071 can change agreement with 1115 only when those two neighboring calls differ. That happened once per 128 predicted draws in each version. Thus the two agreement **changes** can differ by at most 2/128, or 1.56 points, on these data. The two links are highly redundant.

**Whole-read check.** A nonlinear rule learned on the first 64 draws looked at the complete binary vector. Its rate of predicting the edited version was at least ten points higher on edited draws in 89 checks. In all 89, a single site also moved by more than five points. A corrected lower bound on the rule's shift exceeded ten points in 32 edits. This rule can pick up many small changes, and can miss higher-order changes. [Classifier results](results/classifier.csv)

## 2. How much does the negative result mean?

The original confidence test was too conservative to succeed at 128 draws. We found this after locking the design. The zero in the table above is an observation about the frequencies themselves. It does not depend on passing that test. The [separate power analysis](METHODS.md#how-much-can-even-an-ideal-test-do) gives a more fundamental limitation. In a specified favorable case with a true 20-point switch and stable individual frequencies, **even with the right pair supplied**, the chance of establishing all requirements at the 5% error level is at most 31.1% with 128 paired draws. Other effects and assumptions can have different limits.

Using [simultaneous 95% limits](results/limits.csv) on the fixed panel under the draw assumptions, we could individually rule out a hidden change of at least the indicated size for the following numbers of edits.

| Agreement change | Ruled out by pair limit | Ruled out because a site moved more than 5 points | Total ruled out |
| --- | ---: | ---: | ---: |
| 10 points | 9 | 32 | **41** |
| 15 points | 385 | 32 | **417** |
| 20 points | 619 | 32 | **651** |
| 25 points | 671 | 32 | **703** |

The columns happen to be disjoint here. The remaining edits are unresolved. A [separate exploratory bound](results/count.csv) gives at most **544** qualifying edits at the 10-point threshold with 95% confidence under the same simulator assumptions. It does not say which ones or suggest that this many are present. The bound on *any* event of the whole vector could exclude a 20-point change in only 36 edits. Allowing arbitrary dependence inside each seed block made that bound uninformative.

## 3. Can we spend less on a first pass?

For this question we **allow individual site changes**. A flag requires the same pair to shift by at least ten points in the same direction in both later batches of 64. There were 118 flagged edits in 37 windows, including 96 single edits and 22 doubles. This is a deliberately sensitive target for triage. A pair's agreement can change solely because one site's frequency moved.

| First 64 draws per version | Edits kept | Later flags kept |
| --- | ---: | ---: |
| Absolute change of whole-window average above 5 points | 12 | 12 / 118 |
| Largest individual change above 5 points | 287 | 117 / 118 |
| Also keep a pair change of at least 10 points | 294 | 118 / 118 |
| Add a random 10% audit of the remaining 496 | 344 | 118 / 118 |

The added pair rule retained W78-G597T through positions 621 and 986. The later flag was at **583 and 712**. Finding an edit is easier than identifying the right pair. Swapping which 64-draw batch came first gave 121 and 122 later flags. The combined screen kept them all in both rotations. These are overlapping sensitivity checks. [Stability](results/stability.csv) · [All pilot decisions](results/triage.csv) · [First-pass follow-up](FOLLOWUP.md)

**Fairer comparison.** Each method below gets 287 slots. Changing just how we average over sites matters. Measuring the size of each change before averaging prevents cancellation.

| Early ranking | Later flags kept | Range from ties |
| --- | ---: | ---: |
| Absolute change of window average | 110 | 110 |
| Largest absolute site change | 117 | 117 |
| Average absolute site change | 118 | 118 |
| Root mean square site change | 118 | 118 |
| Largest absolute pair change | 118 | 115–118 |
| CTCF motif score times score loss | 76 | 69–118 |
| Random choice, expected | 42.9 | — |

The motif score uses no model draws and has many tied zeros. A fixed rule requiring the original CTCF score to reach 12 bits and drop by at least three flagged 77 edits, 57 of which had a repeating pair shift. Four edits could not be scored. The panel is enriched for these motifs. At a tight 79-edit budget, ranking by the largest site change and the largest pair change each kept 79 of the 118 flags. We see no decisive advantage for pair ranking on this archive. [Matched budgets, costs and subgroup results](results/budget.csv) · [Design](BUDGET.md)

The combined screen plus audit would require **112,128** model draws versus **172,800** if all 900 sequences received 192. This is a projected 35.1% reduction with reuse of WT across edits. All these draws already existed. Processing time, GPU time and accuracy on a different panel are separate questions.

## 4. How reliable are the flags?

**Stress tests.** Swapping the original and edited labels at random within matched draws gave a median of 66 flagged edits across 199 runs. Swapping whole 16-draw blocks gave 72. The original 118 exceeded both simulated ranges. The very same search can select many noisy shifts. The swaps need not represent a true exchangeable null, so subtracting 66 or 72 would give an unjustified estimate of real effects. [All reversals](results/noise.csv)

**Planted changes.** In 1,024 artificial cases with a 20-point shift, unchanged site probabilities and strong sharing of randomness, ranking by the early pair score picked the right pair in all 1,024. The early 5-point site filter alone kept just 321 edits. The combined rule kept 1,006. The correct pair passed the full-profile point criteria in both stages in 608 cases. When 10% of edited draws used independent randomness, only 82 cases met those criteria even when the pair was supplied. With fully independent draws, every edit triggered the site screen even under a zero shift. These controls explain the audit option and why one should check seed alignment before using the thresholds. [Controls](results/controls.csv)

**Additional predictions.** Of the 118 later flags, 44 had deeper sampling. The strongest qualifying pair on the later halves repeated a shift of at least ten points in 22 of those 44. Twenty-five cleared a corrected directional test against zero. Ten cleared a stricter lower confidence limit above ten points. Those ten all came from R01. The additional samples were selected in earlier work, so this does not estimate replication in the remaining edits. [Coordinates, counts and tests](results/diagnosis.csv)

![In R01, on 832 additional draws per version, 236 original and 609 edited predictions had matching calls at sites 882 and 916.](../docs/agreement-R01.svg)

The G922A edit reduces the score of a CTCF sequence match at 913–931 from 21.5 to 14.2 bits. Position 916 lies inside that match, and 882 lies outside. Reduced protection inside and increased protection nearby are compatible with a change in local protein occupancy. This explanation is only a hypothesis. Altered nucleosome placement, other factors, training correlations or the sequence dependence of the assay can also change these readings. The model has no measured edited molecules here. On the original DNA, 30 of 110 complete observations agree, close to 236 of 832 predictions. The 36 original molecules missing at least one call widen the possible agreement frequency to 20.5–45.2%.

## 5. What survives a wider buffer?

All ten strongest links had an endpoint within ten bases of the edit. We then [specified a sensitivity test](DISTANCE.md) that chose coordinates again after excluding larger neighborhoods. Values in the final column include an additional adjustment for all five settings.

| Exclude through | Flags across 790 | Same exact winning pair as at 5 bases | Pairs checked at extra depth | Repeat at extra depth | Lower limit above 10 points |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5 bases | 118 | 118 | 44 | 22 | 10 |
| 10 bases | 115 | 86 | 44 | 21 | 9 |
| 15 bases | 111 | 76 | 42 | 20 | 5 |
| 25 bases | 102 | 56 | 38 | 22 | 5 |
| 50 bases | 81 | 13 | 29 | 11 | 3 |

Three of the original ten edits still cleared the stricter criterion using **different pairs** outside 50 bases. For example, at R01-G922C, positions 800 and 1086 agreed in 613/832 original and 434/832 edited predictions. Their individual protection rates also fell by 13.3 and 9.9 points. This shows that the predicted difference extends beyond the edit neighborhood. The data do not show communication between the two positions. [Summary](results/guards.csv) · [Coordinates and measured support](results/distance.csv.gz)

The hidden-change search stayed at zero at each distance. Grouping sites into 64-base intervals at three thresholds and 128-base intervals at one threshold gave the same negative result. Only the 128-base grouping gave a repeating link with two quiet endpoints, in one edit. Grouping can erase a local difference. [Alternative annotations](results/cuts.csv.gz)

## 6. Do predicted relationships add information?

To isolate association, we compared forecasts with **identical per-site probabilities** on the edited sequence. These all use model draws from both sequence versions. We estimated the pair relationship from original draws alone, directly from edited draws, or by fitting one relationship to both. We scored agreement on extra edited draws for 406,481 edit–pair combinations across 102 edits in nine windows. We weighted each region equally.

| Relationship used in the forecast | Mean squared error in squared percentage points |
| --- | ---: |
| Original only | 16.68 |
| Edited only | 15.83 |
| Shared, fitted to both versions | 15.51 |
| Halfway between original and edited forecasts | 15.58 |

The direct edited relationship improved on the original-only forecast in seven windows. Most of that improvement came from R01. The shared fit beat the direct edited fit in **eight of nine**. Excluding any one region left the shared fit ahead on average. The outcome held for pairs at least 50 bases apart and for single substitutions alone. The selected-pair subset had observations in just four windows and was unstable. None of the 44 selected pairs rejected a constant odds ratio in our stringent corrected test. Limited power, selection and noise could all contribute.

**Interpretation.** Learning a separate relationship for every edit can cost more precision than it buys at this depth. Keep the joint patterns for inspection, benchmark against the pooled fit and avoid claiming an edit-specific biological interaction on this evidence. [Per-window comparisons](results/forecast_summary.csv) · [Scores](results/forecasts.csv) · [Design](ASSOCIATION.md)

All sampling limits on this page condition on the saved model, a fixed analysis, independent paired simulation draws and correct sampling labels. Earlier selection and repeated analyses make these exploratory. The model's accuracy in cells is a separate source of uncertainty.
