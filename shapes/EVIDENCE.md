# What the study establishes

[Plain-language walkthrough](README.md) · [Methods](METHODS.md) · [Saved counts](results) · [Independent checks](../docs/reproduce.md#changes-inside-groups)

All mutation results are retrospective analyses of saved SMFNet predictions. This study adds no new experimental treatments. The original molecules, the simulated edits and the separate hybrid mouse experiment answer different questions.

## How far can we compress a window?

Suppose two fixed populations of molecules explain all responses to the edits in one window. Each edit changes only the mixing proportion. Every measurable property must then move along the **same line** across versions. This gives a way to disprove that compression without naming the populations. A line can have many biological explanations. [Proof, limits of the converse and tests](METHODS.md)

We kept all comparable positions more than five bases from **every** single substitution in the window. We used the first 64 predictions per sequence to learn directions across DNA versions, then estimated the changes on 128 other predictions. A direction learned from single-site frequencies can be tested on every subset size at once using a weighted comparison of whole patterns. The measure gives much greater weight to any particular low-order subset than to a particular high-order subset. The method leaves rare configurations weakly tested.

![Using only two edits per region makes one direction look more sufficient.](panels.svg)

* [Whole-pattern results](results/pooled.csv) put 98.9% of W's estimated weighted variation and 88.7% of R's along one direction per window. R01 alone supplies 77.8% of the R signal. Without R01 that fraction along one direction drops to 65.5%. Using a 49-base exclusion radius instead gives 98.9%, 78.7% and 56.8%, respectively.
* R has 37 to 57 single edits per region. Taking every possible two-edit subset of each R window gives [9,649 choices](results/thin.csv). The estimate rises to 97.0% on those smaller panels. Limited perturbation diversity can make the system look simple. These are signal fractions, never percentages of recovered molecules or accuracy on new edits.
* We tried [recognizing which of two stretches changed](STRETCHES.md), leaving out all edits of the tested base when learning the directions. [Balanced accuracy](results/stretch.csv) was 57.9% for the whole response, 58.0% using the response magnitude and 64.4% using just the substituted letters. Seven of ten windows favored the expected alignment, below the required eight. The smaller, selectively extended sample gave 67.5% accuracy. We did not adopt this grouping scheme.

### A direct contradiction at R02

The pilot selected positions 1435 and 1480. Each row below compares two **different single substitutions** in the same window. The table reports the second version minus the first. It does not describe sequential mutations.

| Compare versions | 1435 protected | 1480 protected | Evaluation draws per version |
|---|---:|---:|---:|
| A1392T vs A1455T | +20.31 points | +13.84 points | 448 |
| G1398C vs A1402T | +12.92 points | −4.06 points | 960 |

One comparison moves both averages up. The other moves one up and one down. Two fixed populations cannot give both results exactly. This contradiction is visible in averages alone. It neither requires a joint measurement nor counts biological states.

No window passed the [initial 128-row check](results/reversals.csv). Appending the available [follow-up draws](results/details.csv) gives an adjusted directional p of 0.00291 under independent simulation rows and 1 under independent 16-row blocks. The [depth correction](RESERVE.md) covers ten R windows and nine permitted choices of depth. Under the row assumptions the weakest change has a lower bound of just 0.38 points. A systematic difference between model and biology could easily matter at this scale. [All estimates and error bounds](results/reserve.csv)

## What do we learn from the single molecules?

The [direct screen](WITHIN.md) asks whether changing group sizes alone would predict a change in the wrong direction. Each of 742 single substitutions is compared with the original. All 4,925,228 ordered pairs across these comparisons are considered in the 64-row pilot. Of these, 156,625 meet the pilot filters. The orientation and best pair for each edit are frozen before inspecting the later draws. The output retains every edit, including those with no qualifying pair. One pair per edit answers a specific question. Other changes remain possible.

| [Outcome](results/within_panel.csv) | Initial 128 | Including available extensions |
|---|---:|---:|
| No pilot selection | 23 | 23 |
| At least one direction failed to repeat | 597 | 590 |
| All three directions repeated | 122 | 129 |
| Of those, sample averages allow fixed group responses | 58 | 58 |
| Passed the corrected row test and the sample check | 0 | 1 |
| Passed under the block assumption | 0 | 0 |

The last three rows narrow down the preceding rows. The only row candidate, R02-G1404T, has 3,520 evaluation draws. It received the deepest follow-up in a previous analysis. The other 100 extended single edits have 192 to 960 evaluation draws. Depth varies because of earlier choices. Treating the one candidate as the prevalence of this phenomenon would be misleading.

### What the edited pairing adds

For the selected example, X means 1435 protected and Y means 1480 protected. Both are offsets in the 2,048-base input. The central 1,024 bases contain 75 eligible sites. The common exclusion rule retains 73. [All selected counts](results/within.csv) · [All pilot choices](results/nominated.csv)

| Prediction | Neither | Y only | X only | Both |
|---|---:|---:|---:|---:|
| Original | 859 | 515 | 749 | 1,397 |
| Edited | 711 | 372 | 1,041 | 1,396 |

1. **Only the four separate frequencies.** Holding Y rates fixed at 84.5% when X is absent and 35.0% when X is present can reproduce the two overall Y frequencies as a probability model. The actual original joint table rules this story out. This compatibility of sample frequencies is uncertain at the population level.
2. **Add the original table.** Its conditional Y rates are 37.5% and 65.1%. At the edited X frequency, keeping them fixed predicts a 2.28 point increase. The actual 4.09 point decrease therefore requires a 6.37 point net reduction inside groups. Calculating this net term requires no edited pairs.
3. **Add the edited table.** Among edited draws with X present, 1,396 of 2,437 have Y too, giving 57.3%. The [extreme permitted counts](results/completions.csv) are 685 and 1,768. The edited joint table tells us which group rates rose or fell.

The [independent-row directional test](results/within.csv) gives an adjusted p of 1.93 × 10⁻¹². The more conservative seed-block test gives 1. The [separate conditional test](GROUPS.md) uses paired simulations and corrects for 742 edits, two groups and five possible lengths. Four [conditional declines](results/groups.csv) have a positive lower bound under row independence. None have one under block independence.

| Edit | Original group rate | Edited rate | Range using only edited totals | Lower bound on decline under row independence |
|---|---:|---:|---:|---:|
| R01-C917G | 49.5% | 34.6% | 12.9–45.6% | 1.51 points |
| R01-G922A | 49.5% | 33.4% | 14.5–40.8% | 1.63 points |
| R01-G922C | 49.5% | 33.9% | 16.2–40.5% | 2.05 points |
| R02-G1404T | 65.1% | 57.3% | 28.1–72.5% | 2.21 points |

Every row holds the original joint table fixed. The three R01 cases concern **accessible** calls at 687 within the group protected at 985. Their edited totals already force a decline. Only the last case permits either direction. The conditional test and directional screen ask different questions. A group rate can fall even if the original group and response were negatively associated.

[Preserving the original odds ratio](results/example.csv) predicts 58.6% for the last group. Neither a group-specific decline nor a change in overall agreement proves that the association itself changed. Crossed halves give two conditional p-values of 0.00287 and 0.723. Requiring both to agree leaves the change unresolved. In [27 disjoint slices of 128 draws](results/depth.csv) the three signs repeated 26 times, but none passed the adjusted directional threshold. The [power argument](GROUPS.md#how-demanding-is-the-block-assumption) gives an illustrative 9.1% ceiling for a uniformly corrected test of a 4.09 point mean change with this many blocks and unrestricted dependence inside blocks. It is not a power estimate for the actual sampler.

### Can the unedited molecules resolve the interpretation?

In R02, one measured original molecule out of 151 has all 73 calls, and 93 have both selected calls. Of those 93, 19 of 35 original molecules with X also have Y. Including all ways to complete the missing measurements gives **21.8% to 80.0%** in this group. These bounds address missing values only. The original positive association remains unresolved. The [pair-level discrepancy](results/original.csv) is at least 7.38 percentage points of total variation on these sample frequencies. Already 48 of 151 measured molecules have neither event, versus 859 of 3,520 predictions. A conditional test gives 0.027 before correction, 1 after the search correction. It does not establish model failure.

The [broader discrepancy screen](ORIGINAL.md) considered 353,707 W pairs and 33,911 R pairs. The largest apparent excess joint discrepancies did not persist on average on separate measured reads and separate draws. [Selection and later checks](results/discrepancy.csv)

The [archived CTCF motif score](../hidden/results/primary.csv) at R02 drops from 13.64 to 6.93 bits at the original match. A score is a sequence clue. It does not establish CTCF occupancy or explain the changed association. Neither this screen nor a larger number of draws can identify what happened to a specific protein over time.

## Does a separate forecast for each version pay off?

If the original and edited association differ only a little, the edited pairing may be hard to estimate from a small simulation. We fixed the two site totals in each check set and predicted the single missing count, the number with both events. A positive gain means the forecast gave that observed count a higher probability, on a log base-two scale. The forecasts assume independent rows conditional on the DNA. [Scoring rule and split](TRANSFER.md)

For each locked pair we compared the pairing estimated on edited DNA with two alternatives. One transfers the original association unchanged. The other averages the original and edited log odds to reduce sampling noise. One version may have many more protected marks than the other under **all three** forecasts.

| Predict a new edited batch | Regions | Gain over original, bits per pair count | Gain over shared | Reduction in absolute group-rate error vs original |
|---|---:|---:|---:|---:|
| W, 64 training draws | 100 | +0.07190 | −0.02923 | +0.164 points |
| R, 64 training draws | 10 | −0.01815 | −0.04506 | −0.035 points |
| R follow-up, 256 training draws | 9 | +0.04330 | +0.01019 | −0.143 points |
| R02-G1404T, 960 training draws | 1 | +0.07793 | +0.03553 | +0.249 points |

The first two rows average 70 overlapping divisions of the same 128 evaluation draws. Each uses four whole blocks to train, four to score. The third uses a separate 320 draws per version for 100 previously selected edits. Four of nine regions favored the matching forecast over the original and the sign of the average depended on which region was left out. The last row uses 40 separate 64-draw groups in a case chosen after earlier analyses. The results support keeping the raw tables, but do not justify assuming a separate estimate always wins. [Forecasts by edit](results/transfer_edits.csv) · [All directions, sample counts and deletion checks](results/transfer_model.csv)

## What did the measured fragments show?

The [B6 and CAST hybrid mouse data](../visibility/DATA.md#the-four-position-pilot) provide 2,645 fragments from two libraries across the same 66 regions. We used all six pairs among the four common readouts per region and the stored SMFNet probabilities for each allele. The question is which measurements go together **given the exact measured site counts**. This removes the value and the errors of predicting the site counts themselves. The model was trained for a different assay and the archived four-position query differs from sampling a whole window. These natural alleles may differ at multiple positions.

| Comparison, bits gained per measured pair table | Library CII | Library CI |
|---|---:|---:|
| Direct matching forecast over independent positions | +0.9265 | +1.6939 |
| Direct matching forecast over the opposite allele | −0.0002 | −0.0014 |
| Direct matching forecast over shared odds | −0.0004 | −0.0012 |
| Learned distance rule over a constant association | +0.2805 | +0.7485 |
| Add shared SMFNet pairing to distance | +0.0258 | +0.0560 |
| Also add the matching allele's deviation | −0.0004 | +0.0002 |

The first three rows use the supplied probabilities directly. The last three evaluate nested [rules trained on the other library and other chromosomes](SPACING.md). The descriptive 95% region bootstrap ranges for the shared prediction's increment are −0.0040 to +0.0567 and +0.0183 to +0.0955. For the allele-specific increment they are −0.0035 to +0.0026 and −0.0011 to +0.0016. The shared and allele-specific claims both fall short of the two-library decision rule. The percentages do not describe classification accuracy.

**Would this experiment distinguish the two forecasts if one were correct?** Even granting the exact proposed distributions and equally likely alternatives, the best guess from one overlap count at the observed totals succeeds on average only **50.52% of the time in CII and 50.72% in CI**, compared with 50% for guessing at random. This follows from the total variation distance between the two conditional count distributions. It is a model calculation per pair. It places no ceiling on a different experiment or an optimal analysis of many fragments together.

In a [separate comparison](results/contrast_scores.csv) we also fixed the pooled number of double calls across alleles. This removes a common pairing preference of any strength from the conditional law. Only **149 of 396** region-pair cases in CII and **223 of 396** in CI retained more than one possible allocation. Matching the predicted difference scored −0.00189 and −0.00107 bits relative to no difference. Both intervals include zero.

[Measured tables](results/transfer_measured.csv) · [Direct comparison](results/transfer_mouse.csv) · [Fitted rules](results/spacing_fits.csv) · [Held predictions](results/spacing_details.csv) · [Scores by chromosome and filter](results/spacing_scores.csv) · [Pooled controls](results/contrast_pairs.csv) · [Earlier four-site power analysis](../pairing/POWER.md)

## What is new here?

The [SMFNet authors](../reliability/PRIOR.md) already provide the model, assay masks, in silico perturbations and biological analyses of molecule patterns. Conditional rates, odds ratios and decompositions of changing group sizes are established tools. This project contributes a reproducible way to check **which claims need the joint predictions**, what the missing observations permit and whether the extra information helps on separate data. The paired conditional bound and weighted pattern comparison have proofs and implementation tests. We make no claim of priority for the mathematics or a new mechanism.

A discriminating biological test would require DNA versions with clearly different *predicted conditional relationships*, comparable assay positions and enough matched measurements to tell the proposed relationships apart. The original mouse demonstration and these two natural alleles cannot establish the predicted effect of a particular R02 mutation. Further model draws alone would reduce simulation error without resolving that gap.
