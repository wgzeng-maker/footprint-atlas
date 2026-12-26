# Testing changes in pairing

[Short review](README.md) · [Study plan](PLAN.md) · [Matched comparison](MATCHED.md) · [Screen](SCREEN.md) · [Longer menus](DENSE.md) · [Selection bias](INVENTORY.md) · [Results](results)

## What the links mean

For two positions on one molecule let 0 mean accessible and 1 protected. Using the probabilities of 00, 01, 10 and 11, define

$$T=p_{00}p_{11},\quad U=p_{01}p_{10},\quad V=T+U,\quad Q=T/V.$$

Draw two molecules independently and keep comparisons that differ at both positions. The two protected marks land together with probability $Q$. It is undefined at $V=0$. Its odds are the cross-product odds ratio when both products are positive. This is a conditional statistic of the two-site distribution. Ordinary agreement is $p_{00}+p_{11}$.

**Why use two measures?** If both sites are independent and their protection frequencies both move from 50% to 75%, agreement on a single molecule rises from 50% to 62.5%. Pairing remains 50%. A change in $Q$ requires a change in this aspect of the joint table. It can still result from a different mix of molecules. The [counterexample](test_compare.py) keeps two sites independent within each of two contexts, varies only the frequency of the contexts and changes the pooled odds. A network edge cannot by itself prove molecular contact, binding by a named protein, a mechanism or an order in time.

## Data and calculation

[Archive history, selection, coordinates and seed policy](../hidden/DATA.md) · [Compressed predictions](../variants/draws.csv.gz) · [Original experimental calls](../footprint_atlas/mouse.csv.gz)

* The primary set contains 303 single substitutions from W00–W99, selected regions on mouse chromosomes 8 and 16. We use all pairs separated by at least 50 bases after excluding positions within five bases of the edit. There are 989,374 edit-specific pairs. On the initial division 981,871 had a positive estimated weight. The screen reuses positions, original draws and experimental molecules.
* In the main comparison the first 64 draws (A) predict the change, the next 64 (B) and final 64 (C) estimate it. A 16-draw seed block is the unit of independence assumed by the calculation. Corresponding blocks for original and edited DNA may be dependent. Identical seeds do not track a molecule across conditions. We assume the blocks are identically distributed for each version and independent between seed numbers. These assumptions about a pseudorandom sampler could fail. No result corrects an inaccurate checkpoint.
* The selective [additional archive](../hidden/extra.csv.gz) contributes the first 192 **additional** draws for 101 edits from nine R regions. One edit is a double. R02-C1393A has only 64 additional draws and is omitted. The other 688 archive edits have no additional draws. They remain in the full screen. R windows reuse seed numbers, so the R checks are descriptive. The original R00/R01 runs include some different numerical implementations for their first 48 draws. The later batches come from one implementation throughout.
* Other comparisons include W doubles, initial R draws, shorter distances and original coverage. All R singles and doubles remain inspectable. The matched comparison reuses the same 192 W draws with a different split. These panels were previously explored. None represents prospective data collection.

**Avoid estimating signal by squaring noise.** With $w$ for original and $a$ for alternative, put $D=T_a U_w-U_a T_w$ and $H=V_aV_w$. Then $D=H(Q_a-Q_w)$ where defined. For each product assign the four factors to four different blocks, multiply empirical proportions, and average the 24 possible orders. Within-block independence is unnecessary for the expectation of this product. Use separate batches B and C for the two copies of each estimate. The expected values of their products are $D^2$ and $H^2$. Their ratio after pooling estimates

$$10^4\,\frac{\mathrm{mean}(D^2)}{\mathrm{mean}(H^2)}.$$

This is the **weighted mean squared change in pairing**, in squared percentage points. It favors pairs that often supply informative comparisons in both versions. Pairs with poor support carry very little weight. If a site becomes constant after a mutation, the association statistic may be undefined exactly when the site change is large. Keep the [site and group maps](../docs/windows.md) alongside this check.

Average over pairs within each edit, edits within each window and then windows, taking the ratio last. This gives equal weight at each level **before** weighting by $H^2$. The numerator and denominator have unbiased estimators under the assumptions on fixed inputs. Their ratio is generally biased at finite depth. Negative estimates of a nonnegative parameter can occur. We retain the signed estimate and report the root only for a positive estimate. No individual effect is certified.

**More efficient use of the same 128 predictions.** The primary forecast study follows the fixed B/C split. In the software we use the average over all 35 unordered divisions of the eight held-out blocks, equivalent to all 40,320 permutations. These estimates have the same targets for a fixed grid. Under exchangeability, averaging reduces or leaves unchanged the variance of each component by conditioning on the unordered blocks. It does not create new data. The 35 values overlap and their range is a sensitivity check. [All divisions](results/order.csv) · [Integer verification](test_effects.py)

## Can we predict the change?

For a frozen pilot forecast $f$, estimate gain over a forecast of zero using

$$f(D_BH_C+D_CH_B)-f^2H_BH_C.$$

Its conditional expectation given the predictor is $D^2-(D-fH)^2$. Divide the pooled estimate by the pooled estimate of $H^2$ and multiply by 10,000. The [first plan](PLAN.md) defines the feature blocks, support, fitting and reporting rules. The direct estimate adds half a count per cell. Only the raw forecast and model features use smoothing. Fits are trained on W singles on the other chromosome. We keep the adjustment between zero and one and the predictions between −1 and 1. Each descriptive interval resamples whole windows within chromosome 10,000 times, seed 453752, with the fitted coefficients fixed. These intervals omit fit uncertainty, previous selection, shared model biases and measurement error.

The W squared signal was **4.940** (descriptive 95% range 2.886 to 7.465), equivalent to a 2.22 point root mean square shift (1.70 to 2.73). Requiring at least 20 original reads with both calls and at least one informative comparison gave 4.925. This mask describes the opportunity to learn from the original DNA. It cannot validate how the edited sequence behaves.

| Pilot forecast | Gain over zero | Estimated remaining squared loss | W windows improved |
| --- | ---: | ---: | ---: |
| Zero change | 0 | 4.940 | — |
| Direct smoothed shift | −24.802 | 29.742 | 0 |
| Multiply direct shift by 0.129 or 0.150 | 0.623 | 4.317 | 28 |
| Site frequency changes and spatial context | 1.023 | 3.917 | 39 |
| Same plus original pairing | 1.024 | 3.915 | 41 |
| Same plus pilot shift in pairing | 1.523 | 3.416 | 28 |

The full fit gained **0.499** over sites plus original pairing (0.189 to 0.859) but won in only 35 windows. Omitting the ten largest positive contributors reduced that gain to 0.012. Symmetrically trimming ten at each end gave 0.096. For the 27 substitutions meeting the earlier CTCF rule the increment was +6.416. For 272 scored substitutions failing the rule it was −0.045. Four lacked sufficient reference context. The association fit lost 0.056 on average to the nested comparison in the additional R draws (−0.055 on singles). The raw pilot and the full fit both lost to zero when extrapolated to pairs closer than 50 bases. The full fit lost 26.086 squared points on those close pairs. This fit is a research comparison only.

[Results by contrast](results/outcome.csv) · [Coefficients](results/fits.csv) · [Influence](results/concentration.csv) · [Historical edit roles](results/roles.csv)

## How were links chosen?

The original study takes the largest absolute pilot $D_A$ per edit. This ranks a change by both its magnitude and the support in the two tables. Ties use position order. Pool the absolute $D_A/H_A$ using later weights $H_BH_C$. For the later value use the original sign times $(D_BH_C+D_CH_B)/2$ in the numerator. Keep edit weights within each window. The W values were **19.27 and 2.34 points**. The later signs matched for 161, reversed for 130 and tied for 12. Two selections did not have sufficient original coverage. The extra R panel gave 22.50 points initially and −0.62 in the original direction on later draws. The largest original estimates are affected by selecting extremes from many noisy pairs.

The display continues through the same pilot ranking, skipping reused endpoints and contrasts of zero until five highlights have been found or candidates run out. This rule chooses 3,946 links across 790 edits. It makes no use of later shifts or measured counts. In the 1,512 W single-edit highlights, 317 had both later shifts in the pilot direction, 216 had both opposite, 524 had opposite signs between checks and 455 included a tie. A tie is a zero estimate for a batch. A missing or unsupported estimate has a separate unresolved label. Repetition is neither an individual significance test nor a false discovery rate estimate.

[First selections](results/choices.csv) · [Weighted results](results/leaders.csv) · [All displayed links](results/highlights.csv) · [Full edit index](results/panel.csv)

## Which mutations could we compare?

The [assignment sheet](design.csv) includes 68 central CTCF and 49 paired-motif regions. Twenty-five windows occur in both panels. There are 283 roles and 279 distinct edits. Four have two roles. The other 24 W singles are from eight earlier pilot regions. The table projects the original substitution design into W labels and contains zero-based offsets, motif names and strands, score losses, the four historical target positions and their context flag. [Extraction](design.py) checks the three source manifests by digest if available. All reruns use the provided assignment sheet.

We verified the scores and eligibility from the [cropped reference](../visibility/DATA.md) and [seven JASPAR matrices](../NOTICE.md). Use a pseudocount of 0.5 per base, equal background frequencies and sum log base two odds at the recorded match. A is the allowed substitution with the largest positive score loss. The paired design also supplies a B edit at its second match. Among ties take the greatest tuple of loss, position and alternative base. The outside change is the first eligible occurrence of the same substitution from 100 to 41 bases upstream of the A match start. The crop verifies every lead assignment and 113 full upstream search intervals. We verified all 117 upstream choices with the [full reference](../docs/reproduce.md#changes-in-pairing).

Across **164 distinct placements** in 92 windows, 4,355 of 7,239 substitution opportunities retained every readout. There were 1,696 additions only, 1,041 losses only, and 147 both. Repeated placements use a single entry here. A nucleotide in two different motif placements can contribute twice. All 636 opportunities at directly readable cytosines were excluded. For 64 placements every maximal loss was excluded. The penalty in maximal loss averaged 0.49 bits with median zero. These score differences have no direct conversion to changes in accessibility. [Opportunity totals](results/opportunities.csv) · [Placement records](results/inventory.csv)

### Applying the same edit upstream

The [matched design](MATCHED.md) uses the same set of readouts and a common support weight $V_w^2V_a^2V_o^2$ for original, A and outside. We divide each version into two halves of 96 draws and assign factors to all 720 permutations of six blocks within each half. [The direct check](test_matched.py) tests both alternative orderings and individual products. This analysis uses all predictions for estimation after the design was fixed. It does not evaluate selection on the same data.

| Regions | Guard around both changes | Pairs | Motif minus upstream squared change | Descriptive 95% interval |
| --- | ---: | ---: | ---: | ---: |
| 61 central | 5 bases | 173,378 | +5.82 | 0.54 to 12.26 |
| 61 central | 25 bases | 144,190 | +5.01 | 1.00 to 10.14 |
| 61 central | 50 bases | 111,761 | +2.02 | 0.31 to 4.30 |
| 40 paired | 5 bases | 122,264 | +0.80 | −0.01 to 1.70 |

The five-base guard removes 99 of 4,743 positions in the primary comparison. We omit comparisons affecting any three-base context of the four original calls. Including those seven central and nine paired comparisons gives differences of +5.40 and +1.47 respectively. The paired result changes direction between chromosomes with these cases included. Removing windows shared between designs makes the central estimate less precise (37 windows, +4.93 with range −1.76 to 12.81). Restricting to pairs with sufficient original calls gives +5.81 in the 61 central regions. All these comparisons depend on the same selected inputs.

The five largest positive contributions account for 95.8% of the **net** difference and 76.8% of all positive contributions. Removing the largest ten flips the sign. Symmetrically trimming the six largest and six smallest yields +1.42. Trimming after seeing the results diagnoses concentration. The untrimmed result remains the primary analysis. An upstream change may matter too. Neither the magnitude nor the spatial extent identifies a molecular mechanism. [All checks](results/matched.csv) · [Individual regions](results/matched_regions.csv)

## Which screen is worth using?

[First comparison](SCREEN.md) · [Tie and cost checks](results/challenge.csv) · [Larger menus](DENSE.md) · [Per-region breakdown](results/dense_regions.csv)

The first budget was one edit per W region. Score individual sites by the average absolute change in protection frequency, pairs by mean absolute $D_A$, and the motif by the best original CTCF match overlapping the edit. The initial comparison uses the edit-specific guard. For ties we also use expected sums under uniform tie breaking. We evaluate a score’s change in expected numerator and the ratio of expected totals. Retained share divides the sum of selected contributions, keeping the original reciprocal edit counts within each window, by the sum of all contributions with those weights. This estimates a share of **weighted squared model change**. It can exceed one if omitted contributions are estimated to be negative. We suppress the share for a nonpositive overall estimate.

* The original motif score alone retains 69.2% of estimated W signal. A 64-draw site pilot retains 71.4%. Their difference in weighted mean squared changes is +0.47 with range −0.02 to +1.06. Product of positive original score and positive loss retains 62.5%. The binary CTCF rule tied for first in 89 of 100 windows.
* Pair screening retains 70.7%. There is no clear advantage over sites. Moving the pilot to a different 64 draws changes many individual decisions. With 16 pilot predictions, the list of tied winners included the 64-draw choice in 79 of 100 regions. Similar aggregate results do not establish equivalence of rankings.
* With 303 variants and 100 reusable originals, 64 pilot draws plus 128 further draws for 100 edits and their originals cost 51,392 draws. A 16-draw pilot costs 32,048 including the same follow-up. Taking 128 draws on all versions costs 51,584. The latter estimates the preset panel signal. It does not supply extra independent pilot samples to select a pair and evaluate it.
* Requiring the same positions across **all** choices in each W window and averaging over all 35 validation divisions yields squared changes of 9.88 for sites, 9.98 for pairs, 9.50 for original motif score and 4.95 for uniform selection. This small rank reversal is another reason to avoid claiming a winner.
* For the top tenth of R singles per region (48 of 439), using the common grid and site ranking gives 5.13 squared points over all divisions. Omitting R01 gives 0.59, with a range of −0.49 to +1.74 over divisions. Removing R00 as well gives 0.18. The motif product gives 4.88 on all ten regions. None of these exploratory gains establishes general performance on new DNA.

## Files and units

`edits.csv` and `windows.csv` multiply mean numerators, weights and gains by $10^8$ for precision. The same factor applies to numerator and weight columns in the screen, challenge, order, roles and panel tables. `matched_regions.csv` multiplies the two mean squared components and their common weight by $10^{12}$. Scales cancel before converting the ratio to squared points. `choices.csv` gives unscaled quantities rounded to ten places. `highlights.csv` preserves exact integers for every displayed link. The [application guide](../footprint_atlas/USAGE.md#check-changes-in-pairing) explains the ledger fields. All controls and estimates refer to these particular saved predictions.
