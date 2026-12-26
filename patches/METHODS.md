# Counting protected stretches

[Results in plain language](README.md) · [Selection](PLAN.md) · [Within-group plan](LINK_PLAN.md) · [Forecast plan](PROXY_PLAN.md) · [Reproduction](../docs/reproduce.md#protected-stretches)

## Samples and geometry

Reuse the exact [field split](../field/METHODS.md) and [profile caches](../fiber/DATA.md). Both use public human GM12878 Fiber-seq measurements near pooled FIRE peaks. These are previously studied windows with isolated heterozygous variants in a benchmark call set. Other differences can remain. Version assignment, read filtering and alignment can introduce artifacts. Orientation splits share biological material. No part of this analysis estimates a transition rate, a binding identity or a population-wide frequency for genomic DNA.

Each window spans the central 1,024 bases of a 2,048-base model input. Use common A/T positions at offsets −512 through −33 or +33 through +511. On the field panel require a usable mark on every pilot read. For model nominations use sequence eligibility alone. A call of 1 denotes protection inferred from the assay. A call of 0 denotes accessibility. A missing call cannot serve as either without a sensitivity calculation. An interval of width 15 means 15 **bases**, with at least three retained positions. The 147-base interval needs at least ten. No window crosses the exclusion zone. A window may contain long gaps. Coverage and the half threshold are analysis choices.

The panel of 236 uses 16 pilot molecules from each version, balanced over orientations. All 20,893 other reads enter the check. The two profile panels have 5,274 and 4,818 reads across 44 and 39 disjoint regions on chromosomes 1, 3 and 6. The input to selection is two single-pass, fully masked profiles per region. Convert the two sets of logits to probabilities by the logistic function. The profile panels have no pilot split. They were held out from checkpoint training, but observed repeatedly during development of this project.

## Learning and testing are separate

[Search](../footprint_atlas/patch_search.py) all single positions, pairs allowing either AND or OR, threshold counts, sliding placements and [increasing labels](../ordering/METHODS.md). The flanked event requires at least half the center positions protected and at least half the positions in **each** immediately adjacent span accessible. The latter reverses the success definition on those disjoint columns. The total-count and increasing families can use sites on both sides of the exclusion zone. The number of pairs includes singles, both-protected and either-protected choices, giving `m²` functions on `m` sites.

For each family freeze one event maximizing the absolute difference in pilot counts. Ties follow the [recorded order](PLAN.md). Use no check calls in selection. Multiply the alternative-minus-reference check difference by the pilot sign. Use sign zero for abstention. Average the two read orientations equally, then the regions equally. With unknown calls compute the least and greatest possible successes on each observed row. To minimize a signed contrast, minimize successes for the favored version and maximize them for the other. Reverse for the maximum. No reads are dropped for this comparison. Differences of interval endpoints for competing rules give conservative intervals since shared calls can couple their errors.

[All tied choices](../footprint_atlas/patch_ties.py) are evaluated separately. For the increasing family we solve two lexicographic minimum cuts with integer weights, following the [previous derivation](../ordering/METHODS.md). Scale check strata to a common denominator first. Each tied direction gets its own sign. The tie range describes uncertainty in the annotation choice. It cannot select the best-looking check result.

For each event test exchangeability of version labels within orientation. Given group sizes and total positives, the favored group's count has a hypergeometric law. Convolve the two integer histograms and use the inclusive upper tail. Adding a positive in the favored group increases the observed statistic by one. Couple the null assignments before and after by the same permutation. Its statistic increases by zero or one. Thus the tail cannot increase. Adding a positive in the other group cannot decrease the tail. This proves the extremal assignments also bound the exact p-value. Require both adverse orientation differences positive and the worst p at most `0.05 / 1652`. This correction covers the frozen screen only. The control on choosing among locations depends on pilot and check observations being independent under the tested null.

Resample the 18 field chromosomes 10,000 times with replacement using Python's `Random(61503)` in numeric chromosome order. Each draw retains the within-chromosome number of regions, so aggregate the sums and divide by the resampled number of regions. Report the 250th and 9,750th ordered values at adverse and favorable endpoints. These descriptive intervals omit repeat train/test splits, alternative thresholds, earlier analyses, selection of peak-associated regions and any systematic assay bias.

## What position totals alone force

Consider `n` binary rows with success totals `c[j]` on `m` columns. Let `t` be the number of rows meeting threshold `k`. The exact criterion is

```text
sum min(t, c[j])       >= t k
sum max(0, c[j] - t)   <= (n - t)(k - 1).
```

The first inequality counts how many successes can possibly be placed on the `t` qualifying rows. The second bounds the spillover onto the rest. To prove sufficiency, put `min(t,c[j])` successes from each column onto the first `t` rows, cycling continuously through rows as columns change. No column can hit a row twice. Every row total on that side differs by at most one from every other, so each reaches `k`. Cycle the remaining successes independently on the other rows. Each must fall below `k`. Empty groups need no assignments. This constructs actual integer witnesses.

Sort columns by decreasing totals. The first inequality holds exactly when `(k-j)t` is at most the sum after discarding the largest `j` counts for each `0 ≤ j < k`. Take the smallest of the integer upper bounds and `n`. Apply the same calculation to complementary counts with threshold `m-k+1` for the lower bound. Every integer in the interval is attainable. With missing calls, the lower endpoint uses all failures and the upper all successes. This calculation forgets which rows had missing calls, retaining only the column counts of successes and unknowns. It is a different experiment from completing the same rows. This is a finite application of classical bounds on sums of indicators. We make no priority claim.

For disjoint blocks required simultaneously, the largest possible intersection is the smallest block upper count. Align qualifying rows at the front. The smallest intersection is zero or `n` minus the sum of the largest failure counts, whichever is greater. Place block failures successively on a circle to cover as many distinct rows as possible. Permuting a whole block's rows preserves every column total in that block. These arguments require disjoint sets of columns.

[Implementation and compact witnesses](../footprint_atlas/patch_bounds.py) · [Exhaustive small examples](../tests/test_patch_bounds.py)

## What would count as extra evidence?

Use each nominated short label, retaining its sign. Analyze the 236 pilot choices and 83 independent-profile choices in their own panels. Choose the interior anchor by the greatest absolute single-position change in the same pilot or profile. Only this follow-up starts with rows complete in the span. Repeat over every binary completion of the incomplete rows. Missingness related to an unobserved biological variable can still bias the set of available molecules.

1. **Within anchor groups.** Within each orientation and each anchor value, fix the numbers of molecules on each version and the pooled number high. Under conditional exchangeability use the ordinary hypergeometric law, then convolve across groups. Since the anchor is part of the label, some answers can be fixed mechanically.
2. **All positions.** Denote complete binary words by `w`. Let `h[w]` count the pooled observations, and `x[w]` those on the version favored by the pilot or forecast. The conditional null allows `log(P_favored(w) / P_other(w)) = a + sum b[j] w[j]` on the shared support. The common baseline distribution can have arbitrary interactions. Fix the favored sample size, every favored site total, and `h`. In the joint multinomial likelihood the exponential tilt and common baseline are constant on this set. Thus the probability of an allocation `x` is proportional to `product choose(h[w], x[w])`. Sum these weights by the number above threshold on the favored version. A shared baseline with per-site shifts can already change the observed correlations. The test asks specifically about a residual threshold count, without testing every possible departure.

### Counting assignments

[The exact solver](../footprint_atlas/patch_law.py) visits distinct words with multiplicity `h`. For a word assigned `v` times to the favored version and `h-v` times to the other, multiply the suffix polynomial by `choose(h,v)` and shift it by `v` if that word qualifies. Memoize suffixes by remaining constraints. Include every individual column, a constant, complements and redundant signed column differences to reject impossible assignments early. For any such linear row `d` taking values −1, 0 or 1, its remaining budget is the number in the other group with `d=1` plus the number in the favored group with `d=-1`. This equals the remaining pooled count at `d=1` minus the remaining favored sum of `d`. The contribution is always nonnegative. A negative budget cannot be repaired. Including the constant and all columns enforces the requested constraints exactly.

Each budget gets enough bits for the sample size and an extra sign bit for subtraction. The first slot that underflows always sets its guard. Each polynomial coefficient counts a subset of the at most `2^N` assignments of `N` molecules. Slots of `N+1` bits therefore keep coefficients separate. Multiplicities are exact integers. The number of possible states can still grow exponentially. We verify small cases by [reassigning the distinct molecules directly](../tests/test_patch_law.py).

Center every null law at its observed statistic. Convolve orientations and use the probability of a nonnegative sum. The mass of the largest attainable count is the **best possible** inclusive upper tail at these constraints. A region cannot reach the adjusted cutoff if that mass exceeds `0.05 / 638`. This is a limit of this conditional test, not a statement about all possible experiments or other hypotheses.

### Missing values and pooled panels

For each orientation, enumerate all binary assignments to its missing entries, recalculate each conditional law, and retain distinct outcomes. Combine one law from each orientation and obtain exact local minima and maxima. To maximize an entire panel's tail, a region's law can be discarded if another valid completion has at least as much probability above **every** cutoff. Adding independent shifts preserves this ordering by averaging over the other regions' sums. Reverse the test to minimize. Enumerate every combination remaining after this pruning. At most 288 combinations remained per endpoint. An independent outward-rounded stochastic envelope brackets both attained extrema.

Apply the follow-up thresholds separately to the 638 local and six panel questions. They do not adjust for the history of the project. The combined statistic adds molecule counts and is conditional on independent draws across the included strata. Several reads can come from the same biological source. Dependence between observations, alignment differences and batch effects can change the tails. These calculations do not establish replication across biological systems.

## Predicting a label from individual probabilities

The independent approximation uses the Poisson-binomial tail for each span. Subtracting two probabilities close to one loses precision. Let `D(r)` be the difference between the alternative and reference probabilities of reaching `r` successes before a new position is added. At new probabilities `u` on reference and `v` on alternative, condition on that last position to get

```text
D_new(r) = (1-v) D(r) + v D(r-1) + (v-u) P_ref(previous count = r-1).
```

Start with all differences zero. This [recurrence](../footprint_atlas/patch_search.py) avoids subtraction of nearly equal saturated tails. [A separate program](../scripts/audit_patches.py) multiplies and divides generating polynomials with integer coefficients at every start. Its inputs are the exact binary fractions represented by the profile probabilities, or exact observed success fractions for the shuffles. It checks selected locations, tie counts and controls. See the [numerical correction](PLAN.md#numerical-correction-before-release). Inference uncertainty in those probabilities is much larger than arithmetic precision.

At each target, assigning protection when a uniform percentile is below its probability always reproduces that probability. If one percentile is shared by all positions, the probability of meeting threshold `k` becomes the kth largest marginal probability. Mixing this construction with independent percentiles also preserves all marginal probabilities. A different coupling can give a larger or smaller threshold probability than either reference here.

We fit one convex weight `w` for each scale. Let `I` denote the independent forecast, `C` the common-percentile forecast and `Y` the midpoint of the measured interval. Give regions equal weight, then placements and versions equal weight inside regions. The least-squares solution is the weighted mean of `(C-I)(Y-I)` divided by the weighted mean of `(C-I)^2`, clipped to [0,1]. Fit the linear control to the mean profile by least squares with an intercept and clip the outputs. Use the same fitted functions on both versions in the remaining 39 regions. Changing the training panel or scale would change these fits.

Squared-error advantages for predictors `f` and `g` are `(f-g)(f+g-2Y)`. Evaluate both endpoints of the possible response and retain the worse and better differences for each placement. Averaging these gives conservative bounds because overlapping placements may share unknown calls. Compare frequencies and changes separately. No rule was refitted to changes. The comparisons describe root mean square error relative to measured **sample frequencies**, so their size reflects sampling variation too.

[Proxy implementation](proxy.py) · [Fitted weights](results/coefficients.csv) · [All region errors](results/losses.csv) · [Reported summaries](compare.py)
