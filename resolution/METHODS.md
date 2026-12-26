# How much can a finite table tell us?

[Plain-language result](README.md) · [Mouse plan](PLAN.md) · [Human plan](HUMAN.md) · [Exact calculator](../footprint_atlas/resolution.py) · [Independent small-case tests](../tests/test_resolution.py)

This note gives the calculation behind `footprint-atlas resolution`. There are two limits. A given read depth constrains the most favorable evidence possible in **any** table. Fixing the observed lower-order summaries can make the limit much stricter. Calculating the first limit requires neither a fitted model nor a measurement of the calls.

## The question

For a prespecified set of $k\ge 1$ binary readouts, count complete patterns $w\in\{0,1\}^k$ on two DNA versions. Write $a_w,b_w$ for their counts and $p_w,q_w$ for their positive population probabilities in the sampled complete-read population. Class 1 is protected. Assume independent multinomial sampling in each version within each stratum. A stratum could be a library or an alignment orientation. Define

$$
s_w=(-1)^{k-|w|},\qquad
\theta=\sum_w s_w\log(q_w/p_w).
$$

Here $|w|$ counts the ones. For a single site this is a log odds ratio. For two sites it is the difference between log pairwise odds ratios across versions. For three it is the difference between the two log three-way odds. A positive value favors the parity class containing the fully protected pattern on the second version, relative to the first. The interest is in the highest-order contrast, **given** differences in every lower-order term. Raw protection rates can move in the opposite direction. No protein, causal process or time direction enters the definition.

The null allows any shared value of the highest-order term, with every lower-order term free by version. Condition on all $(k-1)$-site tables within each version (for $k=1$, just the sample sizes), and on the pooled histogram $h=a+b$. This removes these nuisance parameters. It is a strong way to rule out simpler explanations, and it can discard substantial information.

## Every possible answer is on one integer line

Consider any other table after these summaries are fixed. Its second-version difference $v$ has zero sum in both cells of every one-coordinate slice. Toggling any bit must therefore reverse its sign. Every pattern is reachable from the all-ones pattern by toggling bits, so $v_w=s_w d$ for one integer $d$. Conversely these shifts keep every required summary unchanged. The first version must shift oppositely. There are no other possibilities.

Write $(D_w,R_w)=(a_w,b_w)$ where $s_w=+1$, and $(b_w,a_w)$ elsewhere. Increasing $d$ transfers one observation per pattern from a donor bin to its receiver on the opposite DNA version. Thus

$$
-\min_w R_w\le d\le\min_w D_w.
$$

The data lie at $d=0$. A nonzero move is possible exactly when all donors on at least one side are occupied. The number of possible all-protected counts is $1+\min R+\min D$. **One possible count means every statistic of this conditional table is fixed.** This holds regardless of the neural network or the sophistication of the test.

## Exact conditional evidence

Substituting the shifts in the product of multinomial probabilities and canceling constant factors gives

$$
P_\theta(d\mid\text{summaries})
=\frac{W(d)\exp(\theta d)}{\sum_j W(j)\exp(\theta j)},\qquad
W(d)=\prod_w {h_w\choose b_w+s_wd}.
$$

The null uses $\theta=0$. We use the inclusive upper tail $P(d\ge 0)$ for an independently specified positive direction and the inclusive lower tail for a negative direction. At the most extreme feasible table the smallest possible tail in that direction equals its endpoint mass. Doubling the smaller tail and capping at 1 gives the conservative two-sided convention in the calculator. Other conventions can have different bounds.

Within a comparison across independent strata we convolve the integer weights for the sum of the shifts. Each stratum's proper margins and pooled pattern counts remain fixed. Endpoint probabilities multiply, since the sum reaches its extreme only if every stratum is at that extreme. The null is equality in each stratum. Interpreting a single nonzero parameter across strata additionally assumes a common tilt. Central 95% intervals invert the two inclusive tails numerically at 0.025 after tilting the distribution. The interval is unbounded at the corresponding support endpoint, and unbounded in both directions for a one-point law. It is an **unadjusted** interval.

## Sharp depth bound

Let $n_0,n_1$ be the two sample sizes and $m=2^{k-1}$ be the number of words of either parity. For $n=m q+r$, $0\le r<m$, define

$$
B(n,t)={q\choose t}^{m-r}{q+1\choose t}^r,\qquad
Z=\sum_{t=0}^{\lfloor \min(n_0,n_1)/m\rfloor} B(n_0,t)B(n_1,t).
$$

**Claim.** The smallest possible nonrandomized inclusive one-sided conditional tail over every table with these depths is $1/Z$. The smallest doubled tail is $\min(1,2/Z)$. With independent strata, replace $Z$ by the product of the individual values.

**Proof.** An inclusive tail contains its endpoint. Start at that endpoint and orient the allowable moves inward. Call the donor counts there $D_i$ and receiver counts $R_i$. There are $m$ donors on each version. The mass $t$ steps inward relative to the endpoint equals

$$
\frac{W_t}{W_0}=\prod_i\frac{{D_i\choose t}}{{R_i+t\choose t}}.
$$

All denominators are at least one. The donors on a version sum to at most its sample size. At fixed $t$ the product of donor binomials is maximized by using the full total and dividing it as evenly as possible across the $m$ bins. Indeed, $\binom{x+1}{t}/\binom{x}{t}=(x+1)/(x+1-t)$ decreases with $x\ge t$. Transferring a unit from a larger donor to another smaller by at least two cannot decrease the product. If one donor has fewer than $t$ units the product is already zero. Hence the relative mass is at most $B(n_0,t)B(n_1,t)$. Sum over $t$ and invert to get the probability bound.

For equality, put all observations of the first version on one parity class and those of the second on the opposite class. Balance the counts among donors on each version, leaving every receiver empty. This gives an endpoint and realizes equality for **every** $t$ simultaneously. Swapping parities covers the other direction. Apply the construction independently in each stratum. This proves sharpness.

For $k=1$ the denominator reduces to $\binom{n_0+n_1}{n_0}$ by Vandermonde's identity, the ordinary Fisher bound. In higher orders each version needs at least $m$ observations in the same stratum for even one move. The implemented recurrence updates the integer product between adjacent terms. We compare it to direct summation, exhaust small histograms and construct witnesses including unequal depths.

### Examples

For three positions and eight observations per version use histograms in order `000` to `111`.

| Reference | Alternative | Number of choices | Smallest one-sided tail |
| --- | --- | ---: | ---: |
| `0,2,2,0,2,0,0,2` | `2,0,0,2,0,2,2,0` | 3 | 1/258 |
| `4,0,0,4,0,0,0,0` | `4,0,0,4,0,0,0,0` | 1 | 1 |

The first table permits relative weights 1, 256, 1. The second has the same depths. Both directions of exchange are blocked. Even arbitrarily large samples concentrated on those same two words would have this limitation.

For three positions and **12 per version** in one stratum, the most favorable directional tail is $1/13124$, slightly above $0.05/742$. Thirteen is the first equal depth allowing this target. These are bounds for ideal arrangements. They provide neither a sample-size recommendation nor a guarantee of useful power. The actual archived prediction checks each used 64 per version. Read depth alone would miss the key limitation there.

## Study conventions

* **Simulated edits.** We cross two later batches, testing original batch B against edited C and original C against edited B. Each test fixes the relevant margins separately. Requiring **both** to pass at 0.05/742 uses the larger p value, without assuming independence between tests. This is a simulation check under a row-independence assumption. [Selection and assumptions](../triples/METHODS.md)
* **Mouse measurements.** Enumerate all common, context-matched GCH sites, pairs and triples. Keep both original libraries separate, then combine their shifts at the same sites. Count a comparison as covered when each version has at least one complete reading in at least one common library. A library without such a comparison contributes a fixed shift of zero. `depth` means that some library has at least $2^{k-1}$ complete readings per version. `depth05` and `depth742` use the sharp bound for 0.05 and 0.05/742. `variable` counts supports larger than one. `allowed05` and `allowed742` use the better endpoint at the actual margins as an opportunity only. `best` and `observed` are minima over sites and both directions before correction. For the exploratory actual search `actual_family` uses $0.05/(2F)$ for both directions among all $F$ site, pair and triple choices. Each grid is a separate sensitivity analysis. The overlap of many tests is compatible with this Bonferroni calculation. It prevents treating counts of sites as numbers of independent experiments.
* **Human measurements.** Use 16 pilot molecules per version, eight per orientation. Use all shared A/T positions more than 32 bases from the variant called on all pilot molecules. Choose one ordered triple per rule and spacing band and freeze the direction from the early contrast. In the pilot only, add half a count to every pattern and divide the absolute log odds contrast by the square root of the sum of the 16 reciprocal corrected counts. Rank at a precision of one billionth. The balanced rule maximizes the least populated of the eight combined groups before comparing scores. The location control minimizes distance to offsets −150, 0 and +150. Resolve ties by ascending positions. [Full plan](HUMAN.md)
* **Held human tests.** Keep all other complete reads on the chosen positions. Convolve separate conditional laws for the two orientations. A zero pilot direction contributes no test and stays in the denominator. The primary family has $236\times3=708$ one-sided choices with both adjacent gaps at least 50 bases. The other band is descriptive. Test aggregate alignment by orienting each shift to its early sign, then summing across the distinct regions for **one rule at a time**. This requires independence across regions and read samples. Use 0.05/3 for the three aggregate tests. An interval for the aggregate assumes a common log tilt after sign alignment. It can mask heterogeneous effects.
* **Sensitivity.** Pair selection rules within regions. Resample chromosomes with replacement 10,000 times (NumPy seed 962671), keeping the regions of each chromosome together. Use the 2.5% and 97.5% quantiles of the region-weighted difference. Recalculate after omitting each chromosome. These descriptive checks do not account for all dependence or for reuse of an existing analysis panel. They are not biological replications.

## Limits and related methods

We assume independent molecules in each conditional sampling model. Batch effects, duplicated molecules, differential missingness and shared biological history can invalidate extrapolation. Neither a nonrandomized resolution bound nor a high p value rules out an effect on a different representation or population. A different design can make other questions identifiable. Neither natural human versions nor mouse strains isolate a single edited base.

This uses established ideas from [exact inference for contingency tables](https://doi.org/10.1214/ss/1177011454), [integer moves at fixed sufficient statistics](https://doi.org/10.1214/aos/1030563990) and [minimum attainable p values for discrete tests](https://pubmed.ncbi.nlm.nih.gov/2364136/). We give the depth argument here so readers can verify our exact convention. We have not established priority for the bound. We do not redefine the number of tests after seeing which comparisons had a chance to pass.
