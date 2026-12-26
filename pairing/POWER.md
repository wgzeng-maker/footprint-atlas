# How much can these measurements tell us about a predicted change?

[Overview](README.md) · [Data source and filters](../visibility/DATA.md#the-four-position-pilot) · [Study plan](STRAINS.md) · [Precision plan](PRECISION.md) · [Reverse check](REVERSE.md)

**The strongest result here is a limit on a particular experiment.** We can now distinguish a weak test from a question that has no remaining information once we fix the summaries.

![Maximum chance of detecting the specified forecast under fixed totals. About 78% with sites free, 15.7% fixing site totals and 5% fixing all pair totals as well.](power.svg)

Imagine sorting measured four-position patterns into two piles, B6 and CAST. Keep the observed patterns, the pile sizes and the number of protected marks at each position in each pile. Could a different sorting be more consistent with SMFNet? In **53 of 132** region-by-library groups there is only one possible allocation of pattern counts. The remaining 79 provide some opportunity, but most competing allocations receive similar predicted weights. Requiring all six pair totals as well leaves just one allocation in **every** group.

| Information kept fixed, in addition to pooled patterns and allele sample sizes | Groups with one allocation | Maximum power at 5% size |
| --- | ---: | ---: |
| No further counts | 0 / 132 | 78.024% to 78.033% |
| All four site totals per allele, primary | 53 / 132 | **15.709% to 15.712%** |
| Also the histogram of protected-site counts per allele | 116 / 132 | 8.146% to 8.148% |
| Instead add six pair totals to the four site totals | 132 / 132 | Exactly 5% |

Bounds are rounded outwards. The two main rows use [the finer calculation](results/reverse.csv). The other rows use [the initial integer calculation](results/proof.csv). The 5% floor comes from allowing a test to reject at random with that probability.

**What this says about the actual comparison.** The primary observed result slightly favored the predicted change. It was unremarkable under either explanation. Letting changes at individual sites count gave more power in principle, but the combined observation favored the simpler explanation slightly. Neither pooled comparison met the detection threshold. Neither rejected the specific forecast in the opposite direction.

| Pooled comparison | Log likelihood ratio favoring the forecast | Probability of at least this much support under the null | Probability of at least this much disagreement under the forecast |
| --- | ---: | ---: | ---: |
| Fix site totals | +0.232 | 0.225 to 0.273 | 0.490 to 0.549 |
| Allow changes in site totals | −0.671 | 0.160 to 0.193 | 0.060 to 0.078 |

These are guaranteed enclosures of two inclusive tails for the specified conditional distributions. The [finer numerical estimates](results/strains.csv) are about 0.247 and 0.518 in the first row, 0.176 and 0.068 in the second. Neither tail is the probability that a model is true. An observed outcome can be compatible with two explanations.

There is a warning in the second row. The CII library favored the forecast (+0.760), while CI favored the null (−1.431). The numerical reverse tail for CI alone is around 0.045. Its integer enclosure spans 0.05. The pooled comparison was specified in advance of this calculation, and the separate libraries come from the same clone. The primary log ratio remained positive with the strict alignment flag, and maximum power dropped to about 13.66% on 2,272 fragments. In the two shorter libraries only 255 of 489 fragments have all four calls and just one group can vary after fixing site totals. [Per-group audit](results/groups.csv)

## What is and is not being tested

The measurements come from [Baderna and colleagues](https://doi.org/10.1038/s41588-026-02703-x). The selected B6 × CAST DNMT triple-knockout stem-cell panel contains 66 loci with four shared GCH readouts. Pooling the evidence means multiplying conditional distributions across region-by-library groups, retaining each group's observed counts. CII contributes 1,099 fragments and CI contributes 1,546. We assume independent exchangeable fragments within groups under the sampling model and independent groups for this calculation. Shared preparation, endpoint selection, mapping errors and incomplete coverage can compromise that interpretation.

The [archived probabilities](../visibility/inputs/pilot.csv.gz) are a restricted four-position query of a mouse ONT model. All remaining positions stayed masked during the query. The measurements use a short-read capture assay and natural haplotypes with possible differences at multiple bases. [Initial criteria and reuse](../visibility/DATA.md#how-the-panel-was-selected) · [Earlier arrangement comparison](../replication/README.md)

The bound applies to rules controlling the false-positive rate **conditional on these totals**. It allows the test to know exactly which of two distributions it should favor. Even an arbitrarily flexible predictor of that choice cannot exceed the optimum in this experiment. The result is specific to the positive archived probabilities, the grouping, the constraints and this allocation test. It does not bound a study using other positions, a model pooling nuisance parameters across loci, or an experiment whose totals could be different. Conditioning can remove biological effects along with unwanted variation.

## The conditional distributions

For a group, index binary patterns by $i$ from 0 to 15. Write $h_i$ for the number observed in the pooled sample and $x_i$ for the number assigned to CAST. Let $\mathcal F$ contain all integer vectors satisfying $0\le x_i\le h_i$, the CAST sample size and the chosen constraints. For site totals we require $\sum_i x_i s_{ij}$ to equal the observed CAST count at each site $j$, where $s_{ij}$ is its bit. Fixing the pooled table simultaneously fixes the corresponding B6 counts. For the pair check add $s_{ij}s_{ik}$ for the six pairs. For the protection-count check instead add indicators for the number of ones.

Under the null, the two versions have arbitrary common pattern preferences. Their log probability ratio may also be a linear combination of the constrained features and an intercept. Every such term is constant over $\mathcal F$. The number of ways to assign labels to distinct fragments with the same pattern counts gives

$$w(x)=\prod_i\binom{h_i}{x_i}, \qquad P_0(x)=\frac{w(x)}{\sum_{y\in\mathcal F}w(y)}.$$

Let $a_i,b_i$ be the positive B6 and CAST forecasts. The specified alternative adds the predicted log ratio to the nuisance terms. Thus

$$r(x)=\prod_i a_i^{h_i-x_i} b_i^{x_i},\qquad
P_1(x)=\frac{w(x)r(x)}{\sum_{y\in\mathcal F}w(y)r(y)}.$$

Common factors and separate overall scales for the two forecasts cancel. The primary null permits arbitrary additive shifts on the log scale at the four sites. If those are the only changes predicted, $r$ is constant and $P_0=P_1$. The same conclusion follows whenever $\mathcal F$ has one element. For any test function $0\le\phi\le1$ with conditional false-positive rate at most 0.05, its detection probability is then $E_1\phi=E_0\phi\le0.05$.

**Why fixing pair counts can be costly.** A four-bit distribution in general can have different higher-order structure at identical pair counts. The lack of alternative allocations here is a property of these small observed tables and the chosen conditioning. It is not a theorem that pair statistics suffice for chromatin. See the earlier [example of discarded information](../replication/README.md).

## How we certify the maximum

The best test for two specified distributions accepts evidence for the alternative in order of decreasing likelihood ratio, randomizing at the final threshold to attain size 0.05. This is the Neyman–Pearson lemma. All likelihood ratios below refer to the conditional distributions above. The product across groups has too many outcomes to list directly.

1. **Enumerate one group exactly.** The archived decimal forecasts are scaled to integers. [First implementation](laws.py) recursively tracks remaining capacity. [Second implementation](envelope.py) forms two smaller lists of partial histograms and matches complementary constraints. The second reads the expanded assay table and extracts the same four positions. Every group's assignment and allocation counts and observed log likelihood are checked against the first. [Verification](proof.py)
2. **Bound from below by an attainable rule.** In each group divide the factor $r$ by its observed value and put the result $R$ in a bin $b^j\le R<b^{j+1}$ with $b=1+1/D$. Within each group the conditional likelihood ratio is a fixed positive constant times $R$. Compute indices by integer comparisons with exact rational boundaries. A test thresholding the sum of lower indices is feasible. Even if the order is imperfect its power is a lower bound.
3. **Bound from above by a more informative experiment.** For each original outcome with value $R$, split its null mass between endpoints $u=b^j$ and $v=b^{j+1}$, sending fraction $(R-u)/(v-u)$ to $v$. Use the corresponding endpoint times the group's normalizing constant as the new likelihood ratio. Summing over the two new outcomes gives the original mass under **both** laws because the weighted average endpoint is $R$. Ignoring the extra endpoint label therefore recovers every old test. The new optimum is at least as high as the old one. Its likelihood ratio order depends only on the sum of endpoint indices, so one-dimensional convolution suffices.
4. **Round in safe directions.** For the attainable rule overestimate null mass and underestimate alternative mass. For the upper limit underestimate null mass and overestimate alternative mass in the more informative experiment. In each case use the same descending-index threshold until exhausting the allowed null budget. For the upper limit this can only extend the accepted prefix and increase the calculated power. Coefficients are rounded outwards in units of $10^{-22}$ throughout. Nonnegative integer polynomial multiplication implements convolution with a carry check. The final fractional thresholds use rational arithmetic. Neither floating-point logs nor numerical Fourier transforms decide the certified bounds.

[Exhaustive small products](test_envelope.py) verify both inequalities and the convolution. A separate numerical implementation uses fine bins and [Fourier convolution](ordering.py). Two additional checks use moments and Hellinger affinity. If $L=P_1/P_0$, $\alpha=0.05$ and $\beta=E_1\phi$, Cauchy–Schwarz gives $\beta\le\alpha+\sqrt{\alpha(1-\alpha)(E_0L^2-1)}$. For $\rho=E_0\sqrt L$, applying the same inequality separately to the rejection and acceptance probabilities gives $\rho\le\sqrt{\alpha\beta}+\sqrt{(1-\alpha)(1-\beta)}$ at the size boundary. Both $\rho$ and $E_0L^2$ multiply across independent groups. The first [integer ceiling](results/strains.csv) was 20.45% for the site-fixed test. The likelihood ordering sharpens it to under 15.712%.

## How we check the reverse direction

For an outcome in bin $j$ write $\log_b R=j+t$, with $0\le t<1$. The integer endpoint in the split experiment rounds upward with probability $(b^t-1)/(b-1)$ under the null and $b(1-b^{-t})/(b-1)$ under the alternative. The first function is convex and the second concave. Both agree with $t$ at zero and one. Their second derivatives in absolute value are bounded by $b/D$. Linear interpolation therefore bounds the difference in each mean by $b/(8D)$.

Let $S$ be the exact sum of log scores relative to the observation and $J$ the summed randomized indices. For $n$ nonconstant groups, conditional on the original outcomes, the mean of $J$ lies in $[S-c,S]$ under the null and $[S,S+c]$ under the forecast, with $c=\lceil nb/(8D)\rceil$. For $m=\lceil 2\sqrt n\rceil$, Hoeffding's inequality bounds either one-sided deviation of $m$ units by $e^{-8}<1/2000$ for $n>0$. In particular,

$$P_0(J\ge m)-1/2000 \le P_0(S\ge0)\le P_0(J\ge -m-c)+1/2000,$$

$$P_1(J\le -m)-1/2000 \le P_1(S\le0)\le P_1(J\le m+c)+1/2000.$$

The [reverse check](reverse.py) combines these bounds with deterministic floor-index bounds. The split is a mathematical construction evaluated by summation. No random simulation determines the certificate. A single pooled observation cannot independently validate this model, even if the calculation itself is exact.
