# What is identified by the two-edit screen?

[Read the example](README.md) · [Fixed comparisons](PLAN.md) · [Sensitivity choices](AFTER.md) · [Equal training counts](BALANCE.md)

## Scope

The [SMFNet archive](../reliability/DATA.md) supplies sample draws for the original sequence, single substitutions and 48 preselected doubles. The [previous study](../association/METHODS.md#which-mutations-could-we-compare) explains the eight older W pilot regions and the 92 others. Our contribution here is a downstream check on a proposed forecast, its denominator and where it fails. Model inference, motif discovery, odds ratios, probability bounds and the general idea of comparing mutations have prior uses. No methodological priority is claimed.

One means a protected mark and zero an accessible one. Keep positions shared by all *single* versions and WT, farther than five bases from every single change in a window. A double cannot choose a position or an event. All 48 saved doubles have matching readouts. A 15-base or 147-base span cannot cross the excluded interval. Require respectively at least three or ten retained calls and protection at half or more. These are adjustable lengths and thresholds. They assign neither a protein nor a binding event.

## A limit that follows from the singles

For one fixed partition into patterns let $p,a,b$ be the three true distributions of the original and two singles. Add the changes on the probability scale to get $q=a+b-p$. The signed vector sums to one. Let $E$ be the cells with negative entries and $s=-q(E)$. For any distribution $z$ of the combined edit,

$$
\frac12\|z-q\|_1
=\max_F \{z(F)-q(F)\}
\ge z(E)-q(E)\ge s .
$$

The equality follows because $z-q$ has zero sum. Set the negative entries of $q$ to zero and reduce the remaining entries proportionally by a factor of $1/(1+s)$. This valid distribution attains the bound. Thus $s$ is the **exact minimum** change needed to repair this partition. The direction and size of the actual double's departure remain unknown. A zero bound only says this particular obstruction is absent. Additivity on another scale is a different hypothesis.

For a site, there are two cells. For a pair there are four, in the order 00, 01, 10, 11. Every site event is a union of pair cells for each pair containing it. That is why searching pairs can only raise a pilot maximum when at least two sites are available. The new test asks whether a frozen event holds up. An estimate of $s$ from a small set of draws need not be a lower bound on the population discrepancy.

## Three consistent pairs can still be impossible together

Consider three binary marks. Suppose each proposed pair table is internally valid and the one-position totals agree across tables, as they must for our signed forecast. Let $d_{ij}$ be the probability of different marks. Put $u=(d_{12}+d_{13}+d_{23})/2$. On every row the number of disagreeing pairs is zero or two. The probabilities of all equal, only the last different, only the middle different and only the first different must therefore be

$$
1-u,\quad u-d_{12},\quad u-d_{13},\quad u-d_{23}.
$$

These four inequalities complete the feasibility test on **three** sites. To see why, start with the signed eight-cell table on those sites. A change preserving every pair has opposite entries across every edge of the three-dimensional binary cube. The only freedom is to add $t$ to all even-parity cells and subtract $t$ from all odd-parity cells. A feasible $t$ exists exactly when every even cell plus every odd cell has nonnegative sum. They differ in either one coordinate (the twelve ordinary pair entries) or all three (the four complementary sums above). The interval is given by `triple_constraints` in [the scalar calculation](../footprint_atlas/combination_math.py). Any two of the four relative probabilities sum to a valid agreement or disagreement probability, so at most one is negative. No global sufficiency claim follows for four or more sites.

In the constructed demo all originals have three equal bits. The singles each give equal mass to all eight words. The additive forecast says that each pair always differs. Each of the three pairs has a legitimate two-by-two table. The implied probability of three equal marks is −0.5. The software counts this outcome directly as well as through the pair constraints. The demo repeats synthetic rows to illustrate the arithmetic. Its test bound has no sampling interpretation.

## Protect against an extreme pilot

For each of five families the first 64 predictions per version select a location and all negative cells. Break ties by increasing position. Freeze that event. A score of zero selects no event. The first location still enters the separate double forecast evaluation. Of 40 R doubles, 13 have zero two-position pilot score. This makes the [all-pair check](AFTER.md) important. A triangle must pass the three pair validity conditions in the pilot. On later draws we keep the same event regardless of pair validity and report the later conditions separately.

For each aligned row in the later 128, form $X=I_p(E)-I_a(E)-I_b(E)$ with support $-2,-1,0,1$. Under the null $\mathbb{E}X\le0$, conditioning on a nonzero value preserves the inequality. Conditional on $m$ nonzero draws, let $S$ be their sum. A negative-mean distribution can be dominated by moving probability from negative outcomes to +1 until the mean is zero. All such mean-zero distributions on the three remaining support points are mixtures of fair signs and an asymmetric law giving +1 with probability 2/3 and −2 with probability 1/3. Conditional on any allocation with $j$ asymmetric rows, the total is

$$
m-2U-3V, \qquad U\sim\mathrm{Bin}(m-j,1/2),\qquad V\sim\mathrm{Bin}(j,1/3)
$$

with independent $U,V$. The largest upper-tail probability over $j=0,\ldots,m$ bounds any mixture. Use one for nonpositive $S$. The calculation uses integer counts and rational comparisons. The [independent recount](audit.py) uses polynomial convolution.

This is a conservative bound assuming independent, identically distributed aligned rows conditional on the pilot. Dependence between versions within a row is allowed. Aligning shared seeds does not pair real molecules. One seed generates 16 draws. We report all eight held block sums. If only eight blocks were independent, treating them as 128 independent rows could substantially overstate precision. Prior searches, repeated R seeds across windows and the historical choice of doubles restrict interpretation to an internal check. See [seed and numerical provenance](../hidden/DATA.md). Bonferroni correction uses all $5\times9745$ opportunities, even inactive ones. This controls the stated family under those assumptions, without requiring independence across combinations. It cannot correct the entire history of work on this archive.

Require at least five percentage points on each of three batches, equivalent to a count of at least four in 64, and a corrected bound at most 0.05. The [warning table](results/warnings.csv) distinguishes a positive sign, repetition and a pass. Two alternative ties were checked descriptively after the screen. In nine of the ten reported later batches for the five first choices, the pair shortfall exceeds even the largest site shortfall reselected anywhere on that batch. That finite comparison says nothing about the other 9,740 cases.

## What a saved double can check

Let $z$ denote a double table and $d=p+z-a-b$. Count unsmoothed proportions in each later half independently. For a fixed selected pair the dot product $d_1\cdot d_2$ estimates the squared size of a repeatable departure if halves are independent with common means. It can be negative. We kept negative estimates. For any two such zero-sum four-vectors the dot product is also the sum of products of the changes for the first mark, the second mark and the disagreement indicator. This follows by expanding the four signed cells. The last term can include changes due to the position frequencies themselves.

For the top-quarter check, the [rank table](results/ranking.csv) includes fractional ties. At the selected positions the new score gives 0.247604 average squared departure versus 0.247396 for ranking by the larger single change at those positions. Omitting one window can reverse this tiny lead. The average over every position pair is 0.051128 versus 0.051152. The gap from uniform selection largely reflects mixing two very different designs.

The [forecast comparison](results/performance.csv) trains on one later batch and scores on the double in the other, then swaps the batches. Smooth each training table by adding half a count per cell. Compare normalized $ab/p$, clipped addition, the larger single by distance from WT, the average $(a+b)/2$ and WT. Sum squared errors over all four cells. The product loses to clipped addition on average (0.03521 versus 0.02644), with 18 strict wins in 48. The sign reverses by a very small amount in R. Averaging singles gives 0.02341. Giving each window one vote also favors the average over the product. Across all pairs the stronger single has slightly lower average error than the mean. The difference is sensitive to the window.

Given the **actual simulated double's** two site totals $x,y$ and depth $n$, the conditional likelihood of $k$ doubly protected calls is proportional to $\binom{x}{k}\binom{n-x}{y-k}\theta^k$. The log score uses base two, with larger scores preferred. Use the odds ratio $\theta$ of each smoothed forecast. Scores are −3.01 bits for the product and −2.51 for the mean. This test uses information unavailable before the double simulation. The only [extra R04 check](results/doubles.csv) has 832 further draws. Its product loses to the mean at the selected pair and wins across all retained pairs. One historical follow-up cannot establish a preference.

## Equal draw counts and fixed site percentages

The [follow-up](BALANCE.md) uses all 151,145 position pairs summed over 48 double comparisons. They are **not independent observations**. Each double has three batches. Hold one out, use different remaining batches for the two singles, then swap. Average the six losses within case. Add half a count per cell. The linked predictor uses the full two single tables. In the primary comparison each single's site frequencies are kept, but the association comes from the corresponding original batch. With fixed marginal probabilities $x,y$, solve for $z=P(11)$ using

$$
z(1-x-y+z)=\theta(x-z)(y-z)
$$

on $[\max(0,x+y-1),\min(x,y)]$. The odds are strictly increasing on the interior. A bisection with 55 steps suffices here. Average the two reconstructed tables. The program checks matching marginals for **every** alternative within $10^{-12}$. The [full comparisons](results/equal.csv) include independence, shared odds, covariance, correlation and an aligned-seed control.

That last control uses only original pairs and the univariate association of a single's mark with the original at the *same position and seed*. Fit the two conditional means separately at each position. Multiply these fitted probabilities within an original row and sum over rows. Use the constant fitted mean at invariant positions. Apply the same half-count correction. It can follow changes that retain the same seed structure, without using any two-position table from an edited version. It outperforms the linked forecast for 35 of 40 R doubles. Omitting R01 reverses the R average against this reference. All eight W doubles favor the linked forecast. The separate R04 check with three groups of 272 gives a 1.84% reduction against the primary original-odds control.

The percentages in [the figure](gain.svg) are reductions in **mean squared error**, relative to the mean forecast error of the corresponding control. They are neither the percentage of recovered biological binding events nor changes in accessibility itself. Held counts are finite, so this error includes their sampling variance. Use [per-fold records](results/folds.csv.gz) to explore the scale. The study used the [JASPAR annotation already recorded for each edit](../hidden/DATA.md). The historical selection leaves the eight W same-match examples inseparable from pilot membership among the available doubles.
