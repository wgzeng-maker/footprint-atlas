# A worst-case test of a change in the relationship between two positions

The [plain-language result](README.md) and [software](../footprint_atlas/odds_change.py) are separate from this derivation. The complete-table conditional law is classical. See [Agresti's survey, especially the discussion of homogeneous association](https://alanagresti.com/articles/agresti_1992.pdf#page=10), [exact tests of homogeneity](https://pubmed.ncbi.nlm.nih.gov/10363329/) and our earlier [complete-table implementation](../replication/conditional.py). We use inclusive one-sided tails. A two-sided probability-ordering test would require a separate argument.

The argument here explains why just **two pairs of completed tables** suffice to find the two exact worst-case tails. It also covers an adversarial allowance for misclassified records. Both exact conditional tests and [sensitivity analyses for missing outcomes](https://pmc.ncbi.nlm.nih.gov/articles/PMC5717805/) have a long history. We have not established priority for this particular result.

## Setting

Let $X=(a,b,c,d)$ and $Y=(e,f,g,h)$ be separate collections of complete observations, with cells ordered 00, 01, 10, 11. The labels are consistent across collections. Assume independent categorical observations drawn from a fixed distribution per version, conditional on each depth. Independent tables follow, for example, after independently sampling rows of a pooled categorical experiment and fixing the two group sizes. Biological replicates are a separate question. The calculation does not establish that amplified reads satisfy this model.

For positive population probabilities write $\lambda=\mathrm{OR}_Y/\mathrm{OR}_X$ with $\mathrm{OR}=p_{00}p_{11}/(p_{01}p_{10})$. Sampling zeros are allowed, and the test adds no counts. The alternative of interest is $\lambda>1$. Swapping versions gives the opposite direction. We condition on each table's two binary margins, each depth, and the pooled 11 count. These also fix each pooled cell count. All possible tables on this conditional sample space differ by an integer $k$.

$$X_k=(a-k,b+k,c+k,d-k),\qquad Y_k=(e+k,f-k,g-k,h+k).$$

Write $q=(a,d,f,g)$ and $r=(b,c,e,h)$. Then $-\min r\le k\le\min q$. The observed value is zero. Multiplying the two multinomial probabilities and canceling factors constant across the allowed tables gives

$$W_\lambda(k)\ \propto\ \lambda^k\prod_{i=1}^4\binom{q_i+r_i}{q_i-k}.$$

This expression uses unnormalized weights. In particular, the ratio of adjacent weights is

$$\frac{W_\lambda(k+1)}{W_\lambda(k)}=\lambda\frac{\prod_i(q_i-k)}{\prod_i(r_i+k+1)}.$$

At $\lambda=1$ compute $p_+=\Pr(K\ge0)$ including the observed table. The monotone likelihood ratio in $k$ gives a valid right-tail test for the composite null $\lambda\le1$. The reverse tail $p_-=\Pr(K\le0)$ tests $\lambda\ge1$. Both equal one on a singleton support. This is conditional inference for a ratio of odds ratios. Joint frequency, conditional frequency and covariance can all change at a fixed odds ratio.

## Maximizing the right tail over missing calls

Compare different *possible completed datasets*. Each has its own margins, centering and conditional distribution. Changes that increase every adjacent ratio on the common support, with a left endpoint that moves to the right or stays fixed and a right endpoint that also moves to the right or stays fixed, increase the right tail at zero weakly. To see this, the ratio of the new mass to the old mass is nondecreasing on their common support. It extends by zero on the old-only left and infinity on the new-only right. All distributions contain zero. After normalization the difference in masses changes sign at most once, from negative to positive. Summing on the right proves the claim.

* Each row with one unknown bit can always enter one $q$ cell or one $r$ cell. Choose its $q$ cell. Switching a row from $r$ to $q$ meets the above conditions, including at a support endpoint.
* A row with both bits unknown can first be placed in a $q$ cell. Within each table split these free rows so its two $q$ counts are as equal as possible, never moving already fixed rows. For fixed sum, $(q_i-k)(q_j-k)$ is largest at the most balanced feasible split, simultaneously for every $k$ in the common support. This split also maximizes their minimum.
* This constructs a maximizing table pair. For $X$ the favored cells are 00 and 11. For $Y$ they are 01 and 10. The lower tail uses the opposite assignments. The two witnesses need not agree. Each one attains the corresponding maximum.

These arguments establish the maximum tail probability directly. Maximizing a point estimate of the odds ratio alone would not prove that the conditional test is conservative as its margins vary.

## Allowing wrong known calls in up to $B$ rows of a table

A row in the error allowance can have either or both bits wrong. The same worst case is achieved if only one erroneous bit per suspect row is allowed. The row remains in its original reporter group. Fill all missing bits freely.

1. Start with all partially observed rows assigned to favored cells. If an allowed correction was used on a row that can already enter a favored cell and an untouched complete unfavorable row remains, restore the former to an allowed favored cell and send the latter to the favored cell previously chosen for the former. If the former ended in an unfavorable cell, replace it directly by an allowed favored call. These steps cannot hurt the right tail. This exchange also covers moving a complete favored row to the other favored category.
2. Consequently one can spend $\min(B,r_i+r_j)$ corrections on complete unfavorable rows alone, where $r_i,r_j$ are the two unfavorable counts in that table before filling gaps. If the budget suffices to remove all unfavorable rows there, the conditional support starts at zero and the upper tail is one. Otherwise both favorable destinations are possible from either unfavorable cell by changing a single bit.
3. For a fixed number of such corrections, take from the **smaller** unfavorable count first. This minimizes $(r_i+k+1)(r_j+k+1)$ at fixed sum on the common support and raises or preserves its lower endpoint $-\min r$. Balance the two favored counts with the freed rows and all completely unknown rows as before. The source and destination choices can be made independently and simultaneously.

Thus the construction gives an attainable upper bound for each tail. It applies to fixed row membership and count budgets. Barcode misassignment across reporters, unmeasured molecules and systematic changes of the labeling reaction are outside this error model.

For a shared error fraction $\rho$, permit $\lfloor\rho n_X\rfloor$ and $\lfloor\rho n_Y\rfloor$ suspect records, respectively. The maximum p-value cannot decrease when either budget grows. Each possible change lies on the grid $j/\operatorname{lcm}(n_X,n_Y)$. Binary search finds the first budget breaking the cutoff. The [audit table](results/fragility.csv) stores the failing completion, tail, and tail at the preceding grid point where applicable. The reported tipping fraction is a sensitivity statistic. It does not estimate a probability of assay error.

## Replicates, multiplicity and resolution

If the true complete data are in the allowed set, their one-sided p-value cannot exceed our maximum. Pointwise domination is enough even if missingness is informative. The probability of a false rejection is bounded under the complete-data model, **without conditioning on a particular pattern of missing entries**. There is no claim that each missingness stratum is exchangeable.

For a single direction to hold throughout a list of libraries, take the largest directional p-value. Under the null that this direction fails in at least one, all must pass, including a true null. Thus this intersection-union test needs no independence among libraries. Searching both directions at $M$ specified pairs uses the cutoff $0.05/(2M)$. Requiring a second mapping to pass in the same direction can only shrink this rejection set. These bounds apply to a fixed family under the read model. They do not undo selection of this study or exploratory analyses on the same panel.

For the [resolution calculation](depth.py), take jointly readable rows and freeze their margins and pooled overlap. Determine the complete-table rejection region from $W_1$ using integer comparisons. Sum $W_\lambda$ over that region and divide by its full sum. At factors 2, 4 and 8 (or reciprocals) this needs only integer shifts and sums before the final division. Take the minimum of four per-library probabilities as an upper bound on the probability of passing all four in that direction in this hypothetical fixed-margin design. Multiplying them would assume independence. This describes the specified conditional experiment, not the probability of detecting a true protein footprint.

[Exhaustive checks](../tests/test_odds_change.py) compare both extrema to a second enumeration based on binomial coefficients. They include samples with no information, every two-row by three-row partial histogram, adversarial errors in both versions, and larger cases. The [application](links.py) uses [streamed integer weights](../footprint_atlas/link_evidence.py). Decisions use exact fractions even when the displayed data are rounded.

## Comparing the DNA contrast between two conditions

The [baseline check](BASELINE.md) uses four tables in the order original and alternative at baseline, then original and alternative in the comparison condition. Define

$$\lambda=\frac{\mathrm{OR}_4/\mathrm{OR}_3}{\mathrm{OR}_2/\mathrm{OR}_1}.$$

This is a **four-way interaction** in a binary contingency table. It is possible for a substantial DNA difference in each condition to cancel exactly. The question concerns a ratio of odds ratios between conditions. It does not test whether the change in the joint percentage or either conditional percentage stayed fixed.

Condition on the four depths, each table's left and right totals, and the pooled 11 total per DNA version and per condition. One of the last four constraints is redundant. Equivalently, fix all three-way margins. The only possible changes to the four 11 counts are $(k,-k,-k,k)$, with the 00 count moving with 11 and the other cells moving oppositely. The ratio of probabilities between adjacent feasible tables is again $\lambda\prod_i(q_i-k)/\prod_i(r_i+k+1)$, where $q$ now lists the **eight** counts decreasing as $k$ increases, and $r$ the other eight. This follows by multiplying four independent multinomial probabilities. The same two extremal assignments per table therefore maximize the two one-sided p-values, regardless of the positive null factor. Budgets for misclassified calls apply separately to each of the four tables.

For a factor $f>1$, exclude $\lambda\ge f$ using the left tail tilted by $f^k$, or exclude $\lambda\le 1/f$ using the right tail tilted by $f^{-k}$. The largest null probability occurs at the boundary by monotonicity. Rescale positive weights to integers before summing. The [software](../footprint_atlas/interaction.py) uses exact fractions. An [independent check](../tests/test_interaction.py) enumerates the margins in each table, retains the compatible combinations and weights them with separate hypergeometric masses.

* To reject the hypothesis that at least one replicate reaches a given upper boundary, **both** must exclude it. Likewise for a lower boundary. The resulting bound on the maximum (or minimum) over replicates uses the larger p. For simultaneous bounds on these extrema across 162 links and both directions use $1/(40\cdot162)$.
* For a simultaneous confidence set with separate bounds for both replicate-specific parameters, use the stricter $1/(80\cdot162)$ per tail. Crossing it in both replicates excludes the factor for each replicate. Checking several nested factors in one direction is equivalent to reading marks along the same interval. With discrete conservative tests the grid endpoints give only coarse bounds.
* The relaxed mapping is an extra consistency requirement. All nominal guarantees assume the main mapping samples the four specified populations independently and meets the stated call allowances. Selection on a published dataset, repeated copies, cell mixtures and read filtering still limit interpretation.
