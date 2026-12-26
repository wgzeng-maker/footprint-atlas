# What can change within a measured pattern?

The [four-group comparison](CONTROLS.md) asks whether the difference between reporters persists after forcing both reporters and both treatments to have the same mix of neighboring patterns. In the first completed inhibitor series, four-way overlap fell below the threshold. This check stays unresolved there. We now ask a narrower question **within each reporter separately**. This follow-up is motivated by seeing the large shifts under α-amanitin. It is exploratory.

## Keep the entire observed population

Let A and B stand for two samples with identical reporter sequence. Let X denote the pattern of three marks in the promoter interval. Repeat with the seven bits covering all of the short read outside the downstream segment. Y is the fraction marked at those seven downstream positions. It lies between zero and one.

For each X pattern, keep the smaller of its two observed fractions as shared weight. The rest of the weight in each sample is unmatched. With m as the shared weights and p and q as the two fractions, the mean difference splits exactly.

```text
within     = sum m (mean_A(Y given X) - mean_B(Y given X))
unmatched  = sum (p - m) mean_A(Y given X) - sum (q - m) mean_B(Y given X)
difference = within + unmatched
```

No term needs a mean for an absent pattern. The **within** term is in points of the original population. It is not a mean restricted to just the matched fraction. The two leftovers have the same mass. This equals total variation, half the sum of the absolute pattern-frequency differences. Since every Y is in [0,1], the unmatched term cannot exceed that mass in either direction. This bound is tight. A hypothetical Y assigning 1 to patterns more common in A and 0 to the rest reaches the positive bound using a fixed rule.

Two questions follow. If we lost every joint read and kept only the X distributions and overall Y means, would those summaries alone force a within-pattern difference? That requires an absolute difference larger than the unmatched mass for this particular bound. With the joint reads retained, how big is the observed within term? We can measure it directly even when the bound is inconclusive. Neither statement identifies transitions of individual molecules.

## Interpretation and checks

* Show both quantities on the full pattern counts at each resolution. Repeat the observed calculation using the more permissive alignments. Average equally over 5–8 sites within background, then across the three backgrounds. Show the zero-site reporter separately. The two reporter types can have different shared pattern distributions. Their within terms cannot replace the four-way comparison.
* Include a second, exact calculation using the full empirical marginal means. For a shared response function f taking values in [0,1], require that q times f averages to the observed B mean. The largest possible A mean puts the available B mass on patterns with the largest p/q first. A fractional last pattern is allowed. Give A-only patterns value 1. Reverse the order and set A-only patterns to 0 for the smallest mean. Moving mass from any lower ratio to a higher one improves the first objective, proving the endpoints. Every point in between is attained by mixing the two functions. This gives a sharp feasibility check at the level of empirical means. Conditional responses in the actual data can still differ even when the summaries admit a shared rule.
* Compare the same three-site split on the independent sorted data using their 11-position table, with and without collapsing repeats. Estimate it at each matched dose and each cross-dose pairing. Show the sensitivity to adding the one remaining neighboring position there. This is a comparison of descriptive effects only.
* Distinguish small samples from missing calls. Measure how sensitive the within term is to sparse cells, by letting cells with fewer than 10 or 30 reads in either sample take any conditional means in [0,1]. Keep their original shared weights. This is a sensitivity bound, not a sampling interval. The analysis conditions on observed short-read patterns. The separate missing-call bounds for the raw mean do not extend to pattern matching.
* Report observations by replicate. A sign forced by the empirical summaries is not a significance test or a guarantee for a population. Differences in labeling, material collected or unobserved protection can all affect a within-pattern comparison.
