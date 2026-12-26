# When could a comparison of molecular patterns have worked?

The [matched mouse comparison](../triples/STRAINS.md) left one possible assignment in every group on the four selected readouts even after dropping any one position. There may be more information elsewhere. This is a prospective calculation on previously selected and studied data. We have inspected the input sizes and original four-site results.

## What the calculation addresses

Use the exact conditional test of whether the highest-order log-linear term on a set of binary positions is the same on two DNA versions. Hold all proper lower-order tables fixed separately, and fix the complete patterns pooled between versions. With strata, do this in each stratum, allowing a separate common higher-order term in each. Unknown calls do not form a third biological state. Only complete observations on the specific subset enter the test. This is a test of the available complete-case distribution, with no correction for selection into that population.

There are three distinct questions.

1. Could the two sample sizes, even with the most favorable possible patterns, reach a threshold? Derive a sharp bound by balancing the donor counts in a parity exchange. Verify it by exhaustive enumeration on small tables, against the Fisher bound for one position and by explicit witnesses.
2. At the actual lower-order margins, does more than one arrangement remain? If so, could any arrangement reach the threshold? Count exactly. Use a one-sided level of 0.05 for a single direction fixed in advance and a more stringent reference of 0.05/742 for comparison with the edit screen. Let either direction qualify as a potential opportunity. This calculation does not select the better direction and declare it significant.
3. Is any actual table unusual? A real search in either direction must account for both directions, every planned position set and each search family. Report an exploratory check separately. Never estimate a discovery rate from the count of possible tests. Neither the number of eligible triples nor the number of possible calls measures independent sample size.

## Mouse coverage check

Use the [66 hybrid regions](../visibility/DATA.md#hybrid-mouse-data) and the two main libraries CI and CII from the same clone. Reuse the endpoint-deduplicated fragments already selected for the four original positions. Extend to all shared, sequence-identical labeling contexts, including those with zero recorded readings. The main grid uses GCH. The dual grid adds both enzyme contexts, and the no-GCG grid omits overlapping targets. Analyze these grids separately. Also repeat the primary grid on the stricter alignment subset. No substitution of sites with better outcomes.

* For all individual positions, pairs and triples, record the number of candidates, the number with at least one complete row per version together in a library, and how many could vary at the given depths. Compute the sample bound, actual support, and best possible tail at the stated thresholds. Combine library-specific shifts by their sum. At an endpoint the joint tail is a product, so no independence between overlapping triples is needed. Combining strata assumes independent fragments. Keep each library's summary as a check.
* For triples give a separate summary requiring both gaps to span 50 bases. Also describe triples at the original four selected positions. For the main grid, rescore the available evidence in either direction at 0.05 divided by twice the number of individual, pair and triple choices together in all regions. Use this only for a sensitivity check to the number of comparisons. Multiple regions overlap within a common biological preparation. Do not interpret this as validation of a predicted effect.
* Keep original and expanded results separate. The original 132 stored model probabilities supply no forecast for new sites. The question is whether there is room to evaluate a future forecast. The goal is to distinguish a hard measurement problem from an impossible conditional comparison in the data we have.

## Limits

This is conditional resolution, without a random tie-breaking coin. Even the best attainable tail is **not** statistical power. Passing the bound can require almost ideal arrangements. Failing a conditional bound does not exclude other estimands, more data or external assumptions. A version difference on a chosen set of calls cannot identify an edit as causal or a TF as bound. No additional model runs are part of this plan.
