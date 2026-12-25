# Would the mouse result survive different pairings?

The frozen [comparison](PLAN.md) helped on background windows and did not clearly help on active ones. This diagnostic was designed after seeing that result. Its purpose is to detect dependence on the hash order or the assignment of the six slopes to distances. It cannot establish a new confirmatory finding.

## Remove the arbitrary matching order

First verify the observed pair counts and contributions by a second implementation using positions and explicit loops. Then use every unordered pair that satisfies the original matching constraints. In a uniform random matching of a group of `n` molecules, the probability a specified pair is matched is `1/(n−1)` when `n` is even. For odd `n` leave a random molecule out. Both specified members survive with probability `(n−2)/n`, then their pairing probability is `1/(n−2)`. The product is `1/n`.

At each region take the ratio of the **expected sum of error reductions** to the **expected number of scorable pairs**. The weights above give this ratio exactly. It is not the mean of ratios over random matchings. Include every region with positive expected support, and separately restrict to the original set with a scored disjoint pair. Continue to weight regions equally. Bootstrap regions, never the overlapping pairs (10,000 draws, seed 25881).

## Check whether the distances matter

For each of the four group and mask combinations compare the original human forecast with the mean of the six slopes used at every distance. Also report its rank by error reduction among all 720 permutations of the six coefficients, including the original. Use the same eligible sites, pairs, bands and region weights in each comparison. A band enters the loss if a pair has at least one measured target there. The rank is descriptive. Distances are not exchangeable observations, so it is not a p-value. Report band contributions and do not fit a new ordering from mouse outcomes.

Finally report the active minus background difference in the original disjoint-pair estimates and in the all-matching calculation. Resample whole regions separately in each set. This describes the analyzed panels. Differences in sequence content, missingness or ascertainment prevent attributing any gap to activity alone.
