# What could the four-position experiment detect beyond pairs?

A synthetic test exposed a limitation in the [arrangement score](ARRANGEMENT_PLAN.md). The model favoring even numbers of protections differs sharply from the model favoring odd numbers, even with identical single and pair frequencies. Once we fix how many positions each molecule protects, even versus odd has already been specified. A forecast cannot earn any credit for that difference in this score. The earlier compression comparison is useful for prediction but is not a direct test of an irreducible four-way effect.

## A direct count before interpreting the difference

On the same measured four-site groups, hold **the six observed pair tables** fixed within each locus, library and version. These determine the sample size and all four column totals. Enumerate **every** histogram of four-position patterns with those six tables. Count how many groups permit more than one histogram. Repeat with the additional requirement of the observed per-molecule protection totals. Distinguish alternative histograms from permutations of labels. Retain all groups, including zeros, in comparisons. Show primary and strict alignment filters in both libraries.

The probability of one feasible histogram under an exchangeable forecast is proportional to its multiplicity times the product of its predicted word probabilities. Without fixed row totals the multiplicity is the multinomial count. With fixed row totals it counts permutations inside each total class. For any strictly positive forecast containing only single-site and pair terms in log probability, all compatible labeled matrices have the same weight. The same remains true with arbitrary count effects when row totals are fixed. The conditional reference assigns probability in proportion to multiplicity alone. A full model can improve on this reference only when the observed pairs leave something to predict.

Report conditional log gains of the archived SMFNet forecast against that reference. Keep matched and shared forecasts separate. This is exploratory on the same observations. A stratum with only one possible histogram supplies **zero** evidence on these contrasts. Show whole-region means across 66 regions with the existing paired bootstrap. If the informative strata are scarce, prioritize the count over the score. Never turn a unique histogram in a small sample into a general theorem that pairs always suffice.

## Checks

Compare with exhaustive enumeration of labeled small matrices. Include pair models with arbitrary main effects, a synthetic parity example that must be distinguishable before conditioning on totals and indistinguishable afterward, and a three-position contrast that survives both controls. Verify that all reported alternatives reconstruct every prescribed pair count and that the observed histogram appears exactly once.
