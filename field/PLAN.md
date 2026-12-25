# Can a short list made from real molecules survive a fresh sample?

Recorded before fetching or scoring the additional measured windows. This is a local analysis plan. The previous mouse simulations and human comparisons informed it.

## Scope and selection

Use the public GM12878 Fiber-seq source and [original coordinate filters](../fiber/SELECTION.md) on every remaining autosome, excluding 1, 3, 6 and 20. These chromosomes have not entered our earlier human comparisons. Use all eligible regions after the same 50 kb spacing rule. No replacement for failures. Use the same reference, alignment checks, upstream decoder, common A/T targets, orientation and haplotype filters as the [earlier study](../fiber/DATA.md). Drop positions within 32 bases of the variant, inclusive. Do not run the neural network. Keep sequence, genotypes, read identifiers, per-read calls and absolute coordinates out of the repository.

These are fresh regions from one existing study. A result here tests the strategy of screening from a small set of measured molecules. It cannot validate simulated mutations, demonstrate a causal effect of a single variant or establish a binding mechanism. Even with enough molecules, the two haplotypes can differ in other ways.

## Fixed split

Require at least 16 qualifying reads in each of the four DNA version by alignment orientation combinations after the original panel checks. Within each combination sort by the existing digest of the read identifier. Use the first eight as the pilot. This gives 16 reads per version with equal orientation counts. Keep **all** remaining reads for checking, separated into the two orientations. Require at least 64 common sites fully called in the pilot and at least 64 of those fully called in the check. Use pilot positions alone for ranking. Use the latter intersection for the outcome. Never replace unknown marks by protected or accessible calls. Keep an exclusion ledger. Test coverage and selection effects explicitly.

## Compare at one budget

Give each region equal weight. Keep the ceiling of 287/790 of the eligible regions per rule, matching the earlier mouse budget. Break ties by region code. Compare

* the mean absolute change in protection across pilot positions (the cheap rule),
* the mean absolute change in agreement across all distinct pairs on the same pilot molecules (the more expensive rule),
* the absolute change in the window mean, the largest single-site change and the largest pair change as descriptive alternatives,
* uniform random selection, whose expected selected mean equals the full-panel mean.

The **primary endpoint** is the mean over distinct position pairs of the product of two signed changes in agreement, one for each check orientation. Each change is alternative minus reference. An agreement is either both protected or both accessible. A positive cross-product measures a same-direction difference on separate molecules. Under equal orientation effects its expectation is the mean squared change, without the upward noise bias of squaring one estimate. Never take a square root or truncate negative estimates.

The **primary contrast** is the mean endpoint of the pair shortlist minus that of the cheap shortlist. The first secondary contrast is cheap minus random. Include selected counts, overlap, rank boundary ties, direction after leaving out each chromosome and descriptive 95% percentile intervals from 10,000 paired resamples of whole chromosomes, reranking within each resample (NumPy seed 74123). Use the same resamples across methods. Report the original result regardless of sensitivity. Prefer the more expensive rule only if the primary lower limit is positive and every leave-one-chromosome-out contrast favors it. A cheaper screen still needs positive evidence versus random to recommend it for this setting. Uncertainty is across genomic regions in this panel. The orientations do not constitute replicate cultures.

## Diagnostics

Repeat for the product of single-site changes and for the product of changes in excess agreement. Excess means observed agreement less expected agreement under independence at the two observed site frequencies, using the unbiased sample covariance correction within each version and orientation. This quantity can change with the margins even under a shared biological process. It is a diagnostic, not an isolated measure of cooperation.

Test sensitivity to deleting the region with the largest primary endpoint, restricting pairs to distances of at least 64 bases, changing the budget to one quarter and one half, and reversing which eight reads are used for the pilot within each combination. Examine differences in missingness and site counts. Independently recount the primary endpoint from binary agreements. Keep technical checks separate from claims about edited DNA.
