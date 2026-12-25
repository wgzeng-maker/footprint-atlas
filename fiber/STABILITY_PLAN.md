# Does the difference involve more than total protection?

This was added **after** seeing excess variation across 44 regions in the [data-only test](MEASUREMENT_PLAN.md), with a one-sided permutation p of 0.0002, and no single position or pair passing its threshold. The largest region contributed about a fifth of the net excess. All four groups defined by DNA version and alignment orientation contain ≥11 molecules per region. We have not examined test-region checkpoint accuracy. The checks below are exploratory and reuse these data.

Hold the same complete positions and decompose the mean squared frequency difference at each region into two parts.

* **Amount.** Square the difference in average protection across the window.
* **Location.** Subtract that average difference from each site's difference before squaring and averaging. This removes a uniform offset. A nonzero residual can arise from uneven chemistry or a shift in the mixture of molecules, even in the absence of a change in pairwise dependence.

For a second check, compute each version difference separately on forward and reverse read alignments. Take the mean product of those two difference vectors across positions at a region. A positive product rewards matching direction on distinct molecules in both orientations. Split the product into amount and location in exactly the same way. The two orientations are technical subsets from the same experiment.

Use an independent implementation of whole-molecule permutations within region and orientation, 19,999 draws with seed 40387. Verify the original null mean analytically. Apply an upper-tail threshold of 0.05/6 across the two sets of three statistics as a descriptive safeguard. Use the same draws across all reported subsets. Report full results, removal of the strongest prior region (1-06), all single-region deletions, regions with perfect tag agreement, each omitted chromosome and scoring beyond 32 bases of the variant using the same molecules. Sensitivity comparisons do not create new discoveries. Keep arithmetic decomposition, hypothesis tests and biological attribution separate.
