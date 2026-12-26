# Do additional DNA versions constrain the hidden overlap?

This is a follow-up on the previously studied [eight-hour reporters](../swaps/README.md). We know the prior results, including the results of the [two-version check](../movement/README.md). The comparison below is specified before fitting the many-version models. It is a retrospective analysis.

## Primary panel

Read the 162 edit and position pairs and four samples in `swaps/results/eight_hours.csv`. Reconstruct the ten sequences per background and assert that every repeated count is identical. Use the two outer positions in each of nine blocks. Treat the backgrounds, readout positions and samples separately. A panel fixes one of each (72 panels of ten sequences). Never count an intermediate sequence twice. For the main comparison restrict each sequence to jointly readable rows at these two positions.

## Mathematical control

At a given pair, ask if **one common pair of continuous ranks** can give all the observed overlaps. Allow each sequence its own two thresholds, fixed by its single-position rates. Use a probability matrix with row and column masses given by consecutive observed thresholds. Require each lower-left cumulative probability to match the measured fraction unmarked at both ends. Minimize the largest absolute error in joint fraction across sequences. Compare with the best error allowed by checking every two sequences separately. A larger error is evidence that simultaneous consistency adds a mathematical restriction at these empirical counts. No sampling conclusion follows.

Repeat the compatibility calculation allowing incomplete records. Fix each missing-positive total by rounding its site-specific observed rate times the number of missing calls, then allow any overlap inside the resulting interval. This is an assumption and a continuous relaxation of the interval, not reconstruction of missing labels. Check how robust the panel conclusions are to that choice. Look separately for direct two-sequence violations that persist without that assumption.

## Prediction with one version hidden

Use each replicate label for scoring and the other replicate label in the same series for training. Hide one sequence's overlap in the target sample and withhold the same sequence from the training panel. Supply the individual site frequencies on jointly readable rows, no other pair counts from the target sample. For a replacement of block k, the held version has k intact motifs. The earlier version has k−1.

* Score the 72 changed-block examples first (four directions with 18 examples each), then the 576 other-block examples. The latter reuse the same constructs. The configurations in one library, alleles and probe pairs are not independent biological replicates.
* Compute the interval with site totals alone, after adding just the earlier version, and with the nine training versions. Use the common ranking with the smallest uniform tolerance needed to fit the nine training overlaps. Also check the pairwise inequalities at **the same tolerance** and the earlier version alone at that tolerance. Separately show the earlier version alone with zero tolerance. Use interval midpoints as point forecasts. Report widths and how often the actual held overlap falls inside. Width alone is insufficient.
* Compare absolute error on the joint fraction with independence, copying the previous version's log odds ratio, the average log odds across the nine other versions and the average over those in the same block state (intact versus scrambled at the readout). Fall back to the nine-version mean for an empty stratum. Add 0.5 to each cell for the log odds estimate. Include access to the exact sequence in the other replicate as a separate reference only.
* Claim predictive value for the common-rank midpoint only if it beats independence, previous odds, mean odds and motif-stratified odds in **all four** changed-block comparisons. Evaluate the value of joint versus two-at-a-time consistency separately. Report any conflicts. Do not retune tolerance after seeing the outcomes.

The held-out sample shares its assay and design with the training sample. The score concerns overlap at known site frequencies. This is neither a DNA-only forecast nor a test of mouse variant effects. No molecules are followed over time.
