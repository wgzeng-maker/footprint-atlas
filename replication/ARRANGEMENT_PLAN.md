# Does the model know more than the distance between sites?

This follow-up was designed after seeing strong pooled evidence of co-protection and weak evidence about differences between versions. It reuses the **same** mouse data. This is an exploratory check of an existing four-position forecast, with no new SMFNet run or external preregistration.

## Fix two summaries simultaneously

Use all 2,645 primary mouse fragments at the four complete control positions in their original order. These positions are shared by the two versions. Work separately within each region, version and library. Hold fixed both the number of protected calls on **each fragment** and the number of protected fragments at **each position**. Consider all binary matrices with those margins, keeping rows labeled. This controls for differences in individual site frequencies and overall levels of protection across molecules under an additive log-odds model. It does not remove every artifact.

Score the conditional log probability of the observed matrix for each forecast. Compute the normalizing sum over all compatible arrangements by dynamic programming, including all weights for distinct labeled rows. Report fixed strata and effective variation. A stratum with just one compatible matrix cannot discriminate forecasts and contributes zero to each difference. Keep zeros in averages. Do not score only unusual configurations.

## Locked comparison

* **No spatial term.** All compatible matrices are equally likely. This covers arbitrary site and row effects additive in log odds.
* **Distance alone.** A symmetric two-state spatial chain assigns adjacent sites at distance `d` the probability `(1 + exp(-d/L))/2` of matching. Use the product along the four sites. Test `L = 0, 5, 10, 20, 40, 80, 160, 320` bases. Zero means independence. Select the value maximizing the summed conditional log score across regions and versions in CII, breaking ties toward smaller L. This parameter describes spatial correlation only.
* **SMFNet.** Use the archived 16-pattern distribution for each specific DNA version at these four sites. No tuning or additional masking. This restricted prediction need not match a full-window simulation.
* **Same prediction for both versions.** Use the normalized geometric mean of the two predicted probability vectors. Averaging in log space preserves shared interactions while suppressing differential ones. As a check also swap the two versions' forecasts.

Evaluate in CI. For each of 66 regions add the two version-specific conditional log scores. Report gains over the uniform model, over distance alone and over the common forecast. The main comparison for added predictive value is the correctly matched forecast versus the distance model. The contrast with the common forecast asks about version-specific information. Use equal-region means and a paired percentile bootstrap with 10,000 whole-region samples using NumPy seed 4021. Report the sum as an interpretable conditional likelihood ratio in log units. Repeat in reverse as a sensitivity analysis. Keep library roles separate. Report changes under the tighter mapping flag at fixed settings. Do not pool the two directions to claim independent replication.

## Validation

Check against brute force on small matrices. Verify invariance to arbitrary site and count reweighting, row order, recoding protection and accessibility with the corresponding change of forecasts, and allele relabeling. Check uninformative matrices, impossible margins, and a known spatial positive. A comparison supported by very few informative regions, unstable under a few regions or changing sign between libraries should remain tentative.

This question concerns how calls are arranged **on a measured molecule**. It cannot tell us what protein bound, how much a specific edit will change the cell, or what happened first.
