# When is the shortcut responsible for a poor forecast?

The local comparisons showed that a 147-base threshold can be almost certain under an independent-position approximation. We want to understand whether this comes from the input profiles, our rule for combining them, or both. This is an exploratory diagnostic on the **same** 83 human regions. We have already seen rankings and outcomes at selected locations. We record this before evaluating all placements or fitting a correction. There is no new validation set.

## Keep positions fixed

Use every eligible 15-base and 147-base placement defined for the profile comparison. Start on every base. Exclude the central 65 bases. Use identical grids for the two versions. Keep all reads, score each orientation separately, then give them equal weight. Within a region give all eligible starts equal weight. Averages over regions give each region the same weight. Overlapping spans share information. They are never counted as independent repetitions. Use only the existing two fully masked profiles for choosing forecasts.

## Separate two sources of discrepancy

For each span use the original at-least-half label. Compare the following fractions of high molecules in each version.

* **Recorded** keeps marks on their original molecules.
* **Shuffled** is the expectation after shuffling each position separately among the measured molecules of the same version and orientation. This preserves the tally at every position while breaking their relationships. No random shuffles are needed.
* **Independent forecast** combines the SMFNet profile as independent probabilities, as in the location comparison.

Report the signed gap in percentage points. The gap between the independent forecast and recorded molecules is the sum of the profile difference under the shortcut (forecast minus shuffled) and the linkage difference on measured data (shuffled minus recorded). Opposite signs can cancel. These are finite-sample descriptions of recorded calls. The latter comparison borrows the actual site totals and is ineligible as a DNA-only forecast.

## Try a correction that changes no single-position probability

In one extreme all marks are independent. In another the same random percentile is compared with each position's protection probability. The latter gives the kth largest probability as the chance that at least k marks are protected. A mixture of these two constructions preserves every individual rate. It need not be the true dependence structure and these constructions are not universal bounds.

For each scale, fit one mixture weight in [0,1] to the per-version high fractions across the initial 44 regions, giving each molecule with unresolved status a half contribution while fitting only. Also fit a linear prediction from the mean of the protected probabilities at that scale by least squares on those regions, clipping its predictions to [0,1]. Evaluate on the additional 39 regions with both outcomes of each unresolved label allowed.

1. **Frequency.** Compare mean squared error of the mixture against independent, common percentile alone, raw mean of the probabilities, calibrated mean and a constant learned on the initial regions.
2. **Difference between versions.** Without refitting, compare the error in the predicted alternative-minus-reference change against the same baselines. The constant now predicts zero.

Keep the two tasks separate. Paired loss differences are linear in the unknown outcome. Give conservative upper and lower bounds using the endpoints, and remove each chromosome in turn. Also report the number of regions favoring the mixture. To recommend using the shortcut beyond this check, require lower error than the independent and simpler baselines under the adverse endpoint, including each chromosome deletion. A benefit for absolute frequencies alone cannot justify ranking sequence changes. No further method selection on these panels.
