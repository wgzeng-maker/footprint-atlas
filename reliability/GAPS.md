# Do the gaps between measurable sites matter too?

Added after both groups had passed through the primary and secondary checks, before the new thinning experiment. This is exploratory in both groups.

## What this tests

The main calculation keeps the list of assayable sites fixed. A missing call on that list can be represented by a question mark. DNA between neighboring sites has no column at all. A guarantee about a row of marks can change when the list changes.

For a controlled test, use earlier recordings to create two sparser lists in each region.

1. Retain the cytosines with an upstream G, including GCG, and delete the other assay positions (HCG). This uses the same removed columns as the previous context test. Now we actually remove them from the coordinate vector used in the caller.
2. Retain the same number of columns, chosen by a separate uniform random permutation of the sites in that region. Use the project seed with prefix `thinning/` and the source interval. One random mask per window. No stratification by the measured values.

Keep every original missing call. Require at least three retained positions for the published caller. Use all pairs in the original 20–250 base range with an interior column on the full grid and both endpoints on the retained grid. An adjacent retained pair is allowed. Reference eligibility, original classification and minimum counts are as in [the primary protocol](PLAN.md). Always compare the same rows and anchor coordinates. Population membership may still change when the definition of long changes.

Compare three representations of exactly the same observed subset.

* The sparser grid alone. Classify the shorter table, challenge a positive proposal by filling remaining missing values with zero, and use exact frequency bounds on the shorter grid.
* The sparser observations padded with unknown values at the original positions. This is an oracle for the removed coordinates. It cannot tell the original hidden marks apart. Check whether a sparse claim would survive that uncertainty, using its original direction. Also compare with proposals recalculated on the padded grid.
* The recorded locally complete segment on the original grid, used only for scoring.

Count disagreements among sparse proposals that pass the one-extra-call check on their own grid. Separate missed breaks (both long in the reference but in different runs) from failures of either long label. For disagreements involving a lost break show an actual recorded row. Check how many sparse guarantees survive the conservative full-grid audit. Check that the padded rule covers the original reference, including at the population level. Report the fraction of sparse intervals excluding the original group share, and strict majorities contradicted by the original data. A tie in the reference does not count as a reversal. Conditioning on both long at some stage can leave no qualifying molecules. Keep empty and possibly empty denominators separate. Report subsets by whether a removed site lies strictly between the anchors, by whether the anchors become adjacent, and by the longest stretch without a retained site between them (0–14, 15–29, 30–59, 60+ bp). Give region averages and raw counts. These subsets overlap.

## The original measured results

For each earlier half-sample confirmation, compute the longest interval with no eligible position between the two anchors. Count how many of the repeated majorities are exposed to a wholly invisible 5, 10, 15, 20 or 30 bp internal break by geometry alone. This is an opportunity for ambiguity. No assertion that such breaks exist or follow a particular length distribution. Recalculate the held-out decision at long thresholds 60 and 80 bp, using the same 50 bp border. Keep the selected pair fixed. Count loss of eligibility separately.

## Limits

Deleting a recorded column is a proxy for an assay blind spot. Real blind sequence, edits that change the measurement pattern and a different experimental chemistry need not act like this. The original grid is itself sparse. We can test how much an interpretation depends on the grid. We cannot estimate the biological probability of a hidden protein, or exhaust every source of measurement error. The two demo sets are from one study. This extension reuses the same windows. No change in the primary decision rules.
