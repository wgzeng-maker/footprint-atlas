# Would the result survive the missing calls?

Question added after the counts of fully observed, bracketed separations. Some separations are unobservable or ambiguous because of missing readings. The selection can make single-mark examples disproportionately easy to count. Extend the same definition to the entire supplied measurement grid, filling every missing grid value with an unspecified binary mark. Do not interpolate bases with no assay position. Count each boundary once for each whole molecule, including any that become measurable on a completed row.

## Outcome

S is the number of fully bracketed neighboring long runs with a single intervening accessible mark. M is the number with two or more intervening accessible marks. The target is total S divided by total (S + M) over all reads in each group, whenever that denominator is positive. This is a pooled finite-table target. It differs from a mean of regional fractions. The complete local evidence contributes fixed events to every completion. Compare directly with the pooled ratios in [the preceding analysis](BOUNDARIES.md).

## Calculation

Enumerate **attainable count pairs**, avoiding an independent choice for every link on a molecule. Bound the ratio over completions by maximizing and minimizing a linear combination of counts on each row. Require exact integer agreement and an attaining witness in counts. Compare with the original ratio on complete portions, two uniform fills, and a conservative bound that optimizes S and M separately. Verify the attainable counts against exhaustive enumeration with the upstream caller on small cases. Use the published 70 bp definition and 50 bp edge threshold. A fully bracketed run is internal.

Use all original retained rows, then rows with three or more measured positions (the caller requirement), at least 85% recorded positions, at least 95%, and finally fully measured rows if any, with thresholds applied before completion. As a separate sensitivity, keep only those with at least one already fully bracketed break. Report input and effective row counts. If there is no denominator say so. The covered subsets need not represent all molecules. An extreme fill is a logical possibility subject to the caller and observed grid alone. No probabilities or biochemical preferences are assigned. A wide interval establishes the need for extra information or assumptions for this target. It is not an error bar on a recovered biological quantity.
