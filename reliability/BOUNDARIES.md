# Count a break once per molecule

An all-pairs screen can count the same accessible mark many times. The terminal example counted 117 pair occurrences depending on a single mark on one row. The following descriptive check returns to the gap between two neighboring long protected runs. It is a secondary analysis after the paired deletion comparisons.

Scan every assay column of each original cropped row in order. Find the exact pattern

`accessible / protected run / accessible run / protected run / accessible`

Require all listed positions in that pattern to be recorded and each protected run to have length at least 70 bases by the authors' midpoint rule. A physical gap between assayed sites is allowed. Count each intervening accessible run once, including overlapping patterns when three long runs occur consecutively. A missing observation anywhere in this local pattern disqualifies that case. No distance restriction. The resulting denominator represents a selected class of **observed** separations. Selection can favor shorter gaps and closely spaced runs.

What fraction are supported by just one recorded accessible position? If that one column were absent, no recorded break would remain between the two long labels. Verify that the single-position tallies agree with the new scanner when using all pairs. Report per-region, per-occurrence and per-read summaries. Give the fraction among the simpler subgroup with at least two readings in each protected run. Repeat the size definition at 60 and 80 bases. Also count how many unique pairs of protected endpoints these individual separators can create by multiplying the numbers of readings in their left and right protected runs.

This statistic cannot count unobserved breaks. It does not establish that an accessible mark is accurate or that the neighboring runs correspond to two proteins. It is an audit of the support for annotations on the supplied grid.
