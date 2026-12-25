# What the bounds mean

[Results](README.md) · [Original-label comparison](../docs/reference-plan.md) · [Missing-call calculation](MASKS.md) · [Implementation](../footprint_atlas/compatibility.py)

## Data and assumptions

Use four labels, LL, LH, HL and HH, in that order. An original or alternative molecule contributes one unit of mass. A high flank has at least the specified percentage of protected calls among **all retained positions on that flank**, including missing calls in the denominator. At a site, 1 means protected, 0 accessible, and −1 unobserved. For each unknown the underlying call can be either 0 or 1. Known calls are treated as correct. There is no independence assumption about which values the unknowns take when bounding the group shares.

The extrema are conditional on the included molecules, eligible positions, group definition and observed values. They describe uncertainty attributable to missing information. Sequence selection, model and measurement error, population sampling and variation in effective detection time are different uncertainties.

## Which labels can a row carry?

With `n` sites in a flank, `c` known protected calls and `u` unknowns, protection ranges from `c/n` to `(c+u)/n`. A high label is possible if the upper endpoint reaches the threshold. A low label is possible if the lower endpoint is strictly below it. The two flanks use disjoint sites. Their allowed labels therefore form a Cartesian product. A row can be assigned exactly one, two or four of the four possible labels. In the latter two cases it ultimately belongs to one label, but we do not know which.

Write the allowed set for a row as $A_i$. The lower and upper counts in group $g$ are the number of rows with $A_i=\{g\}$ and the number with $g\in A_i$. For computation we encode the four choices with bits 1, 2, 4 and 8. For example, 10 represents LH or HH. In the CSV histograms the 15 entries separated by `|` are counts at masks 1 through 15, in order. Internally a leading entry for the empty set is always zero. The report preserves the joint possibilities. A table with just the four ranges can lose information.

## How far apart must two distributions be?

Total variation between two fully specified distributions is half the sum of their absolute share differences. Equivalently, it is the largest difference in share for any subset of labels. It can also be written as one minus the maximum mass they can share.

For a subset of labels $S$, define $F_X(S)$ as the fraction of sample $X$ forced to be in it, and $P_X(S)$ as the fraction that can be in it.

$$
F_X(S)=\frac{1}{n_X}\sum_i \mathbf{1}\{A_i\subseteq S\},\qquad
P_X(S)=\frac{1}{n_X}\sum_i \mathbf{1}\{A_i\cap S\ne\varnothing\}.
$$

Allow a row to distribute its mass over its possible labels. The exact smallest and largest distances of the two frequency distributions are

$$
D_{\min}=\max_S [F_X(S)-P_Y(S)],\qquad
D_{\max}=\max_S [P_X(S)-F_Y(S)].
$$

**Why the lower bound is sharp.** For any completion, the share assigned to $S$ by $X$ is at least $F_X(S)$, but $Y$ can supply at most $P_Y(S)$. This proves the inequality. To prove attainability, put one node for each left row, four nodes for labels and one node for each right row between a source and a sink. Limit source-to-left and right-to-sink flow by the normalized row weights. Give every compatible left-to-label and label-to-right edge unlimited capacity. Each flow unit matches mass with the same label on both sides.

In a finite cut let $S$ be the labels on the source side. A left row can remain there only if all its choices are in $S$. A right row must be there whenever any of its choices is in $S$. For fixed $S$ the cheapest cut therefore costs $1-F_X(S)+P_Y(S)$. Minimize this over the label subsets. By the max-flow min-cut theorem the largest matched mass is $1-D_{\min}$. All unmatched row weight can still be assigned to allowed labels. Any additional overlap would contradict maximality of the flow.

**Why the upper bound is sharp.** For a fixed $S$ put every eligible left row inside and every eligible right row outside whenever possible. This attains $P_X(S)-F_Y(S)$. A maximizing subset always exists because there are only 16 choices. The full set supplies the candidate zero. Complements account for the reverse direction.

**When rows can be indivisible.** With equal sample sizes, integral capacities in units of one row imply an optimal solution matching whole rows. For different sizes we scale by the product of the two sample sizes. A matched row can split among several labels. The minimum then gives a conservative lower bound for assignments that must keep each individual row intact. Example — one ambiguous row that permits LL or LH can match two equally weighted definite rows, one LL and one LH, only if splitting is allowed. The maximum always uses whole rows. The continuous interval contains every possible distance. It need not consist solely of values achievable with unsplit observations.

The [independent computation](flow.py) directly connects compatible left and right row types and finds augmenting paths with integer capacities. It never enumerates cuts. The [small-case tests](../tests/test_reference.py) also compare the extrema with all literal assignments for every pair of two-row choice histograms, including choice sets more general than the flank rule produces.

## Why testing each group separately can miss a discrepancy

In [W75](results/windows.csv), the four original prediction counts are 8, 21, 18 and 81 out of 128. Measured ranges are 11–72, 3–71, 25–92 and 66–140 out of 194. Every individual predicted fraction fits. LH and HH together need 102/128. At most 144/194 measured molecules can be in that union. The two upper limits cannot be added because some rows appear in both. The gap of 5.46 percentage points is an empirical discrepancy before any sampling model.

The `single` diagnostic uses subsets containing either one or three groups, so it includes both directions for each single group. `joint_only` counts strictly positive gaps when that diagnostic is zero. `witness` supplies a maximizing label subset. In a tie we choose the fewest labels then the smallest bit mask. All threshold decisions compare integer counts before rounding.

## How much does retaining the pairing add?

Here the baseline keeps the two percentages of high protection, one for each flank. It throws away which left label went with which right label. A flank can contain many measured positions. This baseline differs from checking the four group percentages one at a time.

For a side $j$, let $H_j$ be the two labels high on that side. The possible fraction high in sample $X$ is the entire interval $I_{Xj}=[F_X(H_j),P_X(H_j)]$ under fractional allocation. Let $d_j$ be the gap between the two samples' intervals, zero for overlap. The smallest joint total variation required by the separate percentages alone is exactly

$$
D_{\mathrm{separate}}=\max(d_{\mathrm{left}},d_{\mathrm{right}}).
$$

Taking a marginal cannot increase total variation. This proves the lower bound. For attainability, choose closest endpoints or a common point in each pair of intervals. Both choices are possible at the same time because each original row permits a Cartesian product of left and right labels. After discarding pairing, we can rearrange the two columns freely within a sample.

To construct two compatible tables, use a uniform variable on the unit interval. For each side $j$, make the two samples disagree on the first $d_j$ units of the interval. Assign high there to the sample with more high labels. On the rest, assign high to both samples on a segment of length equal to the smaller high fraction, and low to both elsewhere. This fits both marginal frequencies exactly. The disagreement intervals start at zero for both sides, so the fraction on which the full labels disagree is their larger length. Total variation is at most the disagreement probability in any such construction. This proves equality. With equal integer sample sizes one can perform the construction in row units.

The difference $D_{\min}-D_{\mathrm{separate}}$ measures the increase in the lower bound from keeping the pairing. It is nonnegative by construction. For example, samples split equally between LL and HH versus LH and HL have equal high fractions on each side while the four-group distance is one. A positive gain alone cannot establish a change in association or protein interaction. Even independent flanks with slightly different high rates can yield a gain, and finite sampling affects the comparison.

The software uses integer products for threshold decisions. An edit is added by the paired rule exactly when the separate minimum is strictly below ten points and the paired minimum is at least ten. The [independent recount](flanks.py) spells out allowed labels and uses [matching](flow.py) for the paired result. The [tests](../tests/test_reference.py) enumerate all pairs of possible marginal counts and all compatible joint tables with up to five rows per sample.

## What varies inside a group?

A per-position value can itself influence whether the molecule qualifies for a group. Among $n$ definite members, suppose $m$ have a known value at the position, of which $z$ are protected. Let $a$ be the number of optional members that can join **with a zero at this site**, and $b$ the number that can join **with a one**. These sets can overlap. The position's protection fraction is bounded by

$$
\frac{z}{n+a}\quad\text{and}\quad 1-\frac{m-z}{n+b}.
$$

The lower endpoint includes every optional zero and sets unknowns among definite members to zero. The upper endpoint reverses that logic. For a missing flank position, fixing the bit can remove an allowed label. The implementation checks the threshold again with that bit fixed. Each position's interval is sharp individually. Optimizers for different positions or groups need not be simultaneous. The software withholds the conditional proportion if there are fewer than five definite members.

For the mean over all outside sites, group membership depends only on the flanks. Each optional row can be included or excluded independently of its outside values. For a fixed number of additional members, the smallest possible mean takes the smallest optional lower bounds, and the largest takes the largest upper bounds. Scanning all group sizes supplies the exact extrema. Averaging independent per-site bounds would generally be looser. [Implementation](../footprint_atlas/observability.py) · [Enumeration checks](../tests/test_math.py)

## What the mask transfer assumes

For each complete model row and each measured original mask, keep the predicted values only where that original row has readings. This is an exact Cartesian product. It represents the empirical product of the two distributions, conditional on the window. We repeat the same operation with the same masks on edited predictions. This deliberately places each predicted configuration under all measurement patterns, assuming that the original masks can apply to both sequences independently of configuration. We do not use the hidden model values to constrain completion. The fully known difference is one feasible completion and must fall within the range. Knowing that the difference exists in the full predictions does not make it recoverable from the reduced data.

This operation does not increase sample size. The rows reuse predictions and masks extensively. Missingness may genuinely depend on sequence, structure or experimental artifact. The software refuses this projection across different assay grids even in shared-site mode. In the bracketed subset, require at least one actual call before the first flank and one after the second. We use this subset only where there are at least 20 qualifying rows. This gate changes the question. [Selection checks](SPANNING.md) · [Extra predictions](REPEAT.md)

## Reproduction

Run `make reference`. The scripts compute into memory and compare with the public tables. Each script also has an explicit `--write` option to regenerate its own files.

* [pack.py](pack.py) selects the 110 matched original windows through the [existing reader](../hidden/saved.py). That reader verifies the archive, context and mapping hashes. Each unedited matrix becomes a row of [mouse.csv.gz](../footprint_atlas/mouse.csv.gz) with ordered offsets, row count and hexadecimal row-major calls. Byte values 0, 1 and 2 encode unknown, accessible and protected. The CLI checks SHA-256 of the decompressed table and each coordinate vector. No read identifiers enter this file.
* [run.py](run.py) computes placement totals two ways, using cumulative counts and gaps between known marks. It checks the minimum distances for all windows and group settings against direct matching. The [per-window coverage table](results/observability.csv) weights positions on each sequence. The [pooled table](results/coverage.csv) divides sequence totals by all starts and call totals by all start–row combinations.
* [masks.py](masks.py) partitions empty intervals and recomputes both distances for every supported edit at each setting. `*_window_rate` averages per-window fractions. `*_window_median` is the median of per-window medians.
* [spanning.py](spanning.py) rechecks the bracketing requirement on the same 719 edits. [repeat.py](repeat.py) checks both mask rules on all 102 available additional batches, recording the fixed subset's signed contrast where applicable.
* [flanks.py](flanks.py) recovers the original complete groups from the earlier [patterns](../variants/results/default/patterns.csv) and both masked comparisons from the archived histograms. In [flanks.csv](results/flanks.csv), divide `left`, `right`, `joint` and `gain` by `units` to obtain fractions. `extra_joint` is already a fraction, the total variation on complete supplemental draws. Empty fields mean no additional comparison. The paired mask counts use the product of masks and draws as units, never as an independent sample size.
* `make workflow` independently verifies the release CLI outputs against these ledgers, the original packed calls and previous studies. The [reproduction guide](../docs/reproduce.md) distinguishes offline verification from optional raw-data extraction.
