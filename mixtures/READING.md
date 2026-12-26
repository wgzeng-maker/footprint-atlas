# Matching two independently sampled molecules

[Question fixed before the recount](MATCHED.md) · [Main comparison](README.md) · [Source files](../docs/reproduce.md#optional-paired-read-audit)

## The question

Select one early read and one late read, independently. Keep the pair when their edge patterns agree. How much more often is the late promoter highly marked? This is the difference in the two proportions among those pairs. It can remain positive even if looking only at the promoter cannot beat a large pattern table in a timing quiz.

The same pattern may occur thousands of times. Imagine 90% of early molecules and 90% of late molecules carry pattern A, and 10% carry B. Then 81% of all possible pairs are A–A, only 1% are B–B, and the remaining 18% differ. A accounts for 81/82 of matches. Matching is therefore a precise question about **common** molecules. It does not estimate the effect on rare molecules equally well.

For complete data the matched effect is

```text
D = Σx p(x) q(x) [late mean(x) − early mean(x)] / Σx p(x) q(x)
```

Here p and q are early and late frequencies. We display the probability of a match, the share of reads with at least one counterpart, the largest contribution, and the effective number of matched patterns (one divided by the sum of squared normalized weights). We also discard every pattern tied for the largest contribution. A million pair comparisons may involve only a few thousand reads. None of them add biological replicates.

## Which parts are known?

* A probe is marked (0), unmarked (1), or missing (2 in the archive, `?` on screen). In the **individual** view, each edge gets a bit. In the **both** view, a motif has bit 1 if both edges are unmarked. One mark fixes the bit to 0 even if the other call is missing. In the **count** view, retain only how many motifs have bit 1. Uncertain counts form an integer interval. Encoding a lower bound L and upper bound U by L ones, U − L question marks and then zeros exactly preserves the test for overlapping intervals.
* The primary outcome is at least two marks among three promoter targets. Two marked probes imply a positive call even when the third is missing. Two unmarked probes imply a negative call. The other outcomes are thresholds of one and three, the mean of three binary marks, and each position individually.
* The [aggregate file](partial.csv.gz) includes all conversion-passing reads of the zero-site and 5–8-site reporters in the [12 libraries](time_libraries.csv), each in two mapping rules. Each `hex.count` key encodes a **base-three integer** in hexadecimal. Read its ternary digits with leading zeros to length 2n+3, from the first motif edge to the last promoter target. The three core calls are in ascending order, 159, 164, 190. The [loader](partial.py) regenerates all of the original fully observed histograms and checks sample identities and filter counts before use.
* `effect` uses only complete reads. `unique` uses every observation whose compressed pattern and outcome are both determined. `mask` also retains partially determined patterns if the **same** missing symbols appear in both records, with a determined outcome. This last comparison conditions on the measured pattern including gaps. An identical missing symbol need not hide the same true value.

## A guarantee without filling gaps

For each pair let d be the late outcome minus the early one. If the two patterns are fully determined and equal, the match is forced. Any conflict rules out a match. Otherwise, agreement is possible. In the [general command](../footprint_atlas/matching.py) unknown bits are free. This is conservative when biology could restrict them. It uses an index of conflicting positions, avoiding enumeration of all whole-molecule states.

To get a lower limit give each late read its lowest compatible outcome and each early read its highest. Start with all forced matches. Add optional pairs by increasing d while they lower the average. To see why this works, a minimizing subset cannot omit a value below its mean or contain an optional value above its mean. Reverse the choices to get the upper limit. If no pair is forced we leave the result unresolved, since positive matching mass has not been established.

These bounds allow even inconsistent completions for a read used in several pairs. This **enlarges** the feasible set, so a positive minimum remains informative. A negative minimum does not prove that any single set of filled reads can reverse the conclusion. The [tests](../tests/test_matching.py) enumerate all feasible fillings of many small tables and check that the actual values stay inside the limits. We repeat the analysis allowing every conversion failure to have an arbitrary pattern and outcome. That check still excludes unassigned reads. Bounds on the zero-site change use the two unconditional means with their missing outcomes set adversely. Subtract the largest possible zero-site increase from the lower limit for the matched contrast. The control has no binding array. This removes a uniform additive shift only under transport of that shift.

## A technical check without counting every pair as independent

Under a null of nonpositive matched change in the sampling populations, an independent pair has no greater probability of a positive discordance than of a negative one. Set Z to +1 for a matched late-only positive, −1 for a matched early-only positive and zero otherwise. For any fixed λ between zero and one, E[1+λZ] ≤ 1. With partial calls we score a positive only if the match and win are forced and a negative whenever both are possible. The resulting score never exceeds the unknown complete Z. We can use the same null bound.

For a uniformly random **disjoint** pairing of the two samples of sizes n and m, use the smaller sample once and choose distinct partners from the larger one. With independent draws, the expected product of 1+λZ over the disjoint pairs is at most one. The geometric mean over all such pairings is no larger than their arithmetic mean. Its natural logarithm is easy to compute because every candidate pair appears in the fraction 1/max(n,m) of the pairings. Write W for the guaranteed wins and L for possible losses over the full cross product.

```text
log e(λ) = [W log(1+λ) + L log(1−λ)] / max(n,m).
```

This statistic, after exponentiation, is an e-value lower bound for the disjoint-pair procedure. We average e-values for λ in {1/32, 1/16, 1/8, 1/4, 1/2, 3/4}. By Markov's inequality a threshold of 2,592/0.05 covers 12 constructs, three views, two harvest series, three time pairs, two replicates, two mappings and three read selections. The three selections are fully observed only, all passing conversion, and all assigned. The complete-only check is about that selected population. The technical check uses the two-mark binary response. No inference is attached to the other outcomes, rank of the most common pattern or the zero-site subtraction. For a depth sensitivity, divide each individual log value by ten before mixing, as if there were tenfold fewer independent draws with the same histogram. This is a stress test, not a duplicate correction.

The calculations are conditional on independent sampling, accurate observed marks and the stated fixed choices. They do not cover library errors, PCR dependence, post-selection of the example, time-specific processing or biological variation beyond the two replicates. The libraries are reused. Keep every result exploratory.

## Keeping each read consistent

The first bound gave each possible match a separate choice. The [refinement](CONSISTENCY.md) keeps the same question and tests whether even the worst completions could reverse a positive difference. It follows the initial negative decision. See the [implementation](../footprint_atlas/completions.py), [validation by exhaustive search](../tests/test_completions.py) and [independent check](../scripts/check_matched.py).

For a target difference k/10,000, give a matched pair with early outcome u and late outcome v the integer cost

```text
C(u,v) = 10,000 × (v − u) − k.
```

Unmatched pairs cost zero. If the total cost is nonnegative **for every completion** and a match is guaranteed, the difference must be at least k/10,000. For this lower limit it suffices to make each uncertain early outcome high and each uncertain late outcome low. This relies on disjoint pattern and response probes. Outcomes may be statistically associated with patterns.

1. Count the cost of pairs where both patterns are fixed.
2. Consider a read whose pattern is uncertain. For each of its possible labels, sum the costs against **all** fixed patterns on the opposite side. The read gets just one label for all these partners.
3. For an uncertain partner, charge the smaller of zero and the cost whenever the chosen label is possible for that partner. This can overcharge a loss or miss a gain. For each pair of uncertain reads split that charge between the two perspectives in fractions h/4 and 1 − h/4. For a true match their combined charge is at most the true cost. For a mismatch it is at most zero.
4. For each read minimize its total charge over its possible labels. Sum these minima and the fixed term. Every actual completion costs at least this much, as each read in that completion picked one allowed label. Keep the strongest such bound over h = 0, 1, 2, 3, 4. The bound is nonincreasing in k, so an integer binary search finds the last certified step. We independently bound wins and losses with this construction for the sampling check.

The other end of the bracket is a **realizable example**. Hold the late labels fixed. Let the current excess of wins over losses be N and the current number of matches M. Choose each early label to minimize its total cost with coefficient M(v − u) − N. The old assignment scored zero overall, so the new ratio cannot be larger. Repeat on the late side, trying both starting orders and two initializations. Stop at a tie or after 64 cycles. Any returned assignment is feasible. It may miss the global minimum. The output can therefore certify a direction, exhibit an attainable reversal, or leave an open gap. The general command swaps the samples to bracket the other extreme too.

The [endpoint results](results/consistent.csv) give the integer net and number of matches for the examples. The [summary](results/consistent_summary.csv) takes the minimum over two replicates and two mappings separately at each end of the bracket. The limiting rows may differ. These are bounds on a minimum, **not confidence intervals**. Repeating the same disjoint-pair check with tighter bounds increases the score for some rows. Its pointwise lower bound remains valid even when the bookkeeping depends on many reads. The old and new bounds both lie below the same unobserved full-data score.

## What survives on the seven-motif example?

* The original [endpoint screen](results/matched_decision.csv) failed for the main seven-bit comparison. The conservative lower limit was −0.42 points. Requiring consistent labels raised this to +2.61. In the shorter control series the corresponding change was −8.49 to +0.45. Subtracting an adverse zero-site change leaves +4.87 and −0.67 points. A positive adjusted guarantee therefore did **not** transfer. Giving failed-conversion reads arbitrary values also lost the guarantee in the initial check.
* Among complete pairs in the primary 2-to-48-hour comparison, the pattern with all motif edges unmarked supplied 75.5% and 76.7% of matches on seven indicators, then 90.4% and 91.3% on all 14 calls. Excluding that pattern **after filling gaps** leaves a seven-indicator minimum of at least +4.22 points. For 14 calls the lower limit then crosses zero and the smallest demonstrated example stays positive. This last sign is unresolved. For the count comparison the largest class is six. The exclusion analysis always removes seven.
* The shorter 2-to-24-hour series admits opposite answers for all 14 calls in replicate 1. Keep the same promoter outcomes, including adverse choices for ambiguous calls. First set all missing edge calls to marked. Then apply the second completion in [the witness table](results/reversal.csv). The two shifts are +6.69 and −1.63 points on the primary mapping, +7.20 and −2.79 on the relaxed mapping. These are examples, with no claim that either completion is typical.
* Across both series, **7 of 12** designs had a guaranteed positive direction for the count in every replicate and mapping. Requiring the same motif indicators left **4 of 12**, all in background 1. Requiring all individual edges left **1 of 12**. These are descriptive counts, conditional on coverage, depth and the assignment rules. They do not compare the intrinsic biology of the backgrounds.
* The three promoter probes differ. For the complete seven-indicator matches on this reporter, the main increase at position 190 was 26.2–34.8 points across the four rows. At 159 it was 4.6–6.2, and at 164 it was 6.3–12.8. Requiring all three marks instead of two gave a 4.5–5.0 point change. The [other outcomes](results/matched_other.csv) use the first, looser bounds. Only the two-mark rule was used for the main tests.

## How many called marks would have to be wrong?

[Analysis plan](STABILITY.md) · [Code](stability.py) · [Error budgets](results/stability.csv) · [Per-probe coverage](results/coverage.csv) · [Compression](results/compression.csv)

For a fixed assignment let T be the net number of matched late-only positives minus early-only positives. A change to one early outcome from low to high reduces T by the total number of late reads with that pattern. Changing a late outcome from high to low works symmetrically. Contributions add even if both partners change. Each such change costs one or two recorded promoter marks under the two-of-three rule after assigning unknowns adversely. For example, three unmarked early calls require two changes. Two unmarked calls and one missing require just one.

For any given number of two-mark changes, take the largest possible reductions of that type, followed by the best one-mark reductions needed to bring T to zero or below. The cheapest choice over all such counts is optimal for that assignment. For a lower bound over **all** assignments use the guaranteed lower T from the cost proof at k = 0 and give each possible change the largest number of potential partners over its possible labels. This relaxation can only make reversal cheaper. For an upper bound use an explicit feasible assignment. This tests errors in recorded promoter marks alone. It gives no protection against errors elsewhere.

In the main comparison for the selected design, replicate 2, relaxed mapping, the two limits on the required changes were 729–839 for count, 71–87 for motif indicators and **8–15 for individual edges**. In the [last example](results/promoter_flips.csv), each of 15 changed early outcomes had 2,881 late partners. Changing one mark on each took T from +41,235 to −1,980 out of 6,451,617 matches. The file gives the original aggregated calls, chosen completion, number changed and new promoter calls. All 15 source records were complete. This is a deliberately targeted construction among 70,718 recorded promoter calls, **not an estimate of the assay error rate**.

For the separate [compression comparison](results/compression.csv) keep complete reads fixed throughout. The set matching by all edges is contained in the set matching by motif indicators, which in turn is contained in the set matching by count. Subtract the finer number of matches and net T from the coarser ones to isolate newly admitted pairs. The coarser effect is exactly the weighted mean of the two component effects with weights given by their numbers of matches.

## Conditioning on the underlying patterns

A second technical check asks whether each complete pattern could have a common promoter probability across the two samples. Assume independent reads given their true patterns. If a pattern has early count a and late count b, each of its early outcomes has weight −b in T, each late outcome +a. Under this null the conditional mean is zero. The sum of squared weights V over all patterns is the sum of ab(a+b). [Hoeffding's inequality](https://doi.org/10.1080/01621459.1963.10500830) gives a one-sided tail bound of exp(−2t²/V) at t ≥ 0.

The unknown patterns can vary subject to the calls. Use the lower limit on T, truncated at zero. To upper-bound V, give each read the largest possible opposite count squared at a compatible label. Also express V as the sum over **all reads** of ab at their label. Upper-bound each term by the largest product of possible early and late counts at a compatible label. Keep the smaller upper bound on V. This yields a conservative test even if missingness depends on the outcomes, provided measured calls are correct. The bound holds at the true complete table for every configuration. It makes no assumption of independent pairs.

The [conditional check](results/stability.csv) crossed the 2,592-comparison threshold in 4, 2 and 1 of the four main rows for count, motif indicators and individual edges respectively. Only count passed in all four control rows. Neither detailed view passed any row at one tenth nominal depth. The original disjoint-pair check remained below threshold for both detailed views throughout this example. These sampling arguments test different nulls. Neither corrects library dependence or turns two alignments of the same reads into replication.
