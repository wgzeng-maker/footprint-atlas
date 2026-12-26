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
