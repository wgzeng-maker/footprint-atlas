# What do we lose by choosing three sites first?

[Budget decision](README.md) · [Design](SITES_PLAN.md) · [Complete search](../compact/README.md) · [Checks](../docs/reproduce.md#replacement-letters-and-cost)

**Use a small display after the search.** In the ten regions with many substitutions, the first three-site shortcut would hide 54 of the 56 flagged edits. Even when we allowed any other readable site as a partner, 18 would stay hidden.

## What counted as a hit?

The archive has 439 single substitutions in the dense panel R and 303 in the sparse panel W. These labels describe how many edits were tried per region. Keep all study positions farther than five bases from each substitution. On two batches of 64 saved predictions, compare the fraction of molecules with matching calls at each pair. Count an edit once if **any** pair changed in the same direction by ten percentage points or more in each batch. There are 56 such edits in R and 40 in W. These descriptive flags include selection noise. They are not confirmed biological effects.

For each edit, take the three positions with the largest absolute change in their individual protection rates in a separate 16-draw trial. Resolve ties by lower coordinate. Test only the three pairs among those positions, or let any other position pair with one of the three. As a different shortcut, pick just one pair by the largest absolute change in agreement in the trial.

| Panel and trial rows | Flags in full search | Both sites among three | At least one among three | One pair picked directly |
| --- | ---: | ---: | ---: | ---: |
| R, 1–16 | 56 | 2 | 38 | 16 |
| R, 49–64 | 56 | 8 | 46 | 15 |
| W, 1–16 | 40 | 10 | 32 | 18 |
| W, 49–64 | 40 | 10 | 28 | 17 |

The two trials use the same later batches. A different pair can rescue an edit. For a stricter check, take the 21 R edits whose [previously chosen pair](results/followup.csv) also cleared ten points in pooled extra draws. The first trial kept that exact pair in only one case among the three positions, or 12 with any partner. The second trial kept zero and 15. The direct pair choice matched none of these 21 in either trial.

Ties matter with just 16 draws. Across all ways to break ties in the first R trial, the three-site rule retains anywhere from zero to 12 of the 56 flagged edits. Choosing uniformly among ties gives an average of 2.97. Choosing three positions completely at random gives 4.15. For the any-partner rule the corresponding numbers are 33–48, 40.59 and 28.34. This last rule has many more chances to find a hit. Across the 56 flagged edits it considers 15,588 pairs, compared with 168 inside the triplets and 292,564 in the full scan. [All cutoffs and ties](results/anchors.csv) · [By region](results/detection.csv) · [Edit records](results/anchor_edits.csv.gz)

### Counting random choices without simulation

For one edit, connect the $n$ positions by the $m$ pairs that cleared the full rule. Write $d_i$ for the number of links at position $i$, $T$ for triangles and $a$ for positions with at least one link. The number of triples containing a whole link is

$$m(n-2)-\sum_i {d_i\choose 2}+T.$$

Each link has $n-2$ choices of a third site. Subtract triples counted for two incident links and add each triangle back once. For the any-partner rule the count is $\binom{n}{3}-\binom{n-a}{3}$ because a miss needs three isolated positions. Divide each count by $\binom{n}{3}$ and sum the probabilities over edits for the expected number retained. These calculations require no independence between links. A [direct check](check_sites.py) enumerated 27,399,290 triples across flagged edit and cutoff combinations. [Formulas](sites.py) · [Tie handling](anchors.py)

## Does a larger grid make it easier to advance?

In the base planner the first score is the largest individual change across positions **and** supplied replacements at the same base. More positions mean more chances for a large score. We split each panel at the median of its regions' median numbers of eligible sites. The first dense trial gave the following results.

| R group | Sites per base | Bases funded | Mean peak change | Expected peak keeping 45 positions |
| --- | ---: | ---: | ---: | ---: |
| Five regions with fewer sites | 45–69 | 61/101 | 12.62 points | 12.25 points |
| Five regions with more sites | 74–140 | 83/102 | 15.20 points | 13.18 points |

For the last column, take the largest change over letters at each position. Count each set of 45 positions equally. The fraction of sets whose maximum is at most $v$ is $\binom{k_v}{45}/\binom{n}{45}$ where $k_v$ positions have scores at most $v$. Differencing successive fractions gives the entire distribution, ties included. The funding column uses the original full grids.

The difference between mean peaks shrinks from 2.57 to 0.93 points using the unrounded values. In W the first trial actually has a lower average peak in the group with more sites (12.01 vs 12.79). Restricting a search can mechanically reduce its peak. It cannot separate sequence composition, choice of edits, assay coverage and underlying biology. Keep grid size visible and audit deferred edits. [All trials](results/thinning.csv)

The [three-position reversal search](../compact/TRIOS.md) asks a different question. It evaluates every eligible trio for each substitution instead of fixing three positions up front. Neither analysis measures changes on edited DNA in cells.
