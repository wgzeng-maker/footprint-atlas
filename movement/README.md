# Which edits share a pair of positions?

[Project](../README.md) · [Download the offline map](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/movement/explore.html) · [GraphML](network.graphml) · [Proof](PROOF.md) · [Study plan](PLAN.md)

**Keep the paired calls. Be careful about interpreting the links.** We can use pairs to find changes that appear only when we look inside a group. We found very little repeatable evidence against a simple explanation in which the amount of protection changes separately at each position.

![In R04, eleven edits nominate six pairs. Eight end at 1064 and three end at 1088.](shared.svg)

These are SMFNet predictions on mouse sequences. We chose the pair for each edit from the first 64 predictions and checked it in two other batches. We have measurements for the original sequences only. The numbers identify positions in the input, counting from zero.

## Start with a single comparison

![W50-C1093A. Right protection falls from 23 of 64 to 19 of 64, while the conditional fraction rises from 18 of 28 to 11 of 14.](counts.svg)

In the first check for `W50-C1093A`, the right position looked protected **less often overall** but **more often inside the left-protected group**. The left group halved. The numerator and denominator both matter.

The second check also showed an increase inside the group, by **16.83 points**. The overall right rate rose by 4.69 points in that check. Only the within-group result reached the ten-point cutoff twice. We chose this example after looking at the results. There are no additional archived predictions for this edit.

On the measured original, 127 of 193 retained molecules had both calls. Of the 78 protected on the left among those, 42 were also protected on the right. Filling the missing readings every possible way gives **30.9% to 73.3%** for the whole original group. This does not validate the edit or identify a protein.

```sh
python3 -S review.py changes
python3 -S review.py changes R04
python3 -S review.py changes W50-C1093A
python3 -S review.py changes W66-C916T
python3 -S review.py changes reporters
```

Save [explore.html](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/movement/explore.html) and open it locally. The initial filter includes all 19 strict single-edit cases and opens their most frequent region. Use **Find any edit** to jump to a failure or an unscored row. Change **Question** to switch searches. Select **First 64**, **Check 1** or **Check 2** to see the actual counts. All examples use separate populations. A line connects a change in DNA to a pair chosen for inspection.

## Two questions about the same predictions

### 1. When did we need both sets of molecules?

Suppose we keep the two position percentages for each sequence and forget which calls came from the same molecule. We ask if protection on the right, **among molecules protected on the left**, changed by at least ten percentage points. We can restore one version's pairs or both. If both versions are needed, the individual percentages plus either set of pairs alone could still allow a smaller shift.

We scanned **2,610,262 edit–pair comparisons** across 742 single edits. The [conditional screen](../recheck/README.md#did-predicted-edit-effects-repeat) selected 371. For 42, the same direction reached the cutoff and still required pairing in both later checks. For 19, **neither version's pairs alone** would suffice in either check. These 19 are distinct from the [earlier study of increasing protection labels](../ordering/README.md), which tested another question.

* In 34 of the 42, the **overall** right rate also moved at least ten points in the same direction twice. The overall right rate is what independence would predict for the fraction within the group.
* Even among the 19 strict cases, that simple prediction reached the cutoff twice for 13. A good guess about the direction can coexist with uncertainty about what the counts establish.
* The 19 edits represent 14 distinct readouts in nine regions. Five share positions 991 and 1064 in R04. Their original counts are reused. Counting every line as independent would exaggerate the evidence.

### 2. Do the four patterns require more than shifts at the individual sites?

Imagine ordering the molecules at each position by how easily that position could be protected. The two rankings can differ and can be related in any way. Keep them fixed across two DNA versions. Allow the cutoff at each position to move independently. Could any such arrangement give the two observed distributions?

**An exception is forced** if both equal patterns, 00 and 11, become more common while both mixed patterns, 01 and 10, become less common, or vice versa. The smallest of those four absolute changes is the minimum fraction of exceptions. Each version can have a different *number* of protected calls. This is a deliberately flexible control. [Proof and prior work](PROOF.md)

In **40 of the 42** earlier cases, both later batches permitted the simple explanation. The other two permitted it in one batch. Among the 19 strict cases the split was 17 and two. We can construct a matching for the W50 example in each batch. We have not identified the real matching, or shown that one joint explanation works for all pairs.

We then gave exceptions their **own search**, without filtering by the first result. At each edit, pick the largest minimum fraction in the first batch. Break ties by taking the lowest coordinate pair. Freeze this pair and the direction before checking the remaining batches.

| Single edits | Count |
|---|---:|
| Tested at all eligible pairs | 742 |
| At least one exception in the first 64 | 692 |
| Same exception direction in both later batches | 2 |
| At least five points in both checks | 0 |
| Same direction in both checks after crossing batches | 0 |

There were 134,449 positive **magnitudes** among the 2,610,262 comparisons in the first batch. After locking choices, the two that repeated were `W66-C916T` and `W80-A1305C`. **One draw in 64** had to break the rule in each check. That is also the size of a single count step. Both lost the exception when comparing original batch two to edited batch three and vice versa. These checks reuse the same predictions. They do not measure statistical significance. Model draws within a seed block may be dependent. [Seed policy](../hidden/DATA.md)

Extra predictions were available for 100 of the 692 choices. Fifteen gave the pilot direction again in the extra pool. Neither of the two repeated examples had extra predictions, and none of the fifteen had repeated in both earlier checks. The extra set was selected for other analyses. We keep the 48 selected double edits separate. [Counts and follow-up](results/extra.csv) · [Five comparisons](results/overview.csv) · [All choices](results/edits.csv.gz)

## What if the measurements have blanks?

We repeated the calculation on [Doughty et al. reporter measurements](../swaps/README.md) in human cells, using the same 162 edit and position combinations as the earlier association analysis. Each has four sample comparisons at eight hours. Here 1 means an unmarked assay position. The missing-call calculation lets every blank vary while keeping each reported mark fixed.

| Where the pair lies | Comparisons | Exception on readable rows alone | Forced despite all gaps | Unresolved by gaps | Compatible for every filling |
|---|---:|---:|---:|---:|---:|
| Changed block | 72 | 0 | 0 | 6 | 66 |
| Other blocks | 576 | 94 | 31 | 226 | 319 |

The last three columns partition the comparisons. Dropping incomplete reads changes the population. Even the largest forced exception after allowing blanks was 2.36 points. No link forced a common direction in all four samples. None passed the simultaneous independent-read test. These 648 comparisons share reads and constructs. They are not independent replicates. [Samples](results/reporters.csv.gz) · [Link checks](results/links.csv)

**The earlier odds-ratio result is consistent with this.** At `B1-8to9`, positions 570 and 591, the measured odds ratio fell under the separate [association test](../swaps/PROOF.md). Yet in all four samples every filling was compatible with one-way shifts. Changing the individual thresholds can itself change the odds ratio. A specific explanation of how proteins interact would require further evidence.

## Reproduce

```sh
make changes-check    # standard library, original count checks and both figures
make changes          # also use NumPy to rerun the prediction scan and tests
```

The [main application](../footprint_atlas/USAGE.md#compare-edits-that-share-a-pair) exports this map automatically for predictions. It also labels every tested measured pair with the signed limits and whether blank readings could affect the conclusion. [Archive replay](../docs/reproduce.md#shared-readouts)
