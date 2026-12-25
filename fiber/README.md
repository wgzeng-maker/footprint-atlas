# How much of a molecule can we summarize?

[Project log](../PROGRESS.md) · [Methods](METHODS.md) · [Source data and reproduction](DATA.md) · [Tables](results/)

**Keep the protection percentages alongside the labels.** Two molecules can both look highly protected on the left and right, yet differ in how much protection is on each side. Preserving the percentages gave a small, repeatable improvement in predicting where protection occurred farther away on the same human molecules.

**Predicting a change from DNA alone is harder.** In a separate comparison we did not establish that SMFNet reliably located the additional differences between two natural DNA versions across new regions. These human measurements cannot validate the [simulated mouse edits](../variants/README.md).

## What we measured

The [GM12878 Fiber-seq study](https://pubmed.ncbi.nlm.nih.gov/42880232/) contains long reads from two naturally occurring copies of human DNA. We compared regions near accessibility peaks where the two copies differ at one known small-variant position in the 2,048-base input. Other unrecorded or linked differences can remain. Labels on exposed adenines provide many more potential readouts here than the cytosine assay in the mouse example.

| Set | Eligible regions checked | Passed the read filters | Molecules used |
| --- | ---: | ---: | ---: |
| Initial | 48 | 44 | 5,274 |
| Additional | 42 | 39 | 4,818 |
| Total | 90 | 83 | 10,092 |

The two sets use disjoint regions of chromosomes 1, 3 and 6 held out from training the checkpoint. Both come from **one experiment and one cell line**. Four development regions on chromosome 20 are separate. [Selection and filters](SELECTION.md) · [Coverage accounting](DATA.md#sample-accounting)

## Can we skip DNA changes at unreadable bases?

**We do not have evidence to skip them.** The human assay could label the changed position on neither DNA version in 4 regions, on one version in 74, and on both in 5. We excluded the center and 32 neighboring bases on either side before comparing measurements. In the group of 74, differences farther away tended to agree across read orientations (adjusted shuffle p = 0.00705). The group of five was inconclusive. The group of four fell below our minimum size, so the comparison of neither versus any remained unresolved.

The [original mouse design](../visibility/SELECTION.md) cannot fill this gap. It excluded every substitution of a directly readable cytosine in its first ten windows. A sensible screen keeps candidate positions separate from the positions where the assay reads out their possible effects. [Analysis plan](TARGET_PLAN.md) · [Aggregate counts](results/targets.csv)

## Read a measured map

![In region 1-30, 14 of 65 reference molecules and none of 67 alternative molecules have low protection on the left and high protection on the right.](../docs/pattern-1-30.svg)

In this selected example, **14 of 65** molecules on the reference version fell into the low-left, high-right group. **0 of 67** did on the other version. Zero in a finite sample leaves open whether this pattern occurs in the population. In the high/high row the far-away averages were similar, 83.5% and 84.3%.

We used fully observed positions 33–128 bases away on each side. High means at least half were protected. Each row's outside average describes the remaining positions on those same molecules. A blank means fewer than five molecules in the group. These words describe the readout. The identity of the protein remains unknown.

Try a different cutoff or flank width. In region 1-30 the direction for low/high stayed the same across all nine choices, but the gap ranged from **1.5 to 35.4 percentage points**. Region 1-07 lacked sufficient coverage at radius 64 and stays unresolved at all three thresholds there. Across the 83 regions these were the only three unresolved settings out of 747.

```sh
python3 -S review.py pattern 1-30
python3 -S review.py pattern 1-30 --radius 192 --threshold 35
python3 -S review.py pattern 1-07 --radius 64
python3 -S fiber/networks.py --out my_analysis/regions
```

The last command writes an index and 83 SVG and GraphML maps in a new directory. You can add `--region 3-20`, `--radius 64` or `--threshold 65`. Available radii are 64, 128 and 192. Thresholds are 35, 50 and 65 percent. [Second example](../docs/pattern-3-20.svg) · [Grouping and decomposition](PATTERN_PLAN.md)

## What the labels discard

We hid outside calls on a molecule and predicted them using its two flanks. For each DNA version the starting prediction used measurements from reads aligned in the opposite orientation. We learned how to adjust that prediction from the other set of regions. This test uses **measured calls**. SMFNet plays no role in it.

The first attempt fit separate corrections at each position within a region. It made spatial predictions worse. We next shared the corrections across regions and used six distance bands. We compared a model with just four group labels to one also given the left and right percentages. To focus on placement, we removed each molecule's overall prediction error before scoring.

| Evaluation set | Reduction in placement error beyond 128 bases | Regions improved | Reduction beyond 256 bases |
| --- | ---: | ---: | ---: |
| Initial, trained on additional regions | 0.75% | 39 of 44 | 0.71% |
| Additional, trained on initial regions | 0.70% | 35 of 39 | 0.71% |

A stricter check matched two molecules on the region, DNA version, orientation, both labels **and total protected flank count**. There were 931 informative pairs in the initial regions and 889 in the additional regions. Knowing which side had more protection predicted some of the farther left–right differences. The measured alignment cleared the within-pair shuffle check in both sets. Prediction error fell by 1.30% and 2.68% respectively, with an interval crossing zero for the first estimate.

These analyses were developed after seeing both panels. Technical differences along a read could also be predictable. A [test on mouse DNA](../transfer/README.md) gave mixed results.

[First attempt](COMPRESSION_PLAN.md) · [Shared model](POOL_PLAN.md) · [Error table](results/pool.csv) · [Matched-pair design](MATCH_PLAN.md) · [Pair results](results/matched.csv) · [Shuffle check](results/matched_shuffle.csv)

## What SMFNet contributed

### Can it reconstruct hidden calls?

In the first 44 regions we compared 2,616 pairs of reads **within** a DNA version. We hid alternating blocks and held fixed the number of protected calls at each position and on each molecule. SMFNet placed the remaining calls better than a rule based on spacing alone in all 44 regions. The tougher control gave it the same visible calls but averaged its forecasts across the two DNA versions. Providing the exact version gave no clear improvement over this shared forecast.

The mean advantage was 16.735 natural log units per pair versus spacing alone and 0.00153 versus the shared forecast, with a 95% whole-region interval of −0.00304 to 0.00627 for the latter. This evaluates masked predictions under a specific scoring rule. We did not generate simulated human molecules. [Illustrated method](METHODS.md) · [Plan](PLAN.md) · [Results](results/test.csv)

### Does the sequence tell us where the two versions differ?

When two reads from opposite versions disagree at a position, guess which one carries the protected call. Here we gave the model **only DNA**. The simpler control uses a single predicted difference across the entire region. We scored positions more than 32 bases from the genetic difference.

| Regions | SMFNet correct | Control correct | Gain in log probability per disagreement with 95% interval |
| --- | ---: | ---: | ---: |
| Initial 44, exploratory | 51.73% | 50.41% | +0.00105 [0.00037, 0.00186] |
| Additional 39, fixed test | 51.16% | 51.02% | +0.00170 [−0.00043, 0.00528] |

Each region counts equally. The [fixed test](HOLDOUT_PLAN.md) uses log probability, which considers forecast confidence. Only 17 of 39 regions favored the detailed prediction. Omitting the strongest contributor reduced the average gain to 0.00017. **Inconclusive.** We retain the two panels separately. A separate ranking check also became uncertain in each panel when we removed the top-ranked region. [Initial](results/specificity.csv) · [Additional](results/holdout.csv) · [Ranking check](results/remove_first.csv)

### Where should we look more closely?

A measurement-only screen in the first 44 regions detected a difference in aggregate under a label shuffle (p = 0.0002). No single position among 24,109 and no pair among 6,733,582 passed the correction for the search. [Search limits](results/observed.csv)

We then tested whole-molecule patterns across all 83 regions. The diagrams show two selected examples where the model-weighted pattern aligned with the measurements. Bars summarize the readings. The short lines show the predicted differences.

![Averages in 64-base blocks. The two examples have different spatial patterns and the model misses some of the block magnitudes.](../docs/profiles.svg)

* **1-30** also stood out under simple distance and shape checks. The model helped locate a real contrast here, but a simpler method found it too.
* **3-20** passed the model-weighted check. A linear distance check initially seemed to pass as well. More precise randomization moved its adjusted probability from 0.0415 to 0.0636, above the cutoff. The model-weighted result was 0.0149 after correction. Crossing different cutoffs does not demonstrate that one method outperforms the other.

These are exploratory leads. The first screen corrected for 332 tests. Two additional checks compared seven possible radii and positions at exactly matching distances on opposite sides. Both flagged 1-30, neither flagged 3-20, using a conservative cutoff of 0.05 divided by 498. No individual bar was tested. [Screen](SCREEN_PLAN.md) · [Numerical audit](NUMERICS.md) · [Distance controls](RADIUS_PLAN.md)

```sh
python3 -S review.py detail
python3 -S review.py scores
python3 -S review.py sites
python3 -S review.py scales
python3 -S review.py region 3-20
python3 -S review.py regions
```

All views work offline. See the [data guide](DATA.md) for what can be reconstructed from aggregate tables and what requires public alignments and the original model.
