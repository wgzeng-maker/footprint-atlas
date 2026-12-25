# Can a footprint tell us which expression group it came from?

**The patterns distinguish groups modestly at a fixed dose.** The biggest improvement came from looking between the binding sites. The comparison changed direction when we changed the dose of the inducing drug. The evidence comes from one reporter and two biological replicates.

[Project log](../PROGRESS.md) · [Question before scoring](PLAN.md) · [Exploratory comparisons](FOLLOWUP.md) · [Methods and sources](METHODS.md) · [Related work](../activation/PRIOR.md) · [Earlier promoter forecast](../activation/README.md)

## What a prediction means

[Costa and colleagues](https://doi.org/10.64898/2026.09.04.749524) sorted cells with the same reporter DNA into bright and dim groups called On and Off. They collected the footprint samples the next day. The label belongs to the group the sample came from. An individual molecule has no recorded expression level.

Pick one DNA read from each group at the same drug dose. Give the model just their footprint patterns. How often does it give the On read a higher score? A coin flip gets 50%. We gave ties half credit. Training always omitted the dose and the biological replicate being tested.

![The reporter has seven repeated binding motifs. The 13 positions between motifs all show more accessibility marks in the On group. Adding their count improves ranking more than adding the 91 motif pairs.](marks.svg)

## What is worth keeping?

| Information given to the classifier | On ranks higher |
| --- | ---: |
| Individual effects at the 14 motif edges and their total | 55.6% |
| Same inputs plus all 91 pairs of edges | 59.0% |
| Original inputs plus one count of marks between motifs | **61.6%** |
| Only three counts across the whole reporter | **62.6%** |
| All 53 position effects plus count terms | 63.3% |
| Previous row plus all 1,378 pairs | 64.3% |

The three counts describe marks on one molecule at **14 motif edges, 13 positions between motifs, and 26 positions outside the repeated region**. They retain much of the ranking ability. A classifier can still use the distribution of each count. Combining all 53 sites into a single number would discard their location.

These numbers use the same 1,947,659 complete deduplicated reporter rows and equal weight for each of eight comparisons. Adding 91 pairs passed the [original screen](results/decision.csv). Looking beyond the 14 positions was exploratory. On all 53 positions, adding just the original motif pairs improved the ranking by 0.29 percentage points. The much larger set of pairs improved a related baseline by 1.04 points. Including repeated reads gave a similar result. Control DNA showed no corresponding improvement in log loss. [All held scores](results/held.csv) · [Gaps](results/gaps_dedup.csv) · [Three counts](results/regions.csv) · [Wider baselines](results/wide_dedup.csv) · [All pairs](results/all_pairs_dedup.csv)

## Could On cells simply have more marks everywhere?

On samples generally had more marks outside the motifs too. We compared molecules with exactly the same number of marks overall **and** the same number at the 14 edges. That leaves one question. Are the remaining marks more concentrated between the motifs or farther away?

* At the same dose, On molecules averaged **0.35 more marks** between motifs after matching, out of 13 possible. The difference was positive in all eight comparisons. The control DNA comparison averaged +0.015 marks. Paired matching covered 80% of each reporter library by weight on average.
* In the preprint's examples, On cells at dose 2 and Off cells at doses 4 or 5 had similar inferred mean TF occupancy. Across these four comparisons, matched On molecules averaged **0.33 fewer marks** between motifs. The classifier using motif edges and the intervening count ranked On higher only 49.1% of the time.
* For the figure below we went further. We used the same mix of count groups across **all 16 samples**. That reduced coverage to 59% by weight. The direction still reversed in each replicate. [Every matched comparison](results/regions.csv) · [Numbers in the figure](results/standardized.csv)

Could incomplete rows explain the reversal? Only 142 deduplicated rows lacked a call on the 53-position grid. [Even the worst-case completion](METHODS.md#could-the-missing-rows-change-the-conclusion) preserves these directions. This leaves the much larger question of what happens at DNA positions that never receive an assay readout.

![On has more marks at each dose in each replicate. At dose 2 On is lower than Off at dose 4 or 5 even with identical total and motif-edge count distributions.](dose.svg)

This comparison cannot tell us whether accessibility caused expression. The dose affects binding and which cells enter the sorted groups. We also conditioned on two features that could themselves change with expression. The clearest lesson is to **keep dose in the interpretation** and to include accessible DNA between annotated sites when comparing footprints.

## Does reading all 53 positions solve the dose problem?

**No.** We kept each model fixed and changed which groups we compared. Look at the two shaded boxes on the left. If On got less drug, the model ranked it higher **52.3%** of the time. If On got more drug, that rose to **75.4%**. Counting repeated reads gave the same pattern. The first 11 positions, on the promoter side of the reporter, were less sensitive to the swap.

![The same model gives different rankings when we switch which group got more drug. The smaller region shows a weaker shift.](transfer.svg)

Ranking and probability are different tests. When On got less drug, the predictions using all 53 positions scored worse on average than assigning a 50% probability to every read. In the first 11 positions, a simpler model using the count and individual positions did slightly better than chance on both measures across every comparison. Adding pairs gave no consistent benefit here. [How we tested this](METHODS.md#scoring-the-same-predictions-four-ways) · [Results by comparison](results/transfer_summary.csv)

**Which of the 11 positions mattered?** Only three lie in the [mapped promoter window](METHODS.md#locating-the-11-positions). We compared those three with every way to pick three of the other eight, using the simpler model. With On at the lower dose, the promoter positions ranked On higher 52.0% of the time. The neighboring trios averaged 54.2%. With repeated reads included, those numbers were 49.9% and 54.3%. This suggests keeping nearby DNA in the analysis. It gives us little basis for attributing the difference to a particular protein or even to the promoter itself.

## What did the pairs detect?

Even among molecules with seven of 14 motif-edge positions protected, the call changed between protected and accessible an average of 4.49 times along an On row and 3.76 times along an Off row. These changes are **across positions** on one molecule. The strongest short-distance difference was between neighboring motifs. [Every protection count](results/conditional.csv) · [Distances](results/distance.csv)

![A matrix of all 91 pairs shows how much the frequency of one accessible and one protected call differs between groups, after accounting for site frequencies and counts.](pairs.svg)

Each edge describes an association. It provides no evidence for a physical contact or the order of events. The colors show averages over the same eight comparisons. The map has no individually tested or selected edges. [Undirected GraphML](pairs.graphml) · [Edge list with range and direction](results/network.csv) · [Each dose and replicate](results/edges.csv)

## What to trust

The public matrix descriptions and analysis code disagree on which symbol means accessible. We [checked the source files](METHODS.md#which-symbol-means-accessible) against paired methylation counts. Zero matched methylated counts exactly in 826 of 848 reporter comparisons. One matched in none. We treat zero as the accessibility mark here. Absence of that mark alone cannot identify a protein.

The preprint already connects binding distributions to expression. Our additional result concerns the compression of observed marks and how their interpretation changes with dose. This secondary study answers a different question from the [time-course forecast](../activation/README.md). It uses measured samples throughout and does not validate a simulated edit, identify a universal expression signature or establish a future switching rate.

```sh
python3 -S review.py expression
python3 -S review.py dose
python3 -S review.py challenge
```

[Reproduce the analyses](../docs/reproduce.md#reporter-studies)
