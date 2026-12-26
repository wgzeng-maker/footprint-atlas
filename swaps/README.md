# When a sequence changes, which molecules change the average?

[Project](../README.md) · [Methods, sources and replay](METHODS.md) · [Statistical proof](PROOF.md) · [Mouse predictions](../recheck/README.md)

**A pair can become more common overall and less common inside a group.** We found an example in published single-molecule measurements of synthetic human-cell reporters. The same DNA replacement in a different sequence background gave the opposite within-group change.

![With seven versus eight intact sites, unmarked pairs rose from 30.9 to 73.1 percent of readable pairs, but fell from 91.2 to 86.6 percent of the reads unmarked at the left.](denominator.svg)

The eighth block has a readable position near each end. Across the two DNA versions, the number of reads unmarked on the left went from 1,530 to 3,318. The number unmarked at **both** ends grew more slowly. Dividing that second count by the first reveals the drop in the lower panel.

These are different reads from different reporter sequences in the same library. We never observe a particular molecule changing its state. An unmarked position can reflect protection or a failure to label. The readings cannot identify the protein on an individual molecule.

```sh
python3 -S review.py swaps
python3 -S review.py swaps time
python3 -S review.py swaps links
```

## What changed in the DNA?

[Doughty et al.](https://doi.org/10.1038/s41586-024-08219-w) measured synthetic sequences in K562 cells. We compared reporters with zero to nine intact TetO motifs. Each step replaces **one scrambled block** with an intact motif. The DNA substitutions inside that block are identical in backgrounds 1 and 2. We checked every position of both versions against the reference.

At step eight, 14 letters change between flanks at offsets 533 and 554. Both flanks remain measurable. Two internal measurement sites, 536 and 544, disappear. The surrounding DNA differs between backgrounds, including just beyond the right position. **We compare only shared measurement sites.** Losing a measurement opportunity is different from observing a change in protection. [All nine replacements](results/layout.csv)

## Does the example repeat?

We first found the pattern at eight hours. Before extending the recount we [specified a check](HOLDOUT.md) in a separate dose series at 24 hours and 1,000 ng/mL. The figure above shows one of these four comparisons. The table reports changes in percentage points, eight intact sites minus seven.

| Background | Replicate | Both unmarked among readable pairs | Right unmarked among left unmarked | Allowing all missing calls, within group | Also allowing read sampling error |
|---|---:|---:|---:|---:|---:|
| 1 | 1 | +58.73 | +8.96 | +8.87 to +9.87 | +5.42 to +13.33 |
| 1 | 2 | +59.78 | +8.08 | +7.89 to +9.25 | +4.39 to +12.78 |
| 2 | 1 | +42.14 | −4.59 | −5.37 to −3.71 | −9.21 to +0.38 |
| 2 | 2 | +31.83 | −7.04 | −7.31 to −6.85 | −11.69 to −2.39 |

The within-group signs held in **four of four** comparisons after allowing every possible missing call, under both mappings. Under a separate assumption of independent reads, simultaneous 95% intervals excluded zero in **three of four**. Giving every distinct complete pattern one vote reduced that count to two. Neither assumption establishes the actual number of independent templates. The highlighted example has the most uncertain within-group direction under the read-sampling check. [All doses and controls](results/holdout.csv)

![At 2 hours and earlier the within-group changes were negative in both backgrounds. At 8, 24 and 48 hours the changes were positive in background 1 and negative in background 2.](series.svg)

The main series and the dose comparison are different samples. In the main series, the split appears at the three latest collections. The simultaneous read intervals for the background contrast after subtracting its untreated value still include zero. An induced pilot did not cleanly reproduce the split. In the separate rTetR-only comparison both backgrounds fell. Labeling duration also mattered. No particular onset time, protein mechanism or activation-specific change is established. [Block eight](results/block8.csv) · [Background comparisons](results/backgrounds.csv)

**Conditioning matters.** If we instead start with reads unmarked on the right, the left fraction rises in both backgrounds in the dose check. Direction in this sentence means which group we counted first. It has no causal meaning.

## What did individual molecules add across the screen?

At eight hours we have nine replacements, two backgrounds, two replicate labels and two series. These 72 comparisons reuse constructs, reads and libraries. The table asks how often the direction is **forced** by the retained information, allowing unknown positions to take either value. We restore successively more information from the same underlying measurements.

| Quantity whose change we want to establish | Site totals only | Also keep earlier DNA version's pairs | Keep both versions' pairs |
|---|---:|---:|---:|
| Fraction unmarked at both ends | 58 | 60 | **65** |
| Right unmarked among left unmarked | 2 | 36 | **60** |
| Left unmarked among right unmarked | 23 | 47 | **57** |
| Joint fraction minus product of site fractions | 0 | 38 | **66** |

With both sets of paired readings, the right-given-left fraction was forced up in 51 comparisons and down in nine. The average range of possible changes narrowed from **54.3 to 3.7 points**. These are statements about the retained records, without an assumption about sampling error. The primary alignment gave 60 certain within-group signs. An alternative alignment gave 58.

We [also tried the opposite order](../recheck/results/keep_summary.csv). Out of those 60 signs, two were forced by site totals alone. In 33 more, the original pairs sufficed but the alternative pairs alone did not. In one, either version sufficed. **In 24, we needed both sets of pairs.** The remaining 12 of 72 could go unresolved even after restoring every observed pair. This check asks for the direction alone. The [mouse check](../recheck/README.md) also imposes a ten-point cutoff.

The joint fraction rose in all 72 on readable pairs, by 23.60 points on average. Multiplying separate site frequencies predicted 30.04 points. At the changed block the joint shift ranked first by absolute size in 56 of 72 comparisons among nine block-edge pairs, in 45 among nearby pairs of similar separation and in 12 among all shared pairs. Choosing only the largest change in a window can overlook the altered block. [Pair ranges](results/limits.csv.gz) · [Ranks](results/steps.csv.gz)

### Do we need to remember the exact pairing?

For a prediction check, supply the true individual site percentages and hide the overlap. When estimating **joint changes** at the replaced block, using the earlier DNA version's pairing from the other replicate gave errors of 1.41–2.52 points, compared with 7.14–8.21 for independence. The exact relationship observed in the other DNA background beat all the planned simpler alternatives in only one of four comparisons. [Forecast table](results/primary.csv) · [Decision rule](results/decision.csv)

For the **within-group change** in the main time series, using the matching pair in the other replicate of the same design got the direction right in 255 of 288 comparisons. Keeping the original association gave 246, using just the right site gave 209. At block eight the scores were 32, 25 and 8 of 32. These predictions rely on experimental inputs at the target collection. They are descriptive checks of repeatability. [All scores](results/inside.csv) · [What transfers between times?](../reuse/README.md)

## Network view

A line connects a replaced block to two measurement positions. It means their **association**, measured by the odds ratio, passed a specified comparison. A change in the number of double marks alone is insufficient. The two networks ask different questions.

| Question | What survived the search? | Main limitation |
|---|---|---|
| Does association differ between the two sequences at eight hours? | 1 of 162. Block 9 to its own edges in background 1. The odds ratio fell while the joint fraction rose by 32.47 points. | A similar difference was present without induction. It missed the cutoff when filtering to complete rows. |
| Does this sequence contrast differ between untreated and eight hours? | 2 of 162. Block 4 to block 9, and block 5 to block 7 in background 1. | Both readouts lie in unchanged scrambled blocks. Neither repeated at 24 hours in that background. |

**Treat the two distant results as fragile.** Adversarial reassignment of as little as 0.041% and 0.083% of rows per table can break the respective tests. These are mathematical stress tests. The true error rates are unknown. Expanding the search to 522 comparisons including inner probes retained only the second edge. Neighboring pairs gave mixed signs for the association change.

A blank network cell can reflect limited information. For 140 of 144 comparisons away from the replaced block, even the upper bound on detecting a twofold increase at the observed margins was less than 50%. This also assumes independent reads. [Details and alternatives](METHODS.md#how-to-read-the-two-networks)

[Eight-hour HTML](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/swaps/network.html) · [GraphML](network.graphml) · [Relative to untreated HTML](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/swaps/baseline.html) · [GraphML](baseline.graphml)

Save the HTML file and open it locally, or inspect a pair in a terminal. These terminal commands keep all 162 comparisons in the correction.

```sh
python3 -S -m footprint_atlas coupling --table swaps/results/eight_hours.csv \
  --edit B1-8to9 --pair 570 591
python3 -S -m footprint_atlas coupling --table swaps/results/main_eight.csv \
  --baseline-table swaps/results/untreated.csv --edit B1-4to5 --pair 496 517
```

**Scope.** This study shows why a network needs denominators, an account of missing measurements and a separate test for association. It uses experimentally measured block replacements. The mouse SMFNet screen uses predictions of different edits, in a different organism and assay. Neither establishes molecular transitions.
