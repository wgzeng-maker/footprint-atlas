# Would more predictions change the decision?

[Read one example](README.md) · [Test design](DEPTH_PLAN.md) · [How much compute?](DEPTH.md) · [Use the map](../footprint_atlas/USAGE.md#build-a-compact-map)

**Keep the search and the viewer. Hold a larger prediction run.** The software can find patterns that individual site percentages miss. The case for preferring one way to rank those patterns depends on what we count.

![Eight repeated edits in R01 point to three middle positions. All six repeated edits in R04 point to position 1069.](reuse.svg)

The middle position is the one between two other readouts on the same prediction. When the outer calls disagree, the middle has to match one of them. Each line above connects an edit with the middle of the trio chosen for it. Other trios may also work. No line represents a physical connection or an observed change over time.

## One typical counting problem

Look at the five edits in R04 that chose positions 825, 1069 and 1213. They share the original sequence, the readout and the simulator seeds. Repeating the same question after five different edits teaches us about that one region. It gives us no direct experience of five new regions.

Are these five results identical? We checked their 320 additional predictions per edit. Every edit produced a different table of eight possible three-position patterns. Comparing predictions at matched seed and row indices, the number of rows with at least one different call at the trio ranged from 17 to 42 out of 320. These indices couple random draws. They never match real molecules to each other. We also checked all 140 prediction columns, and the 139 left after applying every edit's five-base exclusion together. All five sets of predictions remained distinguishable in both checks. [Counts for every group](results/side_groups.csv)

The eight R01 successes all weaken the **same** high-scoring CTCF motif starting at position 913. For R04 the same position weight matrix has **no match reaching 12 bits** in the 1,028 bases available for scoring, including two flanking bases on each side of the prediction crop. We checked both strands. This makes R04 interesting to inspect under a different explanation. It does not identify the protein, rule out CTCF binding or prove an effect in cells. [Existing CTCF rule and its limits](../hidden/DATA.md#observed-originals-and-sequence-context) · [Per-edit scores](results/side_motifs.csv)

## The answer depends on the unit

We gave four methods one choice each on the same 101 single substitutions with additional predictions. One method uses the actual predicted pairings in both versions. Another estimates pairings from the separate site percentages alone. A third carries forward the original pair odds ratio. A fourth fits a common odds ratio to the two predicted pair tables. Both of the leading methods see edited pairing. Every choice is graded on the same rule using actual predictions in two additional halves. [Search and grading](TRIOS.md#equal-numbers-of-choices)

| How we chose a trio | Repeated edits | Edited bases | Distinct signed trios | Middle sites | Disjoint examples | Regions |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Paired calls | **14** | **9** | 7 | 4 | 4 | 2 |
| Shared odds | 11 | 6 | **10** | **5** | 4 | 2 |
| Original odds | 4 | 3 | 3 | 3 | 2 | 2 |
| Site percentages | 2 | 2 | 1 | 1 | 1 | 1 |

Count each group once if any member succeeded. A signed trio fixes the region, all three coordinates and the direction. Disjoint examples are the largest set of successes that use distinct edited bases and never share a readout in the same window. **Disjointness is a display rule.** Nearby sites, common seeds and shared originals can still link the results.

* Each leading method can show at most four disjoint examples. Requiring every readout of one example to be more than five bases from all readouts of the others brings that to three each. At twenty bases, two each. Including edit coordinates in the five-base spacing rule already leaves just two each. [All spacings, ties and example sets](results/side_spacing.csv)
* In R01, the shared model found ten repeats among 18 edits. Paired calls found eight. In R04, paired calls found six among 20 and shared odds found one. Both methods scored zero in the other seven regions. Giving each of the nine regions equal weight, the fractions of successful edits average 8.27% for paired calls and 6.73% for shared odds. [Denominators for all methods](results/side_reuse.csv)
* These are selected model predictions in a dataset already used for exploration. We rechecked all 404 nominations against the individual stored draws. No magnitude of prediction improvement can verify a biological response to an edit.

```sh
python3 -S review.py compact decision
python3 -S review.py compact repeats
```

## Two different ways to spend more compute

**To check one result**, freeze the exact edit, trio, directions and model. Use new independent random draws for a fixed test. The [cost calculation](DEPTH.md) gives an example. A positive result here would only establish a more precise property of the simulator.

**To compare methods**, we need new regions. Prespecify the primary question first. For example, does the paired ranking yield more repeated edits per fixed number of nominations than shared odds? Sample regions independently, use the same substitution panel and follow-up depth per method, and use separate random streams between regions. Record every region, including ties and complete failures. A site-only comparison and readout diversity would be separate outcomes. Include edits with altered measurement grids as a separate comparison. Keep original measurements and any edited measurements separate from predictions.

For a simple future sign test on one chosen comparison, even winning in **two of two** informative regions can occur one time in four under an even split. Five wins in five would be the first unanimous outcome below 5%. If the true chance of winning a non-tied region were 75%, a fixed test at 23 such regions, requiring at least 16 wins, would have 80.4% power. We used 75% to illustrate planning. The current panel gives no reliable estimate of this win rate. Tied regions increase the total needed and can make this goal impractical. Differences in how often and how much each method wins matter too. [Exact regional calculations](DEPTH.md#how-many-regions)

The next decision should depend on whether enough independent regions and suitable evaluation data are available. We would learn little about generalization by adding many more draws to these two regions. Biological validation requires measurements on the original and altered sequences under comparable conditions.
