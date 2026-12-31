# Can other versions of a DNA sequence predict a hidden overlap?

[Project](../README.md) · [Study plan](PLAN.md) · [Exact bounds](PROOF.md) · [Follow-up checks](ADDITIONAL.md) · [Mouse plan](MOUSE.md)

**The other versions help, but the most complicated rule lost to a simpler one.** We gave every method the actual percentage of molecules unmarked on the left and on the right. We hid how often both occurred on the same molecule. This tests what we can learn about pairing once we know the individual rates.

![The two individual rates allow 80.05% to 88.22% for both. Adding nine versions narrows this to 81.96% to 83.42%, missing the observed 84.07%.](hidden.svg)

The red line shows an eight-hour [human reporter measurement](../swaps/README.md). There were 2,212 records with neither end marked. All 2,631 records in this example have readings at both ends. An unmarked site could reflect protection or missed labeling. Other records lack a call and are excluded from this comparison.

## What did we ask the nine other versions to do?

Imagine sorting a population from easiest to hardest to protect on the left. Give it a second ordering on the right. A DNA change can move the cutoff on each list independently. The model asks whether the same two orderings can explain **all** versions, even as the two percentages move. Nobody followed individual molecules between versions.

One comparison at a time can miss a contradiction. In a [four-point example](PROOF.md#when-separate-comparisons-miss-a-restriction), three versions restrict a fourth overlap to 30–50% when considered separately. Requiring a single explanation forces exactly 50%. This is a mathematical example.

How much does that extra restriction buy on **measured DNA**? We used two backgrounds with ten DNA versions each, from zero through nine intact TetO motifs. For each replacement we hid the overlap on the newly intact version. We took the other nine versions from the other replicate of the same series. The positions are the two outer probes of the replaced block. This gives 18 comparisons per sample in two samples from each of two series.

| Information used in addition to the two percentages | Average width | Inside the range | Average error |
|---|---:|---:|---:|
| None | 7.32 | 72/72 | 0.98 |
| Previous version in the sequence ladder | 7.02 | 72/72 | 0.95 |
| Nine versions compared two at a time | 2.72 | 54/72 | 0.790 |
| Nine versions with one shared ranking at each site | 2.65 | 54/72 | 0.785 |
| Average pairing across the nine versions | — | — | 0.76 |
| Average pairing for the same local motif state | — | — | **0.64** |
| Assume independent sites | — | — | 2.11 |

Widths and absolute errors are in percentage points. For a range we scored its midpoint. The two nine-version ranges use the same tolerance learned on the training data. Averages use log odds ratios with half a count added to every cell. We combine the average with the supplied site frequencies. For the final block, no other intact example exists, so the motif estimate uses all nine. [All methods and samples](results/scores.csv) · [Per-case results](results/hidden.csv.gz)

**Simultaneous consistency narrowed only ten of the 72 ranges.** None of these bounds comes with a statistical coverage guarantee. Grouping by local motif state beat the shared midpoint on average in all four primary samples. This conclusion about the pooled average also held with a more permissive alignment, with complete reads, after collapsing repeated complete patterns, at two hours and at the last collection. Some individual samples favored the shared midpoint in the alternate checks. [Sensitivity scores](results/stress.csv)

<details>
<summary>How many of the ten-version panels could fit exactly?</summary>

At each probe pair, background and sample we also fitted all ten sequences together. Of 72 panels, 69 required some error on the jointly readable records. The global constraint required more error than the worst two-version comparison in only four panels. The largest difference was 0.20 percentage points.

As a separate sensitivity check, we fixed the number of unmarked sites among blanks to match the observed site percentage after rounding. We allowed any joint fraction in the corresponding interval. Then 57 panels still needed error and the global restriction added error in three. Allowing missing calls to take any value, 136 of 3,240 two-version comparisons across 38 panels still forced a discrepancy. These are sample discrepancies. Finite counts, shared reads and differing callability can produce them without a biological change in dependence. [Fit table](results/panels.csv) · [What is guaranteed](PROOF.md#missing-observations)

</details>

## Can we predict a change with both versions hidden?

This was a [follow-up](ADDITIONAL.md). We removed both sides of the replacement from training. At blocks 2–8 there are still examples with and without the motif. We measured error on the change in overlap. To count a win, an estimate had to have lower mean absolute error in both directions of transfer between samples. The 24 settings reuse the same two reporter backgrounds across the [48 libraries](../swaps/METHODS.md).

| What the motif rule had to beat | Change at both sites | Change on the right among left-unmarked reads |
|---|---:|---:|
| One estimate for all versions and a linear trend in motif count | 21/24 | 22/24 |
| Both controls and the nearest version on each side | 9/24 | 6/24 |

For change at both sites, the first 21 became 22 with the relaxed mapping, 16 on complete reads and 18 on distinct complete patterns. A common split point anywhere along the series gave higher error than the local split for all nine possible common thresholds in both directions in 15 settings. However, at each block the local motif becomes intact **exactly when the total count reaches that block number**. The two explanations cannot be separated by these constructs alone. The closest training sequences already have the matching local state. No independent motif mechanism follows. [Scores by setting](results/change_scores.csv.gz) · [Every case](results/changes.csv.gz)

## What happened with the mouse edits?

These are **SMFNet predictions**. We used the first 64 draws to select a pair for [371 of 742 single edits](../recheck/README.md). For each of these targets we withheld all substitutions at the same base. We trained on one later batch of 64 and tested on the other, then reversed their roles. Each predictor received the edited version's actual individual rates in the test batch. Each sequence contributed one estimate of pairing. The larger panels are the ten regions with more than five single edits.

| Joint fraction error on 206 selected edits in those ten regions | Second batch | Third batch |
|---|---:|---:|
| Original DNA pairing | 2.92 | 2.80 |
| Nearest edited base | 2.66 | 2.87 |
| Average pairing across the eligible training versions | **2.65** | **2.74** |
| Two versions at a time | 2.97 | 2.91 |
| Shared ranking | 2.95 | 2.91 |

These are mean absolute errors in percentage points, weighted by edit. Averaging pairing also beat shared rankings when weighting each region equally. The shared constraint tightened 23 of the 206 ranges in each direction. It contained the hidden overlap in 144 and 146 cases. The two checks share versions, positions and prior selection. The archive has no corresponding measurements for the edited mouse DNA. [Selection including exclusions](results/edits.csv) · [All scores and weightings](results/mouse_scores.csv) · [Individual forecasts](results/mouse.csv.gz)

## Decision and reproduction

Keep the shared calculation as a diagnostic. Use simple estimates first for prediction. **We still needed the edited single-site frequencies.** A method that can tell us which simulations to skip must choose before it sees those frequencies.

```sh
python3 -S review.py series
python3 -S review.py series B1-2
python3 -S review.py series W50-C1093A
make series-check
```

The standard-library replay checks 5,610 optimization certificates, the held-out scores and the figure. [Recompute the optima with SciPy](../docs/reproduce.md#several-versions-of-one-sequence). The archives contain aggregate tables. Human sequence and mapping provenance are in the [reporter methods](../swaps/METHODS.md). For the mouse draw source and limitations see the [archive guide](../variants/README.md).
