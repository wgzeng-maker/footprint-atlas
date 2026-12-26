# Does a measured pair predict the same pair later?

[Project](../README.md) · [Sequence comparisons](../swaps/README.md) · [Plan](PLAN.md) · [Follow-up](AFTER.md)

**Sometimes a simple summary works as well as remembering the exact pair.** Measurements at opposite edges of a binding motif were useful for predicting the later overlap of marks. Reusing an earlier link between an enhancer and a promoter was consistently worse than multiplying the two later percentages.

```sh
python3 -S review.py reuse
```

## A fair test at known percentages

We used the published synthetic K562 reporters of [Doughty et al.](https://doi.org/10.1038/s41586-024-08219-w). The authors already asked how the number of bound factors on one molecule relates to its promoter state (Fig. 3H and Supplementary Fig. 4I–J). Our narrower question is how much of the **two-mark overlap** transfers between samples beyond what we know from the individual percentages. No conversion from marks to protein identities is required.

Take two positions. Count only molecules where **both** readings are available. Supply the percentage marked at each position at eight hours. Hold out the percentage marked at both. Compare estimates of this missing number.

1. Multiply the two supplied frequencies. This assumes independence.
2. Take the typical association in this design at two hours. Use it with the supplied frequencies.
3. Use the two-hour association of precisely this pair instead.

We use the other replicate label for each two-hour estimate. No cells are followed over time. The older and newer samples consist of separate sets of molecules. The comparison does not test forecasting directly from DNA or time alone.

| Pair placement | Use independence | Use a common association | Use this pair at two hours |
|---|---:|---:|---:|
| One motif edge and a promoter position | 0.64–0.75 | 0.66–0.87 | 0.87–0.99 |
| Two edges of one motif | 2.15–3.14 | 0.73–1.00 | 0.73–1.04 |

The entries are ranges of root mean squared error in percentage points over four comparisons. In each of two series, use one replicate for evaluation and the other for reference, then swap them. Each comparison gives equal weight to eight designs, two backgrounds each with five to eight intact TetO sites. Within each design we weight pairs equally. A common association uses the arithmetic mean of log odds in the same pair class and design. The error measures agreement with noisy counts. [Complete table](results/primary.csv)

**Exact pair identity did not consistently help.** For pairs at one motif, copying a specific pair beat both independence and the common value in two of four comparisons. For motif-to-promoter pairs it did so in none. Neither met our [four-comparison rule](results/decision.csv). We also tried combining earlier links with the change in another background, alternative read mapping, omitted designs and permuted link assignments. [Sensitivity table](results/omit.csv)

## What might explain the difference?

For the same two positions, are the marks found together more often or less often than independence predicts? We calculated that sign at eight hours for both replicate labels. A reversal counts only if *every* binary completion of the missing calls still gives opposite signs in the two libraries.

* At the two edges of **one motif**, 3 of 104 comparisons reversed.
* At a **motif edge and promoter**, 170 of 624 reversed.

Each pair enters once per design and series. These observations share reads and probes. No statistical threshold is implied by the reversal counts. The promoter is farther away and read on the other sequencing mate. A difference in measurement quality or distance could therefore look like a difference between biological roles. Marks at the same motif may also share the same local cause. This comparison cannot tell which explanation is right. [Read-level coverage and sign counts](results/structure.csv.gz)

As a follow-up, we let one parameter control how far to move from independence toward each earlier association. We estimated its value in the **other series**. For motif-to-promoter links the weights on the exact early correction were about 0.16 and 0.28. This helped three of four comparisons by less than 0.04 points each. One became slightly worse. We cannot recommend transferring a complete earlier network for that task. [Main](results/main-scaled.csv.gz) · [Control](results/control-scaled.csv.gz)

## How to reproduce it

```sh
python3 -S -m reuse.audit
python3 -S -m reuse.scores
python3 -m reuse.analysis
python3 -m reuse.size
```

The first two commands use only the standard library. The others use the [analysis environment](../activation/requirements.txt). All four compare against saved outputs. The [partial read archive](../mixtures/partial.csv.gz) stores ternary patterns and multiplicities after alignment and conversion filters. [panel.py](panel.py) projects each pattern to a 3 by 3 table per pair, with marked, unmarked and missing as separate categories. The independent audit reconstitutes 35,280 tables using bit masks and checks the errors by bisection.

At supplied site fractions `x,y`, the joint estimate `z` solves `z(1−x−y+z) = exp(θ)(x−z)(y−z)` inside the feasible overlap range. Earlier log odds `θ` use an extra half count per cell. The [common utility](../footprint_atlas/mark_links.py) solves this equation. All forecasts here target **marked** calls. The [replacement study](../swaps/README.md) asks about **unmarked** calls, with a different denominator for the within-group result.
