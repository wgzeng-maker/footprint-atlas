# Does the same pattern predict mouse measurements?

[Human analysis](../fiber/README.md) · [Fixed test](PLAN.md) · [Results](results/summary.csv) · [Terminal review](../review.py)

**Mixed result.** A rule learned on human single molecules reduced prediction error in mouse background regions. It showed no clear benefit in the active regions, which are closer to the intended use of the edit screen. The rule did not meet our requirement for a general claim across the two panels.

![Two molecules with the same labels and total protection can differ in their left and right percentages. The human rule improves the mouse background result, with no clear gain in active regions.](../docs/transfer.svg)

## The question

Look at the two illustrated molecules. Both have seven protected positions across the two flanks, and both sides qualify as high. One molecule has more protection on the left and the other has more on the right. Can we predict how their protection differs farther along the DNA just from this imbalance?

In the human data we learned one number for each of six distance ranges. Those numbers translate the near left–right difference between the molecules into a predicted difference farther away. The signs can change with distance. For the mouse test, we averaged the two [human estimates](../fiber/results/matched_bands.csv) for each range and froze them. This analysis uses measured calls throughout. It does not evaluate SMFNet or predict a mutation.

## A different assay and a demanding filter

The mouse data are the [two public demonstration panels](../reliability/DATA.md). We used the center of each window, which has a different meaning from a natural variant near a human accessibility peak. The cytosine assay has fewer measurement positions. We paired reads within a region only if both had full measurements on the flanks 33–128 bases away, the same two high/low labels and the same total number of protected flank positions. We could not match on allele or strand in these mouse files.

For each pair we retained only outer distances with a reading on both sides on both molecules. A missing call stays unknown. Pairs with identical input fractions cannot test the rule. Every contributing window has equal weight. Most windows lacked at least one required piece of information.

| Mouse panel | Regions contributing | Disjoint pairs scored | Relative change in error | Error reduction with 95% interval |
| --- | ---: | ---: | ---: | ---: |
| Active | 348 of 899 | 1,146 | 0.32% worse | −0.00239 [−0.01867, 0.01371] |
| Background | 372 of 900 | 1,424 | 3.86% better | +0.02842 [0.01613, 0.04095] |

The baseline predicts no left–right difference between the matched molecules. The last column is baseline minus forecast squared error. The intervals resample whole regions. A directional shuffle swapped the two complete outer patterns within each pair. Its p-values were 0.04745 for active and 0.00005 for background against a cutoff of 0.025 per panel. A [sensitivity check](results/summary.csv) using just the five best-covered positions per side again favored the rule in background regions and worsened the active predictions.

## Could a different choice of pairs or coverage explain it?

Two follow-ups use the same data and are descriptive.

* **Pair selection.** We calculated the expected contributions over all permissible pairings. The results continued to differ between panels. The original ordering of the six human coefficients ranked first of 720 possible orders in the background analysis and twentieth in the active analysis, where the estimated benefit was still negative. This rank is descriptive. Distance bands cannot be exchanged freely. [Derivation](ROBUSTNESS.md) · [Results](results/matching.csv)
* **Coverage.** We gave more weight to regions with similar coverage characteristics in both panels. The weighted means of 11 features agreed. The estimated reduction in error was −0.0040 in active regions and +0.0346 in background regions. The difference was −0.0387, with a 95% interval from −0.0569 to −0.0210. [Weighting procedure](COVERAGE_PLAN.md) · [Results](results/balanced.csv)

Matching those averages cannot remove all differences in missingness, sequence, assay behavior or region selection. The data cannot explain why the panels differ. They also do not identify a particular protein or nucleosome arrangement.

## Reproduce locally

```sh
python3 -S review.py detail
make transfer
```

The first command reads the saved results. The second uses NumPy to replay the [primary comparison](run.py), [independent pair calculation](verify.py) and [coverage check](balance.py). The [region ledger](results/regions.csv) includes excluded windows. The mouse measurements and human coefficients are included. No model download is required.
