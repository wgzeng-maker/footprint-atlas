# How much of the predicted pattern could the assay see?

[Project](../README.md) · [Terminal guide](../footprint_atlas/USAGE.md) · [Mathematical argument](METHODS.md) · [Initial plan](../docs/reference-plan.md)

**About 56% of the original mouse molecules had a clear group.** This describes the default grouping of these particular reads. A clear group means every possible way of filling the missing readings gives that same label. It says nothing by itself about the identity of the protein on the DNA.

Run `python3 -S review.py masks` for the short version or `python3 -S review.py masks R01-G922T` for a single prediction. The public tables include all 790 edits, including those without a usable map.

## The example that explains the problem

![A 50.8-point predicted shift could be as small as 5.2 points with all missing-call patterns. With calls beyond both flanks the smallest compatible shift is 31.1.](../docs/measurement-range.png)

At R01, high protection on both sides goes from 27 of 128 original predictions to 92 of 128 predictions for G922T. That is a 50.8 percentage point increase. The other three groups all shrink. Moving 50.8% of the total share between groups would make the two sets of frequencies match. This measure is called **total variation**. It describes a difference between distributions. We never track an individual molecule as it changes group.

We also have **146 measured molecules on the original DNA**. Only 82 have a unique group. We asked what would happen if the predictions had the same gaps in measurement. We took each of the 146 patterns of missing calls, hid those positions in every original and edited prediction, then allowed unknown calls to be either accessible or protected.

| Information used | Possible difference across the four groups |
| --- | ---: |
| Complete model draws | 50.8 points |
| Gaps copied from all 146 original reads | 5.2 to 66.7 points |
| Gaps copied from 112 original reads with calls beyond both flanks | 31.1 to 58.0 points |

The strongest minimum in the last row comes from the share with high protection on the **left**, regardless of the right. On 320 additional saved predictions per version, the same left-side contrast was at least 30.7 points under the same selection rule.

These are deliberately broad ranges. They allow any completion of missing calls within the group definitions. They exclude sampling error, inaccurate calls and model error. The mask transfer also assumes missingness patterns can be applied independently of the predicted state to both DNA versions. A mutation could violate this assumption. No edited mouse molecule was measured.

## Where do the gaps occur?

The 110 mouse windows cover 20,284 original measured rows. We slid each possible interval along the central 1,024 bases. The first percentage counts interval starts with no eligible site. The second counts all start–row combinations with no reading. The last column uses only combinations with readings **outside the interval on both sides**.

| Width | No eligible site | No reading on the row | No reading when bracketed |
| ---: | ---: | ---: | ---: |
| 15 bases | 31.8% | 50.9% | 35.1% |
| 30 bases | 12.6% | 35.3% | 14.8% |
| 50 bases | 4.6% | 27.9% | 5.5% |
| 147 bases | 0.3% | 22.2% | 0.2% |

This explains how a 147-base interval can almost always contain a chemical target and still yield no reading on many rows. Of the 3,952,786 empty 147-base interval–row combinations, 3,895,576 had targets but lacked a recorded call on at least one side. A read ending or another technical gap could contribute. The stored call grids cannot distinguish the cause.

The denominators differ between the first two columns because windows contribute different numbers of rows. None of these percentages is a miss rate for actual transcription factors or nucleosomes. Real footprints have sequence preferences and detection often needs several informative calls.

[Geometry](results/coverage.csv) · [Call positions relative to the interval](results/brackets.csv) · [Per window](results/spans.csv) · [Mask plan](MASKS.md)

## Can the original prediction fit the measurements?

Of 110 windows, 105 had at least five retained positions per flank and five outside. Of the 19,421 measured molecules in these windows, 10,856 had one possible label. The other 8,565 had several. At 70 windows the original prediction could fit the measured group shares if ambiguous rows were allowed to split their weight across compatible groups. In 35, even this favorable allocation left some discrepancy.

**Checking each group separately missed five discrepancies.** For example, in W75 each of the four predicted percentages falls inside its individual measured range. But 102 of 128 model draws have high protection on the right. At most 144 of 194 measured molecules could have it. The discrepancy is at least 5.46 points. The same ambiguous molecule cannot supply a full count to two groups.

This is an arithmetic check on the observed samples. The median difference between the first 64 original draws and the next 128 alone was 7.8 points. The median minimum discrepancy with the measurements was zero in both comparisons. Uncertainty in the labels makes a match easier. Neither a match nor a mismatch here determines whether a model is calibrated. These selected demonstration windows are unsuitable for claiming independent generalization.

[Counts and witnesses](results/windows.csv) · [Group settings](results/summary.csv) · [How the bounds work](METHODS.md)

## What if the reads cover both sides?

The primary check applies **all** patterns of missing calls. The follow-up keeps a measured row only if it has at least one call before the left flank and one past the right flank. We require at least 20 such rows per window for the second comparison.

| Check | Edits with maps | At least 10 points before hiding calls | Still at least 10 under every completion |
| --- | ---: | ---: | ---: |
| All original patterns, full panel | 719 | 62 | 0 |
| All original patterns, same 82 windows as below | 510 | 57 | 0 |
| Patterns from reads covering both sides, same 82 windows | 510 | 57 | 28 |

The first row describes the default four-group definition. Nineteen edits still had a strictly positive lower bound, all below ten points. The other 71 of the 790 edits lacked support for the default map. A lower bound of zero means gaps could hide the difference. A model with stronger assumptions could still extract a signal.

The 28 selected edits come from just seven windows. Sixteen are in R01. The remaining six windows had no additional model draws. Of the 28 edits, ten had additional predictions. **All ten repeated the same left-flank contrast in R01**. The result is promising for that one region and criterion. All ten share the same locus and original draws. They cannot establish a reliable success rate elsewhere, or show that a two-flank interaction is necessary.

## Does keeping the two sides paired help?

Suppose the only numbers retained for each DNA version were the percentage of molecules with high protection on the left and the percentage with high protection on the right. How many additional edits pass a ten-point cutoff when we also know which two labels belonged to the same molecule?

| Data used | Edits compared | Separate percentages | Paired labels | Added |
| --- | ---: | ---: | ---: | ---: |
| Complete predictions | 719 | 54 | 62 | 8 |
| With all original gaps | 719 | 0 | 0 | 0 |
| Complete predictions in the subset below | 510 | 50 | 57 | 7 |
| Gaps from reads with calls beyond both flanks | 510 | 28 | 28 | 0 |

This is an exploratory comparison prompted by the repeated left-flank result. We use the same group definitions and ten-point cutoff throughout. The separate percentages give the largest minimum change on either flank. The paired labels give the minimum total variation across all four groups. [Why both bounds are sharp](METHODS.md#how-much-does-retaining-the-pairing-add)

**Eight edits in four windows crossed the cutoff only with paired labels in the complete predictions.** Three had additional predictions, all in R01. In those draws the full differences were 7.5, 8.5 and 9.7 points. None reached ten again. The other five edits have no further draws. This small, selected check cannot estimate a replication rate.

Try `python3 -S review.py masks R01-C930A`. The two sides separately changed by 9.4 and 7.0 points. The paired difference was 11.7 points, then 9.7 points on additional draws. Its minimum fell to zero after applying the original gaps. In contrast, `R01-G922T` cleared the cutoff using just the left side in the selected reads.

Pairing raised the minimum by some amount in 193 complete comparisons, zero with all gaps and five under the coverage restriction. It need not change the decision. At a 15-point cutoff **one** restricted comparison changes decision. Each flank already summarizes multiple positions. These results do not test whether a single DNA position suffices, and they do not measure protein cooperation.

[Counts at 5, 10 and 15 points](results/flank_summary.csv) · [Individual comparisons](results/flanks.csv) · [Independent recount](flanks.py)

## What does the extra filter cost?

Across 105 supported windows, 10,671 original reads had calls beyond both flanks. Of those, 8,186 (76.7%) had a definite group. Only 1,173 had every retained flank position called. Grouping allows some missing calls. In the remaining 8,750 reads just 2,670 (30.5%) had a definite group.

In 81 windows both subsets had at least 20 rows. The median range of compatible group differences between the subsets was very broad, from 0 to 80.9 points, using the median of each endpoint. In 61 windows with at least one flank site called ten times per subset, we averaged the absolute site differences within each window. The median of those averages was 10.3 points. Depth and chance matter. These checks cannot establish that the filter preserves the population. We show both scenarios and leave the main result unchanged.

[Subset protocol](SPANNING.md) · [Selection costs](results/selection.csv) · [All 719 comparisons](results/spanning.csv) · [Extra-draw plan](REPEAT.md) · [All 102 extra checks, both masks](results/repeat.csv)

### Dependence on how we label molecules

A radius of 128 instead of 192 bases left 482 supported edits. Under that definition nine had a minimum shift of at least ten points with all masks. A wider exclusion around the changed positions gave three cases among 662. Requiring 65% protection to call a flank high gave four among 719. Changing a rule changes the question and sometimes changes the windows that qualify. These alternatives do not supersede the default result.

[All settings](results/mask_summary.csv) · [Per-edit counts](results/masks.csv) · [Summary for the same 82 windows](results/subset.csv)

## How this relates to SMFNet

SMFNet provides sequence-conditioned predictions, mutation analyses, assay-specific position rules and [existing evaluations of missingness and joint patterns](../reliability/PRIOR.md). The authors already use donor masks for [run-length evaluation](https://github.com/kundajelab/SMFNet/blob/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/src/smf_net/evaluation/run_lengths.py#L57-L114). The [paper analysis software](https://github.com/kundajelab/SMFNet_paper_analysis_code/tree/52c61298b2fcee5e00228955ef9f3fa026b9f2b5) includes motif annotation and state classification.

The addition here is a specific comparison for each sequence pair. We track the complete set of labels compatible with each partial row, find the smallest and largest possible difference in the group frequencies, and expose the set of groups responsible for the lower bound. The software connects those results to the original observations, within-group profiles, ranking and a check on additional draws. We claim neither a new protein caller nor a new matching theorem.

## Reproduce

```sh
python3 -S review.py masks
python3 -S review.py masks R01-G922T
make reference
```

The full check uses NumPy and the existing mouse archive. It validates each derived table against direct calculations. [Data and checks](METHODS.md#reproduction) · [Mouse provenance](../reliability/DATA.md) · [Prediction provenance](../hidden/DATA.md)
