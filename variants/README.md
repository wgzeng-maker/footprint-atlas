# Screen mutations for changes in protection patterns

[Latest decision](../PROGRESS.md) · [All 110 windows](../docs/windows.md) · [Inputs and outputs](USAGE.md) · [Screening plan](PLAN.md) · [Results](results/)

**Use changes in the average protection at each position to pick candidates cheaply. Then open a map to see how the positions behave together.** Our tests use predictions from a previous SMFNet run. They tell us what repeats in the model. The edited DNA has no matching experimental measurements here.

## One edit, two questions

![A branch connects each DNA version to a group of simulated molecules. The high/high group grows from 27 to 92 out of 128 draws.](../docs/edit-R01-G922T.svg)

Start at the bottom row of this example. We split the positions near the edits into a left and right side. A side is **high** if at least half its retained positions show protection on that draw.

* **How common is the pattern?** Before the simulated edit, 27 of 128 draws were high on both sides. Afterward, 92 of 128 were. The branches grow thicker as the group grows.
* **What changes inside a group?** Look farther away on the same draws. Within the high/high group the average protection there hardly changed, from 73.3% to 73.5%. Within the low/low group it fell from 62.4% to 48.3%. That second group had just 11 edited draws, with wide variation. The terminal view prints the spread alongside the mean.

The rows group different samples. A connection gives a count, without implying that a particular molecule changed state. The left and right sides describe accessibility measurements. Identifying what protected the DNA would require other information.

```sh
python3 -S review.py edit R01-G922T
python3 -S review.py window R01
python3 -S review.py shortlist R01
python3 -S review.py screening
```

## Does the choice of positions matter?

![The original and edited fractions are 21% and 72% with a buffer, or 58% and 77% with all positions. Additional draws show the same dependence.](../docs/buffer.svg)

The same model draws produce a **51 percentage point** increase under one rule and **19 points** under another. We repeat the comparison in 320 later draws per version and see increases of 44 and 13 points. These are additional simulations of the same selected edit. Their agreement on direction does little to settle how large the biological effect is.

Why the difference? The default map excludes positions within five bases of any changed letter in that window's list of edits. A sequence change can alter the [measurement context](../visibility/README.md) even at the same readout position. Keeping this buffer constant across edits lets us compare candidates on the same positions. It can also hide useful information. In this example the two rules use 10 versus 15 sites to assign the groups. Both use the same 38 outside sites.

| Archive | Default buffer | All prediction sites |
| --- | ---: | ---: |
| Windows with enough positions | 105 of 110 | 107 of 110 |
| Edits with a supported map | 719 of 790 | 781 of 790 |
| Edits marked unresolved | 71 | 9 |

We require five positions per flank and five outside in total. Meeting that threshold still leaves uncertainty about footprint detection. The [site ledger](USAGE.md) lists every retained and excluded position. The [original selection](../visibility/SELECTION.md) already excluded changes that add or remove assay targets. These 790 edits cannot tell us how common important mutations are across the genome.

## Which candidate deserves more draws?

We used the first 64 draws per sequence to pick one single substitution in each window, then the next 128 to see which choice held up. The simple ranking uses the average protection at each retained position. The two specialized rankings use either the four group frequencies or the outside positions within the groups.

For the 96 usable W windows with two to five single substitutions each, the simple ranking performed as follows.

| What we wanted to find in the later draws | Beat the average candidate | Picked the later winner |
| --- | ---: | ---: |
| A change in group frequencies | 58 of 96 | 56 of 96 |
| A change at outside sites within groups | 64 of 96 | 51 of 96 |

Choosing by group frequency from the start beat the average in 60 of 96 windows. Its mean advantage over the simple ranking was unclear. Choosing by within-group changes from the start fared worse on average than the simple ranking. The remaining nine usable R windows had many more candidates. The simple ranking picked the later winner in just three of nine for group frequencies and one of nine for within-group changes.

**Cost illustration.** For the 676 usable single substitutions and 105 originals, completing every prediction at 192 draws would use 149,952 draws. Completing just the original and one winner per window after screening costs 76,864 draws in this calculation. That would save about 49% of draws and miss some winners. We already had the data, so this is a budget calculation. Actual speed and accuracy on new sequences remain untested.

[Exact scoring rules](PLAN.md) · [Window choices](results/default/choices.csv) · [Comparisons with uncertainty](results/default/ranking.csv) · [Simple ranking and costs](results/priority.csv) · [Later draws](results/additional.csv)

## Can we trust the details inside a group?

Suppose an outside position changes equally in every group. The whole sequence has changed, but group identity tells us little about that position. We therefore asked a harder question. **After removing effects common to all groups and each group's overall shift, can we predict where two groups will differ?**

Among the W windows, 285 single edits in 94 windows had at least two groups large enough for this comparison. There was some agreement in direction across batches. Yet carrying the early sizes straight into the later predictions increased mean squared error in every one of the 94 windows compared with predicting zero extra difference. The five additional R01 comparisons also lost against zero.

In a follow-up we estimated how much to reduce the early predictions on chromosome 8 and tested the rule on chromosome 16, then reversed the roles. The multipliers were only 0.043 and 0.054. The combined reduction in error was 0.35%. The interval for improvement included zero. **Keep the detail available to inspect. Avoid ranking edits on individual group-specific spatial changes for now.**

[Contrast definition](DETAIL_PLAN.md) · [Results](results/detail_summary.csv) · [Additional draws](results/detail_additional.csv) · [Follow-up design](SHRINK_PLAN.md) · [Both chromosome directions](results/shrink.csv)

The split checks are retrospective. Some data influenced earlier choices, and comparisons can share draws for the original DNA. The intervals resample entire windows. The [earlier pair networks](../docs/networks.md) used a different outcome on 32 selected simulated edits. None of those selected links passed the original correction for multiple testing.
