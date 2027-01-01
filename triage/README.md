# Which substitutions deserve more predictions?

[Project home](../README.md) · [One letter comparison](../letters/README.md) · [Use the planner](../footprint_atlas/USAGE.md#plan-a-limited-budget) · [Results](results/delivery.csv)

**For a network comparing letters, keep the replacements at a selected base together.** First try every supplied single substitution with 16 predictions. Look for the largest change at any readable position. If a base looks promising, collect more predictions for all its supplied letters.

![In two archive trials, selecting whole bases kept 139 of 194 complete letter sets. Selecting individual substitutions kept 108 and 119 for slightly more draws.](coverage.svg)

These are cost calculations from **saved mouse SMFNet predictions**. The trials share later draws. Their ordering rules were developed on this archive. The number of complete comparisons is more informative here than whether we kept three particular examples.

**Should we also narrow the positions we read?** Keeping just three high-scoring positions per edit missed 54 of the 56 flags in our first trial on the dense panel. [Compare the shortcuts](SITES.md). The [compact network](../compact/README.md) shortens the display after scanning the full grid.

## Two goals have different costs

At base 923 the archive contains an original A and two substitutions, G and T. Testing T against A needs two versions. To see how [T differs from G](../letters/README.md) we also need G, even if G alone looks uninteresting.

We used 439 single substitutions at 203 bases in ten regions, including 194 bases with more than one substitution. The plans pay once per original sequence at each stage. The cap is 75% of the corresponding full follow-up. Here is the trial using rows 1–16.

| Goal and selection rule | Planned / full draws | Edits advanced | Flags against original retained | Complete sets of alternatives |
|---|---:|---:|---:|---:|
| Screen individual edits | 43,024 / 57,472 | 270 | 56/56 | 82/194 |
| Build maps, select individual edits | 64,560 / 86,208 | 316 | 56/56 | 108/194 |
| Build maps, select whole bases | 64,384 / 86,208 | 315 | 55/56 | **139/194** |

* **Individual screen.** Collect two additional batches of 64 for each selected edit and its original. A full comparison without a pilot costs 128 per version. The first row counts sets of letters that were retained together. Its depth is insufficient for the three-batch map.
* **Letter map.** Extend selected versions to 192 predictions each. The first 64 include the trial and fix one letter contrast and readout pair. Two later batches of 64 check that choice. The individual funding control left 61 bases partly covered. Selecting whole bases left none partly covered.
* **Misses.** The grouped plan kept 46 of 50 initial letter candidates and all three repeated ones. Individual selection retained 30 and one. With trial rows 49–64 **both plans retained all three**. The first grouped plan missed R04-G1103A against the original. Seven pairs crossed the rule there. Extra draws were unavailable. The second grouped plan kept it.
* **Other regions.** A further 303 edits across 100 regions have just one base with two alternatives. This panel can test edit retention, but tells us little about budgeting for complete letter sets. Neither panel supplies measurements on the edited DNA.

```sh
python3 -S review.py triage
python3 -S review.py triage R04-G1103A
python3 -S review.py triage R02-A1392T
```

## What counts as a flag?

We skip measurement positions within five bases of the edit and scan **every remaining pair**. For the cost comparison we use two later sets of 64 predictions, B and C. They are disjoint from both sets of 16 used to rank candidates.

* **Against the original.** At least one pair changed agreement by ten percentage points or more in the same direction in both B and C. Agreement means both sites look protected or both accessible on one predicted molecule. The pair can be found by looking at both batches. This is a descriptive target sensitive to the number of pairs searched.
* **Within a group.** Among draws with the left site protected, ask how often the right site also looks protected. Choose the largest qualifying shift in B. Require at least 16 left-protected draws on each version, a ten-point shift and enough uncertainty that the separate site rates cannot force a shift that large. Check the same positions, criteria and direction in C. Then switch B and C. The first grouped plan kept 32 of 32 and 43 of 44 flags respectively.
* **Between replacement letters.** [Select on the first 64](../letters/PLAN.md) and check that exact contrast on B and C. This is the only flag here that compares one substitution directly with another.

These cutoffs count what a shortlist retained. They give no calibrated probability of binding, significance or performance on new sequences.

## Why try every letter at low depth?

Our first rule tried only the substitution with the largest loss of CTCF motif score per base. It ranked bases by the average absolute change in site protection and kept the top half in each region. It saved 42% of draws but kept only **45 of 56** flags, including **19 of 27** among substitutions it had skipped in the trial. Of the eleven misses, seven had extra predictions. Four still reached ten points at the same pair and direction. The rule failed our [original test](PLAN.md).

Copying one readout from the first substitution was also unreliable. With one pair and direction fixed from that version, the other letters repeated it in 10 of 236 comparisons. Assigning each the nearest eligible control gave an expectation of 9.5. All ten successes came from R01 and R04. [Controls](FOLLOWUP.md) · [Counts](results/one_pair_summary.csv)

We then checked [six rankings over all affordable cutoffs](FRONTIER_PLAN.md). All missed R02-A1392T. Its mean absolute trial change was only **0.58 points** across 75 sites, yet site 1435 changed by **18.75 points**. The pair 1406 and 1435 later shifted by −39/320 in additional predictions against the original.

That miss motivated [testing the largest site change](LOCAL_PLAN.md). It worked well for individual screening in both trials, including after leaving out each of the ten regions and rebuilding the ranking. A score based on the two largest fractions of changed calls also worked. Trying just one letter chosen by absolute motif change and using the largest site change passed the retention goals too, but missed two flags in the first trial. We chose the all-letter pilot for the [map comparison](PAIRS_PLAN.md). **A pilot that works on these known cases still needs a new panel.** A peak can also be easier to find in a window with more measurable positions.

[Average scores](results/budget.csv) · [Extra checks](results/followup.csv) · [Affordable cutoffs](results/frontier.csv) · [Local scores](results/local.csv) · [Per-edit decisions](results/delivery_edits.csv.gz)

## What could a shortcut miss?

Without a validated link between the trial and later predictions, a deferred edit can still change a pair. We constructed examples that attain both extremes of recall while keeping all observed calls fixed. [Proof and audit sizes](LIMITS.md)

The planner can reserve part of the same budget to check a uniform sample of lower-ranked bases. With `--unit base --audit 15 --seed 8129`, 124 bases had priority. The audit found no agreement flags in 15 of the other 79. Its exact two-sided 95% range still allowed **0 to 15** flagged bases among those 79. The full replay found **three missed edits**. The cost including the audit was 62,272 draws. The range is for bases. It does not count how many substitutions at each base might have a flag.

## Do changes at readable positions matter more?

**This panel cannot answer that.** The earlier comparison required matching measurement sites. It excluded all 66 proposed changes at directly readable cytosines among 735 dense-panel candidates. Of the retained changes, 39/311 within five bases of a readable position and 17/128 farther away crossed the agreement rule. In the other 100 regions the counts were 27/194 and 13/109. Distance is a different question from mutating a readable position, and choices of edits were selective.

[Which changes were excluded](../visibility/SELECTION.md) · [Counts by distance and motif](results/context.csv) · [Reproduce](../docs/reproduce.md#replacement-letters-and-cost)
