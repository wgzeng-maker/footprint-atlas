# Research log

[Project home](README.md) · [Measurement audit](visibility/README.md) · [Simulated edit networks](docs/networks.md) · [Reproduce the analysis](docs/reproduce.md)

**Goal** · Screen DNA edits for predicted changes in protection on the same molecule. Trace each result to its supporting evidence.

## Current review · 25 December 2026

**Decision** · Continue improving the measurement checks. Hold larger simulation runs. The warning system found real losses of information. We still lack evidence that the model's joint predictions improve biological forecasts.

| What to review | What we learned |
| --- | --- |
| [A real measurement](visibility/README.md#2-what-happens-when-we-use-real-genetic-differences) | A shared list of sites can hide the only accessible mark between two protected positions. |
| [Which mutations we skipped](visibility/SELECTION.md) | In the first ten regions, 296 of 735 single changes would change where the experiment can read the DNA. We excluded them before running the model. |
| [Whether joint predictions helped](visibility/PILOT.md) | In a four-site test on 66 mouse regions, predicting changes in relationships between sites gave no clear advantage over updating site frequencies. |
| [A prediction to treat cautiously](docs/networks.md#r06) | For one selected edit, the predicted direction depends on how much we trust one position. |

## Evidence behind the decision

* **Measured mouse DNA.** We first illustrated the problem by [hiding position 755 in a copy](docs/walkthrough.md#one-measurement-can-support-many-links). We then tested the filter on two natural DNA versions. Of 2,645 fragments, 417 had a version-specific site between two shared protected marks. Filtering would hide a recorded accessible mark in **29 of 417** across 18 regions. A stricter alignment check found 24 of 349.
* **What remains unresolved.** Only seven of the 29 fragments had enough flanking information to estimate both stretch lengths. None showed two stretches meeting our 70-base cutoff. We cannot estimate how often filtering merges long footprints in these cells.
* **Four-site test.** We independently recalculated the earlier comparison on these same fragments. The joint prediction outscored the frequency update in 36 of 66 regions. The interval for the average difference includes zero. This small test used natural genetic differences and cannot validate the simulated edits.
* **Simulated edits.** All 790 saved edits preserved the set of readable positions by design. Six of the 32 featured edits changed which enzyme could mark a retained position. At [R06](docs/networks.md#r06), the predicted decrease becomes uncertain if we withhold that position on both DNA versions. A wider check affects five of 32 directions, including R06. [Check the assumptions](visibility/README.md#3-did-the-earlier-smfnet-screen-have-this-problem).

![Two fragments illustrate when a wider choice of enzyme targets recovers a reading and when it does not.](docs/fragment-filters.svg)

**A correction worth keeping.** Our [first analysis](visibility/PLAN.md) used a subset of GpC targets. It found 14 cases among 179 eligible fragments. The source experiment used **two enzymes**. [Rechecking the same fragments with both](visibility/BOTH_PLAN.md) changed which observations were available and which fragments qualified. Ten cases overlap. The 29 above replace the narrower result for the main review.

## Review this milestone in a terminal

Run these from the repository root. The first prints the summary. The rest show which changes were simulated, the prediction test, the two fragments in the figure and the flagged network.

```sh
python3 -S visibility/review.py
python3 -S visibility/review.py design
python3 -S visibility/review.py pilot
python3 -S visibility/review.py fragment 1815
python3 -S visibility/review.py fragment 2445
python3 -S visibility/review.py network R06
```

[Original sources and saved inputs](visibility/DATA.md) · [Rebuild the results](docs/reproduce.md) · [Inspect the counts](visibility/results/dual_fragments.csv)

## What changed along the way?

| Question | Evidence | Decision |
| --- | --- | --- |
| Can snapshots tell us the order of binding events? | Different histories can give the same distribution of snapshots. | Set transition inference aside. The network links edits to patterns. |
| Can we look beyond hand-picked positions? | The [scanner](reliability/USAGE.md) checked all 80,968 pairs across 32 selected model comparisons. | Keep the full scan and distinguish selected examples from the search space. |
| Can a large network exaggerate the evidence? | [14 reads accounted for 214 overlapping pairs](docs/walkthrough.md#one-measurement-can-support-many-links) at one locus. | Display distinct supporting reads alongside pairs. |
| Does a predicted change depend on which molecules we count? | At [R01](docs/walkthrough.md#why-the-denominator-matters) the joined fraction rose overall and fell among molecules protected at both positions. | Report both denominators. |
| Do the simulated edits have independent support? | None of the 32 selected links passed the earlier correction for multiple testing. No matched edited measurements are included. | Keep the predictions exploratory. |

## What would justify another round of simulations?

Find independent, sufficiently long reads for both DNA versions in a compatible cell system. Check coverage and whether enough distinct regions can resolve the proposed difference before looking at the effects. Compare full-window predictions on held-out regions against a control that updates individual site frequencies while preserving reference associations. Require a reproducible improvement across libraries. Keep entire regions together when estimating uncertainty because one molecule can support many links.

If no suitable measurements exist, keep the current networks as hypotheses. Natural strain differences can include many linked changes. They cannot isolate the effect of one edit here.

This page records reviewed milestones. A new result belongs here with its data source, the decision it changes and a command for checking it. Detailed calculations live in the linked reports.
