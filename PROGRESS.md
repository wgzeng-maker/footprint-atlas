# Research log

[Project home](README.md) · [Measurement audit](visibility/README.md) · [Simulated edit networks](docs/networks.md) · [Reproduce the analysis](docs/reproduce.md)

**Goal** · Find sequence edits that change how different parts of the same DNA molecule are protected, and show which measurements support each prediction.

## Current review · 25 December 2026

**Decision** · Keep the warnings in the network viewer. Pause larger simulation runs while we look for independent measurements of matching edits.

**What changed our decision?** A DNA change can remove a place where the experiment reads accessibility. A filter that keeps only sites shared by both versions can erase a genuine observation from the original. The [position 755 example](docs/walkthrough.md#one-measurement-can-support-many-links) illustrates this on a copy. We then tested it on real sequence differences.

* **Measured mouse DNA.** In [two natural DNA versions](visibility/README.md#2-what-happens-when-we-use-real-genetic-differences), 417 of 2,645 fragments had a version-specific site between two shared protected marks. Filtering would hide a recorded accessible mark in **29 of 417**, across 18 regions. Both primary libraries contributed examples. A stricter alignment check found 24 of 349.
* **What we could not establish.** Only seven of those 29 fragments had enough flanking information to estimate both stretch lengths. None showed two stretches meeting our 70-base cutoff. This is evidence of lost readings. It cannot tell us how often the filter merges two long footprints in these cells.
* **Simulated edits.** All 790 saved edits preserved the set of readable positions. Six of the 32 featured edits changed which enzyme could mark a retained position. At [R06](docs/networks.md#r06), the predicted decrease could go either way if we withhold that position on both DNA versions. Withholding readings within five bases of the edit makes five of 32 directions uncertain, including R06. [Check the assumptions](visibility/README.md#3-did-the-earlier-smfnet-screen-have-this-problem).

![Two fragments illustrate when a wider choice of enzyme targets recovers a reading and when it does not.](docs/fragment-filters.svg)

**A correction worth keeping.** Our [first analysis](visibility/PLAN.md) used a subset of GpC targets. It found 14 cases among 179 eligible fragments. The source experiment used **two enzymes**. [Rechecking the same fragments with both](visibility/BOTH_PLAN.md) changed which observations were available and which fragments qualified. Ten cases overlap. The 29 above replace the narrower result for the main review.

## Review this milestone in a terminal

Run these from the repository root. The first prints the summary. The next three let you check the two fragments in the figure and the flagged prediction.

```sh
python3 -S visibility/review.py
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

The next test needs independent measurements of the same sequence changes in a compatible cell system. Check which comparisons have enough joint coverage before inspecting their outcomes. On held-out regions, compare the predicted directions against a simple model using individual accessibility percentages. Keep each region together when assessing uncertainty because one molecule can support many links.

If no suitable measurements exist, keep the current networks as hypotheses. Natural strain differences can include many linked changes. They cannot isolate the effect of one edit here.

This page records reviewed milestones. A new result belongs here with its data source, the decision it changes and a command for checking it. Detailed calculations live in the linked reports.
