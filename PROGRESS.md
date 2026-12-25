# Research log

[Project home](README.md) · [Measured results](reliability/REPORT.md) · [Simulated edit networks](docs/networks.md) · [Reproduce the analysis](docs/reproduce.md)

**Goal** · Find sequence edits that change how different parts of the same DNA molecule are protected, and show which measurements support each prediction.

## Current review · 25 December 2026

**Decision** · Continue the measurement checks before generating more predictions. The current networks suggest experiments. They do not establish that an edited molecule behaves as predicted.

**Open test** · If one DNA version has a readable position that another lacks, how often would filtering to shared positions hide an observed break? We will use two natural DNA versions from the same mouse cell line, select positions by sequence alone, then inspect the measured calls. We will report how many fragments can answer the question and whether both libraries show the same example. [Analysis plan](visibility/PLAN.md)

**Why this matters** · A scientist could otherwise see a continuous stretch in a network because the comparison discarded the only mark that split it. In the [position 755 example](docs/walkthrough.md#one-measurement-can-support-many-links), we deliberately hid a known measurement to illustrate this risk. We kept the data intact.

## What changed along the way?

| Question | Evidence | Decision |
| --- | --- | --- |
| Can snapshots tell us the order of binding events? | Different histories can give the same distribution of snapshots. | Set transition inference aside. The network links edits to patterns. |
| Can we look beyond hand-picked positions? | The [scanner](reliability/USAGE.md) checked all 80,968 pairs across 32 selected model comparisons. | Keep the full scan and distinguish selected examples from the search space. |
| Can a large network exaggerate the evidence? | [14 reads accounted for 214 overlapping pairs](docs/walkthrough.md#one-measurement-can-support-many-links) at one locus. | Display distinct supporting reads alongside pairs. |
| Does a predicted change depend on which molecules we count? | At [R01](docs/walkthrough.md#why-the-denominator-matters) the joined fraction rose overall and fell among molecules protected at both positions. | Report both denominators. |
| Do the simulated edits have independent support? | None of the 32 selected links passed the earlier correction for multiple testing. No matched edited measurements are included. | Keep the predictions exploratory. |

## What would change the decision?

* **If filtering hides a measured interruption**, show the lost observation directly on each affected comparison. Separate a missing reading from a sequence that lacks the measurement site.
* **If there is too little coverage**, report which comparisons lack evidence. Avoid using a small number of affected pairs to estimate a genome-wide rate.
* **Before claiming a biological effect**, check predictions against measurements of the corresponding DNA changes, with independent controls. Natural strain differences may involve many linked changes.

This page records reviewed milestones. A new result belongs here with its data source, the decision it changes and a command for checking it. Detailed calculations live in the linked reports.
