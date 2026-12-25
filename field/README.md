# Would a short list have missed a real signal?

[Project](../README.md) · [Decision log](../PROGRESS.md) · [Methods](METHODS.md) · [Data and replay](DATA.md) · [Second assay](../orthogonal/README.md)

**Yes, in one human region.** We chose one position per region using a small set of measured molecules. Three positions showed a difference on separate molecules after correcting for the search. Both ways of ranking whole regions would have left one of those three out.

![Three measured differences and where the two lists put each region. The 86-place boundary would exclude 7-14.](../docs/held-sites.svg)

## How to read the result

The two DNA versions already exist in a human cell line. We grouped reads by version and compared protection, a binary label inferred from chemical marks. In each region, a first sample of 16 reads per DNA version nominated a position and a direction. A second set of reads tested that prediction. The search used measured Fiber-seq molecules throughout. It involved **no model output or engineered mutations**.

| Region | Position relative to the variant | Protected, reference | Protected, alternative | Adjusted p | Rank by sites | Rank by pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 14-11 | +43 | 9 / 31 | 29 / 31 | 0.000014 | 4 | 2 |
| 14-08 | −69 | 4 / 27 | 17 / 22 | 0.0071 | 1 | 1 |
| **7-14** | **+40** | **43 / 51** | **21 / 48** | **0.0121** | **154** | **138** |

These are raw held counts pooled for readability. The exact tests keep read orientations separate and adjust across 708 planned local questions. All three directions agreed across orientations. Region names are study codes. See the [nominations](results/nominated.csv), [tests](results/local.csv) and [full ranks](results/ranks.csv).

### Why was 7-14 missed?

The average absolute pilot change across 536 sites was 6.8 percentage points. At one position, it was **50 points**. A localized change can get little weight when a rule averages hundreds of positions. Ranking by the largest single change would have placed the region 56th. That rule had 73 regions tied at its cutoff. We have too little evidence to pick a winner from one example.

In the held reads the decrease averaged about 41 points at the nominated position, 19 points over seven nearby positions and 3 points over 485 positions at least 65 bases away. These figures weight the two read orientations equally. The neighboring measurements came from the same molecules.

### How reliable are the shortlists?

We started with 280 candidate regions across 18 autosomes unused in our previous comparisons. Twenty-two failed the original panel checks. Another 22 had too few molecules after separating the two orientations. That left **236 regions, 28,445 molecules and 27,173,577 position pairs** in the held comparison.

* **Both lists kept 86 regions.** They agreed on 78 selections. Comparing all pairs did not give a clear advantage over comparing individual positions.
* **Both lists scored higher than random selection on average.** Their uncertainty intervals include zero advantage. Two large results on chromosome 14 contributed heavily. Changing the budget to one quarter or one half reversed the small difference between the lists.
* **A ranking and a local test serve different purposes.** The ranking targets a change across many pairs. A strong change confined to a few positions can matter for a different question. One example establishes the possibility of a miss. It cannot estimate the future miss rate.

[Primary comparison](results/contrasts.csv) · [Alternative budgets](results/sensitivity.csv) · [Chromosome deletions](results/omit.csv) · [Original plan](PLAN.md)

### Did any pair show a convincing additional relationship?

**No pair passed the corrected local checks.** We asked about changes in how often two positions agreed and, separately, whether the strength of association changed after allowing the individual frequencies to vary. For the second question, only **73 of 236** nominated pairs could have reached the threshold given their observed counts. Many tests had little chance to succeed. The result leaves the contribution of pair relationships open.

### Did the change extend beyond one position?

For 14-11 and 14-08, the mean change over the next 15 bases on either side remained large after excluding the selected position. Their neighborhood tests passed the exploratory threshold. The neighborhood at 7-14 shifted in the same direction but fell short. Across all 236 regions, the pilot predicted the neighborhood direction in 117 cases, close to the 117.8 expected by chance. This follow-up was prompted by the three examples and reused the same study. [Context results](results/context_local.csv) · [Exact procedure](CONTEXT.md)

### Can a variant be ignored if the assay cannot read its own base?

**Keep that variant in scope.** This separate check used all 258 regions that passed the original quality criteria. It did not require splitting the molecules. In 24 regions, neither DNA version had a labeling target at the exact changed base. Comparing those 24 with the other 234 gave no clear difference in the signal more than 32 bases away. The [direct contrast](results/opportunity.csv) has a 95% interval spanning both directions. This human assay targets A or T. The mouse assay uses other sequence contexts. [Selection and assumptions](OPPORTUNITY.md)

### What is still uncertain?

These are **within-study associations**. A different haplotype, labeling behavior or mapping artifact can contribute. The second sample uses other molecules from one study. We have no independent culture replication here. A [two-lab DNase check](../orthogonal/README.md) had too few usable fragments to judge the three positions. None of this validates the predictions for edited mouse DNA, identifies a bound protein or measures an event in time.

**Software decision.** Show the local result alongside the regional ranking, including for edits outside the shortlist. Preserve missing measurements and audit a sample of lower-ranked edits. Keep a route to inspect all comparisons.

```sh
python3 -S review.py validation
python3 -S field/recount.py
make field
```
