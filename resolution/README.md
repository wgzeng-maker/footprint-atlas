# Could the molecules answer the question?

**The same number of molecules can support a comparison in one region and make it impossible in another.** Footprint Atlas now checks how much a set of counts can tell us before we interpret the result. A common pattern is not automatically a new relationship among three sites.

[Project](../README.md) · [Evidence and limits](METHODS.md) · [Mouse strain forecasts](../triples/STRAIN_RESULTS.md) · [Counts](results) · [User guide](../footprint_atlas/USAGE.md#can-the-molecules-test-this-comparison) · [Reproduce](../docs/reproduce.md#what-can-the-counts-resolve)

## One measured example

In human region `8-20`, we counted reads with protected calls at three positions. We saw 46% on one DNA version and 24% on the other. This is a **real difference in these recorded percentages**. We asked whether it reveals an extra relationship beyond everything we know from pairs.

![In a measured example, 24 of 52 and 12 of 50 reads had three protected calls. Given the pair tables and pooled counts, the expected count in the second group is 11.96.](measured.svg)

Imagine reassigning the patterns between versions while keeping the following observations unchanged.

* How often each pair of sites has each combination of calls on each version.
* How common each complete three-site pattern is across both versions together.

Keep these summaries separately for each read orientation. The alternative version can have only **10, 11 or 12** triply protected molecules. If both versions have the same extra three-site relationship, the conditional probability of 12 is about 96%. Twelve is exactly what we saw. The two score-based rules chose the same positions. Their agreement here is one observation. The example was selected for explanation after the analysis.

```sh
python3 -S review.py resolution 8-20
python3 -S review.py resolution
```

This comparison uses natural versions of DNA and different molecules. A change in any individual site or pair could still be important. The calculation does not tell us which protein was present or which base caused a difference.

## Can we pick better positions?

We reused [28,445 measured human Fiber-seq reads](../field/DATA.md) in 236 selected regions of one cell line. The first 16 reads per version selected sites, the remaining reads checked the choices. This is a retrospective use of an existing panel. The [selection rules](HUMAN.md) were written before computing these three-site outcomes.

We searched **5,508,814,579** combinations across 119,911 eligible positions. Of these, 4,003,609,809 triples had both gaps of at least 50 bases. These formed the primary search. The rest were a distance check. The search considered all positions with usable calls on the early reads outside the variant guard. It cannot see positions missing from that grid.

* **Largest score** selects the most striking early change in a three-site relationship.
* **Balanced groups** looks first for positions where even the rarest of the eight possible patterns has good representation across both versions. It uses the same score to break ties.
* **Position only** looks near three fixed offsets, using eligibility and location alone to choose the positions.

Each rule chose one triple per region. The early direction of that change was fixed before examining the other molecules. An early tie supplies no directional evidence. All 236 regions stay in each denominator.

![Of 236 regions, 96 versus 132 had more than one possible count. Only one versus three could reach the study threshold. None passed.](selection.svg)

| On the other reads | Largest score | Balanced groups | Position only |
| --- | ---: | ---: | ---: |
| Read depth alone could allow the study cutoff | 236 | 236 | 236 |
| More than one count fits the observed summaries | 96 | 132 | 12 |
| Could reach 0.05 in the early direction | 30 | 47 | 0 |
| Could reach the study cutoff of 0.05 / 708 | 1 | 3 | 0 |
| Actually passed | 0 | 0 | 0 |
| Aggregate directional p value | 0.757 | 0.698 | 0.647 |

**Primary result.** The strict comparison improved by just two regions, or 0.85 percentage points. The descriptive 95% interval from resampling chromosomes was 0 to 2.11 points. This misses our planned stability criterion. There is **no demonstrated advantage at the study threshold**.

**Secondary result.** The number with any room to vary grew by 36 regions. That is 15.3 points, with a chromosome-resampling interval from 5.2 to 24.1 points. The gain stayed positive after every single chromosome omission. The two rules chose identical sites in just 7 regions. A different choice can improve the opportunity to learn, even if it does not uncover an effect.

**Did the original directions hold up collectively?** No rule provided supporting evidence. The unadjusted 95% intervals for a common direction-aligned log contrast included zero for all three. No aggregate passed after removing any individual chromosome or checking the two read orientations separately. Results for the closer sites were also inconclusive. [Local checks](results/human_local.csv) · [Comparisons](results/human_paired.csv) · [Aggregate tests](results/human_summary.csv) · [Chromosome omissions](results/human_omit.csv)

This study used no SMFNet predictions. It asks what a real molecule panel could resolve if presented with such a question. The directions may fail because of noise, differing coverage, biological variation, the choice of sites or an absence of the particular higher-order effect. The study does not distinguish those explanations.

## What about the mouse data?

The [matched strain comparison](../triples/STRAIN_RESULTS.md) found no alternative assignments at the four positions with stored forecasts, even after dropping one position. We then looked beyond those positions, at all shared readouts on the selected fragments from the same two primary libraries. The wider screen has **no saved forecasts at those additional positions**.

![Of 52,483 three-position comparisons with coverage, only 14 had another possible answer after conditioning. Three could reach a single-test threshold in at least one direction.](mouse.svg)

Among 1,997,913 possible triples of sequence-matched GCH sites, 52,483 had at least one complete fragment on each version in the same library. Of those, 12,440 had enough molecules for any rearrangement in principle and 6,357 had enough to reach 0.05 under ideal patterns. After fixing actual pair counts and pooled patterns only 14 choices, spread across four regions, still allowed a rearrangement. Only three could possibly reach 0.05 in either direction. Restricting both gaps to at least 50 bases left two variable choices and none that could reach 0.05.

| Mouse readout grid | Triples with coverage | More than one answer | Could reach 0.05 | Could reach 0.05 / 742 |
| --- | ---: | ---: | ---: | ---: |
| GCH | 52,483 | 14 | 3 | 0 |
| Both enzyme contexts | 350,587 | 101 | 25 | 0 |
| Both, excluding GCG | 201,529 | 32 | 9 | 0 |
| GCH, stricter alignment | 44,478 | 1 | 0 | 0 |

These are sensitivity checks on overlapping data. The last column uses the simulation threshold for scale only. In the separate exploratory mouse search, no individual choice passed a correction covering both directions and all site, pair and triple choices. The grid does not include unselected fragments or unmeasurable DNA. [Mouse plan](PLAN.md) · [Coverage by grid](results/mouse.csv) · [By region](results/mouse_regions.csv)

## What changed in the software?

1. Check a planned depth before spending compute or analyzing more molecules. The command below shows that even ideal counts at depth 12 per version cannot reach this particular cutoff. Depth 13 merely makes it possible.
2. Check actual counts. The two constructed cases below have the same number of reads. Only the first allows the three-site count to change while preserving the summaries.
3. Inspect the [742 simulated edits](../triples/README.md#why-a-repeated-direction-can-still-be-inconclusive). The graph, table, terminal and offline report distinguish fixed counts, several possible counts without enough evidence to reach the threshold, and a threshold that could be reached. No individual change passed both tests.

```sh
python3 -S -m footprint_atlas resolution --depth 12 12 --tests 742 --direction up
python3 -S -m footprint_atlas resolution --counts 0,2,2,0,2,0,0,2 2,0,0,2,0,2,2,0
python3 -S -m footprint_atlas resolution --counts 4,0,0,4,0,0,0,0 4,0,0,4,0,0,0,0
python3 -S review.py triples --filter room --filter repeated --limit 15
```

**Decision.** Use this check to decide what a negative result can mean. Keep individual calls and molecule patterns available for broader analyses. Hold off on a larger simulation campaign based solely on extreme three-position scores. This work provides a method for reviewing evidence. It does not establish a new protein interaction, generate a timeline, or validate the simulated edits.
