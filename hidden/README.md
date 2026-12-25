# What can average accessibility hide?

[Research log](../PROGRESS.md) · [Run the screen](USAGE.md) · [Results and caveats](RESULTS.md) · [Math](METHODS.md) · [Data](DATA.md)

**One average for a whole DNA window can hide a large change. Keeping an average for each position worked much better.** We found no convincing example where *every* retained position stayed nearly the same and a pair changed substantially. We could have missed one.

We checked 790 simulated mouse edits using existing SMFNet predictions. There are measured molecules for the original DNA only. Here, a site is a cytosine where the assay can report a mark. A site with increased protection has decreased accessibility under this binary convention.

## What a single number loses

![The predicted average moves by 0.03 points in W13. One site gains 58.6 points while many other sites lose protection.](../docs/window-cancellation.svg)

The large increases and decreases at different sites cancel. If we had saved only the window average, this edit would have looked uninteresting. It was easy to see from individual site changes.

## What if we keep every site average?

Imagine a pair of positions with each protected half the time. They could **match** on every molecule, or they could **disagree** on every molecule. Both give the same site averages. Can we find an example of that distinction in the model?

We searched every pair of retained sites in each edit. We looked for an agreement change of at least **10 percentage points**, in the same direction in the first 64 and next 128 simulated draws. We called a position quiet if its protection frequency changed by at most **5 points** in each sample.

| What had to stay quiet? | Edits with a repeating pair |
| --- | ---: |
| Both sites in the pair | 5 of 790 |
| Every retained site in the window | **0 of 790** |

Those five were found by looking through both samples. The pair picked from the first sample alone failed the second-sample test for every edit. The archive contains **2,766,818** edit–pair comparisons, so an impressive-looking pair can occur by chance. The conservative bounds could rule out a hidden 10-point change for only **41** edits. [What the test could and could not detect](METHODS.md).

## Why two links can tell the same story

![In W17 the two nearly identical readings at 1068 and 1071 both connect to position 1115. The largest individual change was elsewhere.](../docs/quiet-pairs.svg)

These links show a change in **how often two sites agree on the same molecule**. A link carries no information about which protein was present or which event came first. We keep the strongest individual change in each graph so a quiet pair cannot hide a noisy neighborhood.

[All six links and their cell counts](networks/links.csv) · GraphML for [W17](networks/W17-C924G.graphml), [W29](networks/W29-G923T.graphml), [W47](networks/W47-G1320A.graphml), [W59](networks/W59-C987G.graphml) and [W63](networks/W63-C882G.graphml).

## What to do with the software

**Use a short first pass and audit a sample of the edits left behind.** For this practical test we allowed the individual sites to change. We then asked whether any one pair showed a large shift in both later batches of 64.

* A rule that kept 287 edits by the largest early change at a single site retained **117 of the 118** later flags. Ranking by the average *size* of the site changes kept all 118 at the same budget. Giving opposite signs equal weight prevents cancellation.
* Adding a check for large early pair changes kept seven more edits, including the missed one. It also helped in artificial tests with known hidden changes. These data give no clear advantage over the best simple ranking at the same budget.
* A flag is a reason to look. Of 44 flagged edits with additional draws, **22** repeated a shift of at least ten points at the chosen pair. Ten cleared a stricter size check. All ten came from one region. [Inspect an example and the noise controls](RESULTS.md).

The screen is ready for exploratory use. **Hold larger simulation runs.** A useful next test is to compare these rules on untouched DNA regions with independent measured sequence differences. Keep a random audit of deferred edits. The same model cannot establish that its own predicted response happens in a cell.

### Review in a terminal

Run these from the repository root. Python 3.12 alone is enough.

```sh
python3 -S review.py hidden
python3 -S review.py hidden W13-G913T
python3 -S review.py hidden W17-C924G --pair 1068 1115
python3 -S review.py hidden R01-G922A
```

[Use your own saved predictions](USAGE.md) · [All 790 edits](results/primary.csv) · [First-pass decisions](results/triage.csv) · [Original plan](PLAN.md)
