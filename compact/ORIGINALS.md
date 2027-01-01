# What can the original DNA tell us?

[Walkthrough](README.md) · [Map](METHODS.md) · [Original comparison](ORIGINALS_PLAN.md) · [Additional controls](CONTROL_PLAN.md) · [Reproduce](../docs/reproduce.md#compact-maps-and-trios)

**The paired predictions helped estimate what was seen on readable original molecules.** The size of that advantage depended on which alternatives we tested and how we handled gaps. The data do not tell us what happened on an edited molecule in a cell.

## A case where missing calls cannot explain the whole difference

![In W24, even if all missing pairs agreed, the sample could only reach 62.1% agreement. The model sample had 73.4%.](coverage.svg)

In region W24, consider positions 1208 and 1402 on the **original** sequence. The edit ID below is a way to find the pair. It does not identify a measured edit.

* Of 153 original molecules, 99 have both calls. They agree on 41. This gives 41.4% among readable molecules.
* The remaining 54 pairs could all disagree or all agree. That gives a range from 41/153 to 95/153, or **26.8% to 62.1%**. A missing call supplies no vote for either side.
* The model predicted agreement on **47 of 64** original draws (73.4%). Filling the gaps cannot bring the two recorded samples into agreement. Sampling variation, assay errors or a difference in the molecules represented could still contribute.

```sh
python3 -S review.py compact W24-C1249G --pair 1208 1402
```

There are three such cases among the 78 displayed pairs when every original molecule in each region is included. The remaining 75 predictions are compatible with some assignment of missing calls **one pair at a time**. Wide intervals can make compatibility easy. [Raw counts](results/original_pairs.csv)

## Comparing forecasts of agreement

For each displayed pair, count how often two calls on one molecule agree. Use the first 64 predictions for the original sequence. These did not select the display, although they were used in earlier analyses. Use the exact same 64 rows to estimate the two individual protection rates. The independent estimate multiplies the rates for both protected, then adds the product for both accessible.

We scored against the fraction agreeing among experimental originals with both calls. Average squared errors in percentage points across pairs within a region, then across regions with equal weight. The 78 distinct displayed pairs span 37 regions with 7,037 original molecules. A molecule can contribute to several pairs. The map used measured **availability** to break ties and was selected on predictions. This is a retrospective comparison.

| Forecasts | Before | With paired information | Reduction in squared error | Regions improved |
| --- | ---: | ---: | ---: | ---: |
| Independent percentages vs direct paired frequency | 119.63 | 83.19 | 30.47% | 24/37 |
| Linear profile model | 86.19 | 77.84 | 9.68% | 20/37 |
| Linear model with additional controls | 87.24 | 78.02 | 10.57% | 26/37 |
| Tree profile model | 96.88 | 82.98 | 14.35% | 24/37 |
| Tree model with additional controls | 88.71 | 82.09 | 7.46% | 20/37 |

The first row compares two unfitted estimates. The other rows ask whether adding the predicted agreement between these two sites helps a model already using their individual rates, distance and surrounding protection profile. The stronger controls include neighboring pairs and how much of each molecule is protected. They already contain some joint information.

* Fit on W regions on one mouse chromosome, score on the other and then reverse. There are 40 W training windows for tests on chromosome 8 and 60 for tests on 16. No R window trains these fits. Require 20 jointly readable measured molecules per pair. Weight regions equally, then pairs equally within them. Use the existing [ridge features](control.py) with penalty 0.001 and [boosted trees](trees.py) with 80 rounds and up to 15 leaves. Round clipped fitted probabilities to six decimals for scoring.
* Both chromosome directions favor adding paired information to the profile on the display. The profile gain survives omitting any one test region at fixed fits. For the linear model it can disappear after dropping the three most favorable regions. The tree model takes eight. Across the **whole grid** of 415,059 eligible pairs in 110 regions, gains are smaller. The profile improvement falls to 5.69% for linear fits and 1.49% for trees. With additional controls these fall to 4.52% and 0.97%.
* The 78 displayed pairs are not demonstrably special. For example, the tree profile error fell by 13.91 squared points here and by 13.36 on an alternative [matched list](SELECTION_PLAN.md) of other pairs. Different lists start from different errors. There is no reason to assume small maps maximize forecast improvement.
* Chromosomes 8 and 16 are validation chromosomes in the [SMFNet resource](../pairing/METHODS.md). Only the calibration procedure holds out the target chromosome. Earlier analyses had already examined these regions. The [numerical difference in R00 and R01](../hidden/DATA.md#randomness-and-pairing) motivated a separate exclusion check. Without both regions the linear profile gain is 10.76%.

[Unfitted scores](results/original_scores.csv) · [Linear scores](results/control_scores.csv) · [Trees](results/tree_scores.csv) · [Influence and absolute error](results/influence.csv) · [Alternative lists](results/list_scores.csv)

## How much could missing readings matter?

Keep the two forecasts fixed. Now ask about all rows, including gaps. Suppose that for every pair the fraction agreeing among its incomplete rows, **if filled in**, is within $d$ percentage points of the readable fraction. Increase $d$ until it is possible for the simpler forecast to tie or win. One missing position on one molecule must have the **same** value wherever that position appears.

We repeated this with a narrower group. For each pair, keep only molecules with a recorded call at or before its left end and a recorded call at or after its right end. This proxy for spanning the pair retains all jointly readable rows and drops some incomplete rows. The median retained fraction per pair is 74.2%. The median width of possible agreement rates shrinks from 33.7 to 10.8 points. Now 37 of 78 direct forecasts lie outside the possible range. The proxy changes which molecules count. It cannot tell us whether a missing call represents a truncated read or a failed measurement.

| Smallest allowed difference permitting a tie or reversal | All original rows | Rows spanning each pair |
| --- | ---: | ---: |
| Direct pairing vs independent percentages | 10.66 points | 31.25 points |
| Linear profile, with vs without pairing | 6.85 | 19.84 |
| Linear with additional controls | 7.48 | 22.92 |
| Tree profile, with vs without pairing | 9.27 | 28.06 |
| Tree with additional controls | 5.28 | 16.15 |

For the first row and all original molecules, paired forecasts still win with a ten-point allowance under **every** permitted filling. A reversal first becomes possible at 10.6583 points. The other comparisons can reverse sooner. We do not know the real value of $d$. With no restriction all five rankings can reverse, even in the spanning group. These are limits for these samples. They do not include statistical uncertainty, label errors or different model fits on filled data.

[Spanning rows](results/span.csv) · [Per pair](results/span_pairs.csv) · [Unfitted limits](results/sensitivity.csv) · [Spanning limits](results/span_sensitivity.csv) · [Linear limits](results/control_sensitivity.csv) · [Tree limits](results/tree_sensitivity.csv)

### How the limits were certified

Use proportions in this calculation, so a ten-point allowance is $d=0.10$. For predictions $a$ with pairing and $b$ without, and completed agreement fraction $y$, the change in squared error is

$$(a-y)^2-(b-y)^2=(a-b)(a+b-2y).$$

A negative result favors pairing. This expression is linear in the completed agreement counts. For a pair with readable fraction $q$ and $m$ incomplete rows, the extra number agreeing is an integer in

$$[\max(0,\lceil m(q-d)\rceil),\ \min(m,\lfloor m(q+d)\rfloor)].$$

Apply this constraint to each pair in the same region. Enumerate all possible vectors of agreements from each incomplete molecule, fixing the observed calls. Separate entries that can flip independently. For the coupled entries, search over the distinct vectors, merging equal partial totals at each step. Bound remaining improvements by the best feasible count at each pair separately. A branch that cannot meet the intervals or improve the best score can be discarded. Free entries can then fill any permitted integer count up to their available number. This gives both a bound and a feasible completion. The same procedure works when the set of spanning molecules varies by pair.

Feasibility expands monotonically with $d$ and changes only at $|k/m-q|$ for integers $0\le k\le m$ with $m>0$. Check these breakpoints and the neighbors at a reversal. For the direct spanning comparison, allowing inconsistent fills across pairs would suggest 31.1795 points. Enforcing the shared calls raises it to 31.2515. The first feasible bound can itself be positive because of integer counts. It is 1.49 points for all rows and 8.57 for spanning rows. The optional five-point spanning check allows the nearest whole number where the strict interval is empty. It does not change the reversal calculation.

The [exact search](sensitivity.py) was checked against [small exhaustive examples](test_originals.py) and [2,220 independent integer programs](verify_originals.py), with reconstructed assignments checked against the recorded calls. The public results contain aggregate counts. [Spanning rule](span.py) · [Independent linear fit check](verify_control.py)
