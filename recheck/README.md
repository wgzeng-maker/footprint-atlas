# Can a predicted pair tell us more than two percentages?

[Project](../README.md) · [Missing calls and proof](PROOF.md) · [Measured reporter changes](../swaps/README.md) · [Terminal guide](../footprint_atlas/USAGE.md)

**Yes for one question about original DNA.** On molecules where the experiment read both positions, the pairing predicted by SMFNet helped estimate which marks occurred together. We still cannot tell whether that advantage extends to all retained molecules. We have no matching experiment on these mouse edits.

```sh
python3 -S review.py recheck measured
python3 -S review.py recheck
python3 -S review.py recheck R01-A976T
```

## What we could check against an experiment

Suppose a lab tells you how many molecules look protected on the left and how many look protected on the right. **Of the ones protected on the left, how many are also protected on the right?** To answer, we have to know how often protection overlaps. We hid those counts and tried to predict them.

![Error on readable mouse molecules fell from 7.32 to 5.71 percentage points. On all retained molecules, either model can win at identical per-site totals.](score.svg)

We used model predictions to pick pairs, then looked up the same positions in the experimental **original** DNA. Different edits can nominate the same pair. There were [279 distinct pairs](results/reference.csv), 275 with at least five measured members of the left group, across 82 regions. The 110-region reference archive contains 20,284 retained molecules. The quantities called protected and accessible are assay calls. Neither label identifies a particular protein.

The comparison gives every method the site totals **on the very same jointly readable rows**. The control uses distance, missingness and both experimental and predicted site frequencies. The next model adds one number from SMFNet, the log odds ratio of co-protection on predicted original molecules. We fitted both on the other regions, leaving each region out in turn. This is a test of association at supplied totals. It does not ask a model to predict every mark from DNA alone.

| What else we supply | Mean absolute error, points | Mean negative log probability of the observed overlap |
|---|---:|---:|
| Independence | 9.76 | 4.803 |
| Distance | 7.30 | 3.418 |
| Distance, coverage and site frequencies | 7.32 | 3.482 |
| All of those plus predicted pairing | **5.71** | 2.652 |
| Use predicted pairing directly, without fitting | 5.85 | **2.623** |

Lower is better in both columns. The fitted model did best for absolute error. Direct use of SMFNet odds scored slightly better on probability assigned to the actual count. See the [scores](results/reference_scores.csv) and [conditional calculation](PROOF.md).

* The average improvement over the control was **1.61 points** giving each pair a vote and **1.15** giving each region a vote. It remained positive in each mouse panel, at minimum group sizes 16 and 32 and after dropping the first 64 predictions from the model features.
* When we fitted our comparison on one chromosome and tested on the other, the improvement was [1.58 points on chromosome 8 and 2.03 on chromosome 16](results/chromosome_scores.csv). We checked that all 110 intervals are distinct and nonoverlapping. Both chromosomes belong to the [SMFNet validation split](https://huggingface.co/kundajelab/smfnet-ont-mesc/blob/939917ca46b4cc75b8bd1ce4b13771156fca1219/README.md#L21). These are holdouts for our fitting procedure. The underlying network had a chance to be selected using these chromosomes.
* The pair list comes from a search on these same model predictions. Pairs share molecules. Regions and edits were selected for other studies in this repository. This is evidence of useful information in this archive, with no estimate of genome-wide performance.

## What about the gaps?

For a typical pair, only 60% of retained molecules have both readings. Declaring every missing mark to mean accessible or protected would add information we do not have.

![Four illustrative molecules with two blanks. Both completions have two protected calls per site. The conditional frequency can be either one half or one.](blanks.svg)

We kept every observed call fixed and gave both competing forecasts exactly the same target in each comparison. Even if we prescribe a **single total for each site** using its observed protection rate, changing only which molecules get the missing labels can make the pairing model win by 4.36 points or lose by 4.39. Both extremes are attainable simultaneously over the full set of selected pairs, one consistent assignment per region for each outcome. They are limits, not estimates.

Restricting to molecules with a call at or beyond each endpoint reduced the median width of the unknown conditional percentage from 51.79 to 17.68 points. Even then we could construct both winners. A missing call carries no direct evidence about its own mark. [See exactly what was varied.](PROOF.md)

## Did predicted edit effects repeat?

For every single edit we scanned **all eligible pairs** outside a five-base buffer on the shared measurement grid. We used only the first 64 predictions per version for selection. From pairs with at least five protected-left calls per version, we kept the largest change that reached ten percentage points and needed linked readings to establish that threshold. We locked the pair and the direction before scoring the two other blocks of 64. We never replaced a failed choice.

| Step | Single edits left |
|---|---:|
| Start with all saved single edits | 742 |
| At least one qualifying pair among 2,610,262 comparisons | 371 |
| Same direction and enough support in both later blocks | 175 |
| Also at least ten points in both | 57 |
| Also required some paired data in both to establish ten points | **42** |
| Also required the **edited** overlap in both, even given the original overlap | 29 |
| Required **both versions'** overlaps in each check, even after trying either alone | 19 |

For example, knowing that the protected-left group has 20 members and the right group has 30 among 100 molecules allows anywhere from zero to 20 shared members. This explains why the actual pair is necessary for **certainty**. A statistical guess using just those totals can still be good.

**The 42 edits cover 28 distinct pairs in 17 regions.** R04 and R01 account for 23 edits. Within the 371 choices, five had too little support on recheck. Exact integer comparisons handle cutoff equality and tied maxima, with coordinates breaking ties. A preliminary rounded count of 58 and 43 changed to 57 and 42. A [second implementation](audit.py) recounted every winner directly from packed columns. The [summary](results/summary.csv) also covers the reverse orientation, joint frequency, excess over independence and the 48 selected double edits.

| Minimum group per version and block | Selected | Same direction | Reached ten points twice | Needed pairing twice | Same edit and pair as in first row |
|---:|---:|---:|---:|---:|---:|
| 5 | 371 | 175 | 57 | 42 | 42 |
| 16 | 341 | 164 | 56 | 41 | 39 |
| 32 | 270 | 128 | 41 | 29 | 14 |

The choice of cutoff can change which pair is selected. These are descriptive counts. The supplied model draws use shared randomness across versions. The archive has been examined before. No significance claim follows from these counts.

**A stricter follow-up.** The initial screen first restores the original pairs. We then checked the opposite order as well. We asked whether either version's pairs would suffice if both sets of percentages were already known. The 19 edits requiring both sets of pairs in both checks represent only 14 pairs in nine windows. **Eleven of the 19 are in R04.** With group cutoffs 16 and 32 the stricter counts were 17 and 13. [Breakdown](results/keep_mouse.csv) · [All edit decisions](results/edits.csv.gz)

### The extra predictions were informative but highly selected

The archive has [additional draws](../hidden/extra.csv.gz) for 102 edits in nine R regions. Only 79 of the 371 choices had extra draws. Of those, 32 repeated at ten points with pairing needed. Within the 42 that had already passed both checks, **23** had extra draws, in just **three** regions. Of those 23, **21** repeated on the extra pool. The other 19 of 42 lack that check. Of 29 requiring edited pairing twice, 16 had extra data and 14 still required it.

* `R01-A976T` moved by +27.63 points in the first block, +11.37 and +11.82 in the two checks, then only **+6.09** on 832 extra predictions. The measured original left group had only 26 members on 97 jointly readable rows.
* `R01-A923T` remained large at **+34.06** points in 320 extra predictions.

We used matched depths per version for each edit. Limiting the pool to the first 320 extra predictions for edits with that many left the 21 of 23 unchanged. Of the 19 stricter examples, 11 had extra draws and 10 again needed both versions. These checks were retrospective. [All denominators](results/extra.csv) · [Per-edit counts](results/extra_edits.csv.gz) · [Forecasts](results/extra_scores.csv)

## Can we predict the change more cheaply?

Give each forecast the two later **site percentages** for both DNA versions. Predict the change in the conditional percentage. In 366 choices with adequate support in both later blocks, copying the edited association hurt.

| How the association was estimated | Use original odds in both versions | Use each version's own odds |
|---|---:|---:|
| First 64 draws, also used for selection | **3.27** | 8.81 |
| Other later block, separate from selection and scoring | **3.22** | 3.83 |

Entries are mean absolute errors in points. Each edit contributed two held-out scores. Ignoring pairing completely gave 3.29. A half step between the two estimates gave 3.22 in the second row and helped squared error. It did not establish a consistent absolute-error advantage. [First scores](results/prediction.csv) · [Separate estimation](results/separate.csv)

This is why we keep raw pairings for inspection but would **not** spend more inference time on a full second round based on this screen. The actual later percentages are inputs here. We have not shown that a cheaper sequence model can supply them, or that the edit predictions agree with an experiment. The [reporter study](../swaps/README.md) checks the logic on different, experimentally measured sequences.

## Reproduce

```sh
make evidence-check     # standard library, including the independent recount
make evidence-mouse     # NumPy and SciPy, including the missing-call constructions
```

The archives are [packed model calls](../variants/draws.csv.gz), [experimental originals](../footprint_atlas/mouse.csv.gz) and [extra calls](../hidden/extra.csv.gz). [Source checks](../docs/reproduce.md) · [Selection plan](PLAN.md) · [Forecast plan](PREDICT.md) · [Separate estimation](SEPARATE.md) · [Checks](CHECKS.md) · [Shared gaps](WITNESS.md) · [Fixed totals and spans](SAME.md)
