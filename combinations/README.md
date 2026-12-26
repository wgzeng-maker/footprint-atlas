# Can two single edits predict what happens together?

**Keep which marks occur together on the same molecule. Hold off on a larger simulation campaign.** Those links improved some forecasts of the combined edit, especially when both edits weakened the same predicted CTCF match. A new warning screen caught extreme cases but did not beat a simpler way to prioritize them.

[Project home](../README.md) · [Offline viewer](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/combinations/explore.html) · [Network example](W04.graphml) · [Methods](METHODS.md) · [Use your own predictions](../footprint_atlas/USAGE.md#combine-two-edits)

## One example you can count

![W04. A diagram marks two DNA edits inside a predicted CTCF match and two positions used to read out the change. Both readouts were accessible on 84 of 128 original predictions, zero and one for each single, and zero for both edits.](group.svg)

**W04** is a mouse DNA window. The red letters are two substitutions we want to combine. The blue positions are where we look at the predicted result. For each version, count the molecules with **both positions accessible**. Each column above uses 128 later SMFNet predictions.

* Either substitution nearly eliminates the group on its own. Adding the two drops would remove more molecules than the group originally contained.
* The saved prediction with both substitutions gave zero in that group. A simple explanation is saturation. There is little room for the second edit to lower the count further. This cannot establish molecular cooperation.
* Look **inside the group with position 1169 accessible**. The group shrinks from 105 to 54 predictions. Among those predictions, position 1246 is protected on **21/105** originals and **54/54** doubles. Group size and the pattern inside the group both change. These are different samples from each distribution.

**What did the experiment see?** Only original DNA was measured here. Of 117 original molecules, 68 definitely have both positions accessible, 21 definitely fall outside the group, and 28 are unresolved. An incomplete row with a protected call already rules out two accessible positions. That is why only 84 rows have both readings but 89 rows have definite membership.

Read the result in a terminal from the repository root. No installation or graphics window is needed.

```sh
python3 -S review.py combinations W04-C1211G+G1216A
python3 -S review.py combinations W04-C1211G+G1216A --family site
python3 -S review.py combinations R01
```

## What did the full search find?

We tried every way to combine two available single substitutions at different bases in the same window. The 9,745 combinations include 9,371 in ten R windows and 374 in 100 W windows. Many share the same predictions. Only **48** also have a saved double prediction. We used those after selecting the groups.

| Readout | Pilot warning | Repeated at five points | Also passed the statistical screen |
| --- | ---: | ---: | ---: |
| One position | 45 | 11 | 1 |
| Two positions on the same molecule | 5,573 | 39 | 5 |
| 15-base stretch | 2 | 2 | 0 |
| 147-base stretch | 4 | 1 | 0 |
| Can three valid pair tables coexist? | 9,045 | 0 | 0 |

Each column counts **combinations of edits**. A pilot warning means adding the two effects would give some group a negative probability. Repetition requires a shortfall of at least five percentage points on the pilot and on both later checks. Passing adds an adjusted test under an individual-draw independence assumption. The three-position screen looked especially promising at first and lost every warning at the repeat threshold. A search across many locations tends to pick noise.

**Where do the five come from?** All five already had a repeatable shortfall at one position. The joint readout gave stronger evidence. All 39 repeatable pair warnings were within the 263 combinations where both edits met the same existing CTCF score rule. The other 9,470 scored combinations and 12 unscored ones supplied none. This is a strong reason to include motif scores in a first screen. A motif match alone does not identify the protecting molecule.

| Original choice | Positions | Shortfall on later predictions | Actual group in saved double |
| --- | --- | ---: | ---: |
| W04-C1211G+G1216A | 1169, 1246 | 83/128 | 0/128 |
| W13-C908G+G913T | 837, 939 | 66/128 | 7/128 |
| W22-C937G+G942C | 950, 960 | 54/128 | 13/128 |
| W29-C918G+G923T | 881, 958 | 85/128 | 5/128 |
| W48-C1202T+G1207C | 1168, 1227 | 67/128 | 10/128 |

The group is both accessible except in W22, where the first call is protected and the second accessible. W04 illustrates the strongest adjusted bound. All five shortfalls were positive in all eight later blocks. All tied pilot choices also passed when substituted descriptively. Excluding 15 bases around each edit retained five flags. Excluding 25 retained three, and 50 retained two with new readouts. The precise positions are sensitive to that choice.

[All counts](results/warnings.csv) · [Motif denominators](results/context.csv) · [Ties](results/tied.csv) · [Exclusion sensitivity](results/examples.csv) · [Every window](explore.html)

## What information actually helped?

![With the two individual site frequencies held fixed, keeping the pairing from the singles reduced squared error on average by 9.1 percent in eight W pilot doubles and 0.8 percent in forty R doubles.](gain.svg)

For this follow-up we used **every pair of retained positions**. Two forecasts have identical frequencies at each site. One carries over how the two sites were related in the original DNA, using its odds ratio. The other keeps the relationship predicted for each single edit. Both use the same number of training draws. The second forecast had lower mean squared error in **8 of 8 W** and **32 of 40 R** cases. Leaving out any one window kept the average advantage positive against this particular reference.

There is a serious limit. **All eight** W doubles came from older pilot regions with two changes to the same predicted motif. **All forty** R doubles came from other combinations. We have no saved doubles for the 255 same-match combinations in R or the other 92 W regions. We cannot separate a same-motif effect from selection or panel differences. A stronger control that tracked original and edited predictions by simulation seed won 35 of the 40 R cases. The average in R depended on just one region against this control. The W result remained positive.

## Should we run more doubles?

**Hold.** In the 48 available cases the new warning score selected large departures from addition, but a simpler ranking by the larger single-edit change did about as well. Across all readouts the new ranking was slightly worse. At the selected readouts a multiplicative forecast had larger errors on average than clipping the sum or averaging the two singles. The mean of singles also beat the product at predicting how calls paired up when given the actual simulated double's position totals.

The practical use today is to retain the original molecules, show which groups would make a simple sum fail and flag where the experiment gives too little information. The next scientific test needs independent combinations, including shared and separate motif matches in the same sampling design. The five examples are model diagnostics. No edited mouse molecules were measured in this comparison.

[What was fixed first](PLAN.md) · [What followed the first result](AFTER.md) · [Equal information checks](BALANCE.md) · [Tables and derivations](METHODS.md) · [Reproduce](../docs/reproduce.md#two-edit-combinations)
