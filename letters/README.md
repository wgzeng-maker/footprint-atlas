# Does the replacement letter matter?

[Project home](../README.md) · [Plan a screen](../triage/README.md) · [Offline map](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/letters/explore.html) · [Commands](../footprint_atlas/USAGE.md#compare-replacement-letters)

**Yes, in some SMFNet predictions.** At one mouse DNA position, putting in T produced about twice as much agreement as putting in G. We picked the readout from the first 64 predictions. The bars use extra predictions saved separately. There are no measurements of the edited DNA in this study.

![Two positions, 889 and 912, agree in 89 of 320 predictions for the original A, 105 for G and 206 for T at position 923.](example.svg)

## What changed on a molecule?

One dot in the diagram is the base we changed. The other two are places the assay can read. They **agree** when both look accessible or both look protected on the same molecule. These terms describe the predicted chemical marks. They cannot identify a protein.

| Pattern at 889 and 912 | Original A | G | T |
|---|---:|---:|---:|
| Both accessible | 17 | 15 | 55 |
| Accessible, protected | 223 | 206 | 83 |
| Protected, accessible | 8 | 9 | 31 |
| Both protected | 72 | 90 | 151 |
| Total draws per version | 320 | 320 | 320 |

With T, the number with **both protected** grew from 90 to 151. Now look **only within the group protected at 889**. The fraction also protected at 912 fell from 90/99 (91%) to 151/182 (83%). The group grew faster than the count inside it. These are different predictions for different sequences. A row in the table does not track a molecule changing over time.

The original experiment has usable calls at both positions in **100 of 146** molecules. The 320 draws per bar are separate model outputs. [Source counts](results/reserve.csv) · [Data provenance and shared seeds](../hidden/DATA.md)

```sh
python3 -S review.py letters R01-923
python3 -S review.py letters R01-923 --pair 889 912
```

## Why keep the marks together?

![Three ways to keep all individual counts fixed. Depending on which marks occur together, T minus G can be as low as minus 8.4 points or as high as plus 60.3. The model gives plus 31.6.](ambiguity.svg)

The G version has 99 protected at the left position and 296 at the right. The T version has 182 and 234. Keep **all four counts**. Pairing the calls differently can reverse which letter gives more agreement. Predicted molecule patterns settle that question in the saved sample.

<details>
<summary>Check both ends of the range with integers</summary>

For n molecules with x and y protected calls, both can be protected on as few as `max(0, x+y−n)` or as many as `min(x,y)` molecules. Agreement counts run from `|n−x−y|` to `n−|x−y|` in steps of two. Each endpoint comes from an actual table. The cells below follow the same order as above.

| T minus G | G counts | T counts | Difference in agreement |
|---|---|---|---:|
| Minimum | 24, 197, 0, 99 | 0, 138, 86, 96 | −27/320 |
| Saved | 15, 206, 9, 90 | 55, 83, 31, 151 | +101/320 |
| Maximum | 0, 221, 24, 75 | 86, 52, 0, 182 | +193/320 |

The two endpoints are possible assignments of these calls. They are not confidence limits. We do not claim either extreme is a good biological model.

</details>

## How often did it happen?

We grouped **742 single substitutions** at 505 bases. At 310 bases only one alternative was available. At 153 bases we had two alternatives and at 42 we had three. The latter two groups give **195** direct comparisons after choosing one contrast per base.

1. Keep shared, verified measurement positions more than five bases from the edit. Scan all pairs at each base and all pairs of replacement letters. The original provides a reference.
2. Pick the largest absolute difference in agreement from the first 64 draws. Freeze the letters, positions and direction. The 195 bases contributed 675,870 combinations of a base and a readout pair. A base with three alternatives has three ways to compare them.
3. Ask whether that same difference reaches ten percentage points in the original direction in **each** of two later sets of 64. Keep every failure.

**50** crossed the first cutoff. **Three** repeated. Values below are differences in agreement counts out of 64, with the second letter minus the first.

| Base | Letters | Readouts | First | Check 1 | Check 2 | Original reads with both calls |
|---|---|---|---:|---:|---:|---:|
| R01-923 | G → T | 889, 912 | +25 | +17 | +14 | 100/146 |
| R01-924 | A → T | 912, 956 | −22 | −15 | −22 | 98/146 |
| R04-1107 | A → G | 1117, 1228 | −18 | −8 | −13 | 132/254 |

All three came from two regions. Two share a readout. Only **29 of 195** selected contrasts had extra predictions for both versions. Of the three repeats only R01-923 had them. In the other direction, R02-1398 failed the first check (−3/64) yet its A and C versions had 625 and 494 agreements in 832 extra predictions. We leave its original grade unchanged. Repetition is a screening rule. It does not estimate the fraction of real mutations that matter.

[Selection rule](PLAN.md) · [All 195 results](results/positions.csv) · [Extra counts including unavailable cases](results/reserve.csv)

## How much could simulation noise explain?

We compared the two letters at matching random draws. If these row pairs can be treated as independent, **R01-923** is the strongest supported result. Using the 128 later draws plus 320 extra draws, the lower limit on the simulator's mean increase exceeded **12 percentage points** even charging for all 1,882,780 possible signed comparisons. With only the 128 later draws, no choice cleared zero under that correction.

An alternative analysis allows arbitrary dependence within each 16-row block sharing a seed. **No position cleared zero** under that assumption. That test has little power with so few blocks. The sampler draws separate noise for each row, which motivates the first calculation. The two sensitivity analyses have separate error allowances. Neither addresses model bias or provides a test on edited cells.

[Noise calculation and assumptions](NOISE_PLAN.md) · [All limits](results/noise.csv) · [Tests and power check](test_noise.py) · [SMFNet sampler](https://github.com/kundajelab/SMFNet/blob/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/src/smf_net/model.py#L301-L423)

## Could a simpler explanation fit?

Imagine each site has its own ranking of molecules by how easily it is protected. A sequence change moves the cutoff at each site while keeping those rankings. This simple explanation is compatible with the three extra-draw tables at R01-923. A model can therefore predict the change above without requiring a new physical link between the two sites.

We also checked whether looking at several letters together rules out this explanation when every two-version check passes. With three versions this cannot happen at a single pair. With four it can. Among 132,760 four-version pairs checked in each of three batches, 800 instances needed an additional adjustment. Even the largest extra adjustment was less than one percentage point. **No selected pair repeated this extra discrepancy in both checks.** The calculation extends a [known mathematical framework](../series/PROOF.md#verification-and-relation-to-prior-work). The data give little reason to use it as a discovery rule.

[Proof and 12,238 verification cases](PROOF.md) · [Extra discrepancies](results/extra.csv) · [How to reproduce](../docs/reproduce.md#replacement-letters-and-cost)
