# Which changes would averages hide?

[Home](../README.md) · [Six interactive examples](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/shapes/within.html) · [Evidence](EVIDENCE.md) · [Reproduce](../docs/reproduce.md#changes-inside-groups) · [Results](results)

**Keep the molecular view. Hold a larger mutation screen.** Averages can hide which group of molecules changed. The public experiment gave little evidence that predicting a separate relationship for each DNA version improves the answer.

## One letter, two questions

Take `R02-G1404T`. SMFNet predicts the pattern of chemical marks on individual DNA molecules. Here a “protected” call means a mark consistent with reduced access. It does not identify a protein.

1. **Which group grew?** The share of predicted molecules protected at position 1435 rose from 61% to 69%.
2. **What changed inside it?** Among those molecules, protection at 1480 fell from 65% to 57%.

![One single-base change. The group protected at site 1435 grows, while protection at 1480 falls inside both groups.](branches.svg)

The larger group originally had *more* protection at 1480. If only the sizes of the groups changed, protection there would **rise** by 2.28 percentage points. Including the changes inside the groups turns that into a **fall** of 4.09 points.

## Did we need the edited molecules?

To get the overall change, two site averages suffice. To see **which group changed**, keep the pairing. Each drawing below has identical edited site counts. The far right shows a rise inside the group. The middle shows the predicted fall.

![Three ways of matching the same site averages, giving 28.1%, 57.3% and 72.5% in one group.](alternatives.svg)

A simple rule that carries over the original association predicts **58.6%**. The simulation gives **57.3%**. The dramatic alternatives illustrate what is mathematically possible. The incremental gain over an informed prediction is a harder question.

## Would this work in cells?

[We checked two natural mouse DNA versions](EVIDENCE.md#what-did-the-measured-fragments-show) in 66 regions. Distance between the sites helped in both libraries. SMFNet added a small shared signal. We could not establish that matching the specific DNA version improved the forecast.

![Predictive gains in two libraries. Adding distance helps most. The version-specific gain is close to zero.](mouse.svg)

**The R02 edit is a simulation.** For the original DNA, only 93 of 151 measured molecules have both readings. The edited DNA was never measured here. One of 742 single edits passed the directional screen assuming independent draws. None passed when we allowed dependence within batches of 16. This is a worked example of an analysis, with no confirmed mechanism.

## Try it in a terminal

From a checkout, these commands need only Python 3.12.

```sh
python3 -S review.py within R02-G1404T
python3 -S review.py within R02-G1404T --joint 1768
python3 -S review.py within R02
python3 -S review.py versions
python3 -S review.py shapes
```

The second command keeps both site totals fixed and tries the rightmost drawing. For the interactive comparison, save [the example HTML](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/shapes/within.html) and open it locally. Select **Most**, then **Use predicted counts**. The [R02 GraphML file](R02.graphml) includes all 57 single edits in the window. The [user guide](../footprint_atlas/USAGE.md#look-inside-the-groups) explains how to generate the full screen or use your own predictions.

[Compression across hundreds of edits](EVIDENCE.md#how-far-can-we-compress-a-window) · [Mathematical argument](METHODS.md) · [Why the tests differ](GROUPS.md) · [Data](../hidden/DATA.md)
