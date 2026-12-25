# Can early TF clustering predict a promoter six hours later?

**Decision · Stop this predictor.** In two sets of reporter samples, adding a measure of how often TFs shared a molecule made the forecast worse. The experiments contain very few designs that let us isolate clustering. They leave its biological role open.

[Project log](../PROGRESS.md) · [Plan before forecasting](PLAN.md) · [Checks before scoring](CHECKS.md) · [Methods and sources](METHODS.md) · [Related work](PRIOR.md) · [The separate expression study](../expression/README.md)

![Two groups with the same mean occupancy at each of four sites can have different clustering. The lower panel shows the held forecast errors.](forecast.svg)

## What was predicted?

[Doughty and colleagues](https://doi.org/10.1038/s41586-024-08219-w) induced a synthetic transcription factor in human K562 cells. Each reporter has a row of DNA binding sites and a nearby promoter. Samples taken at different times contain different DNA molecules. The authors inferred binding and classified promoters as active when the promoter was free of a nucleosome.

We gave the models the binding information and the fraction of active promoters at **2 hours**. They predicted the fraction active at **8 hours** on reporters whose DNA background was left out of training. A three-point error would mean predicting 23% active when the footprint calls give 20%. The test does not measure the time of an individual switch, RNA production or a mutation effect.

| Held predictions | Site summaries | Add TF clustering | Equation using mean binding |
| --- | ---: | ---: | ---: |
| Main time course | 4.11 | 4.58 | 3.21 |
| Separate samples from the same study | 4.87 | 5.23 | 2.87 |

Errors are mean absolute percentage points. Each line covers 21 reporter designs measured twice. In the main series we also held out the entire sample replicate. For the second series we trained solely on the main study, always excluding the test background. These are two checks in one experimental system. The equation is a separate, simpler baseline fitted on training samples only.

## Why stop here?

* **The sign was consistent.** Clustering improved just 9 of 42 individual forecasts in the main panel and 11 of 42 in the other samples. The average got worse in all four replicate series. Dropping any one binding-site count from scoring did not change that direction. [All forecasts](results/forecasts.csv) · [Outcomes](results/outcomes.csv) · [Breakdowns](results/strata.csv)
* **There was little independent variation to learn from.** Compare reporters with the same number of sites, similar mean binding and a similar initial promoter fraction. Of 42 possible comparisons within each panel, only three and six respectively met those conditions. Neither panel had even one design pair that also differed in clustering by a percentage point in both replicates. Relaxing the matching rule increases the count. [Exact tolerances and sensitivity](results/overlap.csv)
* **The measurements did carry structure.** Replicate correlations for clustering were 0.98 and 0.94 across designs. But our simpler inputs already predicted much of the variation. In one DNA background the baseline prediction was too low in every case, and adding clustering moved it lower still. [Repetition](results/replicates.csv) · [Predictability](results/properties.csv) · [Why predictions moved](results/increments.csv)
* **More bins did not fix it.** Adding the entire observed distribution of the number bound to its independent-site expectation also worsened the average in both panels. Alternative time intervals showed small gains and losses. An exploratory model using the fraction with any TF improved on the mean-binding equation in the first panel and lost in the second. [All models](results/scores.csv) · [Other intervals](results/intervals.csv) · [Other input functions](results/drive_scores.csv)

## One reproducibility issue

The public notebook and the main article give different numerical cues for the kinetic fit. The reconstruction closely follows the notebook result. Applying the printed Figure 5e rates directly to the published equation and the table's mean TF counts yielded a very different curve. [See the numerical comparison and limitations](METHODS.md#checking-the-published-curve). Neither set of published rates entered the held forecasts.

## Review offline

Run these commands from the repository root. The first uses the Python standard library. The second needs [the optional dependencies](requirements.txt).

```sh
python3 -S review.py activation
python3 -m activation.run
```

A more informative test would need multiple independently measured designs that reproducibly separate clustering at similar early mean occupancy and promoter state, with later outcomes and new biological replicates. These data support a benchmark for that question. They do not yet support a standalone claim that clustering controls promoter activation.
