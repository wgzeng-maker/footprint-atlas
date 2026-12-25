# How the promoter forecast was checked

[Decision and figure](README.md) · [Analysis plan](PLAN.md) · [Secondary checks](CHECKS.md) · [Other studies](PRIOR.md) · [Reproduce](../docs/reproduce.md#reporter-studies)

## Source and sample ledger

We used [Doughty, Hinks, Schaepe and colleagues, Nature (2024)](https://doi.org/10.1038/s41586-024-08219-w), [author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC12326879/), and [Supplementary Tables 1–6](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08219-w/MediaObjects/41586_2024_8219_MOESM4_ESM.zip). [Extraction](extract.py) requires the 203,977,625-byte archive with SHA-256 `f91885f9ffd37c9e95182094f39d86de59ad97b3bc427122b0efc8ac815edc78`. It streams Table 4, discards read identifiers and checks each sample and construct against Table 3.

The [ledger](panel.csv) has 522 rows, one per reporter and sample. There are 29 constructs in 18 pooled libraries. Calling these 522 independent experiments would greatly overstate the evidence.

| Series | Libraries | Molecule calls in the ledger | Molecules used at 2 h | Molecules used at 8 h |
| --- | ---: | ---: | ---: | ---: |
| Main dox time course | 14 | 2,357,139 | 265,042 | 244,413 |
| No-inhibitor arm of drug time course | 4 | 520,047 | 198,459 | 203,769 |

**Selection.** Retain included, induced K562 rTetR-VP48 samples from pool opJS45 at 1,000 ng/mL doxycycline, without inhibitor or washout. In the main course the table records 1, 10, 30, 120, 480, 1,440 and 2,880 minutes, with two biological replicates. The early handling control had inducer in the buffers. We distinguish this row from the uninduced samples. Only the 120 and 480 minute control-arm samples entered this study. Some earlier sample names and replicate fields there disagree. Every included sample name must agree with the replicate field. The assay does not follow one molecule through time.

**Molecular variables.** Table 4 gives the authors' inferred TF calls. `patterns` records the histogram of all binary occupancy configurations in increasing binary order, with the first site as the highest bit, one for occupied. A six-site construct has 64 bins. Unoccupied and unknown would have distinct meanings. Extraction stops if a required TF call is missing. For all 522 rows we recovered the molecule total, mean occupancy, fraction with any TF and occupancy histogram to the published rounding precision.

**Outcome.** Multiply Table 3's `fraction_promoters_active` by its molecule count and require an integer within numerical precision. This is the authors' nucleosome-free promoter classification. We use the sample fraction, with no new assignment of promoter labels to individual Table 4 rows. Both early inputs share the same assay and potential biases. A later sample is a different collection of molecules.

**Design.** The forecasts use only the 2–8 site designs shared by all three backgrounds. This gives seven counts in each of three sequence contexts. Table 1 labels the spacings as 21 bp for background 0 and 18 bp for backgrounds 1 and 2. The article text uses 19 bp for background 1. We retain the table labels and verified 40 and 37 bp repeat periods directly using recurring 19-base substrings. Background and spacing effects cannot be separated in the full comparison. [Inventory](results/inventory.csv) · [Code](inventory.py)

## Forecast and comparison

In each main fold we exclude a whole DNA background and a whole biological replicate. The other two backgrounds in the other replicate provide 14 training examples. In the second panel, both main replicates of the other backgrounds provide 28 examples. Both panels use only the 2-hour measurement from a held reporter to forecast its 8-hour fraction. Rotating the folds gives 42 predictions per panel. Reporter rows have equal weight. Test samples can contribute to training in a different main fold. The control-arm outcomes are never used for fitting.

The [initial predictions](https://github.com/wgzeng-maker/footprint-atlas/blob/6e8d5d869b07607d2bf46ee2d322ade433951bda/activation/results/forecasts.csv) were saved before computing the error tables. This is retrospective work with known publications and prior experience with the source data. The chronological decision log is documented in [PLAN.md](PLAN.md) and [CHECKS.md](CHECKS.md).

* **Baseline.** Current promoter fraction, site count, mean number bound, mean fraction bound, squared mean number, and two quantities calculated by treating the sites as independent with their observed individual frequencies. Those are mean pair occupancy and probability of at least one binding event. This uses summaries of the individual site frequencies. A separate check adds each frequency explicitly.
* **Clustering.** For each pair, subtract the product of the individual frequencies from the observed joint frequency, multiply by `M/(M−1)` for `M` molecules, and average over site pairs. This is a mean sample covariance. If `K` counts occupied sites and `n` is the number of sites, it also equals
  `M/(M−1) × [Var(K) − Σ pᵢ(1−pᵢ)] / [n(n−1)]`
  using the empirical variance with divisor `M`. This follows by expanding the variance of a sum. It shows exactly what we retain. The measure captures an excess spread in the number occupied. It discards the identity of specific pairs. Multiple cell states and variation in assay quality can also produce positive covariance.
* **Fit.** Standardize features on training rows. Fit the change in active fraction by minimizing summed squared errors plus the squared coefficient norm, with an unpenalized intercept. Add back the early state and clip to the unit interval. The main penalty is 1. Also compare 0.1 and 10. The training-only change in scale for a histogram gives the whole block unit mean squared length. [Feature code](measures.py) · [Forecast code](forecast.py) · [Tests](test_activation.py)
* **Decision.** Require a mean absolute error reduction of both 0.5 percentage points and 10% in each panel, positive gain in both replicate series and at least two backgrounds per panel, and no reversal after dropping any site count from scoring. These are project thresholds. Both panels failed. [Scoring](score.py) · [Decision](results/decision.csv)

The simple kinetic baseline starts at the held 2-hour promoter fraction, holds its measured mean TF count constant, fits two effective rates to **training** 2-to-8-hour observations, and propagates for six hours. A second version allows binding to rise using a shape estimated on training time courses and anchored to the held early mean. The loss estimates an effective response over one interval. Rates can reach their numerical bounds when one background is held out. Distinct microscopic mechanisms can have the same population response. [Training fits](results/training.csv)

## Checking the published curve

The [reconstruction](kinetics.py) uses equations 1 and 2 from the Methods and the starting active fraction of 0.02 from the [authors' notebook](https://github.com/GreenleafLab/synthetic_enhancer_footprinting_additional_materials/blob/e73a2263b72f0a493db479ad1bade457c35e0724/paper_analyses/promoter_to_rna.ipynb). Time is in hours. With plateau mean occupancy `M` and active fraction `P`, the model is

```text
μ(t) = M × (1 − a × exp(−t × log(2) / h))
dP/dt = k_on × μ(t) × (1 − P) − k_off × P
```

This is a **retrospective fit** using the full time course. For background 0 fit the occupancy shape across the 5–8 site reporters, normalizing each replicate by its own reference time. Use the mean reference occupancy across the two replicates of each construct as its plateau. Fit the two rates on the 112 promoter observations for 1–8 sites at seven times. Numerical integration uses a scalar integrating factor and 64-point quadrature. Tests compare against a separate adaptive differential equation solver. Neither these fitted parameters nor the reference endpoints of withheld designs enter the held forecasts.

| Interpretation | Reference | First time | Half-time (h) | Amplitude | Activation per TF per hour | Deactivation per hour | Promoter R² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Methods reconstruction | 48 h | 0 | 1.874 | 0.499 | 0.01793 | 0.12276 | 0.888 |
| Notebook reconstruction | 24 h | 1 min | 2.054 | 0.516 | 0.01758 | 0.12631 | 0.891 |
| Figure 5e values inserted directly | 48 h | 0 | 2.100 | 0.520 | 0.11000 | 0.16000 | −3.797 |

The notebook uses 24-hour normalization in `equilibrium_val` and reads a separate TF parameter file. We reconstructed the shape from the tables because that file was absent from the inspected revision. Our fitted rates agree within 0.00001 with its saved `popt_prom` output of 0.01757174 and 0.12631662. Using predictions as the first argument to `r2_score` as in the notebook gives 0.902. The table above uses the variance of the observations in the denominator.

[Figure 5e](https://www.nature.com/articles/s41586-024-08219-w/figures/5) reports 0.11 and 0.16. At 48 hours the seven-site reporter has 31.61% active promoters on average. Inserting those printed rates into the equation with the measured mean occupancy gives **67.18%**. Using the 24-hour plateau gives 68.58%. Refitting with the Methods convention gives 30.30%. A common change of time units preserves the ratio of the rates and cannot explain the difference. Supplementary Note 2 could not be retrieved for this check. An unreported change of scale or convention remains possible. The mismatch is unresolved. This is a reason to avoid adopting the printed numbers as fixed biological rates.

[Five parameterizations](results/kinetics.csv) · [Every observed and modeled point](results/curves.csv). Covariance-based fit errors there are conditional on the model, with the earlier shape fixed during the rate fit. They do not represent biological uncertainty.

## What limits the inference?

* Only two biological series, overlapping training sets and pooled libraries. Millions of calls estimate a small number of distributions. A read bootstrap could give misleading precision for generalization. The [replicate differences](results/replicates.csv), [sensitivity by background and count](results/strata.csv), and separate samples address different parts of that limitation. The [jackknife](results/properties.csv) measures only sensitivity of the input statistic to single molecules within one library.
* The [matching check](results/comparisons.csv) uses the same copy count across backgrounds, mean TF count within 0.1 and early promoter fraction within two percentage points. The reported [sensitivity grid](results/overlap.csv) varies all tolerances. The loss on background 1 has a specific explanation. Its clustering was higher than expected from the training relationship, the learned slope was negative and the baseline already underpredicted. The [ridge update](support.py) verifies the predicted change equals slope times residual clustering before clipping. [Every fold](results/increments.csv)
* More flexible [histogram and site comparators](results/scores.csv) performed poorly on the small training sets. The [other intervals](results/intervals.csv) and [alternative kinetic inputs](results/drive_scores.csv) cannot change the primary decision. The latter were tried after scoring. Fitting the fraction with any TF instead of the mean helped only in the main series when compared with the mean-binding equation.
* Table 5 has only one eligible 8-hour protein entry for 13 of the 21 designs and none for the rest. Table 6 has one RNA series by count, two entries labeled `Rep` per count and no background field. [Inventory](results/inventory.csv) shows those RNA entries once, on background 0 rows for display. There is no verified background-specific alignment. We therefore cannot repeat the complete held-design test on RNA or protein using these tables.
