# Can we learn a reusable spatial rule for measured molecules?

The [first compression check](COMPRESSION_PLAN.md) fit a separate predictor for hundreds of positions from only a few dozen training molecules each time. Continuous flank fractions improved the amount of protection predicted farther away. Prediction of its placement got worse. This suggests a variance problem. It does not tell us whether the flanks lack spatial information. We have already seen the results from both panels. The following test of a lower-dimensional rule is exploratory.

## Hold out regions for slopes and molecules for local averages

* Use the same molecules, same 33–128 base flanks, threshold 50%, and same complete distal sites. For each DNA version hold out all reads of one strand, use the opposite strand's per-site means as the local reference and repeat with strands reversed. This benchmark requires real molecules from each DNA version at the test region. It is **not** a DNA-only prediction.
* Learn shared coefficients from the **other set of regions**. Fit on the 44 initial regions to evaluate the 39 additional ones and vice versa. In each training region center the predictors and responses separately within each version and strand. Share coefficients between left and right by describing the nearer flank as the first input. Split outer sites into six 64-base bands per side starting at distance 129. For each band fit to the molecule's mean in that band. Skip empty bands. Ordinary least squares gives each nonempty training group and side equal weight. Do not choose bands based on outcomes.
* At a test site take the opposite strand's mean for that version. Add the learned correction based on how the held molecule's flanks deviate from the opposite strand's mean features. Clip probabilities to [0,1]. Keep the same five models in both directions. No fine-tuning or new SMFNet inference.

| Model | Information available for the correction |
| --- | --- |
| Baseline | None |
| Level | Average of the two flank fractions, one shared slope for every outer site |
| Labels | Four possible low/high groups, one-hot indicators in each band |
| Fractions | Both protection fractions in each band |
| Both | The indicators and both fractions together |

## Decision of interest

Does adding the actual percentages to the four labels improve spatial predictions on held-out molecules? Calculate the reduction in **centered squared error** of Both versus Labels for all outer sites (distance >128). This measures placement after subtracting the molecule's average prediction error. As a check for effects confined to the neighboring band, repeat scoring with only sites farther than 256 bases. Recenter over that subset. Report total and amount as well as shape, with the other comparisons for context. Check whether the level-only rule explains most of the result. Keep each direction separate.

Use equal fold and region weights as in the initial comparison. Summarize regional differences with 10,000 paired whole-region resamples of the evaluation set, seed 24517. Keep the slopes fixed. Report how many regions improve and whether removing any single test region reverses the mean. Intervals describe variation across test regions given the fitted slopes. They omit uncertainty from the choice of training regions, dependence between nearby DNA, and prior exploratory decisions. Do not infer an optimal threshold or a biological mechanism. A technical effect shared along a molecule may be predictable too.
