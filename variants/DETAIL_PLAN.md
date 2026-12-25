# Can we predict where a change occurs inside a group?

The [first screen](PLAN.md) compared the four group frequencies, individual position averages and changes at outside positions within each group. The last score can be positive even if the edit changes every group in the **same** way. A detailed network would be more interesting if a change at an outside position depended on the left/right group.

These archived model draws have been used before. The question arose after inspecting those results. This is a retrospective diagnostic of simulation repeatability. It cannot show that any prediction describes an experimental edit.

## A subtraction that removes simpler explanations

For every pair of labels with enough support, calculate the following separately in the first 64 and the next 128 draws per version.

1. In each group at each retained outside position, estimate edited minus original protection frequency. Require at least five draws for both groups in each version and each batch. Report the number of groups and affected edits. No extrapolation for a missing group.
2. Subtract the two groups' changes at each position. This cancels a common position-specific shift, even if it varies along the DNA. The average over positions measures a difference in the groups' overall changes.
3. Subtract that average from the vector. What remains cannot be described by a common position shift plus one constant per group, on this additive probability scale. It can still result from the choice of labels, which molecules enter a label, saturation, or sampling noise.

Use the original guard, radius and threshold. Repeat with the guard off, with no change of cutoff or preference for the larger result. Keep the same outside grid in both batches. This question requires at least two groups. A usable frequency map need not support it.

## Predict and check

For the uncentered vector, its mean alone and the remaining centered vector, report two quantities.

* **Alignment** is the average product of the earlier and later estimates. Positive values indicate some repeatability on average if the batches are independent conditional on counts.
* **Forecast gain** is the squared error of predicting zero minus that of directly using the early estimate for the later one. It equals twice the alignment minus the mean square of the early estimate. A consistent but small effect can align and still lose against zero. No shrinkage or model fitting.

Give positions equal weight, then eligible label pairs, eligible single edits in each window, then contributing windows. Separate the R and W families. Show paired descriptive 95% intervals from 10,000 window resamples (NumPy seed 12872) and deletion ranges with at least two windows. These intervals condition on the selected sequence sets. Doubles remain visible in the detailed table. Do not pool reused WT draws as independent examples. Show the same quantities for the five R01 comparisons with extra draws, using all initial 192 against all additional paired draws. These comparisons share the same locus and some WT samples. They cannot rescue the first screen.

Report magnitudes irrespective of sign. Keep a view for inspecting individual patterns even if the extra detail is too noisy to predict. Only a positive lower interval endpoint for forecast gain in the larger W set would support using the **raw** group-specific spatial differences in a future screen. This is an internal decision guideline for the simulation study. It is not a claim of biological interaction, preregistered confirmation, or a test that all possible models fail.
