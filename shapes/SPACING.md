# Does distance explain the shared signal?

In the [fixed-total task](TRANSFER.md), the two strain forecasts were hard to separate. Both beat independence. Nearby sites can be protected by the same protein, share accessibility domains or share technical artifacts, so independence is a weak comparison. We plan two stricter controls on the same 66 regions. These are exploratory checks after seeing the primary result.

## Predict the number of paired marks at an unseen region

Use the same six pairs, two alleles, two main libraries, both alignment filters, score and equal region weights. Learn a rule on the **other library and the other two chromosomes**. For example, to forecast the CI samples on chromosome 6, fit only on CII samples on 1 and 3. Fit the two alignment settings separately. Every region is scored once per library. Individual fragments cannot cross between the training and score sets at one locus. These are cross-checks within an already selected cohort.

Model the conditional log odds as a linear function with nested predictors. All comparisons use the exact target site totals.

1. One constant for all pairs.
2. Add the log base-two distance in bases relative to 30, and three piecewise linear hinges at distances of 15, 30 and 60 bases. Measure the distance between the two cytosines on the sequence.
3. Also add SMFNet's shared log odds for this pair. This is the mean of the two predicted log odds.
4. Also add the matching strain's deviation from this shared value. Check for any benefit beyond the shared prediction. A separate comparison adds this deviation with its coefficient fixed at one to model 3.

Maximize summed conditional log likelihood in natural units. Standardize nonconstant covariates by training means and population standard deviations. Use a ridge penalty of half the sum of squared standardized coefficients, including the intercept. This fixes the numerical scale and keeps extreme estimates finite in small samples. Solve the convex problem with exact support sums for gradient and curvature. Record the fit, convergence and held forecasts. Include all margins with one possible outcome.

Primary contrasts are shared versus distance, and adding the deviation versus shared. Include shared versus constant and the fixed coefficient check. Aggregate the results separately by library and show chromosome breakdowns. Use the same region bootstrap indices as in the primary experiment, holding the trained forecasts fixed, and leave-one-region-out sensitivities. This describes variation between test regions and omits uncertainty in the fitted coefficients. Claim useful separation only with a positive estimate and positive lower descriptive limit in both libraries and no reversal of the mean on stricter alignments. Check the value of the spacing controls themselves.

## Remove any error shared by both allele forecasts

For each pair in each region and library, use the existing [conditional test](../replication/conditional.py) to additionally condition on the **sum** of both alleles' overlap counts. Under a model of freely varying shared pair log odds and known allele-specific offsets, the remaining likelihood depends only on the difference of the offsets. Compare the predicted difference to zero. This is a separate calibration check that does not require fitting the shared odds. Include uninformative cases and count them explicitly.

Report the average conditional score difference, the expected gain if the specified forecasts were correct, and the fraction of the tables with any freedom left. Never multiply the six likelihood ratios as though all six pairs were independent.
