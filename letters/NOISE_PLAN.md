# Are the letter differences larger than simulation noise?

This is a retrospective sensitivity check. We already know the three repeats and the two large examples at greater depth. We wrote the following choices before evaluating the noise calculation. They do not change the reported grades. See [selection](PLAN.md) and [seed reuse](../hidden/DATA.md).

## Sampling units

For each of the 195 edited positions, use the contrast, direction and measurement pair chosen on the first 64 draws. Break a zero tie with a positive direction. For each subsequent row compare agreement in the two alternatives at the **same simulation row index**. This pairing exploits the shared seed. It never links real molecules over time. Recheck the index matching against the [supplement archive](../hidden/extra.csv.gz).

* Check the last two 64-draw batches together, including pilot failures. Then append all available matched extra rows for both substitutions, truncating to the shorter depth. Include all 195 choices in the denominator even if deepening was selective. Never change the chosen pair. Report the extra-only result separately, starting the calculation over at the new rows. It uses a separate error allowance.
* Use two working assumptions. One treats the paired rows as independent. The other permits arbitrary dependence inside each group of 16 draws from one seed and treats the block averages as independent. The block check will have very little resolution. For each assumption the familywise allowance is 5%. No cross-position independence is needed.
* Compute one-sided lower limits for the simulator's **mean signed change in agreement**. Test whole percentage points from −99 to +99. Report the highest rejected value or −100 if none. The primary multiplicity denominator is 195 (one direction and pair frozen per base). Repeat with a conservative denominator covering **both directions, every pair of substitutions and every eligible readout pair** in the same panel, including choices never selected. No adjustment can account for all historical uses of these data or validate a model of edited DNA in cells.

## Calculation

For a paired outcome D in [−1,1] and candidate mean d, multiply factors `1+t(D−d)/(1+d)`. Average the products at the eight fixed t values 1/32, 1/16, 1/8, 1/4, 1/2, 3/4, 7/8 and 1. Reject when this average reaches 20 times the denominator. Use exact integer comparisons.

Each factor is nonnegative and its expectation conditional on the preceding draws is at most one if the conditional mean is at most d. Thus the resulting process starts at one and is a nonnegative supermartingale under that null. Ville's inequality controls the probability of ever crossing the threshold, including checks at multiple depths of the **same** stream. Every product decreases or stays constant as d increases. Inverting the tests therefore needs no separate factor for the number of candidate means. The union bound allows the same seeds in different regions. Different streams (e.g. restarting at the extra rows) and sampling assumptions are separate analyses. The historical selection, nonrandom archive, simulator error and numerical implementation still matter. The analysis is conditional on an idealized repeated sampling scheme.
