# Do the nearest positions also move?

This is a follow-up motivated by the [three selected examples](NEIGHBORS.md). Their neighbors moved in the same direction on average. We have also seen the screening and pilot-nomination results on this panel. The following test extends the question to the rest of the panel. It is exploratory and uses no new donors or experimental replicates.

## Fixed rule

For every region use the first pilot nomination (the largest absolute change at one site). Keep only its position and predicted direction. **Exclude the nominated position itself.** From the existing held reads, take all eligible sites 1–15 bases away, outside the original 32-base guard, called in every held row. Do not select by pilot or check effects at neighboring positions. Report sites lost and unresolved regions. Require at least three neighbors and a nonzero forecast. The mean per molecule over those positions measures local protection. Compare alternative minus reference, with separate estimates for the two orientations.

## Test

Within orientation, under exchangeable version labels, condition on the number of rows of each version and the distribution of protected-site counts per molecule. Compute the exact permutation distribution of total protected calls in rows assigned the alternative label. Combine the two strata by adding their counts. The test uses entire molecules. Neighbors on one molecule may be dependent. A label effect on missingness can still bias selection.

Use a one-sided tail in the direction of the pilot nomination. Count a strict directional win relative to the conditional mean. Compare the number of wins to its discrete conditional distribution assuming independent regions, as in [the earlier check](FOLLOWUP.md). Report the full panel and the result excluding the three motivating cases, and give a sensitivity by chromosome. Keep all 236 slots for the local correction and divide 0.05 by four times that number, allowing for all three previous questions and this one. Report how many pass and their shortlist status. These adjustments do not account for a question chosen after examining the data. No new confirmatory inference follows.

These comparisons ask about a neighborhood around a pilot-nominated site. They cannot show whether two positions are mechanistically coupled. A broad shift affecting a whole region could also give a positive answer.
