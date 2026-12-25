# Can we locate a difference even if the shortlist is uncertain?

This exploratory question follows the first [screening test](PLAN.md). We saw its region scores, the leading contributors and that 78 of 86 selected regions overlapped across rules. We did not use these outcomes for choosing coordinates for this follow-up. Use all supported regions, with the same molecules reserved for the first stage as before. This is a diagnostic on a previously analyzed panel. It cannot change the primary conclusion.

## Three nominations per region

Use only the 16 pilot molecules per version and positions fully called in both pilots. Separately choose

1. the site with the largest absolute protection change,
2. the pair with the largest absolute change in agreement,
3. the pair maximizing the absolute change in agreement minus the sum of both absolute site changes.

Use ascending coordinates for ties. For the third choice break ties first by larger absolute agreement change as in the original surplus score. Predict the sign of the pilot change in protection or agreement. Do not replace a nomination with a better-covered or more favorable one in the held sample. A zero pilot change makes no directional forecast.

## New molecules at the chosen positions

Use the remaining reads in each orientation as separate strata. Include a row for a test only when the measurement or both measurements are available. Allow site-specific depths. For the first two questions test equal frequencies of the binary outcome in the two DNA versions. For the third test equality of the odds ratio of the two calls, allowing the single-site frequencies to differ freely by version. Use the existing conditional integer laws in [the mouse comparison](../replication/conditional.py). Condition on the sufficient totals within orientation, convolve the two independent laws and evaluate the one-sided tail in the predicted direction. Correct local comparisons over all three nominations times the number of regions, including uninformative nominations. Count how often this threshold is attainable under the realized margins. Keep individual predictions separate from average effects.

A second diagnostic asks whether the observed count falls on the predicted side of its conditional null mean in more regions than expected. Count a strict win only. Calculate the chance of a win in each stratum-combined regional law, including its discreteness. Convolve these Bernoulli laws across distinct regions for the aggregate test. Compare each of the three tails to 0.05/3. Include a sensitivity dropping each chromosome, the region with the largest original agreement score, and a check comparing the two alignment orientations for the selected coordinates. Display the highest-ranked regional example for each question with the full contingency tables. These calculations are conditional on correct calls and version assignment and independent, exchangeable molecules within the declared strata. Shared technical errors and correlated genomic regions could undermine these assumptions.

The third question concerns changes in statistical dependence. A positive answer would not identify a protein, establish a causal effect of a variant or demonstrate temporal transitions. The conditions and sample size differ from the mouse simulations. The pilot and check derive from one human cell line and one study.
