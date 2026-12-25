# Can a DNA forecast point to a specific region worth inspecting?

**Exploratory extension after seeing both panels.** The new panel's [primary comparison](HOLDOUT_PLAN.md) was inconclusive. The region ranked first from DNA, 1-30, supplied most of its net log-score gain. The top quarter had a larger noise-corrected measured change in the new panel, with an unclear difference in the initial panel. We know those results and the region-level scores. This follow-up checks individual leads across **all 83** regions. It cannot independently confirm either earlier result.

## One unit of evidence per molecule

Compare the two natural DNA versions. Keep positions more than 32 bases from the variant with a call on **every** retained molecule. This common mask does not depend on the direction of an effect. Count each opportunity and each site lost to this stricter completeness rule. Keep the original sample filters. An unavailable contrast or fewer than five reads of either version on either alignment strand receives no call and stays in the comparison count.

For each position take the reference minus alternative protection frequency, calculated separately on each alignment strand and then averaged equally. Call this vector `d`. For each region compute four statistics.

1. **SMFNet.** The fully masked predicted protection probabilities give a difference `w` at every retained site. Subtract the mean of `w`. Divide by the sum of its positive entries. The positive weights now sum to one and the negative to minus one. The dot product with the calls on one molecule is a contrast between positions the model expects to respond more and less. A uniform change in protection probability cancels. The score is the dot product with `d`. Positive means directional agreement. Test its absolute magnitude, so a reversed pattern can also be flagged.
2. **Distance.** A simple DNA-free spatial contrast uses the same centering and normalization with `w = −abs(distance to the variant)`. Test its absolute magnitude. This is one simple baseline, without fitted parameters.
3. **Amount.** Test the absolute mean of `d`. This can pick up a uniform difference that the two centered weights ignore.
4. **Shape.** Test the mean square of `d` after subtracting its mean, using every retained site with equal weight. This measures spatial variation without specifying a predicted direction. A read-by-read Gram matrix permits exact calculation on permutations without dropping any site.

The first and fourth use different information. Counting their discoveries cannot by itself prove superiority of a model. In particular, a pattern found by both may be visible without SMFNet.

## Safeguards

* For each region use 199,999 within-strand shuffles of the DNA labels with fixed counts, preserving each molecule intact. Generate one randomization per draw for all four statistics. Use NumPy seed 18217, in panel and selection order. Count ties conservatively and add the observed labeling to the numerator and denominator. Compare each result with 0.05 divided by 332 (83 × 4). The correction covers this screen only. The analysis was motivated by outcomes from this same experiment.
* Check linear statistics against direct calculation on molecule scores, and the exact expected shuffled square of the spatial statistic against the simulation. Report direction by strand and the range after dropping each occupied 64-base block and renormalizing. These are diagnostics. They do not change the cutoff.
* Report each panel's previously defined top quarter against the rest and repeat after excluding its **highest DNA score**, without retuning the cutoff or moving another region into the top group. Use the same separate whole-region bootstrap within the original groups. No pooled rescue test.
* Export aggregate summaries by region and by 64-base block, with support and unresolved positions. Block displays describe where a pattern lies. They do not perform separate local tests. Keep identifiers, genotypes, DNA strings and individual molecule measurements out of the public files.

This is a search for spatial differences in **average protection**, including predictions that turn out to be reversed. It does not test a change in co-binding, assign a protein identity, prove a mutation effect or recover rates. Other genetic differences, molecule-dependent labeling or mapping, and batch effects can break the exchangeability assumption even within strand. Published peaks were selected from pooled data in this experiment.
