# Can the same change in association be seen twice?

**Scope fixed before computing this statistic.** Earlier work looked at these fragments, counts of continuous stretches, missingness and four-position forecasts. This plan is an internal record for a new analysis on the same public mouse panel. It is exploratory. There is no preregistration or independent new experiment.

## Question

A higher percentage of molecules protected at both A and B could follow from A alone becoming more protected. Does the *association* between A and B change between B6 and CAST in a direction that repeats in two libraries? Here association is the odds ratio of two binary protection calls on a single measured fragment. A change of that ratio is a statistical description. The assay cannot assign protein identity or binding order.

## Measurements and coverage

Use the frozen [two-enzyme grids](../visibility/DATA.md) for the same 66 loci. Compare every pair of common positions with identical centered triplets in B6 and CAST. A position must have an actual call on the fragment. Require at least three co-observed fragments per version in both primary libraries, recording attrition from the full coordinate set. Treat masks as fixed. Do not substitute protected for missing or absent readings. No locus pooling for the edge calls.

## Decision rules

1. At each pair, in each library separately, condition on the sample size and the two single-position counts per version and the pooled number of double protections. Under equal odds ratios for the two versions the distribution of the CAST double-protected count follows from integer table multiplicities. Compute both inclusive tails, distinguish a fixed table from a variable one and record the smallest possible tail in each direction. This is an application of established conditional contingency-table methods.
2. For a repeated change, take the larger of the two library tail probabilities in each direction, then twice the smaller directional result, capped at one. Use a 5% Bonferroni family threshold across all pairs passing coverage. Also report whether any edge could pass even in principle given its conditioned margins. Count pairs and distinct loci separately. Do not treat pairs as independent.
3. For a single aggregate test choose **one pair per locus** using CII only, among pairs with adequate coverage. Take the smallest directional tail, breaking ties by increasing coordinate pair. Omit exactly neutral and fixed discovery tables. Use the side of the conditional mean for direction. Freeze the selections before scoring CI. Count missing information in CI. Convolve the signed counts in CI exactly, assuming independent sampled fragments across the disjoint loci. Larger means agreement with the selected directions. Report the prespecified one-sided tail without selecting by CI outcome. A panel result could support a general tendency without localizing any link.
4. Quantify sensitivity conditional on the chosen pairs and observed margins. In the validation library tilt the null distribution toward discovery by a factor of two or four per signed double protection. This imposes a common ratio of odds ratios at all selected loci. Report exact detection probability for the 5% aggregate test. This is an optimistic calculation assuming the directions are already correct, conditional on these margins. It is not a prospective sample-size prescription.
5. Secondary stress tests reverse library roles, use only the original four control positions, expand to all jointly targetable positions regardless of triplet, remove GCG, apply the stricter alignment flag, and increase minimum coverage to five. Report these together. No choice of the most favorable test afterward. These reuse observations.

A candidate for biological follow-up must have adequate evidence, survive comparisons and receive an independent measurement. An underpowered null cannot show that the two versions have identical associations. Technical biases, allele-linked differences and selection remain possible.

## Tool checks

Compare against complete enumeration on small synthetic tables. Test a pure marginal shift, an imposed association shift, unequal depths, missing data, ties, orientation changes and zero information. Verify the aggregate distribution by brute force on small examples and include a positive and a negative control. Use the existing classifier separately for footprint questions. The new analysis uses direct calls only.
