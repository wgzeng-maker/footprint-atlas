# Can the edge calls reproduce the difference in TF annotations?

This follow-up is prompted by the large changes in the authors' TF labels and the weak or inconsistent changes when we apply the same rules to edge calls. We have seen both. The sign and comparisons below are chosen with that knowledge. We have yet to calculate the discrimination bounds or the TF-plus-nucleosome comparisons. This is an exploratory decomposition.

## Same-site-count designs and three targets

Use the eight [matched comparisons](PLAN.md) at 2 and 8 hours. Report background 1 minus background 2. Use the following targets in [the authors' TF calls](../activation/METHODS.md).

1. The fraction with at least one TF called. This is the accessible main example.
2. Mean fraction of motifs called occupied.
3. The frozen increasing label maximizing the difference in this direction in the first main replicate. Apply it to both versions in every library. It is selected, so primary interpretation stays with the first two summaries.

Keep all four library pairs and both existing alignment methods. These assays measure different aspects of protection in different retained read sets. This is a compatibility test of summaries, not a same-row validation. Table 4 rows have an ordinal suffix. We have no verified crosswalk from it to raw read IDs.

## How much could an annotation do?

Use [all conversion-passing motif-edge readings](../mixtures/READING.md). Compare three representations, on the same molecule sets.

* Total number of sites with both edges unmarked.
* Complete layout of those site indicators.
* All 2n edge indicators, prior to collapsing them.

With each representation, bound the largest possible background 1 minus background 2 difference achieved by **one function used for both backgrounds**, with values in [0,1]. Allow even functions chosen knowing both samples. Compare (i) all increasing functions and (ii) arbitrary functions. For increasing functions an optimistic completion turns every unknown in the first background to 1 and every unknown in the second to 0. For arbitrary functions upper-bound the total variation by one minus the unavoidable overlap in fully determined bins. These bounds allow the raw representation every advantage. Also provide the complete-case answer conditional on observed rows. Do not treat a nonpositive gap as proof of adequate recovery.

For a TF target difference d and bound U, report max(0,(d−U)/2), a lower bound on the largest error between the two versions. If an empirical bound is positive in every held comparison of a design under both mappings, describe the obstruction as repeated. Also calculate a conditional sampling sensitivity under independent rows and a fixed target. For the 24 held library comparisons allocate 0.05 over 24 × (3 target lower limits + 3 representations × 2 function classes × 2 mappings). Use one-sided bounded-difference limits for each difference of two means. An unknown optimal function for the population is fixed before sampling, so its empirical difference is bounded by the empirical optimum. No inference about independent biological populations follows. Do not count the discovery-selected direction as independent of the data.

## Can nucleosome overlap help account for the difference?

Return to the same annotated Table 4 rows for both TF and nucleosome states. Pair motif landmarks in increasing DNA order. Report the union of the TF calls with the sites at which **both edge positions are covered by the called nucleosome intervals**. Allow the two positions to be covered by different intervals. Require the TF and overlap masks to be disjoint. Use midpoint and either-edge overlap as separate sensitivity checks, using the same coordinates and inclusive span convention as [the earlier joint audit](../mixtures/AVAILABILITY.md). Reconcile each marginal against the previous individual TF and joint count tables before proceeding.

For the trained label, the any-site label and the fraction occupied, record the change when sites covered by inferred nucleosomes now count as protected. Decompose this change by version into molecules or marked fractions added by the alternative definition. Report whether adding inferred nucleosome coverage brings the difference closer to the raw edge contrast. Compare with complete cases and against the full range allowed by the incomplete calls in both mappings. Show all signs. A reduction under this change could reflect a structural property of the label assignment procedure. It would not independently establish a nucleosome mechanism. The two reports do not contain a verified link from each ordinal in the authors' table to a specific aligned molecule.
