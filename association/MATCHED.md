# Is the repeatable change concentrated at the intended sequence matches?

We already saw positive aggregate squared pairing changes and weak transfer in the [first comparison](PLAN.md). The unadjusted pilot forecast lost to zero change in every primary region. The fuller predictor improved the average but won in only 35 of 100 windows against the strongest nested control. Before attributing these results to motif choice, fix the following comparisons.

## Use the historical design

The additional W windows included central CTCF matches and pairs of separated motif matches. The original design selected one assay-grid-preserving substitution with the largest positive drop in score at the central or left match. It placed the same reference-to-alternative letter change at the first eligible position 100 to 41 bases upstream of that match. The displaced position could itself matter. None of these predictions comes from a new inference run.

* Use the historical lead A and displaced alternative in the 68 central CTCF regions and separately in 49 regions with two motif matches. Omit any comparison whose focal or displaced change alters the three-base context of one of the four original readouts. This gives 61 central windows for the primary comparison and 40 paired-motif windows for a descriptive contrast. Report the full 68 and 49 as checks. The panels overlap in 25 windows, so keep them separate. Show the two nonoverlapping subsets by omitting regions belonging to both designs.
* Review the other W singles separately, including edits at the right match and historical pilot substitutions. Count unique edits and repeated roles. Report the concentration of the original W result in the five and ten largest positive window contributions, a 10% trimmed comparison, and the W result after leaving out each panel's A edits. This last check changes the mix of edits in each window. The counts of positive contributions complement the weighted aggregate.
* For the matched comparison retain the **same sites** for all three versions. Drop sites within five bases of either change, as well as every pair closer than 50 bases together. Repeat with a 25- and a 50-base guard against both edits. Also require at least 20 original molecules with both calls and at least one informative comparison, as a separate sensitivity analysis. Do not condition on any estimated effect. Display how many positions and pairs are lost.

## A common denominator across three versions

Let $w$ denote the original, $a$ the motif change and $o$ the displaced change. With $T,U,V$ as in the [first comparison](PLAN.md), put

$$H=V_w V_a V_o,\qquad S_a=(T_a U_w-U_a T_w)V_o,\qquad S_o=(T_o U_w-U_o T_w)V_a.$$

For an informative pair, $S_a/H=Q_a-Q_w$ and $S_o/H=Q_o-Q_w$. Each monomial requires six factors. Split the 192 draws in half. In each half assign each factor to a **different one of six seed blocks**, sum over the 720 permutations and divide by 720. Equivalently sum over partitions into three ordered pairs of blocks, using both within-pair orders. No product uses the original and either alternative in the same random seed block.

Estimate the two squared changes with the cross-half products of the two estimates of $S_a$ and of $S_o$. The common weight is estimated by the cross-half product for $H$. The primary contrast is the difference of their mean cross-products divided by the mean weight. Average all eligible site pairs in each window and give the windows equal weight before taking the ratio. Keep negative estimates of small squared signals. Scale by 10,000 for squared percentage points. The common weighting avoids comparing different versions on different sets of high-information pairs.

Check the algebra on constructed tables, including identical alternatives and swapping the two mutations. Verify a second implementation by direct permutations. Report chromosome directions, a whole-window 95% resampling interval stratified by chromosome and the range on omitting each window. Use the same descriptive consistency criteria as previously. Do not promote an individual link based on the aggregate.

## What could still be misleading?

The survival of the contrast after moving away from a match is a spatial description. A change in mixture proportions can change the odds even far from the edit. Different sequence backgrounds can also affect the model or its assay target. A central match can be weak. The two panels differ in selection and spacing. No comparison here attributes occupancy to CTCF, controls every property of the upstream position or validates the edited DNA experimentally.
