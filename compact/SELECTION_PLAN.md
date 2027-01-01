# What did searching the simulated edits buy us?

The [nonlinear comparison](CONTROL_PLAN.md) showed a larger gain in squared error on the displayed pairs than on the full grid. The two evaluations differ in distance, region composition and site selection. We have already seen some of the available follow-up results. This retrospective exercise is a check against simpler alternatives. Keep all published displays, cutoffs and primary scores fixed.

### Choose lists without inspecting the test outcomes

Keep exactly the same regions and number of columns as the ten-point signed display (78 pairs in 37 regions). Restrict other choices to pairs with at least 20 jointly readable original measurements and usable under the five-base guard for at least one of the single substitutions in the region. Use no recorded **values** from the experiment in ranking, only availability. Use only prediction batches B and C for ranking. Every comparison receives the region list and its number of columns for free. None predicts which regions to screen.

* **Display.** The fixed [smallest map](PLAN.md).
* **Coverage.** Most jointly readable originals.
* **Original.** No mutant predictions. Rank by how far original agreement differs from the independent product estimate computed from the same two predicted site totals. To count, B and C must have the same sign. Take the smaller absolute departure. Zero otherwise.
* **Site totals.** Use predicted site frequencies on original and edited DNA. For each pair use the largest stable change in the product estimate of agreement across eligible substitutions. As before, require the same sign and keep the smaller absolute change across B and C, or zero.
* **Peak.** As for site totals, using the actual paired agreement change. No incentive to cover many edits.
* **Matched.** A comparison set, not a discovery method. Match one distinct nondisplayed candidate to each displayed pair within its region. Minimize total squared differences in log base two of separation, joint original coverage fraction divided by 0.1 and the two endpoint predicted protection rates (sorted lower then higher) divided by 0.1. Estimate rates on the pooled original B and C. Report achieved balance. No matching on measured rates or test predictions.

Break ranking ties by higher coverage and then ascending coordinate pairs. Record all nominated pairs. Include the overlap between lists and how many of the original signed flags they show. The latter is partly by construction. Summaries reuse molecules, test sites and original predictions.

### Check two different uses of the lists

1. **Testing the original prediction.** On these lists evaluate the same chromosome-held ridge and tree forecasts already specified for readable original DNA. Reuse the existing training, first 64 prediction draws and errors. Verify that the earlier 78 scores are unchanged. Compare adding direct agreement to profile and spatial controls, with equal regions then pairs within regions. Report both individual errors and the paired gain in squared percentage points, their difference from the display, region win counts and dependence on single test regions and chromosomes. This is not validation of predicted edits.
2. **Summarizing simulated changes.** For every supplied single substitution with matching extra predictions in the 37 regions, examine the same lists **regardless of whether the edit or pair was flagged**. Use all additional rows common to WT and the edit, split in half. Retain the same five-base guard per edit. Count geometry exclusions. Give each region equal weight, then each edit, then each nominated pair. A filtered pair contributes zero to utility at the stated column budget. Report separately how much of the list can be evaluated. For each pair take the product of the two half changes (in squared percentage points) and separately ask if at least one pair for an edit shows the same direction of ten points or more in both halves. A product can be negative. It estimates squared signal only under independent, unbiased half estimates. The archive has selective follow-up and reused seeds. Report individual regions. This exercise cannot generalize to unseen edits, identify a mechanism or establish an effect in cells.

The smallest map was designed to represent directions of a completed scan. Ranking the strongest predicted effects or finding examples that expose pairing in original measurements could require entirely different choices. Retain negative comparisons and stop tuning the lists.

### Examine overlap and sensitivity after seeing the totals

At ten points, the display reached 21 edits. The ranking by single-site percentages reached 25. Each showed 31 edit directions, 19 shared. Keep these two lists fixed. Use the same 82 substitutions, including any with no usable pair on a list. Give the full counts by region, by edit and by edit with direction. Repeat at 5, 15 and 20 points on the additional halves only. Count a direction only when at least one **same pair** in the list clears the cutoff in both halves. As a stricter check require the pair also to have passed the ten-point search in the same direction in B and C. This favors the display by design. Report losses when the requirement changes instead of changing the primary comparison. No refitting.
