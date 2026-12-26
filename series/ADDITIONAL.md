# Follow-up checks after the primary result

[Primary plan](PLAN.md) · [Primary scores](results/scores.csv)

The motif-stratified estimate had lower average absolute error than the shared-rank midpoint in all four changed-block comparisons. The following are exploratory checks chosen after that result. They cannot replace the primary decision rule.

1. Repeat the 72 changed-block comparisons using the relaxed alignment, reads complete across the full design, and one vote per distinct complete pattern. Also repeat on the primary mapping at two hours and the last collection of each series. Retain the same controls and the same fit tolerance rule.
2. Test whether the information transfers to **a change in overlap**. Hide both versions of the replacement at the observed block from the opposite replicate. Use blocks 2–8 so every training set has at least one scrambled and one intact version at this location. Give all predictors both sets of individual rates from the test sample. Score absolute error on the change and on the change within the left-unmarked group. Keep zero-support cases explicit.
3. Compare independence, a single log odds, separate mean log odds for the two motif states, a straight line in total intact count, the nearest sequence on each side of the held pair, and the exact same pair of sequences from the other replicate as a separate reference. Check the motif split versus the common and linear models in each of the four primary samples. Repeat on all 24 pairs of [libraries](../swaps/METHODS.md) and four existing read treatments. Report how often any advantage is consistent in both directions. The same constructs contribute to all the read treatments. Conditions and technical views should never be counted as independent biological confirmations.
4. Splitting at block k uses the same training versions as splitting by the total number of intact sites reaching k. Examine the average error of splitting by **each possible count threshold** using a fixed set of all eight training sequences. Assign one prediction to each held sequence by that threshold. Keep only thresholds 1–9 with both classes present. This is a diagnostic of the ladder design. No threshold will be tuned or used as a selected predictor.

All of these are tests with the response's site frequencies supplied. A result on these reporters cannot validate the mouse predictions.
