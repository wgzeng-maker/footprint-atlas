# Which patterns would a shorter list of sites lose?

We have seen the [budget replay](README.md) and the agreement flags in that archive. The choice of the largest single-site change is fixed. This follow-up diagnoses sensitivity to the number of readable positions. It does not choose a new scoring rule. Use only the existing calls. Keep the ten dense regions R separate from the 100 sparse ones W. There are no new model predictions or measured edits.

## Number of opportunities

The peak over more positions can be larger even when most positions carry little change. For each base use the greatest absolute 16-draw change across all supplied letters at each retained position. Keep the same five-base exclusion and run the two existing trials separately. Compare bases in windows split at the median of the per-window median number of retained sites within each panel. Report counts of alternatives, site ranges and retained bases. Do not treat a difference between groups as causal.

For a control, use **as many sites as the smallest eligible grid in the same panel**. Keep all letters together. Consider all equally sized subsets, each equally weighted. Compute exactly the average peak and probability of retaining a maximum (handling all ties), without drawing any random subsets. Also show a three-site subset for scale. Report the full and thinned averages and their gap in percentage points. Condition on the calls in hand. This isolates the mechanical score reduction from restricting the selection. It cannot distinguish biological differences between windows, estimate the assay effect of changing a grid or correct for missing positions.

## What would three readable positions capture?

Return to the agreement flags against the original DNA in B and C. For each edit, count precisely the share of all two- and three-position subsets containing at least one flagged pair. Repeat at thresholds of 10, 15 and 20 percentage points. Report both per-edit averages among flags and the corresponding expected number of flags kept. Give each flagged edit equal weight. Ignore incomplete outcomes only if none are present in this archive. No independence assumption about edges or mutations. A few random sites are a baseline, never a proposed replacement for scanning the grid.

Also test a directed three-site choice for each edit. Take the three sites with largest absolute change against the original in the first 16 draws, ties by smaller coordinate. Repeat with rows 49–64. Use the same grades as above. Choosing a site must never use a later call. Report both the full panel and window summaries. The comparison with three **random** positions does not validate a selection mechanism. A remaining flag only means a pair satisfying the same descriptive rule still exists.

## Why did the short list miss so many pairs?

Added after the comparisons above. The first trial kept 2/56 and 10/40 at the primary threshold. We now ask whether the short list captured **one side** of any such pair. Use the same three sites as anchors and allow any retained site as partner. Count distinct tested pairs, edits with at least one flagged pair, the corresponding averages over all tied choices for three sites, and the uniform-subset expectations. Include the complete range over tie choices. Use thresholds of 10, 15 and 20 points as above. For a check on selected cases, use the fixed 10-point pair in `followup.csv` when its shift also reached ten points in further draws. Keep this separate from recovering any pair in the full screen.

At each cutoff compare a second alternative. Select one pair from all positions by absolute agreement shift directly on the same trial rows, breaking ties in increasing readout order. Check that pair against B and C. Report hits ignoring direction as for the site lists, and separately with direction frozen. Use a positive direction if the first score is zero. The full set of flags uses B and C for the search. It is a descriptive reference, with a different number of opportunities. A small list will also omit spurious hits.

These analyses will not change the planner. The goal is to see what can safely be hidden in a display and what must remain queryable. A short list that omits repeated pairs can still be useful as a starting view.
