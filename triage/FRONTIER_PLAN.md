# Could the same shortcuts work with a different budget?

We know the [half-window results](results/budget.csv), the [allocation checks](results/allocation.csv) and the most surprising misses. Here we ask a narrower question before computing the curves. **At the original requirement of saving at least one quarter, does any prefix of a specified global ranking preserve all the required 90% recalls?** A pass would be a reason to test the rule prospectively. This follow-up cannot promote a failed primary test.

## Candidate policies

Rank globally, using the same 16-draw trials, single-site scores and decreasing priorities as in [the allocation check](allocation.py). Use the two later archived batches only for evaluation.

* `loss`, `absolute`, `alpha`. Run just one substitution at each base first. Choose the largest signed CTCF score loss, largest absolute score change or alphabetically first substitution, respectively. Advance all substitutions at a selected base.
* `all`. Run each substitution, rank each base by the largest score there, and advance the whole base.
* `individual`. Also run each substitution, but now let each advance on its own. This can leave the other substitutions at the same base untested in the later batches.
* `motif`. Use the sequence-only priority and keep whole bases.

Resolve ties by increasing window identifier, numerical position and edit label. For a given draw limit take the longest affordable prefix. Every trial policy pays 16 draws per trial sequence and original in its cohort. A follow-up costs 128 per retained edit plus 128 per original with at least one retained edit. The no-pilot comparison follows everything. The search never substitutes a cheap, lower-ranked item for a higher-ranked one. No actual timing or cost is inferred.

## Checks

Work first on the ten dense R windows. At 75% of full cost, require 90% of all flags at ten points, 90% of flagged alternatives set aside under the original loss rule, and 90% of each conditional outcome from [the original plan](PLAN.md). For the one-trial shortcuts require ≥90% of flagged alternatives actually unpiloted by that policy as well. Score all endpoints as numbers of **edits**. Count a zero denominator as unresolved. Test again after each single-region omission, recomputing rankings and the 75% spending cap each time. Report each full-panel curve and the minimum cost of meeting the requirements, even if over budget. Since cost and the counts never decrease down a prefix, failing at the longest affordable prefix rules out every shorter prefix for that policy on that panel.

W has only one position with two alternatives. Use it as a separate stress check for the `individual` and `all` policies. Omit the 90% criterion on unpiloted alternatives there. No claim of transport to other sequences or to edited measurements. All thresholds concern the archived flags, including any noisy ones.
