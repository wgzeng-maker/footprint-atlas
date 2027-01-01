# Does a link need same-molecule information?

This analysis follows the [extra-draw check](EXTRA_PLAN.md) on the ten-point signed display. We already know its results. In particular, we saw a large shift at 882 and 916 after R01-G922C. We want to separate the size of a predicted difference from whether the pair was needed to establish its sign and size. This is a descriptive information check at fixed counts.

For each flag in the complete scan, freeze the edit, positions and sign. Compute sharp ranges for agreement with only separate site totals for both sequences. Then keep the pair table on one side and only totals on the other. Evaluate each information set against the **same** threshold and sign in both checks. Repeat on matched additional draws where available, using the pooled counts only, and restrict conclusions to flags which also reach the ten-point cutoff on those rows.

* Count flags whose ten-point change is forced by the totals alone, those needing pairing on at least one version, and those needing both paired tables. Distinguish needing both tables to make the two checks pass together from needing both within each check.
* Recheck the weaker question of whether the direction alone follows from the totals. Compare to the change predicted by multiplying the two site frequencies under independence. This baseline is one prediction inside the admissible range. Failing that prediction cannot establish a physical interaction.
* Compare selected and full flags in each panel. For a given edit and direction, also report whether **any one** qualifying pair's separate rates alone certify it. This last check evaluates single pairs independently. Different assignments of calls at different pairs need not fit together on the same molecules.
* In addition to the archive, verify the bounds against an independent exhaustive recount of small tables including missing calls. Leave the display solution and grades unchanged.

No new inference. Exact arithmetic about observed tables cannot correct for simulation noise, selection or mismatch between predicted marks and protein binding.

## Check the denominator and separate estimation from prediction

The first table showed independence would also cross ten points on 46 of the 67 displayed links retaining the cutoff in extra draws. That is agreement with positives after using the extra site totals. It says nothing about the false alarms. Before comparing all links at additional depth, fix these checks.

* Include **all displayed links with additional predictions**. At the fixed original sign, give all four cells of a classification table against the ten-point pooled extra-draw outcome. Include the same calculation on all flagged links with extras. Compare using the exact separate totals as a guarantee and multiplying the two frequencies as an estimate. Both use the extra site totals. These are reconstructions, never forecasts.
* For a forecast, use only B and C combined (128 rows per sequence). Compare zero change, independence estimated separately on each sequence, the change in the paired agreement rates and their equal mixture. Use squared error on the change observed on all extra rows. Report equal link weights and equal region weights with equal edits in each region and equal links per edit. Include per-region errors and omit each region in turn. The selection of links already used B and C. None of the results is a new-panel measurement.
* Keep the [previous all-pairs study](../hidden/RESULTS.md) separate. That analysis asked about forecasting the edited table across all pairs with matched site rates, including alternative models of shared dependence. This check asks about forecasting changes specifically at the links shown to a user. No new fit or tuning.
