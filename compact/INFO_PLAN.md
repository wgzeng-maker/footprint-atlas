# Does a link need same-molecule information?

This analysis follows the [extra-draw check](EXTRA_PLAN.md) on the ten-point signed display. We already know its results. In particular, we saw a large shift at 882 and 916 after R01-G922C. We want to separate the size of a predicted difference from whether the pair was needed to establish its sign and size. This is a descriptive information check at fixed counts.

For each flag in the complete scan, freeze the edit, positions and sign. Compute sharp ranges for agreement with only separate site totals for both sequences. Then keep the pair table on one side and only totals on the other. Evaluate each information set against the **same** threshold and sign in both checks. Repeat on matched additional draws where available, using the pooled counts only, and restrict conclusions to flags which also reach the ten-point cutoff on those rows.

* Count flags whose ten-point change is forced by the totals alone, those needing pairing on at least one version, and those needing both paired tables. Distinguish needing both tables to make the two checks pass together from needing both within each check.
* Recheck the weaker question of whether the direction alone follows from the totals. Compare to the change predicted by multiplying the two site frequencies under independence. This baseline is one prediction inside the admissible range. Failing that prediction cannot establish a physical interaction.
* Compare selected and full flags in each panel. For a given edit and direction, also report whether **any one** qualifying pair's separate rates alone certify it. This last check evaluates single pairs independently. Different assignments of calls at different pairs need not fit together on the same molecules.
* In addition to the archive, verify the bounds against an independent exhaustive recount of small tables including missing calls. Leave the display solution and grades unchanged.

No new inference. Exact arithmetic about observed tables cannot correct for simulation noise, selection or mismatch between predicted marks and protein binding.
