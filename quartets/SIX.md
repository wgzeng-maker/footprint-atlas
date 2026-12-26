# A larger rearrangement

This extension was specified **after** the [four-row search](PLAN.md) found six prediction matrices allowing a change, five of them edited, and no instance on a previously selected pair. The aim is to check whether allowing a larger simultaneous switch finds further counterexamples. It is an existence question about these exact tables. A small count is **not** evidence for the sufficiency of pairs.

## Fixed search

Use the same 962 matrices and the same 719 preselected pairs. Form two disjoint groups of three molecules. For each position either

- each group has the same counts of protected, accessible and missing calls, or
- the position is protected on all three molecules in one group and accessible on all three in the other.

Exchange the calls of the latter positions between groups. Require a change in a three-site histogram, with all six rows called at those positions. Such a triple must include exactly one exchanged position and two unchanged positions whose **joint** counts differ between groups. Count a six-row switch separately only when no whole row pattern cancels from both sides of the change. Retain multiplicities when a group has two or three copies of the same row type. Count groupings of row types, ignoring permutations, identical copies and interchanging the two groups.

This operation preserves the complete pair table at every pair, including counts involving unknowns. It keeps every missing entry in place and the entire joint distribution on the untouched sites. As in the first search, flag switches retaining each row's total protected count and those allowing three positions mutually at least 50 bases apart.

Report counts separately for original observations, original predictions and single-edit predictions. For the edited matrices also report how often the example can include both selected sites with a third. Retain all prior exclusions and identify any additional matrices with examples. Verify certificates directly and compare the search with brute-force grouping on small constructed inputs before running the archive. Do not search the follow-up draws or pool across edits. Treat this as one family of six-row operations. A complete classification was only attempted through four rows.

**Inventory correction.** The initial plans added the unchanged category counts incorrectly. The six-row program refused to save its first run at the final inventory assertion. The replay checks the 110 measured originals, 110 predicted originals and 742 predicted edits separately and compares every table identifier with the four-row run. No eligibility criterion changed.
