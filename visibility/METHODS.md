# How to interpret the measurement audit

[Review](README.md) · [Data and files](DATA.md) · [Original methods](../reliability/METHODS.md) · [Prior work](../reliability/PRIOR.md)

## A chemistry rule and a filtering rule

A target is a position whose DNA letters permit a readout in the analysis. A call is the result on a specific molecule. A sequence may support a target while a particular read has no confident call. Protein occupancy is inferred indirectly. Neither an accessible nor a protected call identifies a protein.

| Situation | Representation | What the audit does |
| --- | --- | --- |
| Recorded accessible or protected | `o` or `P` | Preserve the value. |
| Eligible site with a failed or withheld call | `?` | Allow both values. |
| Inside the fragment but no target on this version | `.` | Exclude from its native list. In the strict sensitivity check leave the hypothetical interior unknown. |
| Outside the usable fragment | `~` | Skip comparisons that need a reading there. |

Both experiments used GpC and CpG labeling. We analyze the union of those targets. The first short-read calculation inherited a narrower GCH filter, with H equal to A, C or T. We report both the original and expanded analyses. The samples, read lengths, controls and selection differ. Pooling their percentages would obscure those differences.

## All single substitutions on the original mouse panel

[Design](ONT_PLAN.md) · [Code](long_reads.py) · [Independent check](crosscheck.py)

We use the two existing [measurement grids](../reliability/DATA.md). For each of the 1,799 windows we consider all three alternatives at each of the central 1,024 bases. The only cytosines whose eligibility could change are the edited position and its immediate neighbors. We compare both contexts directly for every alternative. The alternative letter can change gains and the context of a surviving target. The three alternatives always agree on which original targets are lost. That identity is checked before collapsing entries at a single position.

A fully observed break is a local pattern of one or more accessible marks between two runs of protection, with accessible calls immediately outside both runs. All calls in that pattern must be recorded. Both run lengths must meet the authors' 70-base cutoff using midpoint boundaries. Each distinct break is counted once on each measured read. We test whether every separating mark disappears from the intersection and both runs retain a protected position. We rerun the [original classifier](../support/vendor/call_states.py) on the same rows before and after filtering. Only pairs of retained anchors that go from separate long runs to one long run count as mergers.

For a second calculation, group each original row by consecutive equal values and find the bases required for each accessible mark. A readable C depends on the C itself and on its only adjacent G if it has exactly one. With G on both sides, changing either G alone leaves the C readable. Intersect those dependencies across the marks in a break. A common base is a possible single point of failure. Three distinct readable Cs cannot depend on one base because the affected C positions can only be the C itself or the immediate neighbors of a G.

The independent calculation reproduces every affected break and edit position in the first calculation. Of 9,940 breaks with exactly two marks, 401 (4.0%) share a single G. They occur at 269 local positions in 248 windows. The same mark can enter many pair comparisons. Of the 52,905 substitutions that would hide at least one break, 26,322 are changes to a neighboring G, which has no direct C readout itself.

This calculation uses the intersection of **target positions before calling footprints**. An edit can create a target, change measurement efficiency or alter protection elsewhere. None of those effects is being simulated here. Comparing two identical copies on an identical shorter list produces no difference between the copies. Filtering can still erase evidence within each copy. Do not read the count as spurious biological effects, allele frequencies or an assessment of model accuracy.

## The first hybrid comparison used GCH only

[Initial design](PLAN.md) · [Subsequent short-library check](CHECK_PLAN.md) · [Gap code](intervals.py)

For each allele take the GCH positions in the central 1,024 bases. The primary shared list consists of identical GCH triplets at the same coordinate. Select consecutive entries of this list and require calls on both ends. The fragment must have at least one extra native target between those entries because the other version lacks a GCH. The primary local count excludes intervals with a changed H where both versions still have GCH. The first and last common sites define the range of this test.

We count a loss when both retained neighbors are protected and at least one lost native target is observed accessible. A missing interior call by itself cannot establish loss. With no observed accessible call and at least one missing interior reading, classify the interval as unresolved. The annotated tables keep intervals separately from the count of distinct fragments. One fragment can have several intervals. The cohort contains 478 evaluable intervals on 474 fragments, including 179 protected-end intervals on 179 fragments. Each of those 179 would lose exactly one native target. Every one of the 179 had a reading at that target.

Sensitivity checks repeat the analysis with (a) at most one mismatch and no N in the assembled sequence, (b) identical GCH eligibility even if H differs and (c) two additional short-read libraries. In (b), 14 of 186 fragments with protected ends lost an accessible mark. In (c), the original four-site filter gives 12 opportunities. Including fragments that have the marker and both flanks without all four sites gives 20, including the 12. No additional loss was observed. One interval had an unresolved middle call. Of the original 12 distinct affected interval-and-version combinations, the shorter libraries supplied a protected-end example at only a subset. At the highlighted CAST interval they supplied just one.

The featured example maximizes the smaller of the two primary library counts for a matching locus, version and flanking positions, then the sum of counts. It is locus 5 on chromosome 6. At offsets −18 and +26 the shared readings are protected. The CAST-only target at +1 carries an accessible call on fragments 488 and 2445. Fragment 488 has three mismatches and fails the stricter check. Its flanking runs have estimated lengths of 15 and 155 bases. Fragment 2445 has zero mismatches but lacks flanking calls needed for length estimates. Neither establishes two separate long footprints.

## All comparable pairs

[Pair logic](projection.py) · [Enumerator](comparisons.py) · [Counts](results/comparisons.csv)

Under the original GCH filter we considered all 104,469 pairs of shared positions in the 66 windows. Only 16,895 had measured endpoints on at least one primary fragment. At 2,937 pairs we had at least three fragments with both endpoint readings for each of two versions in each of two primary libraries. Of these, 420 pairs span at least one target specific to a version. The criterion depends on endpoint availability. No minimum estimated effect was required.

The event for this check is **protection at both ends and at every listed position between them**. It is a raw event without a length threshold. Within each version and library, use the same rows with two observed endpoints for these three questions.

| List | Question |
| --- | --- |
| Shared | Are all common sites across the span protected? |
| Native | Are all the sites measurable on this version protected? |
| Union | Would the claim hold for every completion of the unreadable positions on the combined list? |

An observed accessible call rules out the event. Fully observed protection requires it. Otherwise either answer is possible. The smallest possible fraction counts only definite events. The largest adds unresolved events. These endpoints are attainable for each pair because the completions of different rows are unconstrained. A claim about an entire network may require incompatible completions across pairs. We make no joint guarantee.

CAST is strictly higher only when its lower bound exceeds the B6 upper bound. Apply the reverse rule for B6. Require the same strict direction in both primary libraries. These are finite-sample comparisons. They provide neither a confidence level nor a formal test of allele effects.

* **Native list.** Of 125 pairs with a strict common direction on the shared list, 111 kept that direction with native readings restored. Fourteen lost agreement. Zero had a consistent reversal. Under the tighter fragment filter, 77 of 82 retained the direction.
* **Union sensitivity.** Of those 125 pairs, only 15 retained it with absent sites treated as unknown. Most of this reduction follows from the rule itself. A version missing any target in a span can have a lower bound of zero, so it cannot be guaranteed to be the higher version. In 41 pairs both versions lacked a target. In 60 more the version that had appeared higher lacked one. This leaves 24 with a possible strict direction, of which 15 retained it. This conservative test sets a high bar for claiming continuity. It cannot establish that the remaining directions were wrong.

Across all pairs, even those with sparse coverage, 240 fragment-by-pair events at 219 distinct pairs depended on the same 14 fragments that drove the local results. One fragment accounts for 54 pairs. [Evidence by fragment](results/loss_evidence.csv) permits auditing this dependence. Loci, libraries and overlapping pairs must not be treated as independent replicates.

## Why we expanded the hybrid analysis

[Follow-up design](BOTH_PLAN.md) · [Results](results/eligibility.csv) · [Code](expanded.py)

The original GCH subset was chosen for comparability with the earlier benchmark. The study description specifically mentions both a GpC and a CpG methyltransferase. After looking at the GCH results we therefore repeated the calculation on the union of those two target types. We held fragment IDs and quality filters fixed. Every GCH record is recovered exactly from the broader matrix. The extra measurements are observed read bases. No model fills the gaps. This is a later sensitivity analysis with a better match to the study protocol.

For the expanded comparison, retain every coordinate where the C is eligible on both sequences, even if the enzyme contexts differ. A GCG contributes one target. Use every adjacent pair of common positions with observed flanks. Inside the span compare the readings from the fragment's own version against those on the shorter common list. Measure the lost interruptions as before. An alternate analysis holds the entire three-base context fixed at shared positions.

| Filter | Fragments with protected neighbors | Would lose an accessible mark | Unknown middle | Regions with a loss |
| --- | ---: | ---: | ---: | ---: |
| Original identical GCH triplets | 179 | 14 | 0 | 11 |
| GCH on both, allowing changed H | 186 | 14 | 0 | 11 |
| Both enzyme targets, identical triplets | 382 | 27 | 1 | 17 |
| **Both enzyme targets, common coordinates** | **417** | **29** | **1** | **18** |
| Both enzyme targets, excluding GCG | 454 | 33 | 3 | 19 |

Removing GCG can itself create additional differences between the two lists. Neither a larger denominator nor more flagged cases demonstrates better detection. Rows can overlap across filters. The protected-neighbor class contains 445 intervals on 417 fragments in the full comparison. The unknown column counts fragments with at least one unresolved interval.

Among the original 14 observations, three sites become comparable because the other sequence has GCG. On one more fragment, the broader list reveals other shared accessible sites between the original flanks. On the remaining ten the disruption is still hidden by common-position filtering, including with the new immediate neighbors.

* At locus 21 the initially selected comparison using the expanded rule has four affected CAST reads at positions −2 and +29, two per primary library. Three pass the tighter filter. Overall three matching intervals had evidence on the same version in both primary libraries.
* In the two shorter libraries, two observations occur at locus 18 on B6 at positions −18 and +7. Both are from CIII. This same interval had one affected primary read in CI. With the four-site requirement relaxed, the two shorter libraries still contribute just those two among 68 opportunities. All libraries come from a single hybrid line. These counts are a check on the observed measurement issue, without independent replication across genotypes.
* In 24 of the 29 affected observations, the C is present on both DNA versions. A neighboring G makes it eligible on only one version. Compare the opportunities before interpreting this number. Among **target observations** between protected flanks, 384 had a retained C with different G neighbors and 111 involved a change of the C itself. We found 24 and five lost accessible readings respectively. Some intervals contain multiple targets. This is a position count, so 495 exceeds the 417 distinct fragments. These data do not show enrichment at neighboring bases or isolate a causal mutation. [Target denominators](results/contexts_by_target.csv) · [Calls and triplets](results/lost_contexts.csv)

## Expanded pair comparison

Using both target types gives 352,926 possible pairs, 57,561 with any measured endpoints, and 9,212 at depth three per version and primary library. Of those, 2,110 span a target available on only one version. At 532 of these the shared list gives a strict direction consistent across both libraries. Restoring the native positions retains that direction for 505 and loses it for 27. None shows a consistent reversal under the main quality filter.

The stringent union check retains 221 of 532. Geometry alone precludes a strict direction in 44 cases with unavailable targets on both versions and 245 with an unavailable target on the initially higher version. The 221 therefore come from 243 that could possibly pass. There are 580 affected pairs across all depths but only 29 source fragments. One fragment contributes 140 pairs.

**A warning about selection.** With the tighter quality filter, 440 of 455 retain the direction, 14 lose agreement and one reverses. At locus 5 (−17 to +4), restoring the extra positions changes the CAST counts from 11/14 to 10/14 in CII and 15/30 to 14/30 in CI. The B6 counts stay at 9/12 and 11/23. One fragment in each library decides this result. It disappears under the main filter. Comparing different native lists also changes the event definition. A biological reversal remains unproven.

[Pair summary](results/dual_comparisons.csv) · [Individual affected fragments](results/dual_loss_evidence.csv) · [Tighter filter example](results/dual_tight_reversals.csv)

## What the model check can establish

[Design](PREDICTIONS_PLAN.md) · [Sensitivity code](predictions.py) · [Baseline code](baseline.py)

For the 32 previously selected edit and pair combinations we preserve the original 128 saved model draws per version. We use the two original denominators, all draws and draws where both endpoints are in long protected runs. The latter group can itself change with the values assigned to withheld calls. We reuse the existing [exact conditional bounds](../reliability/METHODS.md) and compare them against exhaustive enumeration for the six eligibility changes. No new pairs are selected.

| Withheld on both sequences | Comparisons containing any such site | Within-group directions lost |
| --- | ---: | ---: |
| A C changing between CpG, GpC and both | 6 | 1 |
| Any C whose centered triplet changes | 9 | 1 |
| Any listed C within five bases of an edit | 25 | 5 |

The broader check includes the narrower ones. We assumed neither that these measurements were wrong nor that five bases is a known biochemical radius. The one-sided bounds and deleting the position are additional exploratory checks prompted by R06. The two effects in the diagram differ for a reason. The original sensitive site is chosen from many possible hidden sites using the selected result. The new warning chooses which values to question using the DNA sequence alone.

To check what measured data can settle, we also computed the conditional bounds for the 21 distinct pairs on the **unedited** reference. All 14 windows are from the original validation split. At R06 the range is 11.9–82.5% over all 191 measured rows and 27.9–51.7% over the 117 with both endpoints observed. That narrower group leaves out 74 rows and changes the question. The model's reference value of 13/33 falls inside both ranges. This cannot validate a change in a different sequence. The edited molecules have no matched measurements here.

## Relation to the SMFNet team's work

The original software supplies the assay mask and footprint labels. Its [F1 variant code](https://github.com/kundajelab/SMFNet_paper_analysis_code/blob/52c61298b2fcee5e00228955ef9f3fa026b9f2b5/figure_code/Fig5_E8_F1_analysis/compute_variant_metrics.py#L145-L208) filters variable state columns and intersects positions in **already called** matrices. Its [accessibility code](https://github.com/kundajelab/SMFNet_paper_analysis_code/blob/52c61298b2fcee5e00228955ef9f3fa026b9f2b5/figure_code/Fig5_E8_F1_analysis/compute_accessibility_windows.py#L211-L300) also checks common positions and coverage. Those procedures are distinct from deleting a raw column and rerunning a classifier.

This project traces which recorded interruptions a given projection would hide, groups redundant links by their underlying reads, and asks whether withholding sequence-affected readings changes a fixed prediction. The result does not diagnose an error in the original paper, establish a novel biological mechanism or establish priority for coverage checks. See [prior work](../reliability/PRIOR.md).
