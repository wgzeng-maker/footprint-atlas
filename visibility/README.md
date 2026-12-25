# What can disappear when we compare two DNA sequences?

[Project status](../PROGRESS.md) · [Methods](METHODS.md) · [Inputs and reproduction](DATA.md) · [Results](results)

**Keep the readings on each DNA version. Show what comparing only the shared positions would hide.** A new DNA sequence can change both the biology and the places where an experiment can measure it. This analysis checks the second effect.

## Why position 755?

The same C can be measurable on one sequence and invisible on another. In a measured mouse region, a G immediately before C at position 755 makes it a target for the labeling enzyme. If that G were an A, the C would still be there. It would lack the required neighbor.

| Local position | 754 | 755 | 756 | Is 755 a target? |
| --- | --- | --- | --- | --- |
| Measured reference | G | **C** | T | Yes |
| Hypothetical change | A | **C** | T | No |

An analyst who wants the same list of positions on both versions might delete 755 from the reference. We tested that decision on a copy. **We never measured the second sequence in this example.**

![Recorded and two deliberately altered views of the same read.](../docs/one-reading.svg)

This was a deliberately sensitive illustration. Across the two panels, 755 was the position with the largest number of reads relying on a single accessible mark for the separation. Fourteen reads supplied 214 overlapping comparisons. The [walkthrough](../docs/walkthrough.md#one-measurement-can-support-many-links) explains the selection.

## Three checks, three different questions

### 1. Can one DNA letter matter even when we have two readings?

**Yes.** In the sequence `T C G C T`, both Cs depend on the middle G for this assay. A single change to that G can remove both targets from a shared list.

![A shared G makes both cytosines readable. An illustrative change to the G removes both targets.](../docs/two-readings.svg)

We started with 51,496 fully observed breaks between long protected stretches in the SMFNet mouse demonstration data. **13,501 depended on one accessible mark. Another 401 of the 9,940 with exactly two marks could lose both together.** Each of those 401 has the shared-G geometry. We confirmed each merger with the original footprint classifier.

The denominator matters. For 13,902 breaks we could find *some* single substitution that would hide the break. Across all 5,526,528 possible window-specific substitutions, only 52,905 (0.96%) would hide at least one such break in that window. These numbers measure vulnerability to filtering on fixed reference reads. They cannot estimate how often a biological mutation changes a footprint.

[Substitution totals](results/ont_summary.csv) · [Design](ONT_PLAN.md) · [How to reproduce](DATA.md)

### 2. What happens when we use real genetic differences?

**Filtering can hide a recorded mark. Some gaps can also be fixed by using more of the measurements.** We tested both effects in two versions of DNA from the same hybrid mouse cell line. This separate study used short fragments.

| Which measured fragments can answer the question? | Fragments |
| --- | ---: |
| Passed the original selection across 66 regions | 2,645 |
| Had observed shared neighbors around an extra target on their own version | 755 |
| Had protected calls at both neighbors | 417 |
| Had an accessible mark between them that the filter would hide | **29** |

One additional interval had an unknown middle call. The 29 fragments came from 18 regions. They affected 580 overlapping pairs. In 24 of the 29 observations the target C stayed the same on both DNA versions, but a neighboring letter differed.

**Why this depends on the filter.** We first used only a subset of GpC sites called GCH. That identified 14 examples in 179 eligible fragments. The [experiment](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14460) used two labeling enzymes, so we repeated the comparison with all CpG or GpC targets on the same fragments. That gave the 29 above. Ten of the first 14 persisted, four were resolved by additional shared observations and 19 different examples became visible. These groups overlap. Do not add the two totals.

![Two actual fragments, with their original calls and their calls under two different rules for retaining positions.](../docs/fragment-filters.svg)

The two cases illustrate different outcomes. On fragment 1815 the narrower filter hides both accessible calls. On fragment 2445 even the broader comparison would discard the only accessible mark. A stricter alignment filter retained both examples and 24 of 349 overall. Across the two shorter libraries there were two more examples in 40 opportunities. Both came from one locus in library CIII.

**What remains unresolved.** Only seven of the 29 had flanking marks sufficient to estimate both run lengths. None met the two-long-stretch criterion. Genetic differences can be linked, so we cannot isolate a particular mutation's biological effect.

[Filter comparison](results/eligibility.csv) · [Follow the first 14 fragments](results/follow.csv) · [Lost marks](results/lost_contexts.csv) · [All-pair check](METHODS.md#all-comparable-pairs)

**Did the model help on these fragments?** A separate [four-site prediction test](PILOT.md) found no clear advantage from modeling changes in site relationships beyond updating the frequencies of the individual sites. It used these same fragments and cannot validate any of the simulated edits below.

### 3. Did the earlier SMFNet screen have this problem?

**All 790 existing simulated edits preserved the set of readable positions by design.** In the first ten regions, 296 of 735 candidate single changes were excluded before prediction. The [selection review](SELECTION.md) shows exactly which changes were left out. The other 100 regions used a different selection procedure.

An edit can still change whether a retained C has a G before it, after it or both. We found 65 such edits, including 6 of the 32 featured in the network gallery.

For each of those six we kept the position and treated its value as unknown on both versions. Five selected directions held. At [R06](../docs/networks.md#r06), the edit `G1299T` changes the context at 1300 from `GCG` to `TCG`. The C remains eligible. The predicted decrease in joining depends on which readings we trust.

| What we allow to be uncertain at 1300 | Predicted change in joined share among draws with two long labels |
| --- | ---: |
| Keep all saved calls | −10.4 percentage points |
| Withhold only the edited calls | −39.4 to −6.1 points |
| Withhold only the original calls | −22.7 to +28.9 points |
| Withhold calls on both versions | −51.6 to +33.3 points |
| Delete the position instead | −18.9 points on a different list |

These ranges describe all assignments of the withheld calls. They give no estimate of statistical confidence. The last line illustrates why deleting a position can give a specific answer even though the evidence allows both directions on the original list. The one-sided checks were added after seeing the two-sided result.

A broader check withholds calls within five bases of each edit. Twenty-five selected comparisons have at least one such call. Five lose their direction, including R06. The remaining seven of 32 never lose any calls in this check. No selected prediction passed the original correction for multiple testing. The experiment measured only the reference in these windows.

[Selected comparisons](results/selected.csv) · [One-sided checks](results/sides.csv) · [Original measurements](results/baseline.csv) · [What the checks mean](METHODS.md#what-the-model-check-can-establish)

## Run it from the project root

Use Python alone to review results in the terminal.

```sh
python3 -S visibility/review.py
python3 -S visibility/review.py example
python3 -S visibility/review.py design
python3 -S visibility/review.py pilot
python3 -S visibility/review.py hybrid
python3 -S visibility/review.py fragment 1815
python3 -S visibility/review.py fragment 2445
python3 -S visibility/review.py network R06
```

The following commands use NumPy. The first two use the actual reference sequences. The third shows a supplied synthetic example in the existing Atlas input format.

```sh
python3 visibility/audit.py --example one
python3 visibility/audit.py --example two
python3 visibility/audit.py --input whole/demo.json --source predicted
```

For other substitutions on a measured reference, use `--region chr17:33513079-33515193 --edit G754A`. For your own two-enzyme data use [Atlas JSON](../whole/INPUT.md) or [native sample HDF5 with a mapping](../reliability/USAGE.md#compare-changes-across-an-entire-set-of-edits). Set `--source observed` or `--source predicted` explicitly. Add `--out evidence.json` to save the affected rows and intervals to a new file. The preview never overwrites the input or infers missing values.

The existing comparison command skips different lists by default. Use this preview **before** deciding whether to opt into `--project`. Even when no observed break is lost, a lack of data or other changes in the caller's length estimates may still matter.
