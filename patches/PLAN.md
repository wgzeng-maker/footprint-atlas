# Does a protected stretch travel better than a single position?

[Earlier local screen](../field/README.md) · [Mouse rule comparison](../ordering/README.md) · [Earlier two-flank view](../fiber/PATTERN_PLAN.md)

We have seen earlier analyses of these data, including the strongest individual positions, some regional summaries and the model profiles. This is a retrospective development comparison, recorded before running the sliding rules. There is no new independent biological validation. The question is whether changing the unit we annotate improves what we find on other molecules, and how much the answer requires calls linked on the same molecule.

## Learn a label on early molecules

Use the [same human read split](../field/METHODS.md) in all 236 regions. Exclude the variant and 32 bases either side. Keep all shared positions with a call on every early molecule. Use the same 16 early molecules per version throughout, half from each orientation. For each family in each region, choose the event with the largest **absolute** early difference between versions. Freeze the direction of this difference too. Labels describe protection calls. A length is a scale of interest and does not identify a protein.

| Family | Event |
| --- | --- |
| site | One protected position |
| pair | Site, both protected, or either protected, over all pairs |
| short | At least half the eligible positions protected in a 15-base span, minimum 3 positions |
| long | Same in 147 bases, minimum 10 positions |
| flanked | Three adjacent 15-base spans, at least 3 positions each. At least half protected in the middle and at least half accessible in each outer span |
| count | At least k protected positions over the whole retained grid, search k from 1 to its size |
| full | Any rule that stays positive on adding protection, as in [ordering](../ordering/METHODS.md) |

Check every integer placement wholly within −512 to −33 or +33 to +511 for spatial labels, including both endpoints. The short and long labels can include gaps. Keep ties in listed order then increasing coordinate (lexicographic pairs) or increasing threshold. For full prefer an increase on the alternative, then the smallest optimal set. Record the number of tied candidate placements for restricted rules. For zero signal use zero signed change and no test. Retain regions with no candidate as unresolved and score the strategy as abstaining there.

## Evaluate once on the other molecules

* Use all other reads without omitting missing values. Keep the denominator fixed. Count definite and possible positive labels. A missing mark can be accessible or protected. For each orientation subtract reference frequency from alternative, flip if the pilot favored a decrease, then average the two orientations equally. Average regions equally. Report endpoints of these intervals, and direction agreement. A larger result means a larger change in prevalence that transfers. It says nothing about which shapes represent proteins.
* Main contrast is short minus site. Also compare long, flanked, pair, count and full against site, and the spatial rules against pair. Use the challenger's adverse endpoint minus the baseline's favorable endpoint as a conservative lower estimate, and conversely for the upper one. Report ranges after dropping each chromosome and the largest contributor. For a descriptive interval resample the 18 chromosomes with replacement 10,000 times (seed 61503), retaining region weights within resampled panels. Recommend a new general default only for an improvement of at least two percentage points even on the conservative endpoint, with positive chromosome deletion and lower bootstrap endpoints. This is a practical choice for this screen. The intervals neither correct for trying several strategies nor account for transfer to another experiment.
* As a separate screen, for each frozen event condition on its total positives within each orientation. Compute the exact one-sided tail of the sum of positives on the version favored in the pilot under exchangeable version labels within each orientation. Give adverse and favorable missing assignments. Flag only adverse tails at most 0.05 / (236 × 7), with positive adverse changes in both orientations. This adjustment covers this screen only. Keep the first study's adjusted results separate.
* For all threshold rules, also ask how far the change is forced by per-position counts alone, allowing arbitrary rearrangement of columns within each version and orientation. Report sharp feasible limits, with no independence assumption. Compare to random independent column permutations as a reference. A wide range shows information discarded by averaging. It does not prove that the biological association changed. The unrestricted rule has no such calculation in this study.

## Can a DNA-only score locate a difference?

Use the separate [two measured panels](../fiber/README.md) of 44 and 39 regions with existing fully masked SMFNet profiles. Use common A/T targets outside 32 bases on sequence alone. No new model inference. Use the site, short and long definitions above. Choose the largest absolute difference in predicted prevalence and its direction, breaking ties by start. Transform logits to protection probabilities. For stretches, use the probability of reaching the threshold under **independence** between positions. This explicit approximation uses only the individual predictions. It is not a joint forecast from SMFNet. As a sensitivity check rank the same spans by change of the simple mean of their predicted probabilities.

Measure the frozen event with the same signed score as above, using all reads and separating orientations. Keep the original direction when scoring an opposite-side comparison span of the same length, closest to the reflected center, then closest in number of targets, then earliest. Require candidates on both sides. Report both panels separately, the pooled average and sensitivity to removing regions in the earlier numerical audit (3-20, 1-30, 6-05). Check whether the chosen location beats the reflection. This rough control cannot match local biology or sequence content. The three chromosomes (1, 3 and 6) supply too few independent units for a useful chromosome bootstrap. Treat this comparison as descriptive. We will not choose a forecast or declare validation from these reused panels.

Keep aggregate counts and relative positions only. Release neither molecule patterns nor sequences, genomic coordinates or model parameters.

## Ties as a sensitivity check

A wiring check on 2-01 showed 10 tied short placements and 26 tied long ones in the pilot. Before processing the rest of the panel, add the full range across equally strong early choices. Each choice keeps its own pilot direction. For the unrestricted family consider all equally good increasing rules, including both directions when tied. Combine this uncertainty with arbitrary missing calls. The check data can locate the ends of this range for diagnosis. They must never choose the rule used for the main score or test.

## Numerical correction before release

An independent check of the profile choices caught loss of precision in the long-span threshold differences. Subtracting two computed probabilities close to one produced spurious winners. We retained the original estimand, computed its difference by recurrence and saved tiny scores in significant digits. Thirteen of the 83 long independent choices moved, seven also changed direction. No choice at another scale or under mean ranking changed. All short-span conditional counts replayed exactly. The per-region long-span scores in the current release supersede the preliminary values in commit `ff06a6f`.

An [independent check](../scripts/audit_patches.py) represents the input probabilities as exact binary rationals, slides their generating polynomials with integer multiplication and exact division, and compares each selected span and tie count. This checks numerical evaluation of the specified proxy. It does not make a tiny predicted difference reliable. For 68 of 83 regions even the strongest long independent score was smaller than 0.1 percentage point.
