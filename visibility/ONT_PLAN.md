# Could an actual sequence difference remove the measurement at 755?

## Scope

The hybrid short-read comparison revealed raw interrupted intervals but few flanking observations to assess lengths. Return to the original long-read ONT demonstration data. We already know the main counts of bracketed breaks, that 755 was selected for many dependent reads and that its local reference sequence is GCT. These are two separate assays.

This is a reference-only control for shared-position comparisons. Hold every recorded mark fixed. Change only the **list of positions** that would remain comparable after a hypothetical substitution. No model predictions, simulated molecules or cellular responses enter this calculation. This check tests a mechanical consequence of a filtering rule. It cannot estimate the actual effect of a mutation.

## Fixed comparisons

* Consider every possible single substitution at the 1,024 central positions of each measured window. Keep the two original flanking bases outside this range when determining whether a central C is next to a G. Count window-specific substitutions, without treating overlapping windows as independent variants.
* For each substitution, compare the original CpG-or-GpC measurement list with the new one. Count gains, losses, and switches of context among retained sites separately. A gain alone cannot remove a recorded mark when keeping the intersection. A substitution at a G can remove a neighboring C from the list even when the G had no reading of its own.
* Start with the original fully bracketed long breaks under the published 70 bp rule. A reference break is hidden when every separating accessible mark is removed and there is at least one protected anchor retained in each of the original two runs. Verify these events by running the original caller on the reduced inputs. Report denominators for all substitutions, those losing positions, and those hiding evidence. Separate single-site losses and double losses, substitutions at readable and other positions, and the two demonstration panels. Count unique read-breaks separately from substitution-by-break incidences.
* Compare informative examples against a control retaining every original reading. Check the equivalence of all three alternatives for the same position **for losses only** against direct eligibility calculations. Check that intact measurement lists leave the result unchanged. Include the worked example at 755. A continuous stretch on a shared list remains a statement about the chosen positions. Do not infer continuous physical coverage or claim a binding event.
