# Looking inside a change in averages

After seeing the [regional](SCREEN_PLAN.md) and [distance](RADIUS_PLAN.md) results we want to describe individual molecules at the two leads. Use the same rules across **all 83** eligible regions. This is a tunable, descriptive view of the original measurements. The model was used in screening. It did not predict these state counts.

## Which molecule goes in which group?

* Exclude the central 65 bases. Use the same common calls as the spatial screen. Count targets on each flank, missing and retained. Within 128 bases of the substitution call the left and right flanks separately. Each flank is **high** if at least half the measured positions on that molecule are protected, **low** otherwise. This produces four possible combinations. The words describe assay calls only. No rule identifies a TF, nucleosome or even a continuous footprint.
* Keep all nine combinations of a 64, 128 or 192 base radius with a 35%, 50% or 65% threshold. Do not pick the largest difference among settings. Require five positions in each flank and at least five farther away on each side. An insufficient grid gets an unresolved row. Each molecule has unit weight in the display, so the displayed percentages can be recovered from integer counts. Show the sensitivity of each state fraction difference to read orientation. The earlier spatial test instead gives the two orientations equal weight.
* Display the number and fraction of molecules in each group for each DNA version. Within each group also report mean protection beyond the chosen radius. Hide conditional means for groups with fewer than five molecules. Keep zero counts distinct from unavailable measurements.

## A check on compression

How much can the average outside the two flanks change even within a shared label? For group `s` let `p` and `q` be its fractions on reference and alternative. Let `c` be their minimum if both counts reach five, and zero otherwise. For the distant readings the observed difference is exactly

```text
sum over labels of c × (mean_reference − mean_alternative)
+ sum over labels of [(p − c) × mean_reference − (q − c) × mean_alternative].
```

Only nonzero coefficients require a mean. The first sum uses supported common proportions. The second includes all remaining fractions, including sparse groups. It is **not** a pure composition effect. The identity avoids inventing values for empty groups. Under this convention a change in counts and a change within a label can cancel. Group overlap is a calculation on proportions, never a match between physical molecules. Different thresholds and different ways of matching proportions can give different decompositions.

Report the total and both terms for each setting. The distant summary is a single average over the observed outer positions. Changes in opposite directions can cancel there too. The block view retains spatial detail. These diagrams do not test individual cells for significance, identify a mechanism or track an individual molecule over time.
