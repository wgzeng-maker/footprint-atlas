# Does using every measurable position make a better rule for a predicted edit?

**Question.** Can the same edit make one increasing definition of protection more common and another less common? How far can a search of all increasing labels generalize to independent prediction rows, compared with learning a much simpler label? Can we support the direction regardless of which tied winner is used?

This is an internal repeatability study on an extensively reused panel. We have inspected many other statistics of these edits and the new Doughty reporter comparisons. We have yet to search for increasing labels on this panel. These are saved model outputs. The original measured rows for the very same mouse windows give a check on observability. No measurements of the simulated edits are available.

## Fix the comparison

Use all 742 single substitutions in 110 regions with the same [common per-region grid](../triples/CHANGES.md) as the three-site analysis. Retain verified positions more than five bases from *every* tested single-letter substitution in that window. Make no further selection using motif type, signal size or measurements. Report the count retained. One is a protected call. Analyze the following families, with zero always available.

1. A single recorded position.
2. Any threshold on the number of protected calls.
3. A single position or any increasing function of two positions, including both and either. Allow all distances.
4. Every increasing label on the full retained set, with no limit on the number of conditions. This contains the first three families, including total-count thresholds.

For each family choose the label maximizing the increase in the first 64 original and first 64 edited draws. Do the same for a decrease. For restricted families prefer zero over a tie with zero, then a single site, then both sites, then either site, breaking ties by position. For total count prefer the smallest threshold among exact positive ties. For the full search take the smallest positive set among all maximizing labels. Report the number and size of its alternative clauses. Evaluate the **same frozen label** with original rows 65–128 against edited rows 129–192, then original 129–192 against edited 65–128. These combinations avoid comparing two versions from the same seed block inside one check. The checks can depend on each other. Disregard any further draws.

## Decision

* For each direction report whether it retains an advantage of at least five percentage points on the training and both later comparisons. Report the weakest later difference and the pooled change including failures. Do this for all edits. For a pair of opposing directions to pass also require that **each** of the four one-sided Fisher tails on later rows be at most 0.05 / (4 × 742). This is a conjunction within an edit and a family. Separately flag evidence for an individual direction using 0.05 / (8 × 742). Treat these as conditional screens under independently sampled rows within each crossing. Reusing edits, correlated seed blocks, a fixed model and prior looks at these examples limit interpretation.
* Quantify the exact range on the pooled later counts over every earlier optimal label, including possible choices for previously unseen patterns. Report whether the lower endpoint is positive and how often it exceeds five points. The endpoints explain sensitivity to annotation, with no test of their own. Report the same sensitivity to ties for the smaller families. Compare the mean later advantage in the training-selected direction across all edits and also giving each window equal weight. Keep selection on the earlier rows even if a different winner would have worked better.
* For each selected label count the original measured rows that would be positive no matter how missing values are filled, negative no matter how they are filled, and unresolved. Keep separate the case of no measured rows. A positive or negative call is a summary of recorded protection. Complex labels that give constant answers may have excellent apparent coverage while being poor summaries.
* If the full search finds disagreements without a gain on later estimates, retain its bounds as a warning about interpretation. Do not use the early maximum itself to prioritize fresh simulations. Inspect a concrete example selected by the strongest minimum of both later directions among passing edits. If none passes, illustrate the strongest single direction instead and report that selection explicitly.

No label in this analysis names the protecting protein. The sites are inputs to a rule. The rule does not specify a physical interaction between them.
