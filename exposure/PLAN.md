# Can we separate a change in exposure from a change near the promoter?

## Decision and starting point

This is a retrospective test motivated by the [Costa analysis](../expression/README.md). In sorted K562 cells, marks between the seven repeated binding motifs differentiated On and Off at the same dose. Their apparent effect changed direction in comparisons across doses. A weaker signal on the other side of the promoter held up better. The previous analysis selected the regions. We know those results and the findings in Doughty's Extended Data Fig. 5. We have reviewed run metadata, reference geometry and technical error levels in pilot reads. We have yet to compare the regional marks between treatment groups in the second study.

The new question is whether two regions of the same DNA distinguish **different changes to the system**. The [Nature paper](https://doi.org/10.1038/s41586-024-08219-w) already reports lower active promoter fractions during transcription inhibition with relatively stable TF binding. We will test how far one can recognize that distinction from raw labeling patterns and whether simple location summaries behave like the score trained on expression groups. The public data allow a cross-study challenge of the interpretation. The second study has no matched expression sorts. It cannot validate a cell classifier.

## Reference and samples

Use the seven-site background 0 reporter shared by the studies. The two references align exactly on the 600-base inner sequence. Use the [previous coordinate mapping](../expression/METHODS.md#locating-the-11-positions) and the same 53 unambiguous GpC targets. Analyze every complete pattern for this comparison, with a separate ledger for unassigned reads and missing calls. A methylation mark is a proxy for accessibility. The underlying footprint, a protein identity and the rate of expression are all inferred.

The units for transfer are pairs of libraries within each published biological replicate number. There are two replicate numbers per contrast. These are related cultures and shared reporter backgrounds. Reads and individual sites do not increase the number of biological replicates. Use PRJNA1071686 amplicon runs matched by name to Doughty Supplementary Table 3. Group names here refer to published treatment labels.

* **Dose.** Compare 1,000 with nominal 4 ng/mL (3.9 in the run names) in `doxdose1`, measured at 24 hours. This broad dose change need not operate through binding alone.
* **Transcription inhibition.** Compare no inhibitor with 6 hours of α-amanitin in the opJS4 series, and separately with 90 minutes of flavopiridol in `drug_timecourse`. Use 24 hours of high-dose induction. The α-amanitin controls are in `opJS45_pilot`, paired by design, dose and replicate. Residual differences in processing or batch could confound them. Compare the direction with the paper's Table 3 measurements on this design before interpreting either contrast.
* **Stress tests.** Include 25 hours of α-amanitin and 30 minutes of flavopiridol separately. The longer exposure may affect TF abundance. Also compare long and short methylation times at fixed induction in the rTetR-only series (30 vs 3.25 and 15 vs 3.25 minutes). The labeling series lacks the activation domain. Its purpose is to reveal assay dependence. It is unsuitable for a numerical correction in the active system.

## What will count as evidence?

Define the seven positions at 25 through 116 on the transcribed side of the mapped promoter as D, and all 13 intervening positions between adjacent motifs as G. The three mapped promoter positions, 14 motif edges and all 53 positions are comparators. Count marks in each group on each read. Compare the two groups of reads by the probability that a read from the first library has more marks than one from the second, with half credit for ties. Call these values D and G ranks. A value of 50% represents no rank preference. Keep raw mean fractions too.

Before scoring, our proposed directions are:

1. When dose rises, the G rank should exceed 50% and the D rank.
2. Comparing untreated with transcription-inhibited cells, the D rank should exceed 50% and the G rank.

For each of the three main contrasts, require both directional conditions in each replicate, plus a mean difference between D and G of at least two percentage points in the stated direction. Require agreement using full counts and collapsing identical 53-position patterns. These are practical cutoffs chosen here. If either treatment fails, hold the claim of separation. Show the individual scores either way. An unsuccessful screen cannot rule out smaller effects.

As a secondary question fit the same three regional count classifier on all 16 sorted Costa samples, weighted equally, and freeze it. Apply the unchanged score to the second study and compare its ranks with total marks, D and G. No fitting to the second study. A shift under a technical change or a dose change alone limits the score's interpretation. We will also report the sorted data comparisons for the newly defined scores. This reuses the same reporter and is descriptive.

## Checks before interpretation

* Verify public reference and input hashes, sample identities, read counts, mate pairing, strand, conversion context and coordinate agreement. Do not put reads, source identifiers for individual molecules or reference sequences in this repository.
* Check regional counts and position frequencies reconstructed from a Costa FASTQ pair against its previously deposited full and deduplicated summaries. Require mean absolute disagreement in per-site mark frequency below 3 percentage points on the full rows, and agreement within 4 points in both regional means. Recheck in an opposite expression group. Report mismatches and retention. Rows excluded by our filters may differ from the authors' rows. The primary pilot has no treatment contrast from the test study.
* Use a conservative end-to-end reference match with the two cytosine states collapsed for alignment, a unique match, conversion checks and explicit missingness. Compare with a second alignment or quality rule. Treat disagreements across methods as a limitation. Document all choices before computing treatment contrasts. Fewer than 500 complete primary reads in a library is insufficient for a comparison here.
* Check whether the two regions have different technical behavior. They fall in opposite mates, so a read-quality effect can masquerade as a spatial difference. Use non-target controls, technical contrasts and at least one within-mate comparison. Document which limits remain.
* Report these data as a sensitivity study even if all directions agree. No treatment randomization is assumed. Different cell populations, exposure times and selection protocols separate the studies. Neither experiment follows the same DNA molecule over time. No causal edge, exact transition rate or universal expression marker can be claimed.
