# A single reading can separate two long footprints

**Keep the reliability check alongside the authors’ labels. Keep uncertain molecules in the analysis.** The most useful result for a scientist is a position they can inspect and an account of how many distinct molecules support the interpretation.

## What happened on one molecule?

These are measured accessibility calls from an original mouse molecule. Focus on the two protected positions at 702 and 808. The caller also uses the surrounding marks to judge length.

```text
Position        596  620  627  650  664  670  693  702  755  808  878  911
Measured          o    P    P    P    P    P    P    P    o    P    P    o
Drop the site     o    P    P    P    P    P    P    P    -    P    P    o
Keep as unknown   o    P    P    P    P    P    P    P    ?    P    P    o
```

**P** means protected. **o** means accessible. The original accessible mark at 755 separates two long protected runs. Remove the column and the two runs appear joined. Keep the coordinate but withhold the reading and either answer fits. The DNA never changed in this test.

At that same site, **14 different reads supported 214 pairs whose separation depended on the reading at 755**. An automated network can easily make one observation look like dozens of discoveries. The scanner reports both counts. This example was chosen for a high number of distinct supporting reads. It is read 2 of `chr17:33513079-33515193` in the active demo. Positions are relative to the model input. Even the original grid has 52 bases with no assay site on each side of 755. These patterns cannot identify a protein or establish uninterrupted physical contact.

## How common was this?

We counted each break once on each molecule. A break qualified when two consecutive long protected stretches had recorded accessible marks between them and immediately outside them, with every listed site in that local pattern read. The authors’ default long threshold is 70 bases.

| Measured regions | Distinct read IDs | Fully observed breaks | Supported by one accessible mark |
| --- | ---: | ---: | ---: |
| Active | 133,907 | 20,289 | 4,954 (24.4%) |
| Background | 124,616 | 31,207 | 8,547 (27.4%) |

Together, **13,501 of 51,496** fully observed breaks depended on one mark. Requiring at least two measured points in each protected stretch gave nearly the same percentages. A single mark can be correct. This fraction measures how often the interpretation depends on one observation. There is no estimate of a false protein call here.

**Could this be an artifact of which stretches are easy to measure?** Yes. Many potential breaks cannot enter this count. To check that limitation we calculated what every possible completion of the missing calls could produce, keeping all links on a molecule consistent. The full active table permits shares from 2.5% to 89.6%, and the background table from 4.8% to 83.9%. Those extremes include very sparse reads and give no weight to biological plausibility. Even using only rows with at least 95% of sites recorded leaves ranges of 12.7–33.5% and 16.9–37.0%, respectively. These are bounds for the retained rows under the fixed caller. They do not say how likely each value is.

## Does site spacing help?

We compared two ways of losing **one** interior measurement on the same molecule with the same endpoints. One choice left the widest possible gap and the other the narrowest. We required at least a 15-base difference between those widths. Among eligible recorded separations, the fraction that would disappear was

| Which reading disappeared? | Active | Background |
| --- | ---: | ---: |
| Creates the widest gap | 11.7% | 13.3% |
| Uniform random interior site | 3.9% | 4.7% |
| Creates the narrowest gap | 0.9% | 1.3% |

These are means over evaluable regions. The contrast persisted when we used only raw marks, removed the length rule, or chose just one eligible case per read. Simple predictions using site spacing alone already capture much of the difference. This supports showing the gap on each link. The result offers limited evidence for a biological mechanism beyond measurement geometry.

## What should the software do?

1. **Check each proposed link.** Run the authors’ caller once more treating every missing grid call as accessible. A proposed join or separation that survives this check survives every binary fill under these rules. This retained about two thirds of the proposals in our primary test, with no disagreements against the recorded local answers. The zero is expected from the proof.
2. **Keep the original estimate.** We hid known measurements using the missing positions on a different read. Among eligible pairs, estimating the share joined using only guaranteed links increased the average absolute error from 1.12 to 1.45 percentage points in active regions and from 1.59 to 2.06 in background regions. Uncertain cases were often right. Dropping them changes the group being summarized.
3. **Show the possible range separately.** The exact calculation narrowed the original conservative range by about 8.5 and 8.4 percentage points in those two masking tests. With both endpoints still visible and lighter gaps, the range narrowed by about 10 points but only about 1% more pairs obtained a definite majority. On the original incomplete data, average ranges remained wide. For a scientist asking “how many,” this uncertainty matters.
4. **Mark positions that were never measured.** A fixed-grid guarantee cannot cover a site absent from the list. Deliberately thinning the list demonstrated the problem. Our site-spacing warning is adjustable and never silently decides that a protein is absent.

## What about the simulated edits?

We returned to all 32 model comparisons flagged in the previous screen. The 23 single and nine double edits remain exploratory. No edited molecules were measured. None passed the previous correction for testing many comparisons.

**Recomputing on a shorter list gave the same direction in all 2,124 tests.** But each comparison had at least one position where the original direction could disappear if its readings were unknown. On the shorter list the definition of a stretch changes. On the original list a hidden reading could still be the only break. This distinction matters when comparing a network across assays or mutations that affect which sites can be read.

For example, at R06 the simulated fraction joining positions 1175 and 1307 fell from 13/33 to 11/38 after G1299T. Four carefully chosen missing readings at 1178 could allow 9/33 versus 11/38, reversing that prediction. Only 462 of 174,792,640 equally sized subsets at this particular site permit a tie or reversal. That count illustrates the difference between a logical possibility and a random-loss model. Real loss can be systematic. [Inspect the exact readings](results/edit_witness.csv) or run `python3 reliability/view.py edit R06 G1299T`.

**Does the number four tell us which site most needs checking?** Two positions in that comparison tied at four. Of the 117 original mouse reads with both endpoint calls, eight lacked the reading at 1178 and 18 lacked it at 1253. In a simple calculation that hides marks independently at these two measured rates, one position at a time, the chances of losing a guaranteed direction were about 1% and 13%. The answer was sensitive to which reads we used to set the rates. See [the scenarios](SITE_LOSS.md) or run `python3 reliability/view.py loss R06 G1299T`. Those probabilities describe a hypothetical loss of information. The actual edited DNA remains unmeasured.

### A different risk when interpreting a percentage

With G922T in R01, the model predicted **more joined runs overall** but **a smaller joined share among molecules with two long labels**. In extra stored draws, the number joined rose from 40 to 131 out of 320. The group with both long labels grew from 43 to 155. That made the conditional percentage fall from 93% to 85%. This happens because the group changes. The software now reports both counts and automatically checks every pair for this distinction.

The direction recurred for all five edits with additional draws, all from this one locus. The wider screen showed how unstable the magnitude can be. After choosing the strongest opposing pair on half the draws, only 10 of 24 examples that initially changed by at least ten percentage points in both directions repeated both changes at that size. See [the denominator study](DENOMINATORS.md) for the checks, including a stricter group size rule and the original mouse measurements. These are retrospective comparisons within the model.

## Decision

**Proceed with the software as a measurement audit. Hold off on a larger mutation screen and on claims about new biological mechanisms.** The [existing tools](PRIOR.md) already cover prediction, motif analysis, common labels and many comparisons. The useful addition here is a transparent account of the evidence behind a link. For an independent biological test, the most informative data would measure the same edited and original loci with an independently informative readout in the vulnerable gaps. A repeat on the same measurement grid can reproduce a blind spot.

[Detailed results](BENCHMARK.md) · [Methods](METHODS.md) · [Terminal commands](README.md) · [Data sources](DATA.md)
