# What do four marks tell us about a TF annotation?

[Overview](README.md) · [Mathematical limits](METHODS.md) · [Study sources](../activation/METHODS.md) · [Reproduce](../docs/reproduce.md#protection-rules)

**Adding nearby marks helped much more than keeping all four marks on the same molecule** in the primary comparison of two backgrounds. The endpoint is the published fraction of molecules assigned a TF at one motif. The result changes with probe placement and with the endpoint.

![With the nearest outside sites, error in the between-background difference falls from 20.11 points on inner marks to 4.83 on outside marks. Re-pairing gives 4.66 and keeping the full pattern gives 4.60. With shared positions the errors are 20.13, 15.58, 14.21 and 12.22.](context.svg)

## What the samples represent

[Doughty, Hinks, Schaepe et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12326879/) have already studied how background sequence affects binding and modeled TF and nucleosome occupancy. Their [caller](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/workflow/scripts/classify_single_molecule_binding_v2.py#L143-L176) uses local information, including flanks. This analysis asks a narrower question. How much of the **difference between their annotation rates** can a compressed account of the marks recover? The comparison tests information loss. It cannot independently validate their protein assignments.

* Use 5, 6, 7 and 8 TetO copies at 2 and 8 hours after induction. At each of those eight settings compare backgrounds 1 and 2, which have the same 37-base repeat period. Other sequence differences remain. Background 0, with a 40-base repeat, is a separate stress test. See the [spacing audit](../activation/METHODS.md) for the distinction between repeat period and spacer length.
* Learn on main replicate 1. Check separately on main replicate 2 and the two no-inhibitor replicates of the drug series. These are pooled reporter libraries. The eight settings share samples. The two read mappings reuse reads. Neither time point tracks the same molecule forward.
* [Joint counts](joint.csv.gz) come from **600,918** Table 4 calls in 96 reporter samples. The four masks are inferred TF, inferred nucleosome coverage at both edge positions, midpoint coverage and coverage at either edge. Each `hex.count` key stores the four masks in successive bytes, starting with TF in the least significant byte. Within each mask the first motif has the highest of the used bits. The original article's labels are inferences.
* Reprocess **3,356,835 paired reads** across the eight selected [public libraries](../mixtures/time_libraries.csv) using the [same assignment and conversion checks](../mixtures/READING.md) as the prior work. [Four-probe counts](four.csv.gz) contain 2,080 histograms. The 81 bins in each row are in base-three order from 0000 to 2222, for outside left, left edge, right edge, outside right. Zero means marked, one unmarked, two missing. The two edge counts agree exactly with the earlier projection in every histogram. Multiple motifs and methods can use the same read.
* We have no verified link between a Table 4 molecule's ordinal suffix and a raw read ID. Denominators can differ. All comparisons to those annotations are between aggregate rates. The relationships among raw marks are measured on individual reads.

## First check what the edges can express

1. **How much does the label matter?** On the authors' TF patterns, find the increasing definition giving the largest effect in each direction. The background 1 advantage passed all three later checks in each of eight settings. Depending on setting, the weakest later difference ranged from 21.7 to 37.2 points. For background 2 the initial maximum was zero in seven settings and 0.13 points in the eighth. No setting showed both directions. No complex choice consistently beat the simpler comparison by the planned two points. When we instead set a motif positive if both its edges were unmarked, none of the eight background 1 rules kept a guaranteed positive advantage on all six checks. See [plan](PLAN.md), [trained rules](results/rules.csv), [later checks](results/checks.csv), [decisions](results/decisions.csv) and [mark sensitivity](results/edges.csv).
2. **Could another increasing rule rescue the edges?** Give one score access to every inner edge at every motif, allow values from zero to one, fit the two samples jointly, and allow all unknowns their most favorable values. For five sites at eight hours, main replicate 2 with gapped mapping, 85.43% versus 46.67% of molecules had at least one inferred TF. Even the largest compatible edge difference was 14.70 points. At least one fitted rate must be wrong by **12.14 points** or more. This is the sharp empirical error for this class. An unrestricted score can use *less* protection as evidence in some contexts. Its relaxed lower bound here was 0.77 points.
3. **How often does this happen?** A positive minimum error means that no such common score exactly matches these two empirical rates. Results below give later comparisons out of 48, then settings out of eight in which all three checks under both mappings failed to match. There are 24 library comparisons, each processed twice. A tiny positive error need not matter biologically.

| TF summary | Total protected motifs | Pattern across motifs | Every individual edge | Every edge, arbitrary score with relaxed missing calls |
| --- | ---: | ---: | ---: | ---: |
| Any inferred TF | 39 / 48 · 5 / 8 | 32 / 48 · 4 / 8 | 26 / 48 · 3 / 8 | 2 / 48 · 0 / 8 |
| Mean fraction of motifs occupied | 39 / 48 · 5 / 8 | 34 / 48 · 5 / 8 | 30 / 48 · 4 / 8 | 0 / 48 · 0 / 8 |
| Frozen TF rule from main replicate 1 | 46 / 48 · 7 / 8 | 40 / 48 · 5 / 8 | 36 / 48 · 5 / 8 | 4 / 48 · 0 / 8 |

The first three columns restrict scores to increase or remain unchanged with more unmarked positions. The last gives incomplete rows extra freedom, so a zero cannot establish sufficiency. For mean occupancy the four repeatedly incompatible settings in the third column were **five and six motifs at both times**. The mean minimum error was 4.67 points over all 48. The [difference-only test](EDGES.md) flagged 26 of 48 there, including 13 after the conditional independent-row sampling allowance. That allowance concerns only differences and cannot address shared library effects, PCR duplication or bias in either caller. See [maximum differences](results/raw_limits.csv), [sampling check](results/bounds.csv), [rate targets](LEVELS.md) and [certificates](results/calibration.csv).

**A control for saturation.** Count a position as protected when it has the inferred TF or both motif edges lie in inferred nucleosome intervals. Different intervals may cover the two edges. With the gapped mapping the mean fraction with any positive position changes from 83.84% versus 63.43% for the TF label to 99.89% versus 99.91% for this broader label. Its predicted background difference agrees much better with “any motif with two unmarked edges”. But predicting zero difference already gets almost as close. The gain over zero was **0.05 points**. For mean occupancy the corresponding gain was 0.65 points. This weakens a mechanistic interpretation of the improved agreement. See [alternative interval definitions](results/nucleosomes.csv), [individual rates](results/levels.csv) and [differences](results/changes.csv).

## Then use the flanks and remove just one relationship

At each motif retain the nearest outside GCH position on each side of the two edge probes. The offsets from the edge range from 3 to 10 bases in background 1 and 3 to 16 in background 2. A probe may reach into the next motif. An alternative layout uses the closest coordinates common to both backgrounds. Use the same reads with all four calls for each method within a layout.

For the **re-paired** control, keep exactly how the two inside marks occur together and how the two outside marks occur together. Average over all ways of pairing an inside pair with an outside pair from that same motif, background and sample. This deletes their same-molecule connection without changing either two-position distribution. It is computed exactly by multiplying the two distributions. The four-position model gets the actual assignments.

For every tested motif count, exclude that count entirely when fitting. Learn **one** score per pattern on the other counts using main replicate 1 only. Refit each method with the same penalty and the same training rows. No background, motif index, time or sequence identity is a predictor. Compare absolute errors on the difference in TF fraction at each motif, averaging first within setting, then equally over settings. The [four-probe plan](FLANKS.md) spells out the comparison and the practical requirement of at least one point of improvement in all six primary checks.

| Later comparison with nearest probes | Re-paired | Same molecule | Gain in points |
| --- | ---: | ---: | ---: |
| Gapped, main 2 | 4.62 | 4.45 | +0.17 |
| Gapped, control 1 | 3.82 | 3.87 | −0.05 |
| Gapped, control 2 | 5.54 | 5.47 | +0.07 |
| Relaxed, main 2 | 4.49 | 4.39 | +0.11 |
| Relaxed, control 1 | 3.93 | 4.09 | −0.16 |
| Relaxed, control 2 | 5.32 | 5.35 | −0.03 |

**None reached one point.** Gains use unrounded errors. With the gapped mapping the mean gain was 0.06 points, or 0.36 and 0.49 at the other two penalties. On individual rates the primary gain was 0.72 points and on the held-out background 0 rates it was 0.73. Simply copying the same constructs' main replicate 1 TF differences gave 4.91 points of error. This last control requires access to those constructs' previous annotations.

**Where this conclusion changes.** On shared coordinates the four-position score gained 1.99 points over re-pairing in the gapped mapping. Yet its error was 12.22 points. A fixed rule requiring both edges unmarked and at least one flank marked achieved 7.85 there and 6.25 with nearest probes. Training on one layout and scoring the other changed the answer again. With identical probes at the first motif, changing the fitted coefficients alone took the full error from 3.90 to 12.49. A frozen set of coefficients gave identical answers on those identical inputs. The chosen measurement positions can alter both what is measured and what the fit learns to do with it.

Even allowing incomplete readings to vary adversely, using all four nearest marks improved on inner edges by **at least 10.32 points** for the fixed gapped fits. This sensitivity check fixes the learned scores and bounds the two errors separately. It cannot show how retraining on completed reads would behave. The strong improvement from adding flanks and the small gain from retaining the link are answers to different questions.

[Training fits](results/flank_models.csv) · [Evaluation rates and bounds](results/flank_rates.csv) · [Errors by setting](results/flank_designs.csv) · [Scores](results/flank_scores.csv) · [Layout comparison plan](SWAP.md) · [Layout results](results/swap.csv)

This comparison concerns a particular caller, repeated synthetic designs and aggregate TF fractions. It neither establishes a general failure of same-molecule analysis nor validates SMFNet predictions. The practical lesson is to check where the probes are and to compare the full readout to controls that preserve the local information.
