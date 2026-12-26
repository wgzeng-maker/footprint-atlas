# Measuring the information in a footprint

[Figures and decision](README.md) · [Initial screen](PLAN.md) · [Exploratory comparisons](FOLLOWUP.md) · [Reproduce](../docs/reproduce.md#reporter-studies)

## Public inputs

[Costa et al., 2026 preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13622456/), Fig. 6 and [GSE345733](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE345733). The seven-site JS082 reporter in K562 cells has an inducible rTetR-VP48 transcription factor and Citrine readout. Cells were sorted after 11 days of doxycycline exposure. Footprinting occurred the following day. We used the 16 paired samples GSM10015224 through GSM10015239, covering On and Off at 2, 3, 4 and 5 ng/mL in each of two biological replicates. Doses 0, 1 and 1,000 lack both groups. A second cell line with a CTCF reporter was mixed in as a technical control. The same sample labels are used on that control.

The [source script](source.py) verifies the [GEO reference](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE345nnn/GSE345733/suppl/GSE345733_pJS082.amplicon.fa.gz) against SHA-256 `b866d92e72b1d15f76ab51a002572a58358469efa906dd23749e3263430156d3`. It checks the matrix headers and each candidate position. [64 matrix URLs and checksums](manifest.csv) · [32 companion count files](methylation_files.csv) · [Per-position support](positions.csv.gz) · [Coverage by sample](results/coverage.csv)

Positions in this study use the zero-based columns of these amplicons. The assay targets cytosines in GpC context. We keep the unambiguous GCH positions, where H is any base except G. That yields **53 positions** along the 600-base reporter and **46** along the 520-base control. The reporter deliberately has many labeling sites. Assay coverage at endogenous loci can be much sparser.

**Control sequence update.** The two references share their first 227 bases. The original index-based comparison used different upstream sequence layouts. A [later analysis](../exposure/README.md) examines fourteen identical target positions on the shared segment.

| Public input | All rows | Complete for 14 sites | Complete for every eligible position |
| --- | ---: | ---: | ---: |
| Reporter, deduplicated | 1,947,801 | 1,947,801 | 1,947,659 |
| Reporter, full | 5,577,533 | 5,577,533 | 5,577,388 |
| Control, deduplicated | 63,553 | 63,548 | 63,548 |
| Control, full | 278,707 | 278,702 | 278,702 |

Each analysis excludes a read if a required position has a missing call (`-1`). No filling of gaps. The reporter exclusions on the full grid arose at position 594. Deduplication in this study collapses identical amplicon patterns. It can downweight genuine biological repetitions. The full files can overweight amplification copies. The two versions measure sensitivity to counting on the **same samples**. A matrix row is the unit scored and cannot be assumed to be an independent cell.

### Which symbol means accessible?

The GEO [sample description](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10015228) calls 1 methylated. The upstream [matrix code](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/workflow/scripts/dSMF_footprints_clustering_py3.py#L194) uses 1 for a converted cytosine and the [plot code](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/workflow/scripts/common.py#L131) uses 0 for accessible. Conversion is expected at an unmethylated cytosine.

We [compared](polarity.py) the full matrices to paired CHG and CHH bedGraphs at the same positions. Columns five and six give methylated and unmethylated counts under the [MethylDackel convention](https://github.com/dpryan79/MethylDackel#usage).

| Assay | Library × position comparisons | Zeros equal methylated count | Ones equal methylated count | Mean absolute fraction error for zeros | For ones |
| --- | ---: | ---: | ---: | ---: | ---: |
| Reporter | 848 | 826 | 0 | 0.35 points | 25.65 points |
| Control | 736 | 624 | 0 | 0.17 points | 59.42 points |

Use **0 as a methylation mark consistent with accessibility and 1 as a protection proxy** in these files. Some counts differ between representations. We did not assume identical filtering. This check uses companion summaries of the same material. An absent mark still need not mean a bound protein. [Counts](methylation.csv.gz) · [Orientation audit](results/polarity.csv)

Our first pass used the GEO description. Reversing the symbols permutes the count bins, negates signed positions, and leaves products and mismatches invariant. With symmetric penalties the fixed ranking and log-loss results agree under either orientation. We corrected the direction for all biological descriptions, rechecked the summaries and report both types of consecutive run below.

## Held classification

At test dose `d` in replicate `r`, train on the other three doses in the other replicate. For cross-dose examples, test On at 2 against Off at 4 or 5, excluding **both** test doses from training. Give each training library equal total weight. Score each held group at weight one half and report an equal average over comparisons. Never split the rows of a library between training and test. The two replicates and the overlapping training sets limit the evidence. Read-level precision does not estimate variation across biological systems.

The [original analysis](run.py) uses all 14 motif edges, two per repeated block. The first pair is 274 and 295, repeated every 40 bases through 514 and 535. The promoter-side comparison uses all 11 eligible positions through 195. Only three fall in the [mapped promoter window](#locating-the-11-positions). The control comparison takes 14 evenly spaced indices among the eligible positions beyond 195, pairing them in order. The [compressed input](counts.csv.gz) stores one histogram per sample, counting mode and region. The first selected position is the high bit in the binary pattern, with 1 representing protection. Fitting on counts is exactly equivalent to weighting every complete row.

* Fit [logistic regression](model.py) by mean natural log loss plus half the squared coefficient norm times 0.001, excluding the intercept. Keep categories for the total protected count. Add centered signed site terms, the seven within-motif products, then the 84 across-motif products. Use the same terms for the control pseudo-sites. The 11-position block skips the local step and adds 55 pairs at once.
* Within each row subtract the mean signed site value before scaling the block by the inverse square root of its size. The mean of all distinct products is also a function of count. Subtract that mean from the within-motif terms and the across-motif mean from the other products, scaling blocks separately. This avoids giving a second weight to pure count effects. Pair terms are associations on log odds.
* AUROC is the probability of ranking a random held On row above a random held Off row with half credit for ties. Scores are rounded to 10 decimal places for ties. Balanced log loss is in bits per row. Higher AUROC and lower loss are better. The [decision rule](PLAN.md#fixed-design) requires both a 0.01 increase in AUROC and a 0.005 bit reduction in loss, plus consistency across replicates, doses, alternative penalties, counting modes and comparison with control DNA.
* Adding pairs gained 0.03319 AUROC and 0.01145 bits, improving both scores in all eight matched cases. The local-pair step alone gained just 0.00096 AUROC. Control DNA gained 0.00305 AUROC and **lost** 0.00452 bits. [Scores](results/held.csv) · [Sensitivity and summaries](results/summary.csv) · [Different doses](results/across_doses.csv)

## What the map measures

For each pair compute the difference in the fraction of rows with exactly one protected call, On minus Off. In each held comparison form a second allocation of the same pooled patterns to the groups. Maximize conditional label entropy while preserving the observed fraction protected at **every individual site in each group** and each group's **full count histogram**. This allows dependencies present in the pooled patterns. It does not assume sites are independent.

Constrained entropy maximization gives log odds that are the sum of a count-specific constant and individual site terms. This follows by differentiating binary entropy with one multiplier per constraint. The last site term is redundant given the count. Single-group count bins have forced labels. We fit the remaining moment equations to maximum absolute discrepancy below `1e-8`. The map subtracts this allocation's expected difference from the observed one, in percentage points. A positive edge means extra mismatches in the On-minus-Off comparison. Edges have no direction or temporal meaning.

[Pair contrasts](results/edges.csv) · [Pooled by distance](results/distance.csv) · [Map table](results/network.csv). The average residual for 19-base neighbors across adjacent motifs was +3.14 points. For 21-base neighbors within a motif it was +0.44. Pooling products by physical distance gave 58.55% AUROC. [Compact models](results/compact.csv) · [Geometry code](geometry.py)

### A mathematical check on extra information

For two fixed classifiers, logistic loss depends on the labels only through a linear term in the logit. The baseline's empirical loss is therefore identical under the true and constrained allocations. The paired classifier gained 0.01145 bits on observed data but lost 0.00845 bits on the constrained allocation. The difference of 0.01990 bits measures sensitivity to **how labels are arranged beyond the constraints**. It is not a new prediction score. [Decomposition](results/summary.csv)

A further [post hoc calculation](information.py) compares distributions on finite tables. Let `P` be the empirical probability of label and pattern with the two groups equally weighted. Let `Q` be the constrained allocation. Both have the same pooled pattern frequencies. Form `R` from `Q` by adding the paired model's logit minus the baseline logit to its conditional log odds. Keep each pattern's frequency unchanged. The additive model under `Q` has access to the held label summaries. Neither `Q` nor `R` is available at prediction time.

```text
mean under P of log₂(R / Q) = KL(P ‖ Q) − KL(P ‖ R) ≤ KL(P ‖ Q)
```

This follows by cancellation and nonnegativity of relative entropy. The fixed difference in learned log odds improved the fitted allocation by **0.01066 bits** on average for the 14 edges, positive in all eight same-dose comparisons. It lost 0.00394 bits on control DNA and 0.01010 bits across the four different-dose examples. The unadjusted held pair classifier itself failed to beat the additive model with access to held summaries on average. These [diagnostics](results/information.csv) bound a discrepancy in the empirical tables only. Finite samples inflate raw table divergence, especially in the smaller controls. They provide no lower confidence bound on true biological information or evidence of a physical interaction.

## How much does the choice of region matter?

All extensions below are exploratory and reuse the same eight paired samples. They were developed in stages, recorded in [FOLLOWUP.md](FOLLOWUP.md). There is only one reporter sequence, and all 16 libraries have batch label P002.

**Wider baselines.** Add the other 39 additive effects and the categorical total over all 53 positions to the motif baseline. Test the original motif products again. Then add seven local four-position categories using the two flanks and their nearest outer neighbors, plus a category for the longest protected run at eligible positions between 250 and 554. Measure inclusive span in bases and bin with lower edges 0, 1, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 240. Untested bases inside a run remain unknown. Add only between-motif products to the local model. Repeat with the longest marked run. [Implementation](wide.py) · [Deduplicated](results/wide_dedup.csv) · [Full](results/wide_full.csv)

| Baseline | Extra features | Before | After | Loss reduction in bits |
| --- | --- | ---: | ---: | ---: |
| All sites, motif and other positions scaled separately | Motif pairs | 63.46% | 63.75% | 0.00157 |
| Also local patterns and protected runs | Across-motif pairs | 63.80% | 63.98% | 0.00061 |
| Also local patterns and marked runs | Across-motif pairs | 63.71% | 63.92% | 0.00076 |
| All sites in one block | All pairs in one block | 63.28% | 64.32% | 0.00705 |

The last comparison uses categorical total and motif count terms, all 53 sites as one centered block, and all 1,378 product terms as another. The choice of scaling affects regularization. Compare changes **within** a row. Across rows the feature sets and their relative penalties change. Control DNA has 46 positions, 1,035 pairs, and 14 pseudo-sites for the extra count. Its mean AUROC went from 49.51% to 50.08% with a loss increase of 0.00292 bits. All sites and all pairs means every eligible site and pair within one amplicon. Higher-order interactions can remain invisible. [Implementation](allpairs.py) · [Deduplicated](results/all_pairs_dedup.csv) · [Full](results/all_pairs_full.csv)

**The DNA between motifs.** Of the 27 measurable positions from 274 through 535, 14 flank the seven motifs and 13 lie strictly between them. Check that none of the 13 falls inside a motif. Compare models that use one additional count scaled linearly to [−1,1] with those using only motif-edge features. The mean number of intervening accessibility marks was 8.87 in On samples versus 7.68 in Off. Restricting to rows with seven protected motif edges gave 9.30 versus 8.04. We kept the same complete 53-position rows throughout these comparisons, including for narrower models. [Implementation](gaps.py) · [Deduplicated](results/gaps_dedup.csv) · [Full](results/gaps_full.csv)

**Three counts per row.** Count accessible marks on the motif edges, in the intervening sequence, and at the 26 exterior positions combined. To isolate location, compare categorical effects of total and motif counts with and without a linear intervening count. The mean AUROC went from 59.92% to 62.01%. Allowing separate categorical effects of the three regional counts gave 62.59%. These are additive models of counts, without a parameter for every triple. On the control DNA use the original pseudo-sites and 13 evenly spaced indices from the remaining positions as a technical comparator. The geometry differs from the reporter. [Regional histograms](regions.csv.gz) store integer counts in edge, between, exterior order, with exterior changing fastest. [Implementation](regions.py) · [Every comparison](results/regions.csv)

## Scoring the same predictions four ways

We specified this [exploratory check](FOLLOWUP.md#final-transfer-check) after seeing the matched-count reversal. For each replicate reserve doses 2 and 4 together, then 2 and 5 together. Train on both other doses in the other replicate. Within each split score each held library **once**. Compare the scores in four ways, pairing each On dose with each Off dose. As a check, balanced log losses for the two cross-dose comparisons must sum to the losses for the two same-dose comparisons. Each class enters once on each side of that equality. There is no such constraint on ranks.

The reporter regions are all 53 positions, the 42 after position 195 and the first 11 through position 195. All three use the same rows, complete across 53 positions. Use the total count and centered position effects, then all pair products, as in the wider models. Include motif count categories where those positions exist. The control uses all 46 readable positions and its original 14 pseudo-sites. There are 64 comparisons per counting mode. These reuse samples, particularly the 2 ng/mL groups. The matched scores differ from the eight original scores because this check sets two doses aside together.

When On got less drug, the 53-position model with all pairs scored 1.026 bits per row after deduplication and 1.028 with all rows. A constant half probability scores one bit. Switching the dose assignment raised the rank from 52.3% to 75.4% after deduplication. The additive model on the first 11 positions ranked On higher 54.7% of the time when On got less drug and scored 0.993 bits. This was the only model that beat chance on both measures in all four comparisons under both ways of counting and beat the corresponding control averages. Adding pairs to this small block reduced average rank slightly in both modes. Its all-pair loss reached 1.0001 in one full-row test, just above the chosen cutoff. No pair extension cleared the two minimum gains in the low-On comparison. The rule is a practical screen with no claim of statistical significance.

[Model and splits](transfer.py) · [Independent checks](check_transfer.py) · [Deduplicated](results/transfer_dedup.csv) · [All rows](results/transfer_full.csv) · [Means](results/transfer_summary.csv) · [Decision](results/transfer_decision.csv)

## Locating the 11 positions

The table label `promoter` denotes the whole block through position 195. The lab's [window for checking nucleosome overlap](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/workflow/scripts/assign_promoter_state_from_model_new.py#L443) spans 136 to 195 in the [630-base reference frame](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/workflow/scripts/260717_fit_lattice_gas_ising_sketch.py#L196). The GEO sequence aligns uniquely over 600 of 600 bases at offset seven in the reverse complement of the [opJS45 example](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/example_files/opJS45.amplicon.fa) for the same seven-site reporter. The [ambiguous GpC at 130](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/workflow/scripts/fit_two_timescale_potency.py#L45) maps to 123. The approximate window therefore maps to 129–188. We use it as a reference interval. These assays do not independently define its functional boundary.

Three positions fall inside (152, 157, 183), seven below it (25, 34, 43, 75, 78, 90, 116) and one just above (191). We [specified the split](FOLLOWUP.md#which-part-of-the-11-position-block) after seeing the good result on the broad block. Projection of the 11-position histograms uses all rows complete on those 11, gaining 142 deduplicated and 145 full rows with a missing call at 594. Refit each subset using the same held libraries and penalty. We check all 16 original same-dose fits on 11 positions against the saved results. The boundary check includes 191 with the three. In the low-On comparison its additive model scored 52.2% after deduplication and 50.1% on all rows. The remaining seven positions scored 54.5% and 55.3%.

After comparing groups of unequal sizes we also fit the same count and position model to every trio among the eight outside the window. We averaged all 56 ranks and losses within each split. The outside average was better on both measures in every same-dose and low-On comparison in both counting modes. The trios overlap extensively. This controls the number of positions only. Position spacing, labeling efficiency and distance to other features can differ. The result is exploratory and does not localize a causal element.

[Code and optional reference verification](location.py) · [All regions and holdouts](results/location.csv) · [Size-matched comparison](results/location_triples.csv)

## How matching works

Within each library normalize row weights to one. Divide molecules into cells by the pair of counts (motif edges marked, all 53 sites marked). Give each cell the smaller of its On and Off probabilities. Their sum is the overlapping mass. Normalize those weights to sum to one and compare the mean number of intervening marks within the same count cells. A second check weights cells by the product of the probabilities. Conditional rank compares two rows **only within a cell**, with half credit for ties. It is a description of the two groups and is distinct from a model tested on all rows.

Average overlap was 80.0%. The conditional rank was 54.4%, or 55.2% using product weights. Within-dose differences in the mean intervening count ranged from +0.12 to +0.68 marks. At fixed total and motif-edge counts an extra intervening mark requires one fewer exterior mark. Conditioning can induce associations. The result describes a redistribution within these data. It cannot by itself identify the cause.

After seeing the change of direction across doses, repeat with a **single** set of cell weights for all 16 samples. Take the minimum over all libraries before normalizing. This retains 396 shared cells and 59.05% common mass for deduplicated reporter rows. Means using this common mix appear in [the figure](dose.svg) and [the table](results/standardized.csv). They differ slightly from the paired estimates because the weighting differs. The same directions hold with the full files. A comparison across doses also changes which cells pass the sort gate. Any biological account must distinguish exposure, population selection, marking efficiency and protein occupancy.

## Could the missing rows change the conclusion?

We added a conservative [finite-sample check](bounds.py) after the matched analysis. Put each incomplete reporter row back in any pattern, even allowing changes to the calls it already has. This permits arbitrary missingness among the deposited rows.

Let `eᵢ` be the excluded fraction of library `i`. Its completed distribution is a mixture of the observed one at weight `1−eᵢ` and an arbitrary distribution at weight `eᵢ`. Let `w` be the vector of minimum cell masses across libraries and `W` its sum. Each library's total positive and total negative mass changes are separately bounded by `eᵢ`. In any cell, an increase in the minimum cannot exceed the sum of the positive changes, and similarly for decreases. Thus either one-sided change in `w` sums to at most `Σeᵢ`.

After normalizing the weights, their total variation distance is at most `Σeᵢ/W`. To see this, bound the positive part if the new sum is larger, or the negative part if it is smaller. A mean difference between two groups lies in [−13, 13] within each cell, so this reweighting costs at most `26 × Σeᵢ/W` marks. The new total overlap is at least `(1−max eᵢ) × W`. Within each cell, multiplying the change in the conditional mean by the new minimum mass costs at most 13 times the added mass of that library. This also holds for a previously empty cell if its old mean is assigned any value from 0 through 13. Together an absolute error bound for libraries A and B is

```text
26 × min(1, Σeᵢ / W) + 13 × (e_A + e_B) / [(1 − max eᵢ) × W]
```

Across both counting modes and all doses the common-weight differences have lower bounds of at least +0.107 marks within dose and upper bounds below −0.246 for the four cross-dose comparisons per mode.

For fixed ranking functions the fraction of all On–Off comparisons where both rows were complete is `p = (1−e_A)(1−e_B)`. If the observed difference in AUROC is `g`, the completed difference lies in `p × g ± (1−p)` because each unscored comparison contributes between −1 and +1. All 16 same-dose all-pair gains across the two modes stay positive, even at their lower bounds. [Every bound](results/bounds.csv) · [Tests on enumerated completions](test_expression.py)

These are deterministic sensitivity bounds. They leave out training changes under refitting, measurement errors in recorded calls, unmeasurable DNA, molecules lost before deposition, and biological uncertainty.
