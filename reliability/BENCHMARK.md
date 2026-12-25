# What did the checks buy?

The [short report](REPORT.md) gives the main interpretation. [Methods](METHODS.md) defines the quantities and [files](FILES.md) maps each comparison to the saved results.

## The comparison sets

| Ledger item | Active | Background |
| --- | ---: | ---: |
| Original windows | 900 | 900 |
| Retained windows | 899 | 900 |
| Source rows | 135,083 | 128,572 |
| Repeated IDs within a window | 359 | 383 |
| Earlier retained window in the same file | 761 | 2,738 |
| IDs shared with the active file | — | 835 |
| Distinct retained read IDs | 133,907 | 124,616 |
| Listed or restored eligible cytosines, summed over windows | 76,435 | 61,572 |
| Restored as unknown from the reference sequence | 208 | 53 |
| Candidate coordinate pairs, 20–250 bases with an interior site | 1,623,278 | 865,374 |
| Candidate read × pair combinations | 247,086,065 | 121,111,828 |

One active window failed the DNA requirement. No local duplicates conflicted. The background comparison uses nonoverlapping regions and excludes every identifier from the active file. It remains a set from the same study. The demonstration set contains training and validation regions, with no model test chromosomes. No outcome on an edited molecule was observed.

[The primary plan](PLAN.md) was written before scoring. [Secondary controls](FOLLOWUP.md) followed inspection of active results, including the largest discrepancies. The original working history recorded both protocols and the active calculation before the background analysis. Its commit `6ae7233` belongs to that separate history. This public snapshot includes the [frozen checksums](freeze.sha256) so the analysis inputs and code can be checked. This is a local audit trail, without an independent registration. Later experiments are exploratory on both groups.

Each rate below is the mean of the within-region rates over regions with nonzero denominators unless labeled pooled. Counts are totals. A ratio of totals can differ from the displayed mean, especially for regions with many measurement sites. Parentheses or brackets identified as intervals are descriptive percentiles from 2,000 whole-region bootstrap resamples. Sites, pairs and reads from one window are never treated as independent replicate experiments. The bootstraps reuse one mask assignment and exclude uncertainty about the measurement process itself. Tables also give medians, pooled rates, equal-chromosome means and the range after leaving out one chromosome at a time.

## 1. Can we trust an individual proposed link?

The reference consists of two directly protected anchors and an observed accessible call beyond each, with the whole intervening local pattern recorded. Hiding marks according to a second read from the same region gives a fixed reference for checking errors. This selects well-sampled patterns. The proposal is our comparison of two directly observed long labels from the authors' caller on the masked row. A separation requires an observed zero between them. The authors did not propose all of the rules in this comparison.

There were 6,699,391 and 6,728,957 eligible read–pair cases. In 3,095,714 and 2,845,688, respectively, the masked result had no proposal. The table measures retention relative to the remaining 3,603,677 and 3,883,269 proposals. Wrong answers include losing the two-long classification as well as merging two recorded stretches. A coverage filter can leave some regions with no answer.

| Rule | Active retained | Active wrong among retained | Background retained | Background wrong among retained |
| --- | ---: | ---: | ---: | ---: |
| All proposals | 100% | 1.51% | 100% | 1.84% |
| At least 85% of the row measured | 41.74% | 1.06% | 48.92% | 1.25% |
| All positions between anchors measured | 64.28% | 0.31% | 64.26% | 0.39% |
| Same, or a known separator | 77.30% | 0.52% | 80.65% | 0.61% |
| Fully measured including outside flanks | 33.49% | 0 | 33.56% | 0 |
| Original claim also holds after all-zero fill | 65.73% | 0 | 67.78% | 0 |
| Two extreme fills or full exact check | 65.73% | 0 | 67.78% | 0 |

The shortcut retained 2,284,645 and 2,593,205 cases. Its agreement with the other guaranteed checks was verified row by row. The two-flank rule is more restrictive. The 95% resampling intervals for shortcut retention were 65.00–66.49% and 67.25–68.30%. There were 48,929 and 67,694 disagreements before filtering. Of those, 19,438 and 31,839 concealed an actual recorded break. The rest changed whether both labels were long. One or more disagreements appeared on 2,384 of 54,822 and 3,325 of 60,330 distinct read IDs with a proposal.

Of the rejected proposals, 1,270,103 of 1,319,032 and 1,222,370 of 1,290,064 were originally correct. **Deferred means ambiguous.** These rows could be disproportionately important to a frequency estimate. On the original unmasked data the shortcut certifies 67.58% and 70.42% of proposed links by region. Their actual error rate is unknown.

## 2. How well do population ranges work?

The target is the fraction sharing one stretch **among rows on which both anchor labels are long**. The sampled rows contributing to the denominator may change with the fill. In the masking challenges we used pairs with at least 20 original reference rows and 10 original double-long rows. The same original rows enter every method, even if the mask hides an endpoint. See [how the bounds work](METHODS.md) for the important difference between an unavailable group and a fraction equal to zero.

| Primary donor test | Active | Background |
| --- | ---: | ---: |
| Qualifying pairs | 38,892 across 783 regions | 51,979 across 845 regions |
| Original fraction missed by the two whole-table fills | 9.32% | 12.86% |
| Original fraction missed if each row can choose either extreme | 4.62% | 5.69% |
| Missed by the sharp interval | 0 | 0 |
| Mean width of the sharp interval, percentage points | 33.96 | 31.53 |
| Gain in width over ordered-category rule, points | 14.78 | 15.28 |
| Gain over the stronger possible-separator rule, points | 8.46 [8.20, 8.73] | 8.41 [8.18, 8.65] |
| Additional definite majorities versus the stronger rule | 17.90% [16.74, 19.09] | 15.71% [14.87, 16.58] |

The pilot standard of five points of narrower width or 5% additional majorities in both panels was met. These are **gains in logical resolution**. The stronger rule would allow a break where there is an interior missing value, even if either resulting stretch would be too short. The exact calculation checks room for two long runs. Both conservative comparators have zero reference misses by construction. There is no advantage in scientific accuracy established by beating an invalid interval. In the primary challenge 4,584 and 8,664 original fractions were outside the naive two-fill ranges. Even a mix of the two extreme outcomes per row missed 1,947 and 3,603. Those counts refer to different kinds of approximations.

Run `python3 reliability/inspect_case.py --all` to see all 20 reference rows in the example at 704 and 797 on chromosome 12. The recorded answer was 14/19. The two fills both gave 100%, once with 4 qualifying rows and once with 19. The full range was 30.8–100%. We picked a large discrepancy deliberately. All five original separate cases lost both endpoints.

### How much does missingness severity matter?

| Target | Active mean width | Background mean width | Active gain over possible separator | Background gain | More majorities, active / background |
| --- | ---: | ---: | ---: | ---: | ---: |
| Donor challenge, all eligible rows | 33.96 | 31.53 | 8.46 | 8.41 | 17.90% / 15.71% |
| Both endpoints still protected and observed | 2.50 | 3.14 | 10.28 | 9.82 | 1.05% / 1.00% |
| As above, donor retains at least half its sites | 2.56 | 3.16 | 10.15 | 9.94 | 1.10% / 1.11% |
| Original data, all reads | 61.86 | 54.51 | 3.29 | 3.59 | 5.11% / 6.04% |
| Original data, only directly protected endpoints | 17.37 | 17.33 | 5.10 | 4.06 | 3.82% / 3.34% |

Widths and gains are in percentage points. Row restrictions change the target. They are not interventions that improve the precision for the original cohort. The lighter donor test left just 6,341 and 9,031 qualifying pairs. The original-data comparisons require at least 20 rows and 10 **forced** double-long labels. Natural gaps have no hidden reference answer. For native pairs 140–250 bases apart, improvements in majority resolution fell to 0.08% and 0.10%. Gains were concentrated among closer anchors. Leaving out one chromosome at a time kept the main gain between 8.23 and 8.55 points across both groups, up to rounding.

### The original estimate is worth keeping

On identical eligible pairs with both estimates defined, average absolute error in percentage points was

| Estimate | Active donor | Background donor | Active context | Background context |
| --- | ---: | ---: | ---: | ---: |
| Assume all joined | 4.36 | 6.55 | 4.82 | 6.74 |
| Proposed fraction using the authors' labels | 1.12 | 1.59 | 0.27 | 0.31 |
| Keep only guaranteed proposals | 1.45 | 2.06 | 4.55 | 6.00 |
| Midpoint of conservative interval | 19.57 | 17.64 | 2.18 | 2.84 |
| Midpoint of sharp interval | 15.36 | 13.46 | 2.18 | 2.84 |

In the donor challenge the paired error increase for guaranteed-only estimates was 0.324 [0.270, 0.384] and 0.475 [0.417, 0.533] points. A positive sign remained after leaving out each chromosome. On the narrower subset where the reference contains any separated case, mean errors went from 4.41 to 6.01 and 4.33 to 5.95. This subset requires knowing the reference and cannot be used to pick targets. The full reference samples heavily favor joins. A strict majority was joined on 96.88% and 95.53% of evaluable pairs by region. Reproducing an above-half majority alone is therefore a weak biological achievement.

The context challenge hides HCG observations on the original grid and keeps anchors with upstream G. It had 24,661 and 37,461 eligible pairs. Only 15,118 and 27,254 had both point estimates defined. In 38.23% and 23.41% of pairs by region the all-zero fill alone left no qualifying rows. Always report this attrition alongside errors.

## 3. Does a majority recur on fresh rows?

From the native incomplete table select one pair per region using half the rows, requiring that only the exact check over the stronger conservative comparator certifies an above-half majority. Apply the same eligibility cutoff to that pair on the remaining rows.

| Result | Active | Background |
| --- | ---: | ---: |
| Regions selected | 885 | 887 |
| Too few qualifying second-half rows | 47 | 47 |
| Eligible on the second half | 838 | 840 |
| Repeated majority | 828 | 825 |
| Of those, still required the exact calculation | 501 | 439 |
| Range includes a tie | 10 | 15 |
| Strict reversal | 0 | 0 |

At 60, 70 and 80 bases, 684 and 703 originally repeated decisions remained eligible and joined at all three thresholds. Of the original 828 and 825 repeats, 665 and 666 had room for a completely unseen 15-base stretch. Only 125 and 132 both passed all three sizes **and** had no such gap. The gap test is geometric. A short maximum gap cannot prove a physical footprint exists. Selection most often chose pairs closer than 70 bases. The two halves share a site layout, cell system and experimental pipeline. This result supports reproducibility of a grid calculation, without independent molecular validation.

## 4. What if the assay provides fewer positions?

The remaining analyses followed examination of both groups. They are exploratory. Delete HCG columns and use the positions with an upstream G, including GCG, as the new list. Score the sparse list on the recorded, locally complete reference using the same endpoint coordinates. The sparse result can be perfectly correct on its own grid and disagree with what was visible on the original grid.

| Source of disagreement | Active | Background |
| --- | ---: | ---: |
| Guaranteed sparse proposals | 3,634,062 | 4,341,954 |
| Any disagreement with the original | 43,339 | 52,782 |
| Lost the only remaining evidence of an internal break | 14,850 | 23,069 |
| Disagreement rate, averaged by region | 1.39% | 1.42% |
| Disagreement rate with equal-sized random site removal | 2.92% | 2.93% |
| Fraction of sparse guarantees also forced on the restored list | 33.99% | 46.27% |
| Sparse proportion interval excludes the original fraction | 1,465/24,661 | 2,638/37,461 |
| Strict majority opposite to the original direction | 28/24,661 | 71/37,461 |

Reintroducing the omitted coordinates as unknown on the full list covered every original reference fraction. It reduced the number of claims we could guarantee. This is an oracle comparison. Coordinates of unassayable DNA are not generally equivalent to missing assay calls. Deleting columns changes the midpoint boundaries around remaining marks and the available information about separators. It does not re-create a different chemical assay.

For pairs whose largest gap was below 15 bases, regional disagreement averaged 0.51% and 0.41%. For 60 bases or more it was 3.86% and 4.13%. Longer intervals also tend to have longer gaps. A more controlled comparison follows.

### Removing one reading from an otherwise identical pattern

Retain locally complete cases with two long endpoints, at least two measured positions inside, and a difference of at least 15 bases between the largest gaps resulting from the two candidate omissions. Choose the omissions using coordinates alone. The two outcomes in a pair concern the same read and identical endpoints. A recorded separation disappears if and only if we delete its sole internal zero.

| Outcome of losing one site | Active | Background |
| --- | ---: | ---: |
| Eligible original double-long occurrences | 1,314,301 | 1,909,412 |
| Of those, originally separate | 685,792 | 1,105,653 |
| Erased by wide-gap deletion | 80,654 | 131,316 |
| Erased by narrow-gap deletion | 5,499 | 10,502 |
| Regional mean difference among separated cases, points | 10.78 [9.83, 11.77] | 11.99 [11.26, 12.73] |
| Difference over **all** eligible double-long cases, points | 5.11 | 6.55 |
| Difference among separations, each read weighted equally within its region | 7.77 | 9.17 |
| Difference among separations, one random qualifying pair per read | 7.64 | 9.18 |
| Difference with protected anchors and any raw separator, no long rule or outside flanks | 10.75 | 11.65 |

The two deletion choices were also matched on upstream-G status and the number of positions to the nearer endpoint. The gap contrast remained on the resulting 67,503 and 119,581 separated cases, with regional differences of 16.20 and 17.28 points. An additional control required that relocating a sole accessible site to **either** candidate location would retain both long labels. This is a more selected denominator. Among those cases where one of those two deletions erased the separation, the wide-gap site accounted for 83.9% and 85.0% by region before matching. The geometry of the long threshold alone is insufficient to explain the contrast.

A simple alternative explanation is local sampling. Restrict attention to fully recorded interiors with protected endpoints, no size rule and a single accessible mark at one of the two candidate sites. The conditional observed shares at the wider-gap choice were 85.3% and 86.3%. Weighting each potential site by the **sum** of the distances to its immediate measured neighbors predicts 81.1% and 80.9%. Weighting by their **product**, equivalent to counting contiguous open intervals covering just that site, predicts 93.4% and 93.2%. These are illustrations of spacing effects. Neither is a model of biochemical binding. In background regions, mean squared prediction error was 0.108 for the sum rule, 0.111 for the product and 0.119 for a constant set from active regions. Do not interpret the remaining difference as protein-specific information. This is a selected observational comparison, with strong sharing of molecules and reference sequence.

## 5. How many distinct breaks depend on one reading?

Instead of enumerating every spanning pair, count each intervening run of accessible marks once. See [boundary definition](BOUNDARIES.md). No endpoint-distance filter is used here. There were 16,352 and 23,498 distinct read IDs with a fully bracketed break. Among these, 4,658 and 7,820 had at least one single-mark break. That is a per-read count. The following percentages use break counts.

| Long threshold | Active pooled | Background pooled | Mean of regions, active / background |
| --- | ---: | ---: | ---: |
| 60 bp | 5,299/21,328 | 8,958/32,321 | 22.90% / 26.97% |
| 70 bp | 4,954/20,289 | 8,547/31,207 | 22.21% / 26.65% |
| 80 bp | 4,665/19,206 | 8,154/29,835 | 22.17% / 26.59% |
| 70 bp and ≥2 marks in each long stretch | 4,873/20,005 | 8,358/30,662 | 22.23% / 26.80% |

At 70 bp, the regional intervals are 21.14–23.21% and 25.84–27.50%. Each qualifying single mark can be the sole separator in many pairs. The 4,954 and 8,547 breaks generated 352,503 and 584,612 such pair occurrences. These are counts on the same molecules. One view of the experiment should not be used to confirm the other.

### The selection problem

Keep the whole row consistent in a completion and combine the possible count pairs across all reads before taking a fraction. This is a **pooled** ratio. It is compared with the pooled observed break count for exactly the same rows. The numerators and denominators can both change.

| Rows included | Active rows | Active observed | Active possible | Background rows | Background observed | Background possible |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All | 133,907 | 24.4% | 2.5–89.6% | 124,616 | 27.4% | 4.8–83.9% |
| At least 3 recorded marks | 119,234 | 24.4% | 3.4–84.2% | 110,869 | 27.4% | 6.5–76.3% |
| At least 85% recorded | 72,626 | 24.1% | 7.5–53.9% | 75,694 | 27.2% | 10.8–55.2% |
| At least 95% recorded | 15,269 | 21.9% | 12.7–33.5% | 17,869 | 25.5% | 16.9–37.0% |
| Completely recorded rows | 933 | 23.9% | 23.9% | 1,312 | 28.8% | 28.8% |
| Already have a fully bracketed break | 16,352 | 24.4% | 14.4–40.6% | 23,498 | 27.4% | 16.8–42.0% |

The pooled observed share describes complete **segments** even when the rest of a molecule has gaps. The possible share includes every bracketed separation in a completed table. Filling all unknowns identically gives the misleadingly narrow 23.1% and 27.1% for the whole active table. Mixed completions can attain 10,390 single and 406,383 other breaks at one extreme, or 343,314 single and 39,784 other breaks at the other. The unrestricted range is very wide. Separately optimizing the two counts and combining their extremes conservatively would give 2.48–89.81%. The extra cost of coherent optimization offers little practical improvement for that particular target. No completion model changes the fact that DNA between measured positions is unresolved.

## 6. The saved perturbations

For every selected edit use the same 128 original and 128 edited model draws as the earlier test. Mask a single listed **non-anchor** coordinate across both sets. The assay positions themselves were held fixed in this simulation archive. This experiment measures the importance of a readout position, independently of the identity of the changed nucleotide.

| Previously selected comparisons | Single edit | Two edits |
| --- | ---: | ---: |
| Number of selected comparisons | 23 | 9 |
| At least one inside position can erase the sign | 23 | 9 |
| At least one outside position can erase unconditional certification | 21 | 9 |
| At least one position can empty a qualifying group | 4 | 1 |
| Direction changed on deleting a column and recomputing | 0 | 0 |
| Minimum unknown marks at the most vulnerable site to permit a tie or reversal | 4–35 | 4–35 |

Of 2,124 non-anchor position tests, 282 did not certify a direction under arbitrary imputation. These comprised 189 interior and 93 flanking tests. A missing flank can change which draws qualify as double-long. Across all 32 comparisons we reconstructed a minimum-cost completion and reran the upstream caller. Seven chosen witnesses gave a tie and 25 reversed the direction. Under uniform loss of exactly the minimum number at each selected site, the fraction of subsets permitting a tie or reversal was below 0.001% for every comparison. That statement is conditional on the chosen loss count. It says nothing about the chance under a particular experiment with correlated missingness, or a larger number of lost marks.

The original multiple-comparison check, the measurement checks and a biological replication answer distinct questions. An edited measurement would be needed to validate the biological prediction.

**Why failure at an interior position is unsurprising.** If a column strictly between the anchors is entirely unknown, assigning zero there on every row prevents any uninterrupted joined run. Either the numerator can be made zero, or the double-long group can vanish. If applied to both samples, this rules out an unconditional guarantee of a strict difference under every fill. In the data, even conditioning on positive denominators, all 189 interior tests allowed a tie or reversal. Of those, 11 also allowed an empty group. It is the loss budget and its rarity under a specified masking model that make the comparison informative, rather than the bare existence of a failing column.

## 7. Would a typical amount of missing data allow a different answer?

This [follow-up](SITE_LOSS.md) changes the question. The chance of picking exactly the minimum number of adverse marks says little about a mask that hides many more. For every earlier comparison we measured the missing fraction at each non-anchor site among original mouse reads with recorded calls at both anchors. Each of the 256 model readings in that column then had that probability of being hidden independently. No other column was masked. We counted how often **some possible filling** could yield a tie or reversal with both fractions defined. The probabilities below apply to that scenario, without sampling plausible underlying biology.

The 32 selected links use 21 distinct anchor pairs in 14 regions. All 14 coordinate vectors agree with the active mouse grid. The primary denominators range from 69 to 151 original reads. The site giving the highest probability coincided with the earliest site attaining the minimum loss count in eight comparisons. In another 15 it differed but had the same minimum count. In nine the chosen maximum required a strictly larger minimum count. All nine of those maxima were below 0.12%. Most coordinate changes are therefore ties in the count or small in practical terms.

| Loss rate chosen separately at each position | Links with a maximum of at least 10% | Highest such probability |
| --- | ---: | ---: |
| Original reads with both anchor calls | 2 of 32 | 15.8% |
| All original reads | 14 of 32 | 98.6% |
| Fixed 10% | 0 of 32 | 7.2% |
| Fixed 25% | 12 of 32 | 72.0% |

The 10% comparison line is a descriptive reference point. The probabilities are maxima for **one column at a time** across each link's tested sites. Rates estimated on all reads include rows with missing anchors and can be a poor match to a scenario where every other column is observed. The first row conditions on both endpoints but still allows other gaps in the measured molecules. Neither set of rates is known for an edited sample. Dependence among missing marks, different allele-specific rates and sampling uncertainty in those rates are not captured. Use this variation as a warning against treating a single loss model as truth.

For R06 G1299T, 117 of 191 original reads included both anchor calls. Positions 1178 and 1253 each needed a minimum of four unknown model readings. Recorded missing counts were 8 and 18 of 117. Under the primary rule the chances of losing a guaranteed direction were 0.88% and 12.68%, respectively. Using all 191 rows moved the maximum to 1210 and raised it to 75.1%. An unresolved sign under these masks is a statement about available information. It does not say the model's sign is wrong or establish the effect of this DNA change.

[Per-position rates](results/loss_sites.csv.gz) · [Comparison summaries](results/loss_links.csv)
