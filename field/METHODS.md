# Screening from a small sample of real molecules

[Results](README.md) · [Reproduction](DATA.md) · [Primary plan](PLAN.md) · [Location plan](FOLLOWUP.md)

The primary question, local tests, neighborhood check and chemistry comparison were recorded in sequence. These are local research records. They were not externally preregistered. Only the first question was fixed before scoring this additional set of chromosomes. The follow-ups reuse data. They cannot rescue an inconclusive primary comparison.

## Select and split

The original [assembly and filtering protocol](../fiber/SELECTION.md) selects isolated heterozygous substitutions close to a pooled FIRE peak midpoint. Use all qualifying windows on the 18 autosomes left after excluding 1, 3, 6 and 20. The genomic material comes from one GM12878 study. Choosing windows around pooled peaks can favor regions with more signal or easier measurements.

At least 20 aligned, version-matched reads per allele and 95% concordance of the two allele groups with their assigned haplotype tags are needed to pass the original panel checks. For the ranking study, require at least 16 such reads in each version by orientation combination. Exclude every position within 32 bases of the variant, including the endpoints. No DNA letter at the varied position enters the outcome.

Within each of the four combinations, order by a digest of molecule ID. Use the first eight as pilot reads. The remainder form the check sample. The 236 included regions contribute 7,552 pilot and 20,893 check molecules. No molecule entered two regions or both sets. We preserve the two alignment orientations separately for the checks. They share a culture, sequencing study and locus.

Rank on positions called on all pilot molecules. For the primary outcome use the subset also called on every check molecule. Require 64 positions at both stages. The median numbers of pilot and check sites were 453 and 427.5 in the 78 regions on both lists and 558 and 518.5 in the 142 on neither list. Their median fractions of missing readings were 0.100% and 0.128% respectively. Complete-site selection still changes the sampled positions. Bigger samples get more opportunities to exclude a site.

## Rank regions and evaluate other molecules

Rank by the average of absolute pilot changes at sites or by the average absolute change in agreement over distinct pairs. Agreement equals one whenever the two marks on the same molecule match. One version can increase both individual rates and agreement without any change in dependence. Give each region equal weight. Use the upper 287/790 fraction, rounded up. The reference for uniformly random shortlists is the full-panel average.

For a pair of positions let `dF` and `dR` be the differences in agreement frequency, alternative minus reference, on forward and reverse check rows. Average `dF × dR` over pairs, then average over regions on a list. For independent orientation samples the expectation is the product of the two population differences. When those differences are equal it estimates a squared difference without the positive noise term from squaring one noisy estimate. Negative products stay negative. Calling this a squared effect requires the equal-effect assumption.

Two independent computations agree. One counts matching states using a matrix of signs. The other pairs whole rows across orientations. With `p` sites, and `m` identical calls on two such rows, the sum of products of the pair signs is `((2m − p)² − p) / 2`. This follows by expanding the square of the sum of the `p` single-site sign products. Combine the four signed version contrasts and divide by four to convert sign products back to agreement frequencies.

| Contrast | Observed difference | Descriptive 95% interval | Range dropping one chromosome |
| --- | ---: | ---: | ---: |
| Pair list minus site list | −1.21 | −3.68 to +1.53 | −1.79 to +0.46 |
| Site list minus uniform | +7.66 | −1.39 to +22.00 | +1.07 to +8.64 |
| Pair list minus uniform | +6.45 | −2.35 to +20.97 | −0.19 to +7.94 |

Units are squared percentage points. Multiply the [raw fractional products](results/contrasts.csv) by 10,000. The means were 12.62 on the pair list, 13.83 on the site list and 6.17 on the full panel. The 10,000 paired bootstrap draws resample **chromosomes** and rerank in each draw. There are only 18 independent resampling units under that model. A deletion range and a bootstrap answer different questions. The observed contrast is sensitive to how often large contributors enter a resample. For example, 14-11 and 14-08 had the largest scores, 443.5 and 331.7. Dropping just the first reduced the site list mean to 8.77.

The [secondary outcomes](results/contrasts.csv) are the site-frequency analogue, the change in excess agreement and the result using pairs at least 64 bases apart. Excess agreement uses twice the sample covariance with the finite-sample correction. The [sensitivity table](results/sensitivity.csv) also uses different budgets and the opposite end of the molecule sort order for the pilot. The choice of budget can reverse the direction of the comparison.

## Three pilot nominations

Choose only from positions complete in the pilot, in ascending coordinate order.

1. Choose the largest absolute change in protection. Test the frequency of protection.
2. Choose the largest absolute change in agreement. Test the frequency of agreement.
3. Choose the largest value of `|change in agreement| − |change at the first site| − |change at the second site|`. Prefer larger absolute agreement change for a tie, then ascending coordinates. Test a shared odds ratio across versions while allowing the two individual protection rates to differ.

An early implementation of the third rule inherited an additional tie preference for a smaller maximum endpoint change. It affected 16 of the 236 choices. We removed that preference to match the recorded [rule](FOLLOWUP.md) and recomputed all tables. Neither implementation gave a corrected association hit. Only the specified rule enters these results.

### Why subtract the changes in the two site frequencies?

At fixed odds ratio, changing one site frequency by `h` can change the agreement probability by at most `|h|`, holding the other site fixed. To see this, write `a,b` for the two protection frequencies and `q` for the double-protected fraction. The odds ratio is `q(1 − a − b + q) / ((a − q)(b − q))`. It increases with `q` in the interior. Increasing `a` while holding `q` fixed decreases the ratio. Consequently `q` must increase or stay fixed. Applying the same observation after complementing the second mark, whose odds ratio is the reciprocal, shows that `a − q` must also increase or stay fixed. Thus `q` can increase by at most the increase in `a`. Equivalently, implicit differentiation gives

```text
dq/da = (1 / p00 + 1 / p10) / (1 / p00 + 1 / p10 + 1 / p01 + 1 / p11)
```

Here `p10 = a − q` and `p11 = q`. This derivative lies between zero and one. Agreement is `1 − a − b + 2q`, so its slope lies between −1 and +1. Change each margin in turn and use the triangle inequality. Boundary cases follow by continuity where the ratio is defined by a limit.

A positive population surplus would be incompatible with a fixed odds ratio in this binary model. The converse fails. A change of odds ratio may give a nonpositive surplus. Noisy sample estimates selected over many pairs can easily show positive surplus under the null. The surplus selects a pair for testing. It does not certify it.

### Conditional tests

In each orientation use only held rows with the required calls. For the first two questions condition on the number of successes pooled over versions and each version's depth. Under equality the alternative count is hypergeometric. For the third condition on both site totals separately in each version and on the pooled number of double-protected molecules. The common odds ratio cancels from the conditional law. All compatible tables have weights proportional to their number of molecular arrangements. For fixed margins a larger alternative double-positive count means greater agreement and a higher alternative odds ratio.

Add the counts across orientations by convolving the two exact integer laws. Use a one-sided tail in the direction fixed by the pilot. A zero prediction does not select a direction. Correct local results by multiplying by 708, including tests for which the observed margins could never give a small enough tail. We also calculate the probability of exceeding the conditional mean strictly. Convolve those binary win indicators across regions for the panel diagnostic. The panel correction uses three questions. [Independent enumeration](recount.py) checks all local tail probabilities, attainable minima, win counts and panel tails.

| Question | Local tests with a reachable threshold | Passed | Direction wins | Expected | Unadjusted panel p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Protection at one site | 213 | 3 | 125 | 118.64 | 0.221 |
| Pair agreement | 232 | 0 | 122 | 117.11 | 0.283 |
| Pair association | 73 | 0 | 114 | 114.58 | 0.559 |

No global result passed. [Leaving out chromosomes or the largest contributor](results/omit_location.csv) did not change that decision. The panel law assumes independent regions. The individual tests assume independent molecules, correct labels, and exchangeability within each orientation under the corresponding null, conditional on the required calls. Technical artifacts or haplotype effects may violate these assumptions.

### The smallest held p-value for each question

These are examples selected after testing. A site lists accessible and protected counts. Pairs list accessible/accessible, accessible/protected, protected/accessible, protected/protected in that order. Coordinates are relative to the natural variant. All four columns refer to separate check rows.

| Question and region | Position(s) | Forward reference | Forward alternative | Reverse reference | Reverse alternative | Adjusted p |
| --- | --- | --- | --- | --- | --- | ---: |
| Site 14-11 | +43 | 10, 0 | 1, 13 | 12, 9 | 1, 16 | 0.000014 |
| Agreement 14-08 | −69, +171 | 0, 6, 0, 3 | 0, 1, 0, 7 | 2, 15, 0, 1 | 0, 4, 0, 10 | 0.110 |
| Association 13-07 | −275, +34 | 6, 1, 7, 9 | 5, 4, 6, 6 | 4, 0, 3, 10 | 4, 4, 10, 6 | 1.000 |

## Follow-up checks

[Technical filters](results/quality.csv) did not reverse the three site contrasts. Requiring MAPQ at least 60 yielded the same counts. Requiring all nearby target positions within 32 bases of the selected site to be called, outside the original guard, changed only 7-14, to 42/50 versus 21/47. Adding previously excluded spanning reads with a recognizable version changed only 14-08, to 5/29 versus 17/22. No pilot molecules were added.

For the [neighborhood extension](CONTEXT.md), use the count of protected neighboring sites on each held molecule. To enumerate the conditional null, multiply a polynomial `(1 + y x^k)` per row with count `k`. The coefficient at `y^m x^j` counts choices of `m` alternative rows with `j` total protected calls. Working with integer coefficients keeps entire molecules together. Do this separately per orientation and convolve the two laws. Under the exploratory four-question correction, 14-11 and 14-08 passed, with adjusted p-values 0.000000045 and 0.00124. The remaining 233 regions after excluding all three motivating examples gave 114 directional wins versus 116.32 expected. The panel p-value was 0.644. This extension provides supporting context within a sample and cannot count as replication.

The [opportunity test](OPPORTUNITY.md) uses all 258 regions passing the initial filters. The 24 substitutions with neither version targetable had mean spatial agreement 3.23 squared percentage points across orientations. The difference versus the other 234 was −2.02 with a 95% region bootstrap interval of −10.75 to +7.62. Positive spatial agreement in the 231 one-target regions (adjusted p = 0.00015) does not demonstrate a difference between classes. The two-target class had only three regions. Opportunity is inseparable from substitution class here.
