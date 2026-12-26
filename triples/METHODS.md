# Three-position forecasts and checks

[Overview](README.md) · [Measured comparison](PLAN.md) · [Edit comparison](CHANGES.md) · [Additional rows](RESERVE.md) · [Inputs and exclusions](../hidden/DATA.md) · [Reproduce](../docs/reproduce.md#three-position-patterns)

There are two experiments. The **measured comparison** asks whether information from the predicted joint distribution helps forecast an arrangement on real, original mouse molecules. The **edit comparison** asks whether that kind of predicted change repeats in other batches of model draws. The second has no measured mutation outcomes. Earlier investigations used the same archive. The three linked plans record the corresponding choices before each calculation. This is retrospective work.

## What one more number tells us

Use 1 for a protected call, 0 for accessible, and `x` for unknown. These describe the assay readout. The data cannot identify a protein by themselves.

For three positions let $n_s$ count the eight complete words $s$. Denote the two lists by

$$
A=(000,011,101,110),\qquad B=(001,010,100,111).
$$

A word in $A$ has an even number of ones. A word in $B$ has an odd number. Each list has every possible combination at each pair exactly once. Conversely, fix the first two columns to `00, 01, 10, 11`. To get each combination once at the other two pairs, the last column has to alternate along every side of this two-by-two square. Only the two lists above work, up to permuting rows.

For **any** counts at these three positions, subtract two histograms that agree at every pair. The differences at two words differing in one bit must sum to zero, because the two fixed bits have the same count. Thus the entire difference is determined by $d$, the increase in $n_{111}$. Add $d$ at each word of $B$ and subtract it at each word of $A$. Nonnegativity gives the exact integer range

$$
-\min_{s\in B}n_s \le d \le \min_{s\in A}n_s.
$$

Every integer in the range gives a valid local histogram. All four group denominators for each choice of response stay fixed. Within a group the numerator moves by $d$ or by $-d$. This is why the viewer changes all four groups together. Positions outside the triple can further restrict the range. The [separate window exercise](../quartets/METHODS.md) verifies specific moves against **all** pairs and the locations of missing calls.

### Unknown calls on measured molecules

The output keeps the 27 counts in `{0,1,x}³`. For one group, some rows have both grouping positions known and match. Others are compatible and could join or stay out. All other rows are excluded from this group. For the lowest possible response fraction, set every missing response among the fixed members to zero, add every optional member that can have a zero, and leave the rest out. For the highest fraction exchange zero and one. Each operation moves the fraction in the requested direction or leaves it unchanged. This proves sharpness for a single group, allowing arbitrary completions. Require a nonempty group. If only optional positives are possible its rate is one, with the symmetric rule for only negatives. A group that cannot exist has no rate. Separate endpoints need not be jointly attainable. The ranges concern missing calls alone and make no correction for misclassification.

## Measured comparison

**Inventory.** The [unaltered grid](../pairing/PLAN.md) has 15,244,690 triples in 110 regions. W is the primary panel of 100 regions, 8,136 positions and 18,446 recorded molecules. R adds 10 regions with common seeds across regions. Use 192 original draws per region except in R00 and R01, where the first 48 used a different numerical path and are excluded. The 100 W regions come from two validation chromosomes with 60 and 40 regions. These are held out from our own fits in opposite directions. The checkpoint, evaluation windows and DNA versions already existed.

Of 10,048,005 W triples with both gaps at least 50 bases, 10,010,975 have at least 20 measured rows with all three calls. Of those, 9,620,675 have at least one eligible four-row set. Short gaps form a separate analysis. [Inventory](results/inventory.csv)

**Target.** Count the four-row sets of type A and B by $E=\prod_{s\in A}n_s$ and $O=\prod_{s\in B}n_s$. All four words are distinct. Choosing one molecule from each cell counts each eligible unordered set exactly once. The target frequency is $O/(E+O)$. For a forecast $p$, score the sum $E p^2+O(1-p)^2$. Divide the sum across triples by the total eligible sets in that window. Average windows equally. This is squared probability error on the selected sets. There is extensive reuse of the same measured rows. Neither the number of sets nor the number of triples measures independent sample size.

**One extra predictor.** In the predictions, condition on all three pair tables of a triple. For complete independent draws with positive word probabilities $q_s$, the multinomial probability of an allowed table is proportional to

$$
\frac{\theta^d}{\prod_s n_s(d)!},\qquad
\theta=\frac{\prod_{s\in B}q_s}{\prod_{s\in A}q_s}.
$$

This follows by factoring out the common product at $d=0$. Single-site and pair terms cancel from the log of this ratio. Under a log-linear model with no three-way term, $\theta=1$. The ratio of consecutive weights is the product of the four current even counts divided by the product of the next four odd counts. We use this finite conditional distribution to standardize the **predicted** count at 111 by subtracting its conditional mean and dividing by its conditional standard deviation. If the margins force the count, use zero. This is a predictive feature. No fit of the measured outcomes is involved in computing it.

**Reference forecasts.** The [feature construction](features.py) supplies 73 columns determined by positions and predicted site and pair counts. They include gap lengths, products of site rates, pair correlations, conditional moments determined by the pairs and summaries of how the three positions each pair with the rest of the window. A narrower local comparison omits the pair profile features. No measured feature enters the forecast. The main fit adds just the standardized score. The `raw` shortcut uses the predicted $O/(E+O)$ directly after adding 0.5 in each cell. The `smooth` comparison adds that value to the regression instead.

Weighted ridge uses training centers and scales, an unpenalized intercept and a 0.001 penalty on standardized slopes. Clip probability forecasts to [0,1]. The alternative histogram tree fit uses depth 4, 100 iterations, learning rate 0.07, no early stopping and 1,024 weighted training triples per W window sampled with replacement. Both tree fits use the same rows. They score the full primary grid. Train on the other W chromosome for each held chromosome. Fits remain fixed for sensitivity analyses and resampling. Short gaps have a separate linear fit. [Linear coefficients](results/slopes.csv) · [Linear comparison](results/summary.csv) · [Tree comparison](results/trees.csv)

| W comparison | Reference error | With score | Improvement | Descriptive 95% interval for improvement | Regions improved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Linear | 0.244726 | 0.243990 | 0.000736 | 0.000578 to 0.000907 | 82/100 |
| Trees | 0.244686 | 0.244296 | 0.000390 | 0.000126 to 0.000664 | 59/100 |

Both comparisons meet the [planned criterion](PLAN.md). The tree gain differs substantially between chromosomes (0.000610 and 0.000060). Equal triple weights give a 0.124% relative linear gain. Requiring recorded calls outside both ends gives 0.326%. Requiring all four rows to have similar protection on the remaining molecule gives 0.162%. The latter uses five fixed bins of width 0.2 and at least ten other calls. These restrictions change the contributing population. Short gaps yield 0.730%. In R the main interval crosses zero and equal triple weights reverse the sign. Compare the [per-region errors](results/windows.csv) and [tree errors](results/tree_windows.csv).

This target holds the pairs on a **selected set of four** fixed. It does not fix all measured pair counts across the population or remove everything that could be learned from the rest of a molecule. A difference between fitted forecasts cannot prove an information gap against every possible function of the pair tables.

## Edit comparison

**Search.** For every window keep the positions common to the original and all single edits and more than five bases from every such edit. This differs from the unedited grid above. All archived edits preserve the chemistry grid, a selection restriction. Use 192 aligned rows in batches of 64 called pilot, A and B. Here A and B refer to batches. The first batch in R00 and R01 includes the earlier numerical path. Pilot counts select one triple per edit in each gap category. The primary category has both gaps at least 50 bases. No selection is made if all scores are zero or there are fewer than three sites.

Define $L$ as the log of the odd product divided by the even product, after adding 0.5 to every cell. Let $V$ be the sum of the reciprocals of those eight smoothed counts. Rank by the magnitude of

$$
Z=\frac{L_{\rm edit}-L_{\rm orig}}{\sqrt{V_{\rm edit}+V_{\rm orig}}}.
$$

Break ties by coordinate order. This ranks a change in the **three-way odds contrast**, which can differ from a change in the raw fraction protected at all three. It ignores seed pairing in its denominator. It is not a calibrated test statistic. Count a repeat only if both later within-batch contrasts have the pilot sign. Ties fail. These three batches use different seeds. Comparisons within a batch use aligned seeds. The 139 of 742 sign count has no assumed chance benchmark. [Selections](results/links.csv) · [Counts](results/nominations.csv)

**Individual evidence.** Compare original A to edited B and original B to edited A so no seed matches across versions within a test. In each crossing condition on the three pair margins in each version and the combined count of 111. The remaining shift $d$ in the edit requires a shift $-d$ in the original. The conditional weights are proportional to

$$
\frac{(\theta_{\rm edit}/\theta_{\rm orig})^d}
{\prod_s n_{{\rm edit},s}(d)!\prod_s n_{{\rm orig},s}(-d)!}.
$$

The null allows all individual and pair terms to change, with a common three-way odds contrast. It leaves just the reciprocal factorials. Sum the exact tail in the pilot direction, including the observed table. The smallest possible tail under the same margins is the mass at the extreme table. Under independent rows within each crossing, with pilot selection independent of evaluation rows, each conditional tail is valid. The maximum of the two tails must be at most $0.05/742$. Requiring both to pass is conservative and needs no independence between crossings or between edits. It does require the stated sampling assumptions. The nearby and manual results are descriptive.

Under those margins only 48 choices could pass both tests. Only 15 of the 139 sign repeaters were among those 48. None passed. For these 742 choices, 738 had at least 20 original measured rows with all three calls. The other four had zero. The original measurements are a coverage check alone.

**Existing extra draws.** Keep the original choices and directions for 101 R edits. Split the extra rows along block boundaries, giving equal halves per version at matching depth. The extra depths were 64, 320, 832 or 3,392 per version. Of 101, 25 repeat direction twice and 83 could pass both tests. None passed even in the secondary view combining initial and extra evaluation rows. For a hypothetical fourfold odds ratio in the pilot direction, tilt the conditional weights by four per unit shift. Across all initial choices, the mean rejection probabilities at the observed margins are 0.0061% and 0.0075% for the two separate crossings. On the selected extra rows they are 1.81% and 1.69%. These conditional calculations are neither prospective power estimates nor independent probabilities to multiply. [Additional counts](results/reserve.csv) · [Sensitivity](results/sensitivity.csv)

**Across all triples.** In each crossing count $O_{\rm edit} E_{\rm orig}$ and $E_{\rm edit} O_{\rm orig}$. Pool those counts across crossings, giving signed outcomes +1 and −1 respectively. The population odds for the positive allocation are $\theta_{\rm edit}/\theta_{\rm orig}$ under independent sampling in a crossing. Use the total allocations as weights within a region, give regions equal weight, and score by squared error on that signed scale. Swap the version labels and all predictors and the outcome change sign. The pair reference uses differences in [20 functions](change_panel.py) of local site and pair frequencies. The full fit adds $Z$. Both use training root mean square scales, a 0.001 ridge penalty, no intercept and no clipping. As before, train on W from the opposite chromosome. The distinct-block check requires each four-row set to take one draw from each of four seed blocks of 16. It sums all 24 possible assignments exactly. The check changes the way we weight the panel. It does not validate independence for individual tests.

Of 25,782,917 W spaced combinations, 22,259,680 contribute at least one allocation. Early direction agrees with the later allocation 50.157% of the time, giving ties half credit. The score lowers error by 0.0000202 against the pair reference (95% range 0.0000043 to 0.0000387), or 0.0000210 with distinct blocks. Both comparisons pass the planned average criteria. Against a forecast of zero the gain is 0.000728, yet 72 regions do worse. The average is −0.000060 after deliberately dropping the five largest gains without refitting. That last stress test was specified after the original result. The ten R regions give a small negative average gain against pairs. A weighted advantage over all combinations offers little assurance about the single largest score. [Changes](results/changes.csv) · [Regional losses](results/change_windows.csv) · [Coefficients](results/change_slopes.csv) · [Concentration](results/concentration.csv)

## Scope and prior methods

All 95% ranges use 10,000 whole-window resamples stratified by chromosome and fixed fits. They describe sensitivity to the windows included. They omit uncertainty from refitting, reusing a checkpoint and sampling other chromosomes, assays or cell types. Some windows share seeds or original measurements across comparisons. The 110 windows were selected in earlier work and overrepresent CTCF contexts. The assay can miss a footprint entirely. A three-site contrast can arise from mixed molecule states, assay effects or dependence elsewhere. It cannot by itself establish direct contact, a particular protein or an order of events.

[SMFNet evaluation code](https://github.com/kundajelab/SMFNet/tree/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/src/smf_net/evaluation) already provides sequence perturbations and covariation analyses. The conditional argument uses established contingency-table methods, including [Agresti's exact inference review](https://alanagresti.com/articles/agresti_1992.pdf) and [Diaconis and Sturmfels on sampling tables with fixed margins](https://doi.org/10.1214/aos/1030563990). Our contribution here is to compare specific calibrated forecasts on the measured archive, test selection on unused simulation batches and show the pair-preserving alternatives and original coverage together. We make no claim of priority for three-way odds, conditioning or mutation prediction.
