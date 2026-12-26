# Predicting how protection is arranged

[Short version](README.md) · [Conditional power for natural variants](POWER.md) · [Test plans](PLAN.md) · [Reproduce](../docs/reproduce.md#paired-positions)

## What is measured?

A position is a cytosine in the assay grid. A 0 denotes an accessible call, a 1 a protected call and x a missing call. The marks depend on sequence, labeling, sequencing and processing. A protected call alone cannot determine the identity or even the presence of a particular protein.

We use the [existing mouse archive](../hidden/DATA.md), [original ONT calls](../footprint_atlas/mouse.csv.gz) and [source mapping](../support/provenance/recount.csv). Offsets are zero based within the 2,048-base input. The 1,024-base center runs from 512 through 1535. Use the source mapping for chromosome labels. Its earlier read counts predate [deduplication](../reliability/DATA.md). All denominators here come from the deduplicated file. No inference or new selection of DNA windows is required.

| Set | Windows | Measured molecules | Candidate site pairs | At least 50 bases apart | Scored at that distance |
| --- | ---: | ---: | ---: | ---: | ---: |
| W, main | 100 | 18,446 | 379,899 | 341,264 | 339,813 |
| R, secondary | 10 | 1,838 | 36,688 | 32,779 | 32,779 |

The main windows contain 8,136 site columns, of which 21 have zero recorded calls. For a pair to be scored we require 20 or more jointly observed molecules and at least one comparison of reads differing at both positions. Of the 341,264 main candidates, 339,860 pass the first requirement. We do not impute gaps for scoring. The estimand concerns jointly observed rows, which can be a selected subpopulation.

The W windows include 60 on chromosome 8 and 40 on chromosome 16. Each calibration model uses W windows on the other chromosome. Apply it to all W and R windows of the target chromosome. The [SMFNet data card](https://huggingface.co/datasets/kundajelab/smfnet-data-ont-mesc/tree/a96ada63892c4834156d5942abca198527293516) calls 8 and 16 validation chromosomes. Only our calibration step holds out the target chromosome. The archive is enriched for CTCF contexts, and prior project decisions used these outputs. Use the 192 original predictions available per region, omitting the first 48 in R00 and R01 due to [numerical path differences](../hidden/DATA.md#randomness-and-pairing).

## Predicting the pair

Call the four complete counts $a,b,c,d$ in order 00, 01, 10, 11. Compare two distinct reads with both positions observed on each. If they disagree at both positions, one of two complementary patterns must occur. There are $ad$ unordered comparisons with the two protected marks together and $bc$ with the marks split. The empirical fraction together is

$$Q = \frac{ad}{ad+bc}.$$

If the denominator vanishes the fraction is undefined. In a positive population table the odds $Q/(1-Q)$ equal the usual cross-product odds ratio. Conditioning gives exactly one protected mark per site in **each comparison**. It does not remove the effects of mixed populations, site probabilities on support, measurement biases or dependency on other positions. This fraction is different from the [edit screen's agreement](../hidden/METHODS.md) $(a+d)/(a+b+c+d)$, which uses a single row at a time.

For a forecast $p$, loss is $Q(1-p)^2+(1-Q)p^2$. This equals the Brier loss averaged over the informative comparisons. Do not use the number of comparisons as the number of independent observations. The primary analysis weights each site pair within a window by $ad+bc$ and each contributing window equally. The nonlinear table in the [main report](README.md) uses the same weights. The shortlist analysis gives each scorable site pair equal weight within its window, including in its all-pairs comparison. This explains the slightly different scores for the same regressors.

### What the alternatives know

* **Distance.** Piecewise linear functions of log distance, with separate fits above and below 50 bases.
* **Profile.** The endpoint probabilities, their local means within 32 bases, deviations from those means, the intervening profile, site density, window summaries and distance interactions. The profile can be built from the means at all simulated sites. There is no measured profile input from the evaluation window.
* **Controls.** Add a chain preserving adjacent simulated pair tables. For binary variables in a first-order spatial Markov chain the correlation between the endpoints is the product of neighboring correlations, by successive linear conditional expectations. Reconstruct the implied table from this correlation and the two margins. Also include the product of each endpoint's correlation with the total protected count at every other position in that draw. This is the portion of endpoint correlation attributable to a linear projection through that total. These predictors already use some joint information.
* **Paired or combined.** Add the direct simulated $Q$ to the profile or the controls, respectively. Add 0.5 to every simulated cell before computing $Q$ in both the direct and chain predictors. Keep measured cells unchanged. The raw prediction uses the smoothed direct $Q$ alone.
* **Estimation.** The first models use weighted ridge regression with training-only centering and scaling, a 0.001 penalty on the average loss and clipping to [0, 1]. The nonlinear challenge uses boosted trees with 80 iterations, 15 leaves at most, no early stopping, minimum leaf size 100 and learning rate 0.08. It adds ordered endpoints, 16-, 64- and 128-base profile neighborhoods and eight sections along the pair. See the [linear](study.py) and [tree](trees.py) fits and [full feature construction](features.py).

For descriptive intervals we resample whole windows 10,000 times within chromosome, with both fitted functions fixed. These intervals describe window sensitivity. They omit training variability, assay bias and shared genomic context. They cannot establish independent biological replication. We also report chromosome directions and the range after leaving out one W window for the main ridge tests. [Comparison plan](PLAN.md) · [Challenge plan](CHALLENGE.md)

### How much remained?

The full linear comparison with controls reduced loss by 0.002608 (resampling interval 0.002148 to 0.003090). At a 50% threshold, crediting ties by half, accuracy went from 59.90% to 60.62%. The ten R windows all favored the richer linear fit. The strongest nonlinear comparison reduced loss by only 0.000839 (0.000453 to 0.001237). This gain was positive for both training directions. Against the nonlinear profile alone the reduction was 0.48% relative. Scoring the raw probability without calibration lost to the linear profile by 0.000096. [Window results](results/windows.csv) · [Aggregate contrasts](results/contrasts.csv) · [Other losses](results/metrics.csv) · [Tree checks](results/tree_checks.csv)

The linear gain over controls persisted below 50 bases and in each of three longer-distance bands. It persisted for reads with measurements outside both ends, and for comparisons matched by fifths of the protection fraction at other sites with at least ten such calls. These restrictions change the target population. The independent [recount](recount.py) uses bitsets, conditional probability matrices and a separate least-squares solution.

With all other predictors fixed, we retrained after replacing the direct predictor. Rearranging rows independently at each simulated site kept each percentage fixed and reduced the mean gain over controls to about zero. Moving only the direct probabilities among pairs with similar separation and endpoint rates left about 0.000496 on average. There were 12 fixed shuffles of each kind. These are diagnostics, without permutation p-values. [All shuffles](results/shuffle.csv) · [Calibration bins](results/calibration.csv)

## Read a network

[W00 example](W00.graphml) · [Five-pair plan](LINKS.md) · [Selection code](nominate.py) · [All nine cell counts](results/links.csv)

```sh
python3 -S review.py links W65 --pair 851 992
python3 -S -m pairing.network W65 --out my_analysis/W65.graphml
```

The node labels are offsets. Edges are undirected comparisons. A graph merges the two lists, retaining both rank attributes for any duplicate. In each ranking choose the largest absolute difference between the two nonlinear forecasts, skip pairs that reuse either site, then continue to five pairs. Ties use ascending coordinates. Rank A (`rank_model`) uses forecasts only. Rank B (`rank_coverage`) multiplies that difference by the fraction of measured rows called at both sites. For reproducibility, forecasts are rounded to six decimal places before selection. Neither ranking uses the held window's measured protection labels.

* **Base and Full** are calibrated probabilities from the controls and combined models. The difference between them is an adjustment to a forecast for one original sequence. No new sequence is involved.
* **Called** is the number of measured rows with both readings. **Seen** is the observed $Q$ when scorable. The CSV retains the fraction even below the minimum when it is defined. An absent value or a missing rank never means a zero effect.
* **With gaps** is the range of $Q$ over all completions of the missing binary calls on the supplied molecules. The graph reports `minimum` and `maximum` when at least one completion would support a comparison. Check `defined_for_every_completion` as well. The terminal marks the result unresolved if a completion could destroy all comparisons. The range can be conservative for unsequenced ends. It is a sensitivity check on the observed cohort, without a sampling guarantee.

For the minimum, send every partly observed row into an off-diagonal cell. This cannot increase $ad$ and cannot decrease $bc$. Assign fully missing rows to maximize the product of the two off-diagonal counts, which means bringing them as close as possible. Exchange diagonal and off-diagonal for the maximum. If only one product can be positive, the ratio is fixed whenever it exists. A binary table lacks a complementary pair exactly when at least one site is constant. This lets us flag a possible loss of all support directly. [Implementation](../footprint_atlas/cooccurrence.py) · [Exhaustive test up to five rows](../tests/test_cooccurrence.py)

A forecast has lower expected loss if the true $Q$ lies on its side of their midpoint. `robust` asks if the entire possible range lies there. `sampling` asks a different question, restricted to jointly observed rows. Condition on their two site margins. Under the boundary $Q_0$, a table with $k$ double protections has mass proportional to

$$\binom{n_A}{k}\binom{n-n_A}{n_B-k}
\left(\frac{Q_0}{1-Q_0}\right)^k.$$

This is Fisher's noncentral hypergeometric distribution. The two one-sided tests use 0.05 divided by 2 directions × 2 lists × 5 pairs × 100 regions. They assume independent exchangeable recorded rows and fixed held-out forecasts. For each list, two nominations favored each forecast under the sampling test. None favored the full forecast under **all** missing-call completions. Only one favored the base forecast under all completions. The complete-case and sensitivity questions can disagree on the very same edge. [Code](links.py) · [Results](results/link_scores.csv)

## Why separate selection and evaluation?

Each list of 500 uses the full 192 predictions. The lists overlap in 323 pairs. Six nominations on list A lacked support, five with a target missing from the original grid. All 500 on B were scorable. Across all 339,813 scorable pairs with equal site-pair weights the improvement over controls was 0.000585. On list A it was 0.00551 (−0.00390 to 0.01468) and on B it was 0.00246 (−0.00695 to 0.01180). In each selected list the direction differed between chromosomes.

We knew this failure when we proposed a [midpoint](MIDDLE.md). For any binary outcome, averaging two forecasts gives their mean squared loss minus one quarter of their squared disagreement. Therefore a midpoint can look especially good when we select disagreements. Its losses were 0.24083 and 0.24001, compared with 0.25 for always predicting 50%. [Fixed-forecast results](results/middle.csv)

The [new 64-draw comparison](REPEAT.md) retrained calibration at that depth on the first batch of the other chromosome and kept those functions fixed. Among 500 initial nominations, 493 had measured support. The mean absolute adjustment was 20.26 points. Re-estimating the adjustment with later batches retained 4.18 points in the first direction. Exact repeat membership (41/1,000) differs from keeping the same sign (659/1,000). Nine selected R windows allowed a comparison at 192 predictions per batch. Four of 45 exact pairs repeated, while 41 of 45 kept the same direction. The two sets of regions and sampling schedules differ. This cannot isolate a depth effect. [Nominations](results/selections.csv) · [Batch results](results/batch_scores.csv)

The [rotation](SELECTION.md) uses each of the three batches to select once, averaging losses within a window before comparing windows. Of 1,500 nominations including repeats, 1,481 were scored. On the full forecast, the same-batch loss was 0.253491. The mean loss using a single different batch was 0.242212. The loss of the mean probability across two other batches was 0.239732. The respective reductions were 0.011279 (0.006396 to 0.015777) and 0.002480 (0.002217 to 0.002764). The latter is necessarily nonnegative by convexity. The first-batch midpoint scored 0.240948 and the difference from the two-other-batch forecast changed sign between chromosomes. We cannot establish which is better. [All contrasts](results/selection.csv)

For neighborhood checks, each first choice gets credit once if **any** follow-up pair is close at both ordered endpoints. This uses six directed comparisons of batches per window. The ‘area’ reference averages the fraction of all eligible candidates that could match the follow-up list. Its denominator differs from a randomization of disjoint lists. No independence or significance test is assumed. [All four tolerances](results/nearby.csv)

## What is already known?

[SMFNet](https://doi.org/10.64898/2026.10.30.762954) already predicts joint draws, and its [evaluation code](https://github.com/kundajelab/SMFNet/blob/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/src/smf_net/evaluation/covariation.py) studies pair correlations, distance and shuffling. [Molecular co-occupancy](https://pmc.ncbi.nlm.nih.gov/articles/PMC7612519/), [FootprintCharter](https://doi.org/10.1093/bioinformatics/btaf502) and [molecular co-accessibility](https://doi.org/10.1016/j.molcel.2026.07.020) study related features in measured footprints. Odds ratios, held-out scoring and conditional tests are established tools.

This study evaluates one concrete use of the predictions. It quantifies the small gain against strong controls, tests what happens to the **highlighted** pairs under independent batches and missing calls, and [bounds the ability to check a specified change](POWER.md). These are reproducible findings on selected data. We have no basis for a first-in-field claim. See also the [upstream feature comparison](../reliability/PRIOR.md).
