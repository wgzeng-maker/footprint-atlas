# Can the original pairing already predict the edited group?

This follow-up is retrospective. We know the [group results](GROUPS.md), including the closeness of the fixed-odds reconstruction at R02-G1404T. We have also studied [changes in simulated pairing](../association/README.md) and the [hybrid mouse pilot](../visibility/PILOT.md) on these data. Here we lock a narrower question before scoring it.

## The prediction task

Suppose the two site counts on the **target** version are given exactly. Which additional forecast of their shared count is more useful? This asks how much version-specific pairing helps *once we know both site frequencies*. It deliberately removes any advantage from predicting the individual sites better. It also removes any penalty for predicting those frequencies poorly. It is an assessment of compression and a check on interpreting a network. It is not a saving in the cost of a model call.

Write $n$ for the sample size, $x,y$ for event totals and $z$ for the number with both. The four counts are $n-x-y+z,y-z,x-z,z$. A paired forecast supplies one log odds ratio $t=\log(p_{00}p_{11}/(p_{01}p_{10}))$. Under independent rows, conditioning the multinomial likelihood on $x,y$ gives Fisher's noncentral hypergeometric distribution

$$
P_t(Z=z\mid n,x,y)
=\frac{\binom{x}{z}\binom{n-x}{y-z}\exp(tz)}{\sum_j\binom{x}{j}\binom{n-x}{y-j}\exp(tj)} .
$$

The sum runs from $\max(0,x+y-n)$ to $\min(x,y)$. Each row can belong to either group. The counts at one position alone leave all those overlap counts possible. The conditional mean of $Z$ need not equal the population table with exactly the same odds. In small samples it matters which statistic is intended.

* **Main score** is the log probability of the observed overlap count in bits. Positive gain is better. In expectation under a specified target law the gain over an alternative is their conditional Kullback–Leibler divergence. This is a proper scoring rule for the entire remaining uncertainty. Score singleton supports too. They contribute zero for every forecast. The distribution is a working model if there is dependence between rows.
* **Secondary score** is the absolute error, in percentage points, in the fraction of Y events inside the X group. Predict the conditional mean divided by $x$. If $x=0$, leave the rate undefined and count it. Restrict the two methods to exactly the same cases. Report denominators. This gives a familiar scale. The log score decides the comparison.
* Compare the **matching** version against carrying over the **other** version's pairing. Also compare with **shared** pairing, the arithmetic mean of the two log odds, and **independence** at zero. Shared uses both estimates, reducing noise even when the version labels convey no information. The symmetric version-specific comparison averages matching versus opposite on both targets to balance systematic differences. Keep the edited target separate. Never combine the six scores as if they were independent evidence.

## Simulated checks

1. Use all 719 pilot selections, including those whose early signs failed. Keep both positions and both event directions fixed by the first 64 draws. Use no data from that pilot to estimate the odds. A comparison on the one row candidate alone would be highly selected.
2. The initial check uses the next eight blocks of 16. Take all 70 choices of four blocks to estimate the log odds for both versions, and score the remaining four blocks. Add half a count to each training cell. Use the exact integer test totals without smoothing. Average the splits for each edit, the edits for each region, then the regions equally for W and R separately. Repeat the R summary without R01. The 70 splits overlap heavily. Provide leave-one-region-out ranges rather than treating them or the edited versions as replicates.
3. Follow-up sensitivity uses every selected edit with at least 320 additional draws. The first 256 extra rows train both forecasts. Use the next 64 extra rows to score. Also train on just the first 64 of those 256 and use exactly the same check set. Include a separate precision illustration at R02-G1404T. Use the first 128, 448 or 960 post-pilot rows to train and the final 2,560 rows in disjoint groups of 64 to score. Never combine follow-up with the primary scores. These simulations were allocated selectively.

## Measured checks

* Use the [public B6 and CAST fragments](../visibility/DATA.md#the-four-position-pilot) and the two archived four-position probability tables for each of 66 regions. Form all six pair margins of each probability table. Use them without smoothing. Compare each against both alleles' **observed** totals in each of CII and CI, including the uninformative cases. Report the two libraries separately, both allele directions and the symmetric mean, with a sensitivity restricted to the existing strict alignment flag. Track how much potential separation there would be if the matching law were correct. Use no model training on the measurements.
* Each region gets equal weight. Average its six pair scores, then alleles, then regions. Use the same 10,000 region draws across libraries for descriptive 95% bootstrap ranges, seed 35063. Include the number of regions helping and leave-one-region-out ranges. For comparison, report the model-implied chance of identifying which of two equally likely forecasts supplied one overlap count, $(1+\mathrm{TV})/2$. It assumes the two proposals and the given site counts. It does not bound other tests or represent an observed success rate.
* Call a **transfer advantage** only if matching improves over both other and shared odds in both libraries on the symmetric comparison, with positive lower descriptive limits and the same direction on strict alignment. Report failures. This is an internal decision rule within previously explored data. The strain experiment uses natural variants, a different assay and only four queried positions. It cannot validate the specific R02 edit. The [earlier conditional experiment](../pairing/STRAINS.md) fixed pooled four-site histograms across alleles. This task forecasts each pair count separately and does not condition on the pool.

Keep the full single-molecule network for description even if matching loses. A useful visualization, a reproducible prediction and a correct biological mechanism require different evidence.
