# How many fresh predictions could check a single example?

[Decision and overlap](DECISION.md) · [Original question](README.md) · [Plan](DEPTH_PLAN.md) · [Integer calculation](depth.py) · [Reproduce](../docs/reproduce.md#compact-maps-and-trios)

**A worked planning case.** Fix the two DNA versions, three positions, directions and model in advance. Suppose the expected lead is at least 25 points on both versions. To test that both exceed ten points, our conservative rule needs **626 independent units per version**. With fewer than **267** per version, no fixed-size test has the stated guarantees for every allowed distribution. The exact minimum lies between those numbers.

A unit could be one independently generated prediction. If the 16 draws from a seed can depend on each other arbitrarily, use their average as one unit. The two designs cost 1,252 and 20,032 predictions in total, respectively. Generating one independent draw per seed is another option if it samples the intended distribution. No additional prediction has been run. A timing estimate needs a benchmark of the actual sampler, batch size and hardware.

## What is a lead?

On the original, a prediction gets +1 if the middle call matches only the expected side, −1 for only the other side, and 0 if the outer calls agree. Flip the expected side for the edit. Average over **all** predictions in each version. Multiply by 100 to express the result in percentage points. The positions must have complete predicted calls. Never score a missing call as zero.

For R01-G922C at 889, 916 and 1230, the extra original predictions favored the right by 372/832 (44.7 points). The edited predictions favored the left by 231/832 (27.8 points). Those are descriptive values from an explored archive. The assumed **25 points** is a planning scenario. No selected result guarantees a true effect that large. In particular, the 84.1% left share among disagreements is a different quantity.

## How to read the budget

For a single fixed example, allow a 5% chance of declaring both leads above ten points when at least one is not. Aim for at least an 80% chance of passing when both true leads reach the planning target. Count **new** independent units with the same sampling law across units. The predictions on the two versions can share randomness at matching indices. Do not select positions again, include historical rows, change the goal or check early.

| Assumed minimum true lead on each version | Necessary floor per version | Sufficient per version | Predictions in total, 1 per independent unit | Predictions in total, 16 per independent unit |
| --- | ---: | ---: | ---: | ---: |
| 20 points | 605 | 1,424 | 2,848 | 45,568 |
| 25 points | 267 | 626 | 1,252 | 20,032 |
| 30 points | 149 | 348 | 696 | 11,136 |
| 40 points | 65 | 150 | 300 | 4,800 |

At 25 points and 626 fresh units, require the sum of the signed votes on **each** version to be at least 114 for one draw per unit, or 1,821 for 16 draws per unit. A smaller observed sum is inconclusive. This is a fixed-depth test. The [previous simulation noise analysis](TRIOS.md#repetition-and-noise) used different simultaneous limits on already selected predictions.

Testing 14 frozen claims with the same 25-point target raises the sufficient depth to 972 units per version. For 742 claims the depth becomes 1,454. These are per-version counts. An original may be shared. We divide the 5% error budget equally among claims. The power target is **per true claim**. Seeing all true claims pass together is more demanding. [All 12 designs, checks and integer cutoffs](results/depth.csv)

The numbers concern simulation precision. No number of simulations substitutes for biological observations. They also cannot fix a changed measurement grid or uncover what a footprinting experiment could not read.

## Why the two bounds are different

This section is for checking the design. Let $Y$ be the signed unit average, which lies between −1 and 1, and $X=(1+Y)/2$. The null threshold is $p_0=0.55$. For a planning target of 25 points, $p_1=0.625$. Let $\alpha$ be the per-claim allowance and $\beta=0.10$ the allowed chance of missing a strong lead on one version.

* **False positives.** A claim requires both versions to pass. Whenever the claim is false, at least one version has a mean at or below the cutoff. Passing on both is then contained in passing on that null version. Testing each at $\alpha$ suffices for the **joint claim**. This does not supply two simultaneous separate confidence bounds.
* **Power.** If both true leads reach the planning target, missing either has probability at most $2\beta$ by a union bound. This gives at least 80% power even when the two versions are dependent.

### A necessary floor for any uniformly valid test

Consider an allowed special case. The second version is always perfect. On the first, every draw inside each unit gives the same sign, so $X$ is exactly Bernoulli. Compare probabilities $p_0$ and $p_1$. The observations reduce to a binomial count. The likelihood ratio increases with that count, so the most powerful test at size $\alpha$ rejects for the largest counts, randomizing at one boundary to use exactly $\alpha$.

If this optimal test cannot reach 80% power, no procedure can guarantee 80% against every distribution allowed here. At the 25-point target its power at 266 units is 79.965% and at 267 units it is 80.039%. Whether 267 suffices for the larger class remains open. The worst-case statement allows arbitrary distributions satisfying the score and independence assumptions. More specific knowledge about a simulator could narrow the class. For a family, the calculation applies to a test with the stated per-claim allowance.

For any fixed sample size this binary experiment also shows why there is **no finite uniform guarantee arbitrarily close to ten points**. As the alternative approaches the null, the power of its best test approaches the false positive allowance.

### A sufficient rule for all bounded scores

For $n$ independent $X_i$ in $[0,1]$ with means at most $p$, let $S$ be their sum and let $B$ have a binomial distribution with parameters $n,p$. Every increasing convex function $f$ satisfies $E[f(S)]\le E[f(B)]$. Holding the other terms fixed, the graph of $f$ between two successive endpoints lies below its chord. Replace one summand by a Bernoulli draw of the same mean, then increase that mean to $p$. Repeating proves the inequality.

Apply it to the positive part $f(x)=(x-k)_+$. For $t>k$, Markov's inequality gives

$$P(S\ge t)\le \frac{E[(B-k)_+]}{t-k}.$$

For a tail allowance $a$, use the threshold

$$T(n,p,a)=\min_k\left(k+\frac{E[(B-k)_+]}{a}\right).$$

The expression is piecewise linear in $k$. A minimizing integer has $P(B>k)\le a\le P(B\ge k)$. The minimum equals the average of the largest $a$ fraction of binomial mass, taking just enough of the boundary cell. We use this formula only where $T>k$ for the selected hinge. Extremely small sizes with $T=n$ cannot satisfy the combined error requirements below.

Pass a version when $S$ reaches $T_0=T(n,p_0,\alpha)$. Under the target alternative, the sum of $1-X_i$ can be bounded in the same way with $T_1=T(n,1-p_1,\beta)$. When $T_0+T_1\le n$, failing the first rule implies that this deficit sum exceeds or equals $T_1$. This gives the required miss bound. At $b$ raw votes per unit the passing threshold on total signed votes is $\lceil b(2T_0-n)\rceil$. All decisions use integer or rational arithmetic.

The best binary power cannot decrease with sample size because a test can ignore the last unit. Also $T(n,p,a)/n$ cannot increase with sample size. A mean of $n+1$ Bernoulli variables is the average of its $n+1$ means formed by omitting one variable. Convexity bounds the expectation of every positive part of that mean by its counterpart at $n$. Minimizing over the hinge gives the result. These two monotonicity arguments justify separate binary searches. The [independent check](verify_depth.py) used SciPy binomial tails at **every** sample size up to each reported sufficient value. [Small exact tests](test_depth.py)

## How many regions?

Here the unit changes entirely. Choose one primary method comparison in advance and score both methods with equal opportunities per region. Keep the win, tie and loss counts. For the conditional probability of winning **given a non-tie**, use a one-sided sign test. This requires independently sampled regions with a common conditional win chance, independent randomness between regions and predetermined treatment of ties. A shared simulator error or biased choice of regions can invalidate the interpretation.

For $n$ non-tied regions pick the smallest integer $k$ with $P(\mathrm{Binomial}(n,0.5)\ge k)\le0.05$. Compute power by replacing 0.5 with the planning win probability. We enumerated fixed sizes in order because discrete power can fall when one region is added.

| Hypothetical win probability among non-ties | First fixed size reaching 80% power | Wins required | Power |
| --- | ---: | ---: | ---: |
| 70% | 37 | 24 | 80.7% |
| 75% | 23 | 16 | 80.4% |
| 80% | 18 | 13 | 86.7% |

For the 75% scenario at 24 non-ties the cutoff rises to 17 wins and power falls to 76.6%. Decide the target before looking at signs. A protocol stopping at a fixed number of non-ties can track how many regions produced a decision while concealing who won. Set a resource cap and allow an inconclusive outcome if the target is not reached. Report the full number attempted and the fraction tied. A high conditional win chance with frequent ties need not imply a useful average improvement.

[All regional checks](results/region_power.csv) · [What happened in the nine available regions](DECISION.md#the-answer-depends-on-the-unit)
