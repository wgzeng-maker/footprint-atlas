# What would changing proportions alone imply?

[Project](../README.md) · [Results](README.md) · [Analysis plan](PLAN.md) · [Calculations](../footprint_atlas/directions.py) · [Checks](../tests/test_directions.py)

## Exactly two fixed populations

Let $P_v$ be the distribution of the binary readings on the same set of positions for version $v$. Let $m$ count versions, including the original. The hypothesis is that there exist **some** two distributions $A,B$ such that

$$P_v=(1-t_v)A+t_v B,\qquad 0\le t_v\le1.$$

The fractions $t_v$ are unrestricted. For any binary read feature $f$, its mean is $A(f)+t_v[B(f)-A(f)]$. After subtracting its average over versions, every column is proportional to the same vector of centered fractions. This includes site protection, pair agreement and the frequency of any pattern, however complicated. The centered matrix has rank at most one. Equivalently, the points lie on a line.

If the *complete* pattern probabilities lie on a line, take the two most extreme versions along it. Every other probability vector is a convex combination of those two. This proves the converse, including the trivial case of identical versions. The endpoints need not be pure states, and choosing more distant endpoints may also work. With $K$ arbitrary fixed distributions, centering removes at least one degree of freedom from the mixing fractions, so the rank cannot exceed $K-1$. The converse for two does not extend automatically to larger $K$.

A one-dimensional *nonlinear* response can easily fail the line test. Suppose the sites are independent and all have protection probability $t$. A single site's mean is $t$, but two protected positions occur with probability $t^2$. At three different values of $t$ the two columns already trace a curve. No changing interaction is required. The results concern **how far one linear summary goes**. They cannot identify a protein, a causal pathway, the number of biological states or the sequence of events.

## A whole-molecule check without an exponential table

With $p$ common sites, represent one molecule by its binary protection calls $x$. For each subset $S$ of positions form the sign $h_S(x)=(-1)^{\sum_{i\in S}x_i}$. This is positive for an even number of protected calls. Affinely converting each sign to a bit puts the differences on a probability scale. Either sign convention gives the same squared differences.

* **Sites** uses a uniformly chosen single position.
* **Pairs** uses a uniformly chosen pair. The positive sign corresponds to agreement.
* **Whole** keeps each position independently with probability $q=2/p$ and averages over *all* subsets with these weights. This places considerable weight on small subsets. The empty set contributes zero centered signal.
* **Higher** uses the same weights conditional on size at least three. Its changes may still be caused by shifting individual frequencies.

The products of these signs give an efficient algorithm. Two molecules differing at $d$ positions have expected sign product $1-2d/p$ for sites, $[(p-2d)^2-p]/[p(p-1)]$ for pairs, and $(1-2q)^d$ for whole. The last expression follows by multiplying the factors $1-q-q$ for the differing positions. Subtract the contributions of sizes zero, one and two, then divide by the remaining mass to obtain higher. [The code](../footprint_atlas/directions.py) tabulates each Hamming distance once per block pair and version pair. No random subsets are drawn.

The whole comparison retains all directions **in the population limit**. Every weight is positive for $p\ge3$ and the signs form an orthogonal basis. Indeed $\sum_S h_S(x) h_S(y)$ equals $2^p$ for $x=y$ and zero otherwise, by expanding $\prod_i(1+(-1)^{x_i+y_i})$. The linear transform from pattern probabilities to sign expectations is therefore invertible. A weighted norm can still be extremely insensitive to rare, high-order changes. For example, uniform three-bit molecules of even or odd parity agree on every single site and pair, yet occupy disjoint full patterns. Among $p$ sites a change confined to a specific triple receives whole weight $q^3(1-q)^{p-3}$. A negative result cannot rule out such a change.

## Signal and estimates

Let $X$ be the matrix of feature probabilities, centered over versions, with each column multiplied by the square root of its feature weight and the whole matrix divided by $\sqrt{m}$. Its squared norm $s=\mathrm{tr}(C)$, $C=XX^\top$, is the mean variance across versions. Each window contributes one value whatever its number of versions or sites. The Gram matrix $C$ follows by centering the mean sign-product matrix on both sides and dividing by $4m$. The factor four converts sign differences into bit differences. Files report $s$ in squared percentage points.

We estimate the same matrix $X$ separately in each 16-draw block, writing $X_b$ for the estimate. Shared random numbers can couple versions within a block, and different measurements within each row can be arbitrarily dependent. Assume the evaluation blocks have the same expected profiles and are independent across seeds. For distinct blocks $a,b$, form

$$G_{ab}=(X_aX_b^\top+X_bX_a^\top)/2.$$

Then $E[G_{ab}]=C$. Average over all 28 pairs of the eight evaluation blocks. For an orthogonal projector $P$ learned only from the pilot, the signal along those directions is estimated with $\mathrm{tr}(P G_{ab})$. We compare the mean-protection direction across versions, the leading one, two and three directions of the pilot site profiles, and the leading direction of the feature family itself. At a numerical eigenvalue tie we retain only complete eigenspaces within the budget. Zero directions are omitted. We allow later feature loadings to vary freely. This measures alignment of later responses with a fixed early ranking and spacing of versions. Forecasting later feature values would be a harder test.

## What an ideal direction could achieve

Write $\lambda_i$ for the eigenvalues of $C$ in decreasing order. The sum of squared two-by-two minors of $X$ is

$$a=\sum_{i<j}\lambda_i\lambda_j=\tfrac12[s^2-\mathrm{tr}(C^2)].$$

To see this directly, sum over unordered row pairs the product of their squared lengths minus their inner product squared. Expanding the squares gives the sum over column pairs of squared determinants. Each squared determinant measures the area spanned by two response vectors in that plane. The total is zero exactly at rank zero or one.

Use all three ways to partition each of the 70 four-block subsets into two pairs. The independent products $\mathrm{tr}(G_{ab})\mathrm{tr}(G_{cd})$ and $\mathrm{tr}(G_{ab}G_{cd})$ estimate $s^2$ and $\mathrm{tr}(C^2)$ respectively. We report the average first product and half the average difference in fourth powers of percentage points. Products involving the same seed twice would introduce sampling bias.

The best rank-one projection retains $\lambda_1$ of $s$, by maximizing the quadratic form of $C$ over unit vectors. For a window with positive signal define the lost fraction $r=1-\lambda_1/s$ and $z=a/s^2$. Since $\lambda_1^2\le\sum_i\lambda_i^2\le\lambda_1s$,

$$1-\sqrt{1-2z}\ \le\ r\ \le\ 2z.$$

For a single window with $z\le 1/4$, the right bound gives $r\le1/2$ and $z\ge r(1-r)$ improves the upper bound to $(1-\sqrt{1-4z})/2$. Do not apply this last curve to a pooled ratio. For example, mixing equal contributions of rank one and two equal eigenvalues gives average loss $1/4$ at $z=1/8$. That curve would incorrectly cap it at about $0.146$.

For a panel, use $\sum a/\sum s^2$. The first displayed bounds still apply to the **signal-squared weighted** average lost fraction by convexity of the lower bound and linearity of the upper one. Zero-signal windows have zero weight. In contrast, the pilot projection share is weighted by $s$. Their denominators differ. Report concentration explicitly.

These are **population inequalities**. Unbiased component estimates can be negative. Their ratios are noisy, biased plug-in estimates. The endpoints in the tables are illustrations obtained by inserting those estimates, never confidence bounds or proof of the exact rank. We preserve out-of-range ratios and leave derived endpoints empty when $z$ is outside $[0,1/2)$ or the denominator is nonpositive. Deleting a window or one common seed index provides a sensitivity check. The latter removes a shared seed throughout R and the corresponding block number in each W window. Coverage varies by position and describes the original DNA alone.

## A direct sign contradiction

For any two read features, their changes in every version contrast have product $(t_b-t_a)^2[B(f)-A(f)][B(g)-A(g)]$. The sign cannot reverse strictly under the two-component restriction. With the first 64 predictions, [search](../footprint_atlas/reversal.py) every pair of retained sites and every contrast between versions. Rank by the weakest of four one-sided paired results, using the best same-sign and opposite-sign contrasts. Resolve ties by the fixed coordinate and version order. No new site or contrast may replace a failed selection.

On the next 128 rows, let $u$ count discordances in the required direction and $v$ count discordances against it. Under independent, identically distributed row pairs and a nonpositive oriented mean difference, the conditional probability of a favorable result given a discordance is at most one half. Use the exact upper binomial tail at $u$ out of $u+v$ trials. Under the two-component hypothesis at least one of the four directional nulls is true. The probability of passing **all** four is bounded by the probability for that true null alone. Thus the maximum of the four p-values is valid with arbitrary dependence between claims, conditional on independent pilot selection. Multiply by the number of windows, ten or 100, within panel. Tables also report whether the signs recur separately in each half of evaluation.

For a weaker assumption, let $Z_b$ be the oriented difference averaged within evaluation block $b$. Its range is $[-1,1]$. Under a nonpositive mean and independent blocks, $\prod_b(1+Z_b)$ is nonnegative with expected value at most one. Markov's inequality gives a p-value of the reciprocal capped at one. Again use the maximum and correct over windows. This coarse check has low power. Eight blocks cannot give an adjusted value smaller than $10/256$ in R or $100/256$ in W. The historical choice of edits and prior inspection of the archive limit both technical calculations. Neither assesses whether a change occurs on real edited DNA.

## Interpreting the two group branches

[Detailed sign check](WITHIN.md) · [Proof of the paired bound](GROUPS.md) · [Observed results](EVIDENCE.md) · [Forecast comparison](TRANSFER.md)

The estimated direction at fixed empirical counts is separate from all tests. Let the edited group have size $m$, and let $y$ of $n$ edited draws have the target event. At least $\max(0,y-(n-m))$ and at most $\min(y,m)$ of these events can be in the group. Every integer between these limits can be realized by assigning the remaining events to the other group. Compare these fractions with the original measured or simulated group rate using integer products. An empty denominator leaves the corresponding direction unresolved. Equality at a boundary is reported separately.

For the original experiment, allow either reading at every missing position. Suppose the group is known for $a+b+c$ records with $a$ negative responses, $b$ positive and $c$ unknown. Among records whose group is missing, write $u,v,w$ for negative, positive and unknown responses. The smallest and largest empirical group rates, conditional on a nonempty group, are

$$
\frac{b}{a+b+c+u+w} \quad\text{and}\quad \frac{b+c+v+w}{a+b+c+v+w}.
$$

To minimize the rate, allocate all optional negatives to the group, omit optional positives and assign the ambiguous responses to negative. To maximize, reverse these choices. Both limits are attainable. If the first denominator is zero and a group is possible, all eligible responses are positive. Similarly a zero second denominator forces zero. If nobody could be assigned, leave the group unresolved. If $a+b+c=0$, the group may be empty. The two groups' separate limits need not occur in the same completion. These limits do not account for sampling error or miscalled bases.

The three directional tests consider an X increase, a Y decrease and positive original association. The per-group test instead asks for a Y decrease within one X group. Their families have separate corrections. The latter can pass even when the three directions fail. The weight formula for $M$ edits and pilot rank $r$ is $(1/M+1/(r(r+1)))/2$. The sum through $M$ is $1-1/(2(M+1))$. The directional correction divides by that weight and multiplies by the number of planned looks. Conditional bounds use equal weights over both groups, all edits and all looks. A valid calculation requires the selection rows to be independent of the later evaluation rows. The extended archive reuses earlier investigations. No correction for every retrospective analysis is possible here.

Rows from the same seed block can share dependence. The [batch and sampling notes](../hidden/DATA.md#randomness-and-pairing) explain the computational pairing. We show both independent-row and independent-block assumptions. Both concern the simulator. A systematic model error survives either analysis. The first 48 pilot rows for seven R00/R01 versions used another numerical path. The held rows used the accelerated path. The choice of a helpful pair could still depend on that difference.
