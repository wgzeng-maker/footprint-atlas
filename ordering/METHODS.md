# Exact limits on increasing annotations

[Worked example](README.md) · [Reporter application](REPORTERS.md) · [Comparison plans](PLAN.md) · [Mouse selection](EDITS.md)

This page separates finite-table mathematics, assumptions on the measurements and the sampling model. Exact calculations on observed or simulated rows cannot remove bias in those rows. All comparisons use a common ordered set of positions. No argument pairs an original molecule with a later state of itself.

## 1. Search every increasing definition

Let $x$ be the set of positions with a positive call on a molecule. We use protection as positive unless the user explicitly flips selected columns. A binary annotation is increasing if accepting $x$ entails accepting every superset of $x$. Thus each definition is an upward-closed set $U$. Every such set has a unique list of minimal members. The molecule qualifies if it contains every position in at least one member of that list. The empty list means never. A list containing the empty member means always.

For empirical distributions $P$ on the first sample and $Q$ on the second, calculate

$$
D^+(P,Q)=\max_U [Q(U)-P(U)],\qquad D^-(P,Q)=D^+(Q,P).
$$

The two optima can use different definitions. Both are nonnegative because a constant is allowed. A zero in the first direction certifies $Q(U)\le P(U)$ for **every** increasing definition on this table. Both zero implies equality of distributions on complete words, since the probabilities of containing each subset determine the full distribution by inclusion and exclusion. For an increasing score $0\le f\le1$, integrating the indicators of all its upper level sets gives $f$. This proves the same bound for the difference of mean scores.

### Finite graph and proof

Write the counts as $p_x,q_x$, with totals $n,m$. Put $w_x=nq_x-mp_x$. Construct a graph with an arc of capacity $w_x$ from the source to each positive word and of capacity $-w_x$ from each negative word to the sink. Draw an arc from positive $x$ to negative $y$ whenever $x\subseteq y$, with capacity one more than the total positive weight. Words of weight zero can be ignored.

No optimal cut breaks a large arc because cutting all source arcs is cheaper. Any increasing definition gives a cut whose cost is total positive weight minus its selected weight. Conversely, take all positive words left on the source side of any minimum cut and include their entire upward closure, even words absent from both samples. This can force only negative words already on the source side and may add positive words. Its score is therefore at least total positive weight minus cut cost. These two inequalities prove equality. Divide by $nm$ for the reported probability difference.

Residual reachability after maximum flow gives the smallest source side among minimum cuts. Its upward closure is contained in every optimal annotation, including over unseen words. This is the deterministic **smallest positive set** used for prediction. It need not have the fewest clauses. For $s$ distinct observed words, the graph has $O(s)$ vertices and at most $O(s^2)$ arcs. There is no need to enumerate the $2^k$ possible words on $k$ positions. Highly diverse, deep samples can still be expensive.

The equivalent matching interpretation gives $D^+$ as the minimum mass of second-sample rows that cannot be matched to a first-sample superset under any coupling. Give each second row its supply and each first row its capacity, connect only permissible matches, and apply the cut argument to the resulting bipartite flow. With 64 draws per sample unit matching suffices. This construction is a mathematical comparison of two histograms. Many couplings can exist.

See [Strassen on couplings](https://doi.org/10.1214/aoms/1177700153), [ordered affinity](https://johnstachurski.net/pdfs/tov5.pdf) and [prior multivariate order tests](https://pmc.ncbi.nlm.nih.gov/articles/PMC3865181/). The underlying order theory predates this project. The contribution here is the application, the audit of tied and incomplete answers and the checks against simpler summaries.

### How much do ties matter?

Let $W(U)$ be the unscaled integer training objective. Let $V(U)$ be the integer objective on a separate check with denominator $d$, so $-d\le V\le d$. Optimize

$$
(2d+1)W(U) + V(U) \quad\text{and}\quad (2d+1)W(U) - V(U)
$$

over the union of both supports. Losing one unit of training weight can never be offset by the check. These two optima give the exact maximum and minimum later effects among **all** definitions tied on training. They diagnose ambiguity. The reported choice always comes from training alone. [Software](../footprint_atlas/dominance.py) uses integer capacities and rational probabilities. [Independent recount](../scripts/check_order_panel.py) recomputes every winning full rule by matching individual rows, and [a separate check](../scripts/check_order.py) solves on the full reporter cubes using a different augmenting-path algorithm.

## 2. Allow unknown calls without imputing them

A partial pattern defines a smallest completion $x^-$ and largest completion $x^+$. For any increasing score, $f(x^-)\le f(x)\le f(x^+)$. These assignments attain the bounds **simultaneously for every increasing rule**. For an increase the least favorable comparison uses the upper first and lower second histograms. Reverse those choices for the most favorable comparison. This proves sharp bounds for a frozen rule and lets the same maximum-cut calculation find the largest guaranteed advantage and the largest possible one. The two winning rules can differ. With held partial data, use the unfavorable held weights for the lower tie endpoint and the favorable ones for the upper endpoint.

Here every missing entry can be either state. If calls share structural constraints, the resulting interval can be wider than necessary. The procedure cannot address miscalled observed bits, entirely absent molecular classes or sites outside the common measurement grid. An event can be determined on a molecule even when the full pattern is incomplete. For example, `1?` determines “either” but leaves “both” unresolved.

For arbitrary scores, a useful relaxation gives every incomplete row a version-specific wildcard. Only complete bins force overlap. The optimistic difference is then $1-\sum_x\min(P_{\rm complete}(x),Q_{\rm complete}(x))$, using **all** rows as denominators. This is an upper bound on the true optimum. It can assign inconsistent meanings to identical completions. For fully determined patterns it is ordinary total variation.

## 3. Match two rates with one score

A score may reproduce the difference yet fail to reproduce both levels. Order the samples by target so $a\ge b$, with respective complete or favorably completed counts $p,q$ and sizes $n,m$. Minimize

$$
\max\bigl(|P f-a|,|Q f-b|\bigr)
$$

over the same function $f$ for both samples. Values in $[0,1]$ allow probabilistic classification. By the level-set argument the feasible rate pairs form the convex hull of the binary rate pairs. It contains the entire diagonal of constant scores. At a fixed sum of rates $a+b$, let the frontier point be $(u,v)$ with largest first coordinate. If $u\ge a$, mixing this point with the diagonal at the same sum reaches the target exactly. Otherwise the frontier point is closest in the maximum norm. The following construction proves this and certifies its error.

Start with the segment joining count pairs $(0,0)$ and $(n,m)$. For current endpoints $(i,j)$ and $(i+d_p,j+d_q)$, maximize $d_q p(U)-d_p q(U)$ by closure. If the resulting point lies strictly above the segment, keep the subsegment bracketing $a+b$ in normalized rate sum. A strict improvement is between the current endpoints in each coordinate because previous supporting lines bracket its slope. Initially this follows from the count bounds. Each refinement adds a distinct exposed vertex of a finite polygon. Stop when both endpoints maximize the linear objective. Constant-score endpoints with horizontal or vertical faces are allowed.

Let $Z=nd_q+md_p$, $\lambda=nd_q/Z$ and $c=(d_q i-d_p j)/Z$. Every candidate satisfies $\lambda P f-(1-\lambda)Q f\le c$. Therefore its error is at least

$$
\max(0,\lambda a-(1-\lambda)b-c).
$$

Linear interpolation along the final segment gives $u+v=a+b$. The expression before truncating at zero equals $a-u=v-b$, proving attainability as above. For increasing scores filling missing entries toward the higher target can only expand every relevant support bound. These same assignments attain that frontier. For arbitrary scores use the wildcard relaxation and label the result a lower bound. A zero means only that these aggregate targets are compatible under the stated assumptions.

[Implementation](../footprint_atlas/calibration.py) uses exact fractions internally. [Independent verification](../scripts/check_calibration.py) fits explicit linear programs with one variable per distinct word and an error variable. The 2,304 optima for the reporter samples agree to within $5\times10^{-8}$ in probability. Tables are rounded for export.

### Sampling sensitivity on the earlier difference-only test

Under independent bounded rows within each comparison, a one-sided allowance for the difference in means is

$$
\sqrt{\tfrac12(1/n+1/m)\log(360/0.05)}.
$$

The [plan](EDGES.md) allocates 360 checks across 24 later pairs of samples, three TF summaries and twelve combinations of read mapping, representation and score class. Apply a lower allowance to the target and an upper allowance to the proxy. For the population supremum the population-optimal score is fixed before sampling, and the empirical supremum dominates that score's empirical value. This justifies a **one-sided upper** allowance even after empirical maximization. We make no analogous lower claim about the selected score. The bound does not handle library clustering or earlier inspection. The separately reported two-rate minimum errors are empirical.

## 4. How many missing calls could erase an apparent relationship?

For positions A and B, let $a,b,c,d$ count complete patterns 00, 01, 10 and 11 in that order. When both A groups exist the probability gap for B is $d/(c+d)-b/(a+b)$ and has the sign of $ad-bc$. Let $u,v,e,f,w$ count `0?`, `1?`, `?0`, `?1` and `??`. To bound the gap with no assumptions, enumerate the size of the A-positive group. For a minimum put as many available B-zeros as possible in that group and as many B-ones as possible in the other. Both choices are simultaneously attainable. Reverse for the maximum. If a possible group is empty, explicitly flag that case and calculate limits among defined results only.

To challenge a positive observed sign count added **opposite** patterns. For a negative sign flip the B codes and count added **matching** patterns in the original orientation. Consider the positive orientation. Set $M=u+v+e+f+w$. With $s$ additions to 01 and $t$ to 10, $s+t=k$, feasibility requires and suffices that

$$
(s-u-f)_+ + (t-v-e)_+ \le w,
$$

where a positive part is $\max(0,x)$. Only the doubly missing rows can cover the two shortages. The minimum and maximum number $j$ of the remaining rows put in 00 are

$$
j_{\min}=(u-s)_+ + (e-t)_+,\qquad
j_{\max}=M-k-(f-s)_+-(v-t)_+.
$$

For the minimum, spend the two opposing allocations on `0?` and `?0` first, then other compatible rows. Use any remaining doubly missing rows in 11. For the maximum prefer `?1` and `1?` first, putting leftover free rows in 00. At fixed split, the completed determinant is a concave quadratic in $j$. The gap is also concave, since it is one minus two nonnegative multiples of reciprocals of positive affine denominators. Both minima occur at endpoints. Each still-incomplete row placed on the diagonal can move to an allowed opposite cell without increasing the gap. Thus the worst case under a cap uses the whole cap, up to $M$. A binary search finds the first cap reaching zero or reversing the sign. [Implementation and witnesses](../footprint_atlas/link_evidence.py) are checked against [exhaustive small tables](../tests/test_link_evidence.py).

## 5. Distinguish a label frequency from dependence

For a frozen rule use the one-sided Fisher tail on its success counts. For a chosen pair use the [conditional law](../resolution/METHODS.md) fixing both site totals on each version and pooled pattern counts. Under a common odds ratio, let $X,Y$ denote the two original four-cell vectors and $r=(1,-1,-1,1)$. Alternatives have $X-kr,Y+kr$. Their weights are proportional to

$$
\prod_{i=1}^{4} {X_i+Y_i\choose X_i-kr_i}.
$$

An increase in overlap favors the AND rule, a decrease favors OR. At fixed margins each unit of $k$ adds two counts to the edited-minus-original AND difference for equal group sizes and subtracts two for OR. The expected change under equal odds can be large because the one-site rates can change. The conditional probability gap and the odds ratio use different scales.

Each later test compares the first half of one version with the second half of the other, then swaps halves. For a fixed direction take the **larger** inclusive tail. This is a conjunction and needs no independence across the two checks. Repeating with the most favorable attainable tails tests whether a cutoff could be reached. For the [exhaustive comparison](ALL_PAIRS.md) try both signs, take the smaller of the two conjunction probabilities, multiply by two and by the number of edit–pair combinations and cap at one. The [independent implementation](../scripts/check_order_panel.py) enumerates direct binomial weights for all pairs.

Conditional sampling calculations assume independent draws within each comparison, valid seed separation and the specified null. They do not correct for model error or every prior analysis of the archive. No test on simulations establishes a physical interaction.
