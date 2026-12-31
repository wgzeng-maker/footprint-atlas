# How much can the other DNA versions constrain an unknown overlap?

[Results](README.md) · [Plans](PLAN.md) · [Exact checker](grid.py) · [Small examples](test_series.py)

This is a test of **a proposed invariance**. At one pair of positions each sequence has two known rates `a,b` and a joint rate `q`, or a range `[L,H]` for that joint rate. Supply the single rates on the same set of records used to compute the joint rate. With unrelated populations on each version, every target value in

`max(0,a+b−1) ≤ q ≤ min(a,b)`

is possible, regardless of how many other versions are supplied. Indeed the four probabilities are `1−a−b+q, b−q, a−q, q`. Any value in the interval makes them nonnegative, and we can combine separate populations by a product construction. All statements here concern probability masses, allowing continuous splitting. Count discreteness in a future sample is a different constraint.

## What changes if the same two rankings apply everywhere?

Let `U,V` be two uniform ranks in a common hypothetical population. Their dependence is unrestricted. Version `i` is positive on the left for `U ≤ aᵢ`, on the right for `V ≤ bᵢ`. Every version gets its own thresholds. The restriction is that **one joint distribution of U and V** must work for all versions. This is a copula model for binary responses. It places no order on the DNA versions, and assumes neither a time course nor a physical pairing of molecules across samples.

The copula need never be identified. Place vertical and horizontal lines at every supplied threshold, including those of a hidden target, and at zero and one. Assign nonnegative mass to each rectangle. Row and column totals must equal the respective interval lengths. The sum in the rectangle from the origin to `(aᵢ,bᵢ)` gives `qᵢ`.

**Equivalence.** Any copula induces such masses. Conversely spread each mass uniformly inside its rectangle. The row and column equations give uniform marginals. Every requested rectangle has exactly its specified mass. Thus the finite constraints are necessary and sufficient, including for singular copulas. Repeated thresholds need one line. Adding an extra target threshold can always split existing rectangles proportionally.

**Training.** Minimize the common nonnegative tolerance `e` with `Lᵢ−e ≤ qᵢ ≤ Hᵢ+e`. Exact observed fractions have `Lᵢ = Hᵢ`. At this minimum, minimize and maximize the target overlap without supplying its observed value. Both extrema are attained on a bounded, closed feasible grid. Every value between them is feasible by mixing the two grids. We use the midpoint as specified in advance. It minimizes worst absolute loss *within that interval*. A held measurement may lie outside it. No sampling coverage is guaranteed.

## A cheaper comparison using every two versions

Write `xᵢ = (aᵢ,bᵢ)`. The extra area in probability mass that a new rectangle can gain is at most

`d(i,j) = max(0,aⱼ−aᵢ) + max(0,bⱼ−bᵢ)`.

The gain lies in the union of two strips whose probabilities are their widths. Thus `qⱼ−qᵢ ≤ d(i,j)`. Swap i and j for the other bound. For two versions alone these constraints and the individual bounds suffice. In the [two-version construction](../movement/PROOF.md), substitute `g = 2(qⱼ−qᵢ)−(aⱼ−aᵢ)−(bⱼ−bᵢ)`. Its exception mass is exactly the largest positive violation of either directed inequality. Zero gives the required matching, with nested positive sets at both positions.

Let `fᵢ` and `uᵢ` be the lower and upper individual bounds. All directed inequalities taken together (allowing a different matching per pair) require at least

`e₂ = max(0, maxᵢⱼ[Lⱼ−Hᵢ−d(i,j)]) / 2`.

This suffices for consistently chosen values across all pairs. For any `e ≥ e₂`, use

`qᵢ = max(fᵢ, maxⱼ[Lⱼ−e−d(i,j)])`.

The self term gives the required lower bound. Every term is at most `Hᵢ+e` by construction and at most `uᵢ` since `Lⱼ ≤ uⱼ ≤ uᵢ+d(i,j)`. The directed triangle inequality for `d` and the strip inequality for `f` give all the pair restrictions. To fix the target t at any trial value, add it with a zero-width interval and no tolerance. The same argument with version-specific lower and upper bounds gives the sharp interval for this relaxation,

`[max(fₜ, maxᵢ[Lᵢ−e−d(t,i)]), min(uₜ, minᵢ[Hᵢ+e+d(i,t)])]`.

When comparing widths we use the **same** tolerance as the full training grid. That isolates what simultaneous consistency adds. Measuring the difference between the two minimal training tolerances answers a separate question.

### When all these comparisons are enough

Suppose we can order the points so that each coordinate is monotone along that order. The directions can differ. Include the target when making a statement about prediction. Glue together the adjacent two-version matchings by sampling the next pair of binary outcomes conditional on the preceding pair. Zero-probability rows may be dropped. The adjacent marginals agree, so induction gives the prescribed distribution on every version. The positive sets at each site are nested by transitivity. Within the layers formed by consecutive sets, assign uniform ranks between the corresponding thresholds, reversing the order for a decreasing coordinate. This produces one pair of ranks for the entire panel. Thus in this case the two-version constraints give the full answer even for interval data. This construction proves existence only. It supplies no biological time or molecular trajectories.

### When separate comparisons miss a restriction

Here is a constructed example with no sampling noise. Each cell is the fraction positive at both positions.

| Left rate | Right 40% | Right 60% |
|---|---:|---:|
| 40% | 10% | 30% |
| 60% | 30% | 30% |

Every two points satisfy both inequalities. A shared grid would assign `30−30−30+10 = −20` percentage points to the middle rectangle. This is impossible. Each of the four values can correct at most its own error, so a tolerance of at least five points is necessary. Replacing the four entries by `15,25,25,35` works. With the lower right entry **hidden** and the other three fixed at their original values, the pair inequalities permit 30–50%. The common grid requires exactly **50%**. [Tests](test_series.py) check feasible masses and matching bounds for both claims.

## Missing observations

Complete-case results refer to records readable at both sites. The population may differ between versions. In the second fit, we fix the number of positive blanks at each site to the rounded observed fraction times the number of blanks. We use [exact overlap limits](../footprint_atlas/fixed_marks.py) for those budgets and relax the count interval to a continuous one. Feasibility can overstate what an integer completion could achieve. Separately we check the [two-table exception](../movement/PROOF.md) allowing any missing labels. One positive exception rules out a perfect global fit for those archived counts under every completion. Passing every separate comparison still leaves open the possibility of a global contradiction. We do not infer a unique filling or test simultaneous feasibility under arbitrary missing totals.

## Verification and relation to prior work

For a minimization with nonnegative mass vector `x`, equality rows and upper-bound rows, let `A,b,c` denote coefficients, row limits and costs. A vector `y` with nonpositive weights on the upper bounds and `Aᵀy ≤ c` implies `bᵀy ≤ cᵀx` for every feasible allocation. If these two values agree at a feasible allocation, it is optimal. Maximization uses the negative cost.

[HiGHS through SciPy](solve.py) proposes a support and dual vector. We recover exact rational masses from the active rows. [The checker](grid.py) scales to integers, verifies all constraints and checks zero slack times weight and zero mass times reduced cost. Either failure stops the analysis. Every compressed certificate contains a task ID and two sparse `index=value` vectors. Grid order is increasing left threshold, then increasing right threshold, with tolerance last if fitted. Dual rows follow left strips, all right strips except the redundant final one, then upper and negated lower bounds in version order. A fresh solve may give a different equally optimal grid. Displayed rates are rounded. Odds forecasts use floating point. Exactness applies to the optimization on the supplied counts.

This application draws on [Kujala & Dzhafarov on binary couplings](https://arxiv.org/abs/1503.02181), [Tankov on improved Fréchet bounds](https://arxiv.org/abs/1004.4153) and standard linear programming duality. The contribution here is an auditable test on these particular footprint panels, with hidden outcomes and explicit controls. We make no priority claim for transport, copula bounds or linear programming.
