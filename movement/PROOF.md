# When two one-way shifts suffice

[Plain-language result](README.md) · [Plan](PLAN.md) · [Implementation](../footprint_atlas/thresholds.py) · [Independent tests](../tests/test_thresholds.py)

## What is being tested?

Take a left and right binary mark on two DNA versions. Allow the prevalence of each mark to change arbitrarily. At each site, suppose a common ranking of susceptibility applies to both versions. Only the threshold on that ranking moves. The two rankings can differ and can have **any dependence**. This allows persistent heterogeneity among molecules.

We compare distributions of binary marks. We never observe either ranking, or a pair of records belonging to the same molecule across DNA versions. This is a flexible mathematical control. It implies neither binding identity nor a model of biological time.

For a single site the model is equivalent to nesting the two positive sets in some hypothetical matching of the populations. Given common ranks, threshold sets are nested. Conversely, given nested sets of sizes `p ≤ q`, give their common members ranks uniform on `[0,p]`, additional members ranks uniform on `(p,q]`, and the remaining members ranks uniform on `(q,1]`. Ignore any empty intervals. This constructs uniform ranks preserving every binary label. We can do this separately for both positions within a **single matching**. Equal prevalences require identical calls at that site in an exact fit.

## Result for complete calls

Let `Dij` denote the change in fraction of pattern `ij`, edited minus original. Call `a` and `b` the changes at the individual sites and `g = D00 + D11` the change in agreement. The minimum mass of rows that must break a one-way rule at one or more sites is

```text
h = max(0, |g| − |a| − |b|) / 2.
```

This is positive exactly when `00` and `11` both increase and `01` and `10` both decrease, or when all four signs reverse. In that case `h` is the smallest of the four absolute changes. Our signed score is positive for an increase of `00` and `11`, negative for the reverse and zero for a possible fit.

**Relation to previous mathematics.** The complete-table compatibility criterion is established. In [Kujala and Dzhafarov, Theorem 14 and Remark 15](https://arxiv.org/pdf/1503.02181#page=11), take two pairs of binary variables and code their values as −1 and +1. The minimum expected **number of mismatching coordinates** equals the larger of `|g|` and `|a| + |b|`. Its excess over the minimum from separate sites is twice our `h`. Our objective counts **rows** that violate an orientation. The construction below attains both optima. This is a use of a probability result. It carries no claim about quantum biology. See also [ordered matching for larger annotations](../ordering/METHODS.md). We make no priority claim for the identity or for the incomplete-data extension.

### Proof for the row objective

Choose any orientation by flipping one or both bits in both versions. In that coding only increases are allowed. If `11` loses mass, at least that much of the original `11` mass has to match something smaller. If `00` gains mass, at least that much of the new `00` mass must come from something larger. In the alternating case, one of those two obstructions is present in every orientation. The smallest absolute change is therefore a lower bound even if the direction is chosen to minimize violations.

Now flip the coding so both marginal changes are nonnegative, `u = |a|` and `v = |b|`. Write `d` for the change at `11` after that flip. The changes in `00, 01, 10, 11` must be

```text
(d − u − v, v − d, u − d, d).
```

1. If `0 ≤ d ≤ u+v`, match as much as possible in each identical cell. Supply each deficit of a mixed cell from `00`. Send each surplus of a mixed cell to `11`. The total mixed surplus is `max(0,d−u)+max(0,d−v) ≤ d`. The remaining unmatched `00` can supply the remaining `11`. No mass moves backward.
2. If `d < 0`, both mixed cells grow. Original `11` has a surplus of `−d` that must go to mixed cells. Send the rest from `00`. The violating fraction is exactly `−d`.
3. If `d > u+v`, both mixed cells shrink. The new `00` needs `d−u−v` from those cells. Send the rest to `11`. The violating fraction is exactly `d−u−v`.

In cases 2 and 3 the cost equals the smallest absolute cell change. In this orientation `|g| = |2d−u−v|`, which gives the displayed formula. Every violating row moves backward at only one site. Summing the two coordinate mismatch rates gives `u+v+2h`, agreeing with the previous result. For integer histograms of unequal sizes, express both in units of the reciprocal of the least common multiple of their sizes. Every step uses integer mass in those units. The construction is one witness among potentially many.

## Exact endpoints with missing calls

Each version supplies nine counts in order `00, 01, 10, 11, 0x, 1x, x0, x1, xx`. An `x` can be either mark. We vary missing labels only. A missing probe created or destroyed by the sequence must first be dealt with in the shared-grid step. A known call stays fixed. A version with no rows has no defined result.

For a positive score, we want changes in `00, 11, −01, −10` all strictly positive. Reverse the roles of the versions for a negative score. To find the **forced** size in one direction, compute each of the four smallest possible signed changes separately using known and compatible counts. Take their minimum, clipped below at zero. This is exact since minimizing first over completions and then over four cells is equivalent to minimizing in the opposite order. Only one cell must reach its minimum. If neither direction is forced, some filling has zero score. To see this, connect two fillings by changing one incomplete row at a time. A move changes at most two cells, so the two strict alternating patterns cannot switch directly without a zero score somewhere along the path.

To find the **largest possible** positive score, place every partially known original record in the compatible mixed cell and every partially known edited record in the compatible equal cell. Each choice helps one component and avoids hurting another. Use original `xx` records to increase the mixed counts and edited `xx` records to increase the equal counts. The two allocations are independent. Within each pair of cells the best minimum is found by dividing the remaining count as evenly as possible **after allowing for the existing differences**. In integer mass units the objective is

```text
max over j = 0,…,k of min(A + j s, B + (k−j) s).
```

One line increases and one decreases. Check the two nearest integers to their intersection, clamped to the feasible interval. The smaller of the two optimized minima gives the best joint score, clipped at zero. Swapping the versions handles the negative side. These are sharp endpoints for one pair. Endpoints across different pairs need not be attainable together, and the interval can contain values skipped by count discreteness.

### A separate allowance for wrong observed records

For a forced direction of size `h` and table depths `n,m`, let an adversary replace up to `floor(r n)` and `floor(r m)` rows. Each replacement can reduce a chosen required change by at most one row's weight. Conversely, start from a filling that minimizes the weakest change and move records into or out of that cell until it no longer has the required sign. Each table has at least `h` mass available for that reduction. The first sufficient allowance therefore satisfies

```text
floor(r n) / n + floor(r m) / m ≥ h.
```

Changing one record at a time ensures that a zero score occurs before any opposite direction. Binary search on the grid of the common denominator gives the smallest allowance. This is a stress test, not an estimate of assay error.

## Sampling model for the human reporter panel

Assume independent categorical draws within and between the two versions in a comparison. At fixed pooled count for any cell, use an inclusive one-sided Fisher tail for a higher or lower fraction. Equality gives the largest tail under the one-sided null by monotonicity of the noncentral hypergeometric law. The p-value for an increase is maximized by allowing the original count to be as high as possible and the edited count to be as low as possible. One can see the monotonicity by adding a uniformly chosen marked position to a random allocation. The count in the edited sample can only stay fixed or rise by one. Reverse this argument for a decrease.

One direction requires **all four** cell signs in **every sample**. The null is a union. The maximum individual p-value tests the conjunction because rejection entails rejecting each true component of that null. We then correct the minimum of the two directions by `2 × 162`, capped at one. We require no independence across the four cells, samples or links for that correction. These conservative tests do assume independence of the reads used to form each two-sample test. Amplification and shared templates can violate that assumption. No such p-value is claimed for simulations or time trends.

## Checks

* [Unit tests](../tests/test_thresholds.py) enumerate all completions of small partial tables, all matchings at several equal and unequal depths, exact Fisher tails by a second calculation and adversarial row replacements.
* [Archive check](audit.py) counts differing bits directly on the packed columns. It computes the agreement bound at every pair independently of the diagonal-sign code, then checks every selected count and measured original.
* [Viewer check](../scripts/check_changes.cjs) verifies every selected matching's row and column totals, all four displayed differences, the exception mass and the tabs and filters.
