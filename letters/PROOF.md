# A direct calculation for two, three or four versions

[Experiment plan](PLAN.md) · [Definitions and general solver](../series/PROOF.md) · [Implementation](../footprint_atlas/rank_grid.py) · [Check against the solver](verify.py)

**At most three versions.** Every choice of overlap values that works two at a time can use one joint distribution of ranks. This applies at any one pair of sites. It says nothing about whether a common distribution works across all sites.

**Four versions.** The only additional check needed here is a rectangle inequality at the two middle frequencies on each axis. The rectangle can reveal an inconsistency even when every two-version comparison passes. The formula below gives the smallest uniform adjustment to the overlap fractions with the single-site rates fixed.

## Prior results

The three-point extension result and the possibility of failure at four points are established. See [Mardani-Fard, Sadooghi-Alvandi and Shishebor (2010)](https://doi.org/10.1080/03610920903268857) and the [introduction to Klement et al.](https://link.springer.com/article/10.1007/s00362-022-01362-4). A related source is [Tankov on fixed copula values](https://arxiv.org/abs/1004.4153). Below we give a self-contained derivation for the implemented error criterion and check it against a general optimization. We make no priority claim for the formula.

## Notation

Let `xᵢ=(aᵢ,bᵢ)` denote the two individual positive rates on version i. A model with common uniform ranks U,V requires the joint positive rate to equal the probability of the lower-left rectangle `U≤aᵢ,V≤bᵢ`. For a tolerance `e≥0` we allow a value in `[Lᵢ−e,Hᵢ+e]`. In the main analysis L and H both equal the observed joint rate. For the interval version assume `max(0,aᵢ+bᵢ−1)≤Lᵢ≤Hᵢ≤min(aᵢ,bᵢ)`.

For points x and t, the increase in probability is at most the sum of the two new strip widths,

`d(x,t)=max(0,t₁−x₁)+max(0,t₂−x₂)`.

The [two-version argument](../series/PROOF.md#a-cheaper-comparison-using-every-two-versions) gives

`e₂ = max(0, maxᵢⱼ [Lⱼ−Hᵢ−d(xᵢ,xⱼ)]) / 2`.

For any `e≥e₂`, at any new point t define

* `l(t) = maxᵢ [Lᵢ−d(t,xᵢ)]` and `u(t) = minᵢ [Hᵢ+d(xᵢ,t)]`.
* `P(t) = max(0,t₁+t₂−1,l(t)−e)` and `Q(t) = min(t₁,t₂,u(t)+e)`.

The directed triangle inequality gives `P≤Q` everywhere. Both endpoints satisfy the directed strip inequalities and therefore are separately monotone and 1-Lipschitz along each axis. Every feasible shared distribution has value between them. For any new point t with value y in this interval, its two-version constraints against every original rectangle allow some choice of the original overlap in each supplied interval enlarged by e. This follows by intersecting `[y−d(xᵢ,t),y+d(t,xᵢ)]` with the allowed interval and the individual limits.

## Three versions by a middle point

Use the coordinatewise median as an extra point, with any value between P and Q. Match each supplied binary pair to this middle pair, using [nested positive sets at each site](../movement/PROOF.md). These matchings share the same middle distribution. Given the middle outcome, sample the other pairs independently according to their matchings. At each site at most one positive set needs to extend below the median frequency and at most one above. Equal frequencies force identical sets. Thus the sets are nested across all versions at each site. Assign uniform ranks within the consecutive layers at the two sites. This constructs one joint population. Hence the error is exactly `e₂`. For two versions this follows already from the matching.

## Four versions by four middle corners

Take the second and third smallest values of a as `x₀≤x₁`. Do the same for b to obtain `y₀≤y₁`. Use subscripts ij for values at `(xᵢ,yⱼ)`. Then the sharp uniform tolerance is

`e★ = max(e₂, (l₀₁ + l₁₀ − u₀₀ − u₁₁)/4)`.

### Why a central grid suffices

Clip each original point to the middle box. Each clipped point is a corner, including with ties. Suppose we can realize the four corners with values `cᵢⱼ` in their P-to-Q intervals. Match each original point to its clipped corner as in the median proof. Use the joint population of the four corners as the parent, then sample each outer point conditionally on its particular corner. For a given axis at most one threshold lies below the box and at most one above it. Interior values equal one of the two central thresholds, and their sets must be identical to the corresponding corner sets. This proves nesting over that axis, hence we recover uniform ranks at both sites. We never need a correspondence between observed molecules.

On the central grid the strip constraints and the individual limits already give nonnegative mass in the eight outer cells of the three-by-three grid. For example the top left strip has mass `x₀−c₀₁` and the opposite corner has mass `1−x₁−y₁+c₁₁`. The only remaining condition is nonnegative middle mass,

`c₀₀+c₁₁ ≥ c₀₁+c₁₀`.

When an axis collapses, zero-width strips have zero mass. As in the general construction, spread each positive cell uniformly.

### Exactly when can we fill the box?

The condition is `Q₀₀+Q₁₁ ≥ P₀₁+P₁₀`. Necessity follows immediately. To prove sufficiency let `h=y₁−y₀`. For column i, the possible vertical differences `δᵢ=cᵢ₁−cᵢ₀` lie in

`Iᵢ = [max(0,Pᵢ₁−Qᵢ₀), min(h,Qᵢ₁−Pᵢ₀)]`.

Each interval is nonempty since P itself works within the column. We need `δ₀≤δ₁`. The stated condition guarantees `min I₀≤max I₁`, using the strip bounds on P and Q. If the first interval lies wholly below the second, P already works. Otherwise take a common δ in their intersection and set

`cᵢ₀=max(Pᵢ₀,Pᵢ₁−δ)` and `cᵢ₁=cᵢ₀+δ`.

The interval constraints ensure both choices are allowed. The maximum of two nondecreasing 1-Lipschitz functions of x is again nondecreasing and 1-Lipschitz. This gives the horizontal constraints as well, proving sufficiency.

### Why clipping to individual limits does not change the formula

The box condition implies `4e≥l₀₁+l₁₀−u₀₀−u₁₁` before clipping. Conversely if the condition fails at some `e≥e₂`, all four relevant bounds must be set by the supplied observations. To see this, write `w=x₁−x₀`.

* If `Q₀₀=x₀` then `P₀₁≤Q₀₀` and `P₁₀≤Q₁₁`. Exchange axes for `Q₀₀=y₀`.
* If `Q₁₁=x₁` then `Q₁₁−P₀₁≥w` and `P₁₀−Q₀₀≤w`. Exchange axes for `Q₁₁=y₁`.
* If `P₀₁=0` then `P₁₀≤Q₁₁`. If `P₀₁=x₀+y₁−1` then `Q₁₁−P₀₁≥w` and `P₁₀−Q₀₀≤w`. Exchange axes for `P₁₀`.

Each would contradict failure. Thus failure implies `4e<l₀₁+l₁₀−u₀₀−u₁₁`. This proves the formula even at boundaries and tied coordinates.

## Verification

`python3 -m letters.verify` checks the formula against [a rationally certified grid optimum](../series/PROOF.md#verification-and-relation-to-prior-work). It uses SciPy only to propose solutions. All 12,238 results agreed, including every unordered multiset of two through four tables of depth three, all 625 assignments of overlap at the 40% and 60% corners on a ten-count grid and 1,008 successive four-version cases from the reporter study with measured or bounded overlaps. These checks exercise the algorithm. The proof establishes the claim for arbitrary valid probabilities.

The calculation is **conditional on fixed single-site rates**. The software leaves a missing-call comparison unresolved for this diagnostic. It cannot use these equalities to turn absent observations into measured protection. The score is a minimum adjustment to empirical overlaps. It is neither a significance test nor a transition rate.
