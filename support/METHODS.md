# Scope and proof of the support calculation

This extract explains the fixed-grid calculations used by Footprint Atlas. See the [study report](../reliability/REPORT.md) and [validation methods](../reliability/METHODS.md) for their application.

## 1. Observations and the fixed caller

A row consists of strictly ordered integer coordinates and a call at each coordinate, with 0 accessible, 1 protected and −1 unrecorded. A *completion* assigns 0 or 1 to every −1 independently of all recorded values. This defines a set of possibilities. It places no prior probabilities on them. Missing values due to truncation are also free variables on that grid. There is no variable at every intervening DNA base.

We use the MIT-licensed [paper functions](vendor/call_states.py) with their published constants. First they classify protected stretches. Then they classify accessible stretches, allowing a short footprint inside a broad opening. The second pass leaves protected size labels unchanged. Paper codes are −1 unresolved, 0 accessible, 1 linker, 2 short and 3 long. Keep the raw matrix separately. In particular, the same numerical 1 has different meanings in the raw and annotated matrices.

A row with fewer than three recorded positions bypasses the length calculation. The original code can still return a short label on a raw 1 in this case. We preserve that output and exclude these fallback rows from direct label tallies. Frequency bounds on a supplied grid of at least three positions still include them, with missing positions allowed to vary. On shorter grids the annotation command emits zero as the unavailable support mask. Pair comparisons need at least three positions on the grid.

## 2. One position, any number of missing calls

For coordinates `p[0] ... p[n−1]`, let `L(i)` be the midpoint of `p[i−1]` and `p[i]`, with `L(0) = p[0]`. Let `R(j)` be the midpoint of `p[j]` and `p[j+1]`, with `R(n−1) = p[n−1]`. The published length for a fully specified protected run from `i` to `j` is `R(j) − L(i) + 1`. Keep half-base values. If the run touches a grid end and is shorter than 50 bp, censor it. Otherwise use short for lengths below 70 and long for lengths of at least 70. These are operational cutoffs.

**Exact feasibility.** A maximal run from `i` to `j` is achievable precisely when its interior including both endpoints contains no recorded zero and each immediate grid neighbor outside the run, if present, can be zero. Necessity follows from maximality. For sufficiency, assign all missing entries in the interval to one and all other missing entries to zero. The resulting complete row has that maximal run. A focal raw zero is also possible whenever the focal entry is missing or already zero. These cases exhaust all complete rows.

[stability.py](stability.py) stores a union of possibilities as bits.

| Bit | On some complete row |
| ---: | --- |
| 1 | Focal raw zero. We pool accessible, linker and censored accessible, since none is a protected size. |
| 2 | Focal raw one in a protected run censored at an edge. |
| 4 | Short protected label. |
| 8 | Long protected label. |

For example, `12` permits short or long. `9` permits a raw zero or a long protected label. A singleton support set agrees with the original size exactly when its value equals that size's bit. Separate this property from exact run membership and from certainty in protein identity. The algorithm does not resolve linker versus accessible labels on completion.

**Efficient calculation.** For a fixed start, length grows with the endpoint. Except for the last endpoint, which is checked separately for edge censoring, each class restricts the endpoint to an interval of indices. Binary searches on the common right boundaries find those intervals. A reverse cumulative minimum caps the endpoint before the next observed zero. A cumulative maximum finds the latest endpoint at that cap whose next entry could be zero. Reject an endpoint before the class interval or a start preceded by a recorded one. The furthest permitted endpoint covers all columns any shorter feasible run of that class at the same start would cover. Take the running maximum of reachable endpoints across starts, separately for each class. A column is covered exactly when this running maximum reaches it.

This gives `O(n log n + r n)` work and `O(r n)` working space for `r` rows. No enumeration of the exponentially many full rows is needed. The witness function independently enumerates intervals around a chosen anchor, fills a concrete molecule for each possible outcome, and replays it through the authors' functions.

**Stretches and missing entries.** A span is one contiguous positive size segment in the original annotations on a row with at least three calls. The code can bridge missing columns. Compare only the directly protected members when asking if its size is fixed. A single missing interior call can divide the span even if every measured member keeps the same size. An exact span also requires known immediate endpoints and no internal missing marks.

## 3. Gaps in the assay design

On a directly protected position, require a recorded zero on each side before relaxing midpoint placement. Make a separate assumption that consecutive protected grid calls in a completed run belong to one connected stretch and the boundaries can fall anywhere on integer DNA bases between the run and the nearest outside zeros.

* The shortest possible length runs from the first to the last consecutive known one around the anchor, inclusive. All neighboring missing calls can be zero. Bring each boundary up to the protected endpoint.
* The longest possible length equals the distance between the nearest directly recorded zeros, minus one. Fill all missing entries between them with ones and extend to the bases immediately inside those zeros.

Both extremes are achievable. Compare the minimum and maximum to the cutoff. An unbracketed anchor stays unassessed. Direct support in **both** conventions requires the same unique size under the original completion calculation and under flexible boundaries. The integer-base calculation does not have to reproduce the midpoint caller's rounding. The complete-model sensitivity uses the union of these outcomes and the original label. Without a bracket on either side, a protected point may take either size or be censored in this conservative sensitivity.

If a real stretch can split in an unassayed gap, the connected-run assumption can fail. In particular, two protected sites 100 bases apart do not prove protection in the 99 bases between them. Without any continuity assumption a protected point may be isolated. This is why the method does not certify physical binding.

## 4. Exact joint evidence

For two ordered sites, ask whether both have long labels and, if so, whether they lie in one run or separate runs. This implementation requires the long cutoff to be at least the protected edge threshold, as it is at the published settings.

A long run stays long when expanded. Setting all missing calls to protected simultaneously realizes every individually possible long label. Therefore both are possible precisely when each is possible. Both are forced precisely when each is forced.

* **Same run possible.** Both are possible and no recorded zero separates them. The all-protected fill achieves it.
* **Same run forced.** Both are forced and every intervening site is a recorded one. Any intervening unknown could be a zero.
* **Separate runs forced.** Both are forced and at least one recorded zero separates them. With no recorded zero the all-protected fill connects them.
* **Separate runs possible.** Both are possible and there is a recorded zero between them, or an intervening unknown can be set to zero while leaving a long run on either side. To test a candidate cut, extend each side to its nearest recorded zero or grid edge. If either longest attainable side is too short, no smaller run can succeed. If both are long enough, assigning all other unknowns to one gives a witness.

[links.py](links.py) preprocesses the possible separators once per row. Prefix counts then answer each pair query in constant work per row. For adjacent columns a split is impossible under this definition. The exploratory pair screen requires an intermediate column. Measured tallies include adjacent pairs.

**Conditional proportions.** Across rows, write `s` and `S` for the counts forced and allowed to be one run. Use `d` and `D` for forced and allowed separation. The sharp interval for the share of same-run outcomes among rows with two long labels runs from `s/(s+D)` to `S/(S+d)`. For the lower end, make every possible separation occur, retain forced joins and remove optional joins by making an endpoint non-long whenever possible. For the upper end, reverse those choices. Outcomes can be selected independently across rows. If a denominator vanishes, the only nonempty conditional groups give 1 for the lower limit or 0 for the upper limit. If no row can have both labels, the conditional proportion is undefined. A lower bound of zero on group size means the interval is conditional on a nonempty group.

Each event interval is sharp under its specified assumptions. Endpoints for unrelated events need not occur in one global completion. The intervals describe the supplied rows. They do not quantify uncertainty from sampling the population.
