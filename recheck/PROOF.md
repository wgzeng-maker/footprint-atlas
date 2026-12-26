# Which pairing conclusions are identified?

[Plain-language results](README.md) · [Counts](results/reference.csv) · [Checks for measured reporters](../swaps/PROOF.md)

**Claim.** On the measured original mouse panel we can tell which of two fixed forecasts has lower absolute error on jointly readable rows. Even prescribing a single plausible total at every position does not settle the winner over *all retained rows*. We exhibit both winners while sharing unknowns across every pair in a window.

These results concern marks in this archive. They make no assumption about a protein's identity, the physical plausibility of every completion, or the frequency of a hidden state. They establish limits under stated observation rules. They do not establish an impossibility for richer measurements or other biological models.

## What the forecasts see

For a pair, use only the jointly readable rows. Let `n` denote their number, `l,r` the numbers with left and right protection, and `d` the overlap. We target `d/l`. In the evaluation set `l ≥ 5`. Separate totals bound `d` by `max(0,l+r−n)` and `min(l,r)`. Any integer between them works, since the other counts must be `l−d`, `r−d` and `n−l−r+d`.

The link parameter is log odds `θ`. For a working conditional model, an overlap `t` receives weight

```text
choose(l,t) × choose(n−l,r−t) × exp(θ t).
```

At zero log odds this counts the ways to place the right protections among the rows. Multiplying by the odds ratio once per overlap gives Fisher's noncentral hypergeometric law. Normalize over feasible integers. Use its mean divided by `l` as the forecast and minus the log probability at `d` as a second score in nats. This working likelihood does not imply independent pairs.

[reference.py](reference.py) uses offsets `t−d` and divides the weights by the weight at `d` for numerical stability. This leaves the prediction invariant when the target overlap changes at fixed totals. The fitted features are a constant, piecewise linear log distance with knots at 30 and 120 bases, the two measured site frequencies, their absolute difference, the missing fraction, and the two predicted site frequencies. The pairing model adds half the model log odds, estimated with half a count added to each cell. These features are fixed in the [plan](SEPARATE.md).

Fit log odds as a linear predictor on all other windows, with penalty `sum(β²)/2`. The likelihood gradient in log odds is the weighted mean of `t−d`, and the second derivative is the variance. The identity penalty makes the Hessian positive definite. Newton iteration uses a decreasing line search. The check in [test_reference.py](test_reference.py) alters **every** overlap of the held-out window while keeping the other data and margins unchanged. Its forecast does not move.

For the separate simulation exercise, [predict.py](predict.py) plugs the odds into a two-by-two probability table at supplied later margins. This uses a continuous overlap, in contrast to the reference count score. It reads no later edited overlap to make those forecasts.

## Switch the target and freeze predictions

Let `a` be the margin model forecast and `b` the pairing forecast from the leave-one-window-out run. Freeze both at the seven decimal places in [calibrated.csv.gz](results/calibrated.csv.gz). For a possible completed fraction `q` define the gain in percentage points as

```text
g(q) = 100 × ( |a−q| − |b−q| ).
```

Positive favors pairing. For `b > a`, this function is constant up to `a`, increases between the forecasts, then is constant above `b`. It is reversed when `a > b`. Thus it suffices to check the endpoints of the feasible range for `q`. The triangle inequality bounds the absolute gain by `100 |a−b|`. **We do not refit or supply newly completed site totals to the models.** A model retrained on complete molecules answers a different question.

For partial measurements use the table below. `1` means a protected call, `0` an accessible call and `?` an unknown call. Letters are counts.

| Left / right | 0 | 1 | ? |
|---|---:|---:|---:|
| 0 | A | B | E |
| 1 | C | D | F |
| ? | G | J | U |

Without restrictions the smallest conditional fraction is `D/(C+D+F+G+U)`. Make the missing right in `F` zero, use `G` and `U` as protected-left failures and exclude `J`. The largest is `(D+F+J+U)/(C+D+F+J+U)`. Use every possible success and exclude `G`. The positive group size is guaranteed here. Both constructions keep the four observed cells unchanged.

## Prescribe every single-site total

For each column with `m` unknown calls and known protected fraction `r` prescribe `round(m r)` additional protected calls, rounding halves up. This choice is explicit, reproducible and independent of either predictor. It is one sensitivity assumption. Let `p` and `q` now denote those **counts** for the left and right. Their capacities are `G+J+U` and `E+F+U`. Both constructions have denominator `C+D+F+p`. Write `[x]+ = max(0,x)`. The smallest and largest overlap counts are

```text
minimum = D + [ [p−G]+ + [q−E]+ − U ]+
maximum = D + min(p,J) + min(q,F) + min(U, [p−J]+, [q−F]+).
```

* To minimize, first use the free opportunities opposite a known zero, in `G` and `E`. Among remaining positive assignments, each double blank can take one without overlap. Put them on distinct rows as far as possible. If one side needs more than `U` slots its excess goes opposite known ones. The remaining unavoidable overlaps count one per positive beyond the first `U`. The capacity bounds guarantee this allocation works.
* To maximize, give priority to known ones in `J` and `F`. Moving an assigned positive from a double blank to an unused known one loses at most one overlap and gains one. Pair the residual positives in the double blanks until one side or the double blanks run out. Extra positives can use the remaining slots.
* For a single pair, any two fixed-size subsets can be connected by swapping one chosen row with one unchosen row at a time, on one side at a time. Each swap changes the overlap by at most one. Thus all intermediate **integer overlaps for that pair** are attainable. A joint score across pairs need not have a continuous set of values.

One reference calculation assigns the unknown positives uniformly and independently **between columns**, preserving the prescribed totals. If `v` left positives land in `U` and `i` in `J`, the number of possible left assignments is `choose(U,v) choose(J,i) choose(G,p−v−i)`. Now `F+v` of the unknown right cells are opposite left positives. Assigning `t` of the right positives there has multiplicity `choose(F+v,t) choose(E+U−v,q−t)`. Multiply these counts, accumulate at `D+i+t` and normalize by `choose(G+J+U,p) choose(E+F+U,q)`. [fixed_marks.py](../footprint_atlas/fixed_marks.py) uses integer weights and exact fractions. [Exhaustive tiny tables](../tests/test_fixed_marks.py) verify the bounds and full mass function. Expected losses add even when pairs share a column.

## Why independent bounds across pairs are insufficient

When pairs share a position, a missing call on a particular row **must take the same value everywhere**. Give each unknown cell a single binary variable. Each pair has a completed left count `L` and an overlap `K`, the sum of products of its left and right labels on each row. To put its fraction beyond a desired threshold `t` impose `K ≥ tL` or `K ≤ tL`. For fixed totals, `L` is known. Clip the required integer count to the feasible interval. Add one equality per position for its prescribed number of missing positives.

A mixed-integer solver proposes labels. For an increasing constraint a product of two unknowns can use an auxiliary `z` between zero and each factor. For a decreasing constraint require `z ≥ x+y−1` and `0 ≤ z ≤ 1`. The actual binary product is always allowed and can only improve the corresponding inequality. Crucially, the verifier discards all auxiliaries. It checks every known call, binary label, applicable quota and **actual** fraction and gain with integers or rational arithmetic. Finding no solver proposal would leave the result unsettled.

The same construction can use only the rows with a known call at or to the left of the first position and another at or to the right of the second. This is a coverage proxy. The retained set can differ by pair. Every jointly readable row remains. We impose no whole-column quotas in this separate check. If all one-pair endpoints cannot be witnessed at once, [span.py](span.py) tries subsets, largest gain ranges first. It charges every remaining pair its most adverse possible loss and checks the guarantee directly on a shared completion. This gives inner guarantees and outer bounds, without claiming sharpness for the span analysis.

## Results

All rows below use the same 275 target pairs and equal pair weights. A negative number favors the control. Each extreme uses its own assignment. No fabricated read is presented as a measurement.

| Model draws | Retained rows and restrictions | Lower and upper outer bounds, points | Gains demonstrated by consistent assignments |
|---:|---|---:|---:|
| 192 | All, no quota | −4.827 to +4.827 | Both endpoints reached |
| 192 | All, fixed site totals | −4.388 to +4.359 | Both endpoints reached |
| 192 | Spanning rows only | −3.236 to +3.903 | At most −3.016 and at least +3.891 |
| 128 | All, no quota | −4.565 to +4.565 | Both endpoints reached |
| 128 | All, fixed site totals | −4.161 to +4.106 | Both endpoints reached |
| 128 | Spanning rows only | −3.053 to +3.683 | At most −2.785 and at least +3.636 |

Numbers are rounded for display. The two span constructions attain 256 and 273 of 275 one-pair endpoints for the 192-draw forecasts. The median fraction of rows retained by that rule is 72.20%, and the median jointly readable share among them is 83.43%. For the unrestricted target the narrowest interval is still wider than 26 points. No pair passes the illustrative 5- or 10-point width requirement. Independent uniform completion at fixed totals gives a mean gain of +0.316 points, with +1.247 in R and −0.459 in W. Those signs depend on an arbitrary missingness assumption.

[Unrestricted checks](results/witness.csv) · [Pair details](results/fixed_sites.csv.gz) · [Fixed totals](results/fixed_summary.csv) · [Spanning check](results/span.csv) · [Test implementation](test_reference.py)

```sh
make evidence-mouse
```
