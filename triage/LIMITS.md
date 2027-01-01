# What can a screen guarantee for a skipped version?

[Budget study](README.md) · [Proof check](test_triage.py) · [Witness at each deferred base](results/witnesses.csv)

**Without some link between versions, even a perfectly known first substitution gives no guarantee about a second one.** This is an information limit for the person looking only at the results of a screen. It does not say that SMFNet can output every example below. Access to the fixed generator, more predictions, experimental measurements or a justified model relating substitutions can restrict the answer.

## Question

Suppose we know every original call, every pilot call the policy paid for, and every follow-up it retained. We can even give the screen the exact probe coordinates and sequences of the skipped alternatives. We do not supply an equation tying different DNA sequences to their outcomes. Can we tell whether a skipped edit will have **any** pair changing agreement by ten percentage points in one direction in both later batches?

For any skipped edit, copying the original later tables gives zero changes everywhere. The pilot calls remain untouched. Here is the opposite construction. It works even if the original batches differ and we require the **same** pair and direction in both.

## Three positions suffice

Take any three retained binary positions. At a pair, let u and v be the original fractions agreeing in the two batches. If we set the skipped version to disagree on that pair on every row, the smaller drop is `min(u,v)`. If we set it to agree on every row, the smaller rise is `1−max(u,v)`. Both are possible. We can set the two columns equal or complementary and fill all other columns freely. No alternative can have a larger common change on this pair than

`max(min(u,v), 1−max(u,v))`.

**On at least one of the three pairs this quantity is at least one third.** Suppose it were smaller on all three. At each pair, one batch would have agreement above two thirds and the other below one third. In each batch the probability that a uniformly sampled row misses even one of the three majority outcomes is strictly less than one, by summing three probabilities each below one third. So some row in each batch must match all three majority outcomes. Those two rows would have complementary agreement patterns.

That is impossible. Three binary positions have either one agreeing pair or three. Two complementary patterns would have three agreements in total, yet the sum of two odd numbers is even. This proves the bound. It is sharp. Let all pairs agree in one batch and rotate the single agreeing pair evenly in the other. With 64 rows, split the latter as 21, 21 and 22. The best common change is 22/64. [Executable check on all small tables](test_triage.py).

## What follows for the archive

After advancing half the bases per dense region, 216 substitutions lack follow-up under this policy. Of them, 116 would have had no pilot either. Using just the first three retained sites and the two **original** batches, the [witness script](limits.py) found a choice allowing a change of at least 48/64 in both batches at all 100 deferred positions. These are adversarial completions, never estimated effects. We can independently choose the flag or no-flag construction for every deferred substitution.

| Target | Seen in follow-up | Unchecked versions | Sharp recall range from those results alone | Actual recall on the full archive |
|---|---:|---:|---:|---:|
| All flagged substitutions | 45 | 216 | 45/261 to 45/45 | 45/56 |
| Flagged alternatives without pilots | 19 | 116 | 19/135 to 19/19 | 19/27 |

Every intermediate **number of missed flags** is attainable. The finite set of attainable recall fractions has the endpoints above. The argument concerns the predeclared two-batch flag, not the underlying mean effect. If the pilot and later samples obey a known stochastic law, statistical limits can be informative even when deterministic guarantees fail.

## What an audit could establish

If H deferred **positions** out of N contain a flag and we randomly inspect n distinct positions without replacement, the probability of seeing zero is

`choose(N−H,n) / choose(N,n)`.

It decreases with H. To rule out more than g missed positions at one-sided 95% confidence **when zero are found**, take the smallest n at which this probability for `H=g+1` is at most 0.05. The audit must check every alternative at each drawn position. Its size and rule must be fixed first. No independent-sequence assumption is required. This statement covers the archive flags, with no guarantee for unseen regions or proteins.

With 100 deferred positions, even a zero-hit audit would need 95 positions to rule out a single missed position at this level. The expected total cost would be about 59,498 draws, above the 57,472 baseline. Allowing five misses requires 39 positions under the same zero-hit condition. The complete archive actually contains eight missed positions. No zero-hit audit was observed or assumed in the main results. [Exact table](results/audit.csv)
