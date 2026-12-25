# Models, guarantees and limits

For a plain-language account see [the report](REPORT.md). All statements of exactness refer to finite tables of marks and a fixed classification rule. They supply no model of biological time.

## 1. Measurement convention

Let $p_0<\dots<p_{n-1}$ be integer coordinates of assay positions, with $n\geq3$. A row $x$ takes values 1 for protected, 0 for accessible and −1 for unrecorded. A completion retains every 0 and 1 and gives each −1 either binary value. It makes no assertion about unassayed bases. Every possible completion of the fixed grid has equal **logical status**. There is no uniform probability assumption on those completions.

We run the [authors' functions](../support/vendor/call_states.py) in their original two-pass order. A run of ones in a completed row spanning columns $a,\dots,b$ uses

$$
L_a=\begin{cases}p_0&a=0\\(p_{a-1}+p_a)/2&a>0,\end{cases}
\qquad
R_b=\begin{cases}p_{n-1}&b=n-1\\(p_b+p_{b+1})/2&b<n-1.\end{cases}
$$

It is long at $R_b-L_a+1\ge c$. The published $c=70$ is at least the 50-base trim threshold for a protected edge. Under $c\geq\mathrm{border}$, growing a long run into an edge cannot censor it. In incomplete input the original code scans the subsequence of valid marks, can span uncalled columns, and uses adjacent grid positions for the boundaries. A label can therefore cover a missing reading. We keep the raw mask separate. Only direct protected anchors on rows with three or more observed sites can produce a positive proposal in this study.

## 2. One extra pass for checking a proposed association

For two anchors $i<j$, give a completed row the category $Z=0$ if either endpoint lacks a long label, $Z=1$ if they have different long runs, and $Z=2$ if the long run is shared. These are analysis categories, distinct from the authors' label codes.

**Lemma.** Changing any subset of zeros to ones cannot decrease $Z$. Each existing long run can only remain, grow or merge. A shared protected run cannot acquire a separator. This proves monotonicity under the cutoff condition above. Write $Z_-$ for the all-zero fill and $Z_+$ for the all-one fill of the missing entries. Since both extrema are attainable, $Z$ is invariant exactly when $Z_-=Z_+$.

**Corollary for positive proposals.** A proposed join is guaranteed exactly when $Z_-=2$. A proposed separation in our definition already has a directly observed accessible mark between the anchors. Thus $Z_+\le1$, and the separation is guaranteed exactly when $Z_-=1$. The original proposal and **one** added all-zero pass suffice. This does not assert that a negative, unobserved or missing proposal is itself stable. [Public implementation](readout.py) · [independent comparison with both extremes](logic.py)

Only a local region of the original row is used as the reference in masking tests. Both anchors must be direct ones. Moving left from the left anchor and right from the right anchor, the first value other than one must be a known zero on each side. All interior values must be observed. The two outside zeros bracket the relevant runs, so completion of remaining values cannot change the category there.

## 3. The fractional target needs another calculation

A row with $Z_-=0$ and $Z_+=2$ might admit $Z=1$ as well. Monotonicity supplies no answer. To test whether a separation can occur, first ensure both endpoints can be long. An existing interior zero then suffices. Otherwise each candidate for a separating zero must be an unknown strictly between the anchors. Try it as the only new zero in an otherwise maximally protected fill. It works precisely if the resulting flanking runs are both long. Necessity follows by growing the runs of any witness while preserving that zero. Sufficiency follows from the constructed completion. The [existing exact grid routine](../support/links.py) precomputes maximal lengths to the left and right of every possible cut, and checks a prefix count of cuts for each pair. The stronger conservative comparator accepts any interior zero or unknown when the two long labels are jointly possible, without checking lengths. An even looser rule permits every category between $Z_-$ and $Z_+$.

Let $s,S$ be the counts of rows forced and allowed to join. Let $d,D$ be the corresponding counts for separation. The fraction of interest is the number joined divided by the number with both long labels. For a nonempty denominator its sharp limits are

$$
\left[\frac{s}{s+D},\quad\frac{S}{S+d}\right].
$$

The minimum is attained by separating whenever possible and avoiding every optional join otherwise. Avoidance is possible because an optional join that cannot separate must permit category 0. The maximum follows by joining whenever possible. Choices may be made independently **across rows**. A pair of reported limits does not imply all real values between them are attainable. Extrema for different anchor pairs may require different completions.

If no row can have both labels, the fraction is undefined. Otherwise a zero lower denominator in the formula implies that every nonempty group is entirely joined, so the lower limit is 1. A zero upper denominator implies the analogous 0. Record the possible range of group sizes and flag if there is an empty completion. A conditional bound is never used to claim that the group must exist.

**Counterexample.** Take positions 0, 10, 65, 100, 135, 190 and 200 with anchors 10 and 190.

```text
            0   10   65   100   135   190   200
row A       0    1    1     1     1     1     0
row B       0    1    ?     ?     ?     1     0
```

The all-zero assignment gives 1/1 joined. All ones gives 2/2. Filling the unknowns with 1,0,1 yields separated long runs on row B, giving 1/2. Both global fills and the restriction of each row to just its two extremes would miss it. If the coordinates instead are 0, 10, 35, 45, 55, 80 and 90, the split no longer fits and the true lower limit is 1. This distinguishes the conservative separator rule from the sharp one. Both examples and every possible assignment of nonempty category subsets to four rows are checked in [the tests](test_reliability.py).

## 4. Counting distinct recorded breaks

A complete local event is a run matching `0 1+ 0+ 1+ 0` with the two protected runs long. Here `+` denotes one or more marks. Neighboring events may share a protected run. In the central accessible stretch let $k$ be the number of zeros. Each event contributes one to the denominator and contributes to the numerator only if $k=1$. The endpoint count on the two sides is the product of the two protected run lengths in **columns**. The [event counter](boundaries.py) checks physical lengths from midpoint coordinates and verifies them against the caller. The [site scanner](readout.py) counts each position at most once per input row for its site ranking. These agree when the scan includes all pairs.

For a single deletion inside two recorded, bracketed long runs' anchors, loss of their separation and creation of one uninterrupted long run requires deleting the sole zero. No other zero may remain inside. Conversely that deletion merges the fully recorded runs, preserving the outside boundaries, so the combined run is long. The matched comparison fixes its sample of originally separated cases before any deletion. Loss of a long size category without a merge is a different event. A reference with $m$ interior columns and exactly one zero has merge probability $1/m$ under uniformly random single-column deletion. If it has more than one zero, the probability is zero.

The largest gap after deleting column $k$ is the larger of the previous maximum and $p_{k+1}-p_{k-1}-1$. The paired test takes the maximizing and minimizing choices. The exposure-interval control uses $u=p_k-p_{k-1}$ and $v=p_{k+1}-p_k$. For a single contiguous accessible interval to expose just $k$, its first base has $u$ possible integer coordinates and its last base has $v$. Each such ordered pair spans $k$. Thus the weight of $k$ is $uv$ for equiprobable intervals. A nearest-site length rule gives $(u+v)/2$. The scaling factor cancels in the conditional comparison between two candidate positions. These simple controls test how strongly geometry alone favors one alternative.

## 5. A complete table must make sense one molecule at a time

The numerator and denominator count events that overlap on one molecule. Optimizing every pair separately can require incompatible values of the same missing mark. [Whole-row algorithm](whole_read.py)

For each completed row let $(S,M)$ count events with exactly one accessible mark and events with two or more. The following dynamic program enumerates attainable **count pairs**, without enumerating all binary completions. At each possible last zero $j$ store three sets.

* **None** means there is no immediately preceding bracketed long run to continue.
* **Fresh** means a long run has just ended at the zero $j$. The intervening accessible stretch has length one so far.
* **Older** means that stretch has at least two zeros.

The state starts with $(0,0)$ in None at any feasible first zero. Let $i$ be the previous zero. The transition to $j$ requires that neither endpoint is a fixed one and no fixed zero lies strictly between them. Any interior unknowns in this transition are assigned one.

1. Consecutive zeros carry None forward and send Fresh or Older to Older, without a count increment.
2. For a nonempty intervening run, compute $m_{j-1}-m_i+1$ with $m_k=(p_k+p_{k+1})/2$. A short run sends every state to None without an increment.
3. A long run sends every state to Fresh. Increment $S$ on entry from Fresh, $M$ from Older, and neither from None.

Union all feasible predecessors. At a mandatory zero all earlier nodes can be retired after this transition. End at any feasible last zero followed by only possible ones, also allowing the all-one path when no zero is forced. Leading and trailing unbracketed runs never create an event. Every binary completion factors uniquely into successive zeros and these intervening runs. Each such path is a valid completion. Induction therefore gives exactly the attainable count pairs.

The code stores a set as a bit vector with bit $S+wM$. Choose $w$ one greater than an upper bound on the number of events. Disjoint long runs each consume at least $c-1$ bases of midpoint width, and two runs require an intervening zero. The smaller of half the column count rounded down and the physical span divided by $c-1$ rounded down suffices. Shifts and union implement the additions above. For $n$ positions the worst case takes $O(n^2)$ transitions with bit vectors of $O(w^2)$ bits. Mandatory zeros often make this much smaller.

### Exact pooled endpoints

For each row choose one attainable $(S,M)$, maximizing or minimizing the fraction of total $S$ among total $S+M$. For a current trial ratio $a/b$ optimize

$$
\sum_r \left(b S_r-a(S_r+M_r)\right)
$$

over the independent row sets. This is a Dinkelbach fractional-programming step. Equal sets can be grouped and weighted by multiplicity. Update $a/b$ to the attained pooled fraction and stop at zero objective. At a positive denominator the sign of the objective is the sign of the improvement. Once the ratio is feasible, every nonterminal update strictly improves it. Finiteness implies termination. The implementation uses integer products, prefers a positive denominator on ties and checks empty-only cases separately. Each endpoint comes with the two attained counts. The [exhaustive tests](test_whole_read.py) generate every masked word on five small irregular grids, obtain truth from all binary completions using the authors’ code, then compare attainable sets. The ratio solver is independently checked on arbitrary products of row sets.

This bound can be wide. Allowing arbitrary binary fills has no assumption about the spatial arrangement of unrecorded marks, beyond the fixed calls and size rule. The calculation does not address errors in the recorded values themselves.

## 6. Minimum missing readings for an edit comparison

Each challenge concerns a single column across both simulated samples. All other calls are complete. At each row the missing bit has two assignments. The pair engine supplies the original category and any distinct alternative. Direct toggling and the full caller independently verify the selected cases. [Column scan](edit_check.py) · [Witnesses](witness.py)

Let H have the higher original joined fraction, L the lower. A strict advantage disappears when the joined fraction on H plus the **separated** fraction on L is at most one. For each arm minimize its corresponding favorable share. With $F$ favorable rows, $A$ other qualifying rows and O outside the group, the relevant changes are

* $F\to A$, which changes a qualifying class,
* $F\to O$, which removes a favorable row,
* $O\to A$, which adds an unfavorable row.

Changes in any other direction can be omitted. The three groups of rows are disjoint because each row can take at most two classes. Give priority to the first change since it both reduces $F$ and increases $A$. Exchanging either of the other moves for an available first move cannot increase the objective. Write $f,g$ after those moves. If $r$ moves remain and $u$ are removals, the share is

$$
(f-u)/(f+g+r-2u).
$$

Over the feasible integer interval of $u$, its derivative as a continuous function has constant sign, given by $f-g-r$. An endpoint gives its optimum. Use the previous best with fewer changes if a group would vanish. The two arms' frontiers are combined by integer cross multiplication. The smallest total cost satisfying the non-strict comparison is the required number of missing entries. The [tests](test_edits.py) compare with all subsets on small tables. Empty groups are flagged independently.

For the selected minimum-cost coordinate, any successful mask of exactly the minimum size must use every unknown entry in a helpful direction. Otherwise it would give a smaller successful mask. With $R,D,B$ available replacements, drops and additions in one arm, a choice using $x,y,z$ of them has multiplicity

$$
\binom{R}{x}\binom{D}{y}\binom{B}{z}.
$$

Sum the products across both arms for all cost splits attaining the loss of direction. The denominator under uniform loss at that coordinate is $\binom{256}{k}$, where $k$ is the minimum. The [independent subset test](test_evidence.py) checks the count and a concrete reversal. Uniform loss at the worst site is a benchmark. Correlated masks, a different number of losses or another choice of position lead to different risks.

## 7. Reproduction and inference

The primary random assignment uses a deterministic random cycle per region, built from a SHA-256-derived 64-bit seed in [project.py](project.py). Other permutations use separate names. The two splits contain different read IDs. The test rows are evaluated only after selecting one pair from the first half. All pooled percentages in the whole-read calculation are finite-table targets. Region averages, equal-chromosome sensitivity and leave-one-chromosome-out checks in the benchmark are descriptive summaries. The percentile intervals resample regions with replacement, holding masks fixed. Neither the logical intervals nor the bootstrap addresses every biochemical error.

[Source and crop](DATA.md) · [Statistical comparisons](BENCHMARK.md) · [Prior work](PRIOR.md)
