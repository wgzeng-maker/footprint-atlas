# What the screen can establish

[Overview](README.md) · [Numerical results](RESULTS.md) · [Plan](PLAN.md) · [Reproduction](USAGE.md)

**The empirical question and the probability question are different.** A finite table can show whether any pair met both cutoffs on those specific draws. Inferring how often a fixed model would produce a pattern over repeated sampling requires stronger evidence. Biological claims require additional measurements.

## What a link measures

For a retained pair, write $p_{00},p_{01},p_{10},p_{11}$ for the probabilities of its four binary calls on the same molecule. Zero denotes accessible and one protected. Let $x,y$ be the edited-minus-original changes in the two protection probabilities. Let $s$ be the change in agreement, $p_{00}+p_{11}$. Solving the four linear equations including conservation of probability gives

$$
(\Delta p_{00},\Delta p_{01},\Delta p_{10},\Delta p_{11})
=\tfrac12(s-x-y,\ -s-x+y,\ -s+x-y,\ s+x+y).
$$

With direction $d=\pm1$, the smallest favorable signed cell change is $(ds-|x|-|y|)/2$. Maximizing $|s|-|x|-|y|$ ranks pairs by how strongly **both** diagonal cells change in the same direction while both mixed cells change the opposite way. A strictly positive value forces a change in the odds ratio for tables with positive probabilities. The converse need not hold. Agreement can also change with no change in odds ratio. For two independent positions with protection probabilities 0.5 and 0.8, raising the first to 0.8 makes agreement rise from 0.5 to 0.68.

We score all unordered pairs on their aligned physical positions. [The implementation](pairs.py) codes a call as $u=2x_i-1$ for this calculation, so agreement is $(1+u_i u_j)/2$. Matrix multiplication computes the counts for all pairs. The [independent recount](audit.py) instead packs draws down each column and counts disagreeing bits. The stage cutoffs are exact integer comparisons. Ten points require at least seven net changes in 64 draws or 13 in 128. Five points allow at most three or six net changes, respectively. These integers make the effective threshold depend slightly on sample size.

**What pairs can never show.** A uniform distribution on 000, 011, 101, 110 has the same one- and two-position tables as a uniform distribution on 111, 100, 010, 001. Their supports are disjoint. No test that sees only the corresponding population pair tables can tell these distributions apart. The [unit tests](test_math.py) implement this example. Our additional whole-vector rule calls a read edited if the average kernel similarity to the 64 edited pilot rows exceeds similarity to the 64 original pilot rows. Similarity is the average of $\exp(-d/h)$ over $h=1,4,16$ and $d$ is Hamming distance. This learns the balanced three-position example. In long vectors it has no guarantee of finding even simple changes.

## Which columns and molecules enter?

The [data notes](DATA.md) explain the guard around each edit. The position analysis retains individual calls. Bins start at offset 512 and need at least three retained sites. For a bin with $m$ positions, $k$ protected calls and $u$ missing calls, the possible count ranges from $k$ through $k+u$. A threshold label is known only if all completions are on the same side of the cutoff. The bin analysis requires the two bin frequencies to stay quiet and separately checks **all raw marginal frequencies** in the window, including sites outside the scored bins. Bin pairs have disjoint sites. A 50-base separation uses the distance between point coordinates or bin starts.

In measured original data, if $a$ complete pairs agree, $c$ molecules have both labels resolved and $N$ are available, the attainable agreement fraction ranges from $a/N$ to $(a+N-c)/N$. Each unresolved label can take either value, and the two position sets are disjoint. These are logical missing-value limits. They do not assume missing at random or account for erroneous calls. A region without an assay position cannot be filled by this argument.

## A paired confidence calculation

All statistical statements target the **fixed simulator**. Model predictions sharing the same random seed and within-batch index are paired. Different rows of a comparison are assumed independent and identically distributed for the binomial limits. Different comparisons need not be independent. In particular, the R windows share seeds. A first-64 selection and later evaluation use disjoint seed blocks. The historical analysis, previous edit selection, optional deepening and follow-ups limit a confirmatory interpretation.

For a binary event on the two versions define $D=I_{\mathrm{edit}}-I_{\mathrm{WT}}$. Given $n$ draws let $g$ count $D=1$ and $l$ count $D=-1$. Each count alone is binomial. Write $U(n,k,a)$ for the one-sided Clopper–Pearson upper limit with error $a$, and $L(n,k,a)=1-U(n,n-k,a)$. The lower limit

$$
B(D,a)=L(n,g,a/2)-U(n,l,a/2)
$$

covers $\mathbb E D$ from below with probability at least $1-a$ by a union bound. It needs no independence between the gain and loss counts. [The implementation](limits.py) inverts the lower binomial tail, with closed forms at the endpoints. For the pilot-selected direction, a positive decision requires $B(dD_{\rm agree},a)>0.10$, $B(\pm D_i,a)>-0.05$ in **both** directions for **every** site, and positive limits for all four oriented cell changes. A failed difference test cannot establish equivalence.

This is an intersection–union test. Under the composite null at least one of those inequalities is false. The chance of passing every test is at most the chance of incorrectly passing that one, bounded by $a$. No extra factor for the number of sites is needed for the single claim that **all** are quiet. Take $a=0.05$ for the one fixed pilot lead and $a=0.05/790$ for a separate conservative panel check. The individual limits at 0.05 for the other 789 choices are diagnostics. For the separate whole-read rule, use $0.05/790$ for its directional agreement with the edit label.

### A defect of the planned positive test at this depth

The planned test cannot certify the target at 128 draws, even for a single known pair. Here is a finite check independent of the observed data.

1. A positive 10-point lower bound is easiest with zero losses. Even then it requires **at least 25 gains** in agreement.
2. If a site differs between versions on $k$ paired draws, the most favorable split for showing both directions small is to divide those $k$ as evenly as possible between gains and losses. By monotonicity of the binomial limits, an imbalance can only worsen the larger absolute bound. Enumerating $k=0,\dots,128$ gives **at most two differences per site** compatible with the equivalence check.
3. Agreement can change only if a call at one endpoint changes. Two sites with at most two differences each allow at most four agreement gains. That contradicts the required 25. Adding the cell tests can only make the requirement stricter.

This is a limitation of this procedure. The [design table](results/design.csv) shows necessary count conditions for several depths. A row marked `impossible=0` means this particular contradiction disappears. It does not guarantee useful power. We leave the test and its failure visible. The claim that zero pairs met the two-stage *frequency cutoffs* uses none of these confidence limits.

## How much can even an ideal test do?

To separate a conservative method from the data limit, use a specified set of artificial distributions. Assume the true pair is supplied, no missing calls, independent paired draws and no additional source fixing the true site frequencies. All other positions have the same conditional law across the examples.

Start with a uniform original pair. Move a total probability $\delta$ from mixed to equal states, in equal amounts along the four paths 01 to 00, 01 to 11, 10 to 00 and 10 to 11. Leave all other probability on identical paired outcomes. This describes a coupling between prediction versions. Each site gains and loses protection with probability $\delta/4$. The marginal changes are zero. Agreement rises by $\delta$.

Now construct two nulls. Set $p=\delta/4$ and $\epsilon=0.05$. Change probabilities for a gain and a loss at the **first** site to $p+\epsilon/2$ and $p-\epsilon/2$, then reverse these assignments in the other null. All other paired outcome probabilities remain fixed. Both nulls have the same agreement change but fail strict equivalence. For the inclusive quiet definition the same upper bound follows by continuity from changes just outside the boundary. This construction allows the original marginal to be unknown. The upper bound can change if external information fixes that marginal or constrains the model.

Any procedure with a 5% false-positive rate or less throughout the null must also have rate at most 5% against an equal mixture of these two nulls, chosen once per experiment. At the planted alternative, first-site gain and loss counts $G,L$ and the remainder are multinomial with probabilities $(p,p,1-2p)$. With $b=\epsilon/(2p)$ the likelihood ratio of the mixture to the planted alternative is

$$
R(G,L)=\tfrac12[(1+b)^G(1-b)^L+(1-b)^G(1+b)^L].
$$

All other information cancels from the ratio. By the Neyman–Pearson argument, spending the permitted null probability on outcomes with the smallest $R$ first maximizes power, with fractional rejection at the boundary. [The calculation](precision.py) sums the finite multinomial distribution over all $G,L$. The mixture test only has to beat one necessary constraint on a valid procedure, so its power is an **upper bound** on that of a uniformly valid test.

| Paired draws for a supplied pair | Ceiling at a 20-point switch | Ceiling at a 40-point switch |
| ---: | ---: | ---: |
| 64 | 15.6% | 8.4% |
| 128 | 31.1% | 12.6% |
| 192 | 51.1% | 18.2% |
| 320 | 81.2% | 34.9% |
| 512 | 96.3% | 64.1% |

The larger switch changes more paired calls. An imbalance of five points is then harder to distinguish from ordinary fluctuations in the balance of gains and losses. Detecting a difference and proving the *absence* of a meaningful individual change are separate tasks. These are specific information limits under the assumptions above. They do not give power estimates for an arbitrary SMFNet effect or a recommended sample size.

## Can a change be ruled out?

The [exclusion calculation](limits.py) uses three one-sided bounds per edit, each with error $0.05/(3\times790)$. Bonferroni applies even when edits share reference draws. The three bounds can be compared with multiple effect-size thresholds without rerunning the tests.

1. For any fixed binary event of the retained vector, its absolute probability shift cannot exceed the chance that the paired vectors differ. This follows pointwise by bounding the absolute difference of event indicators by the indicator of unequal vectors. Taking a supremum over events also bounds total variation. A poor coupling can give a loose bound. Use the upper binomial limit on this disagreement count.
2. Pick a population pair and direction maximizing the absolute agreement shift. Its true oriented shift cannot exceed its probability of a favorable discordance. Its count of favorable discordances cannot exceed the **largest observed** count over all pairs and both directions. The upper binomial limit increases with that count. Therefore it covers the **maximum population shift** with at least the stated confidence. This is an upper bound on the maximum, with no claim of a positive effect for a data-selected winner. Reversing the inequality to declare the best empirical pair significant would invalidate the argument.
3. Pick the largest absolute site shift and direction on the 64 pilot draws. A lower limit using $B$ on the 128 evaluation draws is a lower bound for the maximum absolute population site change. The chosen site may fail to be the true maximizer. That makes the bound weaker.

If the second limit is below ten points or the third exceeds five, this hidden-pair target is ruled out for that edit under the stated assumptions. The whole-vector bound can also address events more complex than pairs. The [exploratory count calculation](FOLLOWUP.md) uses a looser error allocation of 0.004 and 0.001 at each edit for the last two checks. If $H$ edits truly qualify, at most $0.005H$ removals are expected. By Markov's inequality the probability of more than $0.1H$ mistaken removals is at most 5%. Thus the observed 490 remaining edits imply a separate upper bound $\lfloor 490/0.9\rfloor=544$ on the number truly qualifying. This does not name the affected edits. The count and the simultaneous limits are separate analyses, each at its own error level.

## Controls, later predictions and odds ratios

* We use a **fixed** rotation by 64 to disrupt seed matching. The event-frequency difference stays exactly the same. The median estimated standard error for the chosen agreement changes increases from 1.56 to 6.13 percentage points. [The sign reversals](noise.py) use the actual paired differences, with the swap fixed across all positions on a draw and shared across edits that share the random seed. We also use one sign per 16-draw block. Sign exchangeability may fail. The block upper bound uses the event that **any** row of a block differs. The one-row-per-block diagnostic uses the first row. The short block series cannot establish precise exclusions.
* [Artificial controls](controls.py) use independent fair sites with one randomly located pair undergoing the switch above. The marginal-only control starts from independent sites with probabilities 0.5 and 0.8. We independently redraw 0%, 10% or 100% of original rows before applying the effect. The mask test selects a measured window uniformly, then two assay positions uniformly without replacement and 128 original row masks with replacement. Both versions receive the same missing calls, independent of the artificial state. We count a complete-case shift only with at least 20 usable rows. An extreme completion can change the contrast by one per unresolved row in either direction. In the strongly paired 20-point case, 1,006/1,024 complete-case checks detected at least ten points, but **zero** forced that conclusion under every completion. The rates describe the controls alone. TF detection in cells would need its own validation.
* [The later flag](gates.py) uses the most reproducible pair on two halves of 64 draws. The separate [pilot ranking](budget.py) sees only draws 1–64. For an additional draw test, condition on the total discordant pairs and use the one-sided binomial tail with success probability one half under zero change. The lower bound on the size uses $B$. For these extra checks charge 790 potential edits and four available extra depths in each family. The [wider-buffer study](distance.py) charges an additional five settings. All are post hoc diagnostics on a previously studied model panel.
* [The association calculation](association.py) uses odds ratio $p_{00}p_{11}/(p_{01}p_{10})$. With marginal probabilities $u,v$, fixing the odds determines $p_{11}=t$ by solving $t(1-u-v+t)=\mathrm{OR}(u-t)(v-t)$ over the attainable interval. A common-odds fit matches the observed margins for each sequence and the pooled 11 count. We add half a count per training cell. Forecasts at identical margins can differ only in the single parameter $t$, hence a difference of agreement squared errors equals the corresponding difference of four-cell Brier scores. Extra edited draws provide the evaluation target. We compare methods on identical draws. An error measured against an empirical frequency contains sampling variance, which cancels from the paired loss difference in expectation under independent evaluation.
* For the equality-of-odds test, use the original first half and edited second half, then the opposite pairing. Within each comparison the seed blocks are disjoint. Under common odds, conditioning on version margins and pooled cell totals $m_i$ gives weights proportional to $\prod_i {m_i\choose k_i}$ for the possible edited cell counts $k_i$. Enumerate the edited 11 count. Use twice the smaller inclusive tail, capped at one. Require both orientations by taking the larger p-value. The corrected test has low power, so failing to reject does not show that association is unchanged.
