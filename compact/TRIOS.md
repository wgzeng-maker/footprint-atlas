# What three pairs preserve

[Example](README.md) · [Search plan and amendments](TRIOS_PLAN.md) · [Saved inputs](../hidden/DATA.md) · [Software](../footprint_atlas/USAGE.md#build-a-compact-map) · [All outputs](results)

**The pair map preserves a specific three-position question exactly.** For two possible calls at each position, we can recover the frequency of each matching pattern. If we want to distinguish the two orientations inside a pattern, the pair map can leave several answers open.

## Four patterns from three counts

Use the **same complete molecules** for all three pairs. Call the ordered positions L, M and R. Code accessible as 0 and protected as 1. A call is an assay or predicted state. A missing value stays unknown.

| Pattern | Two possible orientations | Which pairs agree? |
| --- | --- | --- |
| All match | 000, 111 | LM, MR, LR |
| M matches left only | 001, 110 | LM |
| M matches right only | 011, 100 | MR |
| M matches neither | 010, 101 | LR |

Every molecule contributes one agreement, except the all-match group which contributes three. If the three pair counts are $x,y,z$ in LM, MR, LR order and there are $n$ molecules, the number in the all-match group is

$$a=(x+y+z-n)/2.$$

The other three counts are $x-a$, $y-a$ and $z-a$. In particular, the signed left lead is $(x-y)/n$. Among molecules with outer disagreement the left share is $(x-a)/(n-z)$. Leave this fraction undefined when the denominator is zero.

For G922C the four counts in 832 extra draws change from **155, 86, 458, 133** on the original to **368, 285, 54, 125** on the edited DNA. The group with different outer calls shrinks from 544 to 339 even as the fraction favoring the left rises from 16% to 84%. [Complete ledger](results/side_counts.csv.gz)

This works for any summary of three binary positions that is unchanged when all calls are inverted together. Such a summary gives the same value to both patterns in each row of the table. Its mean therefore follows from those four counts. The result depends on having exactly two possible called states. A missing symbol is never treated as a third biological state.

### A boundary on compression

Keep the complete pair tables, including the individual site counts. Write $l,m,r$ for counts of protection and $u,v,w$ for the three counts of double protection in LM, LR, MR order. The count $t$ of 111 must lie between

$$\max(0,u+v-l,u+w-m,v+w-r)$$

and

$$\min(u,v,w,n-l-m-r+u+v+w).$$

For any integer in that interval, subtract $t$ from each double count to get the three patterns with exactly two protected positions. Subtract those and $t$ from the respective single totals to get the three with one. The remainder is 000. The bounds are precisely the conditions for these eight cells to be nonnegative. This proves sharpness. In a larger network the remaining positions can add constraints. [An explicit full-map ambiguity](../quartets/README.md) and [the separate third-order analysis](../triples/README.md) address that distinction. A result about which side matches needs no third-order interaction.

## What if we kept only site percentages?

Keep $l,m,r,n$ fixed and let $t$ now denote the number with both **outer** positions protected. Its range is $\max(0,l+r-n)$ to $\min(l,r)$. Of the $D=l+r-2t$ disagreements, $r-t$ have outer pattern 01 and $l-t$ have 10.

To minimize left matches, assign the $m$ middle protections to 01 first. Then use rows with identical outer calls and leave 10 for last. For the maximum, reverse this order. This gives attainable counts

$$A_{\min}=\max(0,r-t-m,m+l-t-n),$$
$$A_{\max}=D-\max(0,l-t-m,m+r-t-n).$$

The score numerator is $2A-D$. Its minimum is the maximum of a term increasing with $t$ and two constants. Its maximum is the minimum of a decreasing term and two constants. Both outer extrema are thus attained at the smallest feasible $t$. For conditional shares, the variable part of each bound has the form $(c-t)/(l+r-2t)$ clipped at zero or its complement. Its derivative has constant sign on positive denominators. Checking the two extreme nonempty outer tables suffices. If $D=0$ is possible, report that separately. Knowing the actual outer pair fixes $t$.

Assuming independent calls gives an **estimate** of the lead of $(2m-n)(l-r)/n^2$. This is the difference of two independent-agreement probabilities. On G922C the three separate edited totals permit left shares from zero to one, while the product estimate gives 53%. Among the 14 repeats, zero have both full ten-point leads logically forced in both halves by the site totals alone. Even adding the outer pair leaves zero forced. Independence estimates both signs on nine and reaches the ten-point cutoff on four. This calculation uses the same extra site totals and evaluates the already selected positions. A selection experiment is a different test.

## What if the original has gaps?

We store a 27-cell histogram of the observed three-position calls, including unknowns, for nominated trios. Complete-case counts use only rows with all three calls. For each row, list the possible classes after filling its gaps. Let $L_0,R_0$ be the numbers forced to match left only or right only, and $L_1,R_1$ the numbers that could match those sides.

* The lowest achievable left lead is $(L_0-R_1)/n$. Assign every row that can match only the right side to that class. For remaining rows avoid the left-only class when possible. Swapping the roles gives the upper end $(L_1-R_0)/n$.
* For the conditional left share the same assignments give $L_0/(L_0+R_1)$ and $L_1/(L_1+R_0)$. If no right match is possible, every nonempty group has share one. With no left match the share is zero. If neither is possible there is no share. Rows with known, unequal outer calls guarantee a nonempty group.
* These are sharp bounds on a **single trio in the recorded sample**, with arbitrary assignment to missing calls and no correction for mislabeling, sampling or molecule selection. Different trios can need inconsistent fills. See the [joint missing-call analysis](ORIGINALS.md) for a different comparison that enforces consistency across pairs.

## How the search works

The [frozen study](TRIOS_PLAN.md) uses two 64-draw batches B and C, following the first 64 draws. Within each single substitution, scan every ordered $L<M<R$ after applying the original grid and five-base guard. A trio needs complete predicted calls in both versions in both batches. Count incomplete trios as unresolved. In the supplied archive all retained prediction cells are complete.

For each of the two possible directions multiply the original leads by one sign and the edited leads by its opposite. Take the **smallest of the four** resulting values. Keep the trio maximizing this minimum, breaking ties by increasing coordinates. Require that minimum to be at least 0.10. At depth 64 this requires at least seven more matches to the favored side in each sample. It is a count per **all** draws to avoid rewarding a tiny group of disagreements.

The implementation processes one middle position at a time, without allocating a three-dimensional grid. A branch can be skipped when even the best left pair and best right pair in one table cannot attain the cutoff. The [independent recount](verify_sides.py) enumerates every trio without that shortcut, compares scores from dot products of signed calls, and verifies each selected pattern count on individual molecules. Tests enumerate every complete binary table through eight rows and every three-position table with unknowns through three rows. [Arithmetic](../footprint_atlas/sides.py) · [Scan](../footprint_atlas/side_scan.py) · [Exhaustive tests](test_sides.py)

| Panel | Single edits | Trios checked | Passing trios | Edits with a choice | Passed on first 64 | Extra predictions | Passed both extra halves |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| R, dense | 439 | 49,373,317 | 1,635 | 29 | 7 | 24 | 14 |
| W, sparse | 303 | 39,032,098 | 10,578 | 23 | 13 | 0 | — |

The first 64 draws were used in earlier screens. In R all seven prefix passes also passed both extra halves. Of the 24 extra checks, 23 kept the signs on pooled draws and 21 kept them in both halves. Fourteen also cleared the size requirement in both halves. The 24 use 320 or 832 additional draws per version, divided equally. The untested W choices remain unverified at greater depth. [Choices](results/side_choices.csv.gz) · [Original support](results/side_originals.csv) · [Summary](results/side_summary.csv)

## Equal numbers of choices

A cutoff makes methods abstain at different rates. We forced one trio and direction per method for every single edit with matched additional predictions, even with a negative best score. All methods use the same selection batches and fixed evaluation coordinates. The target is **actual paired outcomes** in both extra halves. Sign alone requires a strictly positive margin. Other columns include equality.

| Ranking used to choose positions | Sign only | 5 points | 10 points | 15 points | 20 points |
| --- | ---: | ---: | ---: | ---: | ---: |
| Independent site percentages | 12 | 4 | 2 | 0 | 0 |
| Original odds and edited percentages | 23 | 9 | 4 | 3 | 0 |
| Paired calls on both sequences | 23 | 19 | 14 | 6 | 3 |
| Shared odds fitted to both tables | 25 | 16 | 11 | 5 | 4 |
| Halfway between original odds and direct estimate | 28 | 15 | 8 | 6 | 2 |

The last two use edited pairing. The [odds forecasts](../hidden/association.py) use half-count smoothing, including for the original agreement. The smoothed direct ranking chose exactly the same coordinates and signs as the raw paired search. Using the actual original agreement with an independent edited estimate, or carrying forward its original excess over independence and clipping to feasible pair limits, gave zero at ten points. Those separate pair adjustments need not form one consistent trio.

The ten-point paired outcome is concentrated in R01 (8) and R04 (6). The shared fit gets 10 and 1 respectively. Nine edit IDs are shared. The apparent ranking changes with region and cutoff. These 101 edits had selected follow-up and shared random seeds. Their success counts cannot estimate a population frequency or establish a new interaction. [All comparisons and omissions](results/side_scores.csv) · [One choice per method](results/side_control.csv) · [Odds choices](results/side_odds.csv)

### Distance and coverage

How many of the 14 repeats remain eligible, and how many repeat if the search starts over? The latter question allows a different trio. The fixed 101-edit denominator includes failures. Controls use the same restrictions.

| Restriction | Original choices still passing | New paired search | New independent search |
| --- | ---: | ---: | ---: |
| Exclude within 5 bases | 14 | 14 | 2 |
| Exclude within 10 | 7 | 13 | 2 |
| Exclude within 20 | 6 | 12 | 2 |
| Exclude within 50 | 0 | 0 | 0 |
| Adjacent readouts at least 50 bases apart | 6 | 14 | 2 |
| All three calls on at least 50 measured originals | 14 | 14 | 2 |
| All three calls on at least 100 measured originals | 7 | 16 | 8 |

Spacing between readouts and distance from the edit answer different questions. Some widely separated positions show a reversal, yet the result always involves a readout near the edit. The 100-call restriction leaves one edit without any eligible trio. [All rows](results/side_geometry.csv.gz) · [Summary](results/side_distances.csv)

### Repetition and noise

Two search batches share selection. Both extra halves are from the same model. For the 24 exact paired choices with extra predictions, we used the [same mixture test](../letters/NOISE_PLAN.md) on extra rows only. Score a row +1 for matching the anticipated side alone, −1 for the other side and zero otherwise. Require the lower limits on **both** versions to clear the target. The first family charges for 2 × 742 statements, including absent checks. A sensitivity calculation charges for both signs on both versions of every tested trio.

With independent rows, four meet the positive-lead check and two meet the ten-point check in the first family. With arbitrary dependence inside each 16-draw seed block, one meets the positive-lead check and zero meet the ten-point check. With the larger family the corresponding counts are three and two under independent rows, both zero under the block assumption. The bounds depend on the conditional means assumed for each row or block, and do not correct earlier exploratory choices. [Limits for each edit](results/side_noise.csv)

The model and assay observe sparse methylation patterns. A predicted reversal can reflect a shift in individual site rates, a change in the mix of molecules or a change in their dependence. These checks alone cannot separate those explanations.
