# A small map after a complete pair search

[Walkthrough](README.md) · [Three positions](TRIOS.md) · [Original DNA](ORIGINALS.md) · [Design](PLAN.md) · [Implementation](../footprint_atlas/compact_scan.py)

## What a link means

A left node is one substitution. A right node is a pair of readout coordinates in the same input window, listed from left to right. A **positive** link means the calls agreed more often on the edited sequence than on the original. A **negative** link means they agreed less often. The calls agree when both look accessible or both look protected. Changes in agreement can result from either site's individual rate. There is no implied physical link or clock.

In the mouse archive we take all 742 single substitutions. The 48 combinations of two edits belong to a [different comparison](../combinations/README.md). Predictions use the central 1,024 bases of the 2,048-base input. Keep the study's eligible cytosines and remove positions at most five bases from the edit. [Source and guard](../hidden/DATA.md) · [Which mutations were omitted?](../triage/README.md#do-changes-at-readable-positions-matter-more)

For each version skip 64 predictions and split the next 128 into B and C. For each pair on the same rows, count 00, 01, 10 and 11. In a batch of $n$ the agreement rate can range from $(n_{00}+n_{11})/n$ to $1-(n_{01}+n_{10})/n$. Every incomplete row can agree or disagree. Subtract the upper original end from the lower edited end, and conversely, for sharp change limits for one pair.

* A flag requires the same direction and at least ten percentage points in both batches, whatever the missing calls. With 64 complete draws this takes a difference of at least seven counts.
* If some assignment could pass but the result is uncertain, record an unresolved pair. Excluded, skipped and unresolved have distinct status codes. No retained mouse prediction cell is missing in this scan. Real original measurements have many missing cells.
* Both batches enter selection. The flag is a descriptive threshold. Overlapping pairs, shared seeds, targeted substitutions and varying numbers of candidate pairs limit interpretation.

## Why the number of columns is minimal

Within each region, let a target be a flagged edit and a sign. For a pair $p$ let $C_p$ be the set of targets for which this pair passed. Given remaining targets $U$, choose any $i\in U$. Every cover has to contain some pair covering $i$. Removing its contributions gives the recurrence

$$f(\varnothing)=0,\qquad f(U)=1+\min_{p:\,i\in C_p} f(U\setminus C_p).$$

Appending that pair to a best solution for the smaller set attains the bound. The [solver](../footprint_atlas/cover.py) starts with the target with fewest options, groups choices leading to the same remainder, and stores visited remainders. It tracks the union and intersection of pair identities over **all** shortest solutions. If a group has several interchangeable choices, none in that group is mandatory just because the group was used. Taking unions and intersections again over equally short branches proves which pairs are possible and required. Several columns may have to change together.

Among minimum sets, maximize the sum of joint readable counts on measured originals, then choose the lexicographically smallest list. A molecule can contribute to several columns. This criterion uses availability only. If no original measurements were supplied, coordinate order resolves ties. Beyond 100,000 visited states or a recursion limit, a greedy cover takes over with explicit **minimum unverified** status. All archive solutions were exact.

| Panel | Sites or links being summarized | R, ten dense regions | W, 100 sparse regions |
| --- | --- | ---: | ---: |
| Full scan | Substitutions with a flag | 56 | 40 |
| Full scan | Edit directions | 94 | 70 |
| Full scan | Links | 3,437 | 9,920 |
| Full scan | Distinct pairs with a link | 711 | 6,961 |
| Display | Smallest number of pairs | 23 | 55 |
| Display | Pairs required in every minimum | 9 | 7 |
| Display | Links shown | 144 | 70 |
| Display | Different positions used | 36 | 103 |
| Different goal | Smallest possible number of positions | 31 | 88 |
| Different goal | Pairs if we ignore the direction | 15 | 32 |

Minimizing positions allows any pair between selected positions. That separate problem uses [branch and bound](site_cover.py). A [second implementation](verify.py) checked cardinality, coverage tie-breaking and site minima with integer programs in all 660 region, threshold and sign settings, including empty cases. Small problems are compared with exhaustive search in [tests](test_cover.py). [Results at 10, 15 and 20 points](results/summary.csv) · [By region](results/windows.csv)

### Can we reuse the small map on a new base?

Omit all substitutions of one base and recompute a display. Count a held-out direction as shown only if a qualifying pair for that edit and sign is among the remaining columns. This gives a descriptive recovery rate **conditional on a flag**. It cannot evaluate discovery of new positives.

| Panel | Held-out directions | Every minimum | Chosen minimum | Some minimum | All training links |
| --- | ---: | ---: | ---: | ---: | ---: |
| R | 94 | 55 | 66 | 75 | 85 |
| W | 70 | 1 | 21 | 30 | 30 |

Thirty-seven W directions were in windows with no remaining target. Different sign-specific overlaps can share a column. [Omissions](results/held.csv.gz)

## What did extra predictions show?

The original links stay fixed. When matched additional predictions exist, take the same number from each version after draw 192. Ask if the change at that exact pair still meets ten points in the original direction. The extra halves use equal nonoverlapping rows. [Plan](EXTRA_PLAN.md) · [Results](results/extras.csv)

* 75 of 94 R directions had extra predictions. W had none for its flagged substitutions. Of 122 displayed links with extras, 67 kept the cutoff in the pooled comparison and 52 did so in each half.
* Of 75 directions, a displayed link kept 37 with pooled counts and 31 on both halves. Looking at every initially flagged link gave 51 and 42. A larger list has more chances. Support for 14 pooled directions was outside the display.
* Across the six nonempty R regions there were 536,371,200 combinations of smallest displays. Enumerating the sets per region and combining their extrema shows that any choice keeps between 32 and 46 pooled directions, or 23 and 38 on both halves. Even choosing after seeing those outcomes could not keep all 51 pooled directions. [Tie analysis](TIES_PLAN.md) · [Counts](results/ties.csv)
* For 60 directions a different passing pair had better original coverage than any shown pair for that direction. Of 43 such comparisons with additional draws, both pairs kept the pooled result 17 times, only the most readable displayed pair seven times, only the better-covered alternative twice, and neither 17 times. [Coverage comparisons](results/shortcuts.csv)

For each displayed link the [simulation-noise calculation](../letters/NOISE_PLAN.md) uses the difference of the two agreement indicators at matching draw indices. Charging for 214 displayed links gave lower limits reaching ten points on 13 under independent rows and two allowing dependence within 16-row seeds. Charging instead for all 5,220,524 signed comparisons left six and zero. Each calculation has a separate 5% family allowance under its assumptions. None tests the edited sequence in cells. [Limits by link](results/extra.csv)

## Are paired calls necessary?

With $u$ and $v$ protected calls at two complete sites, overlap lies between $\max(0,u+v-n)$ and $\min(u,v)$. Agreement is $n-u-v$ plus twice the overlap. The code also permits [individual gaps](../footprint_atlas/letters.py). We ask when the ten-point threshold follows from the site totals alone, with just one version paired, or with both. These are logical bounds on fixed sample counts. They are separate from predictive accuracy.

Of the 67 displayed links meeting the cutoff in pooled extra draws, the individual totals forced three, 14 needed edited pairing alone, and 50 needed pairing on both versions. The product estimate using those same later individual rates correctly labeled 46 as passing and missed 21. It had no false positive among the other 55 displayed links. On all 2,994 initially flagged links with extra predictions, it had 1,505 true positives, 100 false positives, 875 true negatives and 514 false negatives. [Information sets](INFO_PLAN.md) · [Reconstruction table](results/reconstruction.csv)

### Estimating the size of change

Forecasting extra agreement changes from B and C can exaggerate change because those rows selected the links. To keep the evaluation separate we also used only the first 320 **additional** predictions from each version at the 122 eligible displayed links. Divide them into 20 seed blocks of 16. Fit on eight blocks and score the change on the remaining twelve, averaging over every possible split. Give each of the four regions equal weight, then each edit in the region, then each link of that edit.

| Forecast | Mean squared error in squared percentage points |
| --- | ---: |
| Zero change | 123.82 |
| Independent sites | 18.88 |
| Direct paired change | 24.19 |
| Equal average of the last two | 17.89 |

Direct pairing beat independence in R01 only. Rankings vary by weighting, training size and region. All splits reuse the same finite archive. [All scores](results/split.csv) · [Using B and C](results/forecast.csv)

The product forecast is quadratic in training site totals and the direct forecast is linear. The held-out agreement change is an affine function of training counts. Squared loss therefore has degree at most four. Expand the sums and group terms by the number $h$ of distinct block indices. Each term appears in exactly $\binom{20-h}{k-h}$ of the $\binom{20}{k}$ subsets of size $k$ when $k\ge h$, otherwise zero. The [exact calculation](split.py) sums these terms. A [direct enumeration](check_split.py) checked the four forecasts on 31,944,480 link and subset combinations over six training sizes. [Design](SPLIT_PLAN.md)

## Which list would we show?

All six lists know the 37 regions and the number of available columns per region. Alternatives require at least 20 jointly readable measured originals and eligibility for some substitution. The rankings use B and C, never measured rates or additional predictions. Each list contains 78 pairs in total. [Full specification](SELECTION_PLAN.md) · [Nominations](results/nominees.csv)

We now check every nominated pair in **every available single edit in those regions**, including pairs with no original flag. There are 82 such edits in five regions. Both extra halves must show ten points on the same pair with the same sign. An edit scores once if any pair qualifies. A guarded-out choice consumes its slot. No list predicts which regions deserve follow-up.

| How the pairs were chosen | Usable out of 444 slots | Edits reached out of 82 |
| --- | ---: | ---: |
| Smallest display | 427 | 21 |
| Highest original coverage | 419 | 6 |
| Strongest original departure from independence | 441 | 0 |
| Largest stable change assuming independent sites | 371 | 25 |
| Largest stable change in actual paired predictions | 381 | 23 |
| Other pairs matched by distance, coverage and site rates | 378 | 10 |

The first and fourth lists shared only three pair coordinates across the 37 regions. They reached 20 of the same edits. Counting a rise and a fall separately, each list showed 31 directions with 19 shared. Eleven of the 12 directions unique to the compact map came from R01. Requiring the same ten-point direction on **both** search batches too changes the counts to 21 and 20 edits. This extra requirement favors the map by design.

At 5, 10, 15 and 20 points in the extra halves, ignoring search flags, the compact list reached 45, 21, 12 and 7 edits. The individual-rate ranking reached 50, 25, 12 and 10. These results suggest different uses for a review map and a ranking. [All list outcomes](results/list_signals.csv) · [Thresholds](results/list_comparison.csv) · [By edit](results/list_directions.csv)
