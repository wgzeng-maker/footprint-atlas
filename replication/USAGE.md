# Compare links in two measured libraries

[Main result](README.md) · [Input layout](../whole/INPUT.md) · [Earlier footprint scanner](../reliability/USAGE.md)

Use this when both libraries contain measured molecules for both versions of a sequence. An edge means the odds ratio of the two protection calls differs consistently between versions. The earlier scanner tests a different question about the continuity of long protected stretches. Neither output gives a transition path.

## Try the positive control

From the repository root with NumPy installed, use a new output directory.

```sh
python3 replication/compare.py --demo --out my_analysis/positive
```

This artificial example plants a change at positions 1 and 5. In WT the two calls are always opposite. In the alternative they always match. In each sample half the molecules protect position 1, and half protect position 5. The scanner reports one link. It also records a lost measurement at position 17. This is a software check, separate from the mouse and human measurements.

## Run a comparison

```sh
python3 replication/compare.py --libraries first.json second.json --depth 3 --out my_analysis/panel
```

Use two [Atlas JSON files](../whole/INPUT.md) for the two-enzyme cytosine assay. Both files must have the same region names, intervals, DNA versions and aligned sequences. Supply `observed` rows for WT and every comparison version in each library. The program ignores any `model` rows. Each measured row represents a molecule. Use `0` for accessible calls, `1` for protected calls, `?` for missing. Remove duplicate molecules before use. Keep different libraries separate. A file comparison cannot verify library independence.

* **sites.csv** lists the union of candidate coordinates for each comparison. A blank count means the coordinate is absent for that version. Zero means it is targetable but never observed. Only common sites with the same centered three letters and both flanks enter pair tests. Changed, gained, lost and boundary sites remain visible.
* **pairs.csv.gz** covers every unordered pair of those common positions, including insufficient coverage, with the four 2×2 count tables. `oP` means accessible on the left and protected on the right. A row with an unknown endpoint contributes to neither the numerator nor the denominator of that pair. It can contribute elsewhere.
* **counts.json** records the coverage rule, number of comparisons, number of depth-qualified pairs, correction threshold and decision counts. Depth is the minimum number with both calls in **each** of the four groups. The standard rule is 3. There is one combined family across windows, variants and pairs. With no qualifying pairs, the threshold is null.
* **changes.graphml** contains all listed positions as nodes and only supported changes as undirected edges. Each window and alternative has its own connected or disconnected graph. Node positions use the original zero-based offsets. Edge attributes distinguish a higher or lower odds ratio on the alternative and report the exact two-library p as a fraction. An empty graph is an allowed result. Open it in Cytoscape or Gephi.

| Pair status | Meaning |
| --- | --- |
| `low_coverage` | At least one version in one library lacks enough paired readings. |
| `fixed` | Conditioning has left only one possible table in at least one library. |
| `insufficient_resolution` | Even the most favorable arrangement under these margins cannot pass the correction. |
| `inconclusive` | Passing is mathematically possible. The observed evidence falls short. |
| `higher_OR` or `lower_OR` | Both libraries support the indicated change in the odds ratio under the stated test. |

A higher odds ratio can describe weaker negative association as well as stronger positive association. It need not imply more protected calls. An unreported link cannot establish equal association.

## The two-library test

For one pair in one library, let `n` be the number of co-observed molecules for a DNA version, `x` and `y` its numbers protected at the two positions, and `k` the count protected at both. Under an odds ratio `θ` the conditional weight for that table is proportional to

```text
choose(x, k) × choose(n − x, y − k) × θ^k .
```

Conditioning on the pooled double protection count `K` across both versions cancels the nuisance factor `θ^K` when the two odds ratios are equal. The remaining products of combination counts give an exact distribution for the alternative's `k`. This is a standard conditional contingency-table argument. See [Agresti, A Survey of Exact Inference for Contingency Tables](https://doi.org/10.1214/ss/1177011454). The implementation uses inclusive directional tails.

For each direction, require evidence in both libraries by taking the larger tail probability. Allow either direction by doubling the smaller of those two values, capped at one. This intersection–union test is conservative. Use the 5% Bonferroni threshold over all depth-qualified pairs. The earliest possible crossing is computed using each table's most favorable feasible endpoint in each direction, under the observed conditioned margins. Overlapping pairs need not be independent for this correction. It does assume valid single-pair tests conditional on the masks and sampled observations.

The [mouse analysis](screen.py) additionally chooses one non-neutral pair per region in library CII and tests the signed sum in CI by exact convolution. This assumes independent sampling across those disjoint regions under the conditional null. It is specific to that study design. The reusable exporter avoids pooling windows or shared WT reads into a fictitious independent sample.

## Scope and limits

This input route covers aligned substitutions on the two-enzyme grid. Assay coverage is handled explicitly, with no imputation. Chemical and biological interpretations still require separate validation. In particular, genotype-dependent missingness and correlated measurement errors can bias even a statistically significant link. The human A/T assay has its own [separate analysis](../fiber/README.md). The exporter stores all common pairs, so output grows quadratically with the number of shared positions. It never overwrites an existing output directory.
