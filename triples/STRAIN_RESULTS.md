# Can the measurements test the forecast for the right DNA version?

**No for this exact comparison.** In every one of the 132 region and library combinations, simpler measurements already locked in the answer. Dropping any of the four positions did not help. This is a limit of the samples and question we chose. A different measurement or a weaker assumption about what must be held fixed can change the answer.

[Plan](STRAINS.md) · [Measured fragments and forecasts](../visibility/DATA.md#the-four-position-pilot) · [Tests](results/strain_tests.csv) · [Group counts](results/strain_groups.csv) · [Expanding the search to other sites](../resolution/README.md)

## What could we ask?

[Baderna et al.](https://doi.org/10.1038/s41588-026-02703-x) measured cells from a hybrid mouse line. Here we use 2,645 complete fragments at 66 previously selected regions, with two DNA versions (B6 and CAST) and two primary libraries (CII and CI). These are selected reverse-oriented, deduplicated short reads from one DNMT triple-knockout stem-cell clone. The mouse ONT model saw each reconstructed sequence in a **restricted four-position query**, with all other calls masked. The forecasts are the 132 saved probability tables. This is a demanding transfer between assays. The two natural versions can differ at multiple bases.

There are two distinct questions.

* **Can the forecast tell us something about the shape of a sample once we know the pairs?** Keep the six observed pair tables separately for every sample. Count all possible allocations of the same number of molecules among the 16 patterns.
* **Does knowing the right sequence predict the difference between versions?** Keep those pair tables and also keep the total number of molecules in each full pattern across the two versions. This allows the two versions to share an arbitrary higher-order pattern, including shared features that a pair-only description misses. Look for an extra preference for a pattern on one version.

The second question is narrower. It protects against crediting a common effect to sequence specificity. It also requires that the counts admit a different assignment to versions.

## Shape of a sample

Of 264 samples, 245 allowed just one table. Of the remaining 19, thirteen allowed two, four allowed three, one allowed four and one allowed five. The product is 13,271,040 joint possibilities. These are alternatives for the **same** observations. They do not supply 13 million replicates.

| Forecast versus a pair-only law | Variable samples | Log likelihood gain, summed | Upper tail | Best power at size 5% |
| --- | ---: | ---: | ---: | ---: |
| Right version, CII | 3 / 132 | +0.981 | 0.100 | 16.8% |
| Right version, CI | 16 / 132 | −0.165 | 0.296 | 36.2% |
| Right version, combined | 19 / 264 | +0.816 | 0.106 | 46.2% |
| Equal mixture of the two forecasts | 19 / 264 | +0.748 | 0.114 | 46.3% |
| Other version | 19 / 264 | +0.678 | 0.122 | 46.5% |
| Right version, stricter alignment | 13 / 264 | +0.686 | 0.132 | 36.2% |

The right-version row gains only 0.068 log units in total over the mixture. Even the sign of its advantage over the pair-only law differs between libraries. Using stricter alignments retained 2,272 complete fragments. The additional shorter libraries had 255 complete fragments and no variable sample. With every triple fixed, no four-way contrast could vary in the primary panel. The shape comparison does not meet a standard for a useful independent version forecast.

## Difference between versions

For the primary test we selected one three-position subset per region with the largest absolute forecast difference in log three-way odds. Both libraries used that choice. Only the same complete four-site molecules entered each projection.

| Fixed summaries | Comparisons with another assignment |
| --- | ---: |
| Each version's pairs and pooled three-site counts, chosen triple | 0 / 132 |
| Same, omitting each position in turn | 0 / 132 for **each** omission |
| Each version's pairs and pooled four-site counts | 0 / 132 |
| Each version's triples and pooled four-site counts | 0 / 132 |
| Each version and library's pairs, one pooled four-site table across both libraries | 0 / 66 |
| Same shared-library assumption, chosen triple | 0 / 66 |

With exactly one allocation the conditional law is the same for **any positive forecast**, the likelihood ratio is one, the inclusive tail is one, and a nonrandomized rejection is impossible. Allowing a 5% coin toss gives only 5% power. The planned evidence test cannot separate the models here. Even an oracle giving the right forecast would have this problem.

## Checking the calculation

The [enumerator](margins.py) varies free higher-order counts, checks every resulting cell for nonnegativity and retains the required lower margins. For the second question it also enforces the pooled counts. [Independent subset inversion](../scripts/check_strain_triples.py) checks the group results, including multiplicities and scores. For each admissible table, the conditional null mass is proportional to the multinomial coefficient. The forecast multiplies this mass by its cell probabilities raised to their observed counts. Fixed lower-order terms cancel. For the shared control we average the two normalized cell distributions before forming products.

The [two-list calculation](ordering.py) uses the exact decimal weights of the saved probabilities, removes common integer factors, joins ties and splits the independent groups into two products. Sorting one list makes the possible likelihood ratios monotone in each row of the cross-product. Integer comparisons and cumulative sums find the upper tail and the size-5% likelihood-ratio boundary without rounding near-ties. Boundary randomization gives the most powerful test of **this specified alternative** in the conditional experiment. It is an optimistic upper bound for nonrandomized testing at that size, conditional on these margins. We also compare with direct enumeration on smaller products, [numerical brackets and an analytic ceiling](../pairing/POWER.md). The exact result for the primary shape test is about 46%, below the 80% planning target. This number concerns a particular model and specific margins. It does not estimate power against all biological differences.

Independence of sampled molecules and groups is a working assumption. The alignment, selection, sharing of one clone, the restricted model query and reuse of regions limit extrapolation. The four omitted subsets overlap. We do not multiply their evidence. The [larger screen](../resolution/README.md) keeps additional fragments and considers many other positions. It has no matching model queries for those new positions.
