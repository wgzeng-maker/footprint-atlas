# Does predicting the whole pattern help?

[Project status](../PROGRESS.md) · [Measurement audit](README.md) · [Scores](results/pilot.csv) · [Reproduction](DATA.md#the-four-position-pilot)

**We could not establish an advantage in this test.** We compared two natural versions of DNA, B6 and CAST, using 2,645 measured fragments across 66 regions. Predicting how four positions occur together scored slightly better on average than updating individual site frequencies alone. The uncertainty includes zero and a small disadvantage.

## The test in plain language

Imagine being handed two fragments from the same region and library. One comes from each DNA version. Their order is hidden. SMFNet predicts patterns from each DNA sequence. We compare those predictions with the measured patterns at four shared positions. Can we tell which fragment came from which version?

For example, if two positions are protected together more often on CAST, that pair could help identify a CAST fragment even if each individual position is protected equally often on the two versions. We asked whether the model's predicted changes in those relationships helped on real fragments.

We scored every possible pair of B6 and CAST fragments within each region and library. The measured strain marker supplied the answer. It was excluded from the four positions being scored. Two identical patterns always give a 50–50 forecast.

## What the controls show

The most informative control uses the same SMFNet predictions for both versions' individual site frequencies. It keeps the relationships between sites from the reference version. This isolates what we gain by letting those relationships change too.

![The estimated advantage of the joint prediction is close to zero. All three intervals extend to both sides of zero.](../docs/pilot.svg)

| Comparison | Mean gain over the control | 95% region bootstrap interval |
| --- | ---: | ---: |
| Random assignment | +0.000677 | −0.002808 to +0.004074 |
| Independent positions | +0.002430 | −0.001467 to +0.006512 |
| Update frequencies and preserve reference associations | **+0.000147** | **−0.001223 to +0.001463** |

Scores are differences in average log probability assigned to the correct answer, in nats per fragment pair. Positive values favor the joint model. Negative values favor the control. These numbers are not percentages. The comparison against random assignment changed sign between libraries, from +0.002083 in CII to −0.000729 in CI.

**What this changes.** The pilot gives us a reason to ask for a more informative biological test before running a larger screen. It does not establish that single positions are sufficient or that SMFNet cannot capture relationships.

## Scope and limitations

* This is a replay of an earlier, restricted **four-position** SMFNet query. All other sites stayed masked during that query. Its outputs can differ from selecting four positions after generating a full molecule.
* The earlier test selected four common GpC sites per region with matching local context and adequate read coverage. The [expanded measurement audit](README.md#2-what-happens-when-we-use-real-genetic-differences) uses the same fragments and more sites. It is not an independent replication of this test. All four original calls agree on every primary fragment under both measurement lists.
* The 66 regions lie on three chromosomes listed as test chromosomes for the mouse ONT model. The measurement study used short reads and a different platform. The two primary libraries came from one cell line. Neither new cell lines nor assay bias are represented by the interval.
* The natural versions differ at linked bases. They cannot validate the [32 selected simulated edits](../docs/networks.md) or identify the causal effect of a single base. The longer protected stretches in those networks also require observations beyond the four tested positions.

## How to check

```sh
python3 -S visibility/review.py pilot
make audit
```

The first command prints the result. The second recomputes scores from saved probability tables and measured calls, and checks the other audits. [Library and region scores](results/pilot_libraries.csv) · [Scoring code](pilot.py) · [Inputs and numerical checks](DATA.md#the-four-position-pilot)

<details>
<summary>Score, controls and independent numerical check</summary>

Let `a` and `b` give B6 and CAST probabilities over all 16 four-position patterns. For a measured B6 pattern `x` and CAST pattern `y`, the probability assigned to the correct order is `a(x)b(y) / [a(x)b(y) + a(y)b(x)]`. Average the log probability over measured pattern frequencies on each side. Subtract the corresponding control score within each region and library.

The independent control uses a product of four Bernoulli distributions for each version. The frequency-matched control retains `a` on the B6 side. On the CAST side it multiplies `a` by four site-specific factors until all four marginal probabilities match `b` to within `10⁻¹²`. This leaves every interaction coefficient of order two or higher in the log probability table unchanged. The code uses iterative proportional fitting. Tests verify that the log ratio contains only an intercept and the four single-site terms. A positive control where the versions differ only in four-way parity verifies sensitivity to an ideal joint difference.

Average libraries within a region, then give regions equal weight. Draw 10,000 bootstrap samples of 66 whole regions with replacement, keeping both libraries and all controls together. Report the 2.5th and 97.5th percentiles. Uncertainty is conditional on the selected regions, model and measurement procedure. Overlapping read pairs are not independent observations.

</details>
