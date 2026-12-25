# How the comparisons work

[Human results](README.md) · [Reproduce](DATA.md) · [Scoring rules specified before the test](PLAN.md)

## What does it mean to predict an arrangement?

Imagine hiding a stretch on each of two molecules from **the same** DNA version. We know how often each position was protected across the two molecules and how much protection each molecule carried in that stretch. We ask if the model can place the calls more accurately than a control given those same constraints.

![Small artificial example. Four hidden positions each have one protection. The two molecules each have two. Six assignments fit.](../docs/masked-read.svg)

In the real benchmark each model input uses the 2,048 DNA bases centered at a substitution. The middle 1,024 have potential calls at A and T. We cover the center and its ten neighbors on each side, then hide alternating blocks 64 bases wide with the central block centered on the substitution. We score hidden positions and repeat with the complementary blocks. Each eligible measured call can be hidden once and visible once. Incomplete pairs and an odd last molecule can limit how many calls actually contribute.

We give the model **the same visible calls** with two sequences. For each call the model outputs a number called a logit. A larger logit favors protection. The matched prediction uses the sequence corresponding to the molecule. The shared control uses the mean of the two logits on that molecule. It still knows the surrounding DNA and visible marks. It loses the distinction between the two local sequences. The swap control deliberately gives it the other version.

The DNA-free control uses distances to visible marks and their accessibility signs. Its length and scale were selected using four development regions. It is a simple baseline. An advantage over it could reflect chemistry, nonlinear smoothing or DNA features common to both versions. **Only the comparison against the shared control** addresses the incremental value of matching local DNA in this test.

<details>
<summary>Exact normalization and what the score removes</summary>

First drop positions with missing data on either molecule. Where both calls agree, the column total fixes the answer. Among the remaining positions each has one protection. Let `y_j` denote its placement on the first molecule. Let `w_j` be the first molecule's predicted logit minus the second's there. Let `k` be the observed number assigned to the first. We use a conditional working distribution.

```text
score(y) = sum_j y_j w_j − log Z(k)
Z(k) = coefficient of u^k in product_j (1 + u exp(w_j))
```

[The program](allocation.py) updates the coefficients in log space. Each possible assignment contributes exactly once. Hidden halves with only one possible answer contribute zero to every gain. A logit contribution that depends only on position cancels in the subtraction. A constant contribution for a molecule cancels at fixed `k`. A shift that acts only on those summaries is deliberately invisible. Context-dependent measurement artifacts need not cancel.

The score is the log probability of the observed allocation under this working distribution, **not** the probability of a biological configuration from a full diffusion sample. Summing the two complementary mask scores is a composite scoring rule. The two halves are dependent. Neither positions nor halves are counted as independent replicates.

As a diagnostic the program computes the model's own expected gain over the shared prediction. It obtains the mean log weight difference by differentiating the log normalizer in the direction of the matched-minus-shared log odds, then subtracts the difference of normalizers. This is the conditional Kullback–Leibler divergence. It is positive even when a model is wrong. The observed score difference can be negative. Tests compare both quantities with brute-force enumeration on every binary assignment through seven positions.

</details>

## What about ordinary site frequencies?

We ask a different question with every call hidden. At one position take one reference molecule and one alternative molecule. If one is protected and the other is accessible, can SMFNet tell us which was protected? The forecast is the logistic function of the difference between their two profile logits at that position. We score all discordant pairs using the measured counts. Every cross-version pair can contribute. A control giving equal odds represents no predicted version difference. A second control uses one constant predicted logit difference for the whole region.

The unit here is log probability per discordant comparison. The arrangement test instead uses log probability per molecule pair across a region. Comparing the numerical size of gains between these tasks is meaningless.

The [follow-up](PROFILE_PLAN.md) also counts correct guesses, giving a tie half credit. Accuracy ignores confidence. We check the count-based score by explicitly going through every discordant read pair. In a separate diagnostic we remove the part of the predicted difference explained by A versus T, distance from the variant and the average predicted protection level and its square. We measure whether the remaining detail improves squared error on completely observed sites. These checks use equal weights per region. The [second panel](HOLDOUT_PLAN.md) tests one fixed log-score comparison beyond 32 bases, without using the first panel to estimate its uncertainty.

## What can we see without SMFNet?

1. [Whole-molecule permutations](MEASUREMENT_PLAN.md) ask if the two versions differ somewhere across the panel. At each region we average squared differences in the fraction protected at each fully observed position. Within each read orientation we shuffle whole molecules between the two labels. This preserves the relationships within each molecule. The rank of the observed average across regions supplies the upper-tail p. Exchangeability is a working null. Mapping and unequal technical error could violate it.
2. [One position or pair at a time](observed.py) uses only co-observed counts. For a single position the margins give a hypergeometric law. For two positions, the [same conditional argument as in mice](../replication/USAGE.md#the-two-library-test) removes separate single-site frequencies. This is one panel, without a second-library requirement. We use a vectorized recurrence for consecutive table weights and check extremes with exact integers. We split the 5% error budget equally among the global, site and pair questions, then use Bonferroni within each local family.
3. [Orientation and total protection](STABILITY_PLAN.md) check whether a signal depends on one read orientation, one region, or a uniform shift in the amount of protection. We use a second shuffle implementation and verify its expected value analytically. Both alignments sample the same cell line and experiment. Their agreement is a technical check.
4. [Resolution](SCALE_PLAN.md) decomposes profile differences into disjoint contributions. We subtract the sampling variance of each version's projected molecule vectors. Since we project each **whole** molecule before estimating variance, coordinated sites remain coordinated. Negative corrected estimates are retained. A prediction gets credit for reducing squared error relative to omitting that detail.
5. [Triage](MEASUREMENT_PLAN.md#does-a-cheap-model-score-prioritize-useful-regions) ranks by predicted differences across all common A/T targets. We compare the top quarter with the rest on a separate, noise-corrected measurement. Ranking is entirely by DNA in this already selected panel. The result does not justify extrapolation to unselected genomic sequences.

## What is inherited and what is added?

The SMFNet team already [computes profiles, covariation, motif effects and single-base substitutions](https://github.com/kundajelab/SMFNet/blob/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/README.md). [Vollger and colleagues](https://pubmed.ncbi.nlm.nih.gov/42880232/) study haplotype-selective accessibility directly in Fiber-seq. We reuse their infrastructure and data. This project asks how much evidence survives explicit measurement masks and fixed totals, how often pair counts leave an ambiguity, and whether matching the DNA version adds predictive information. The tests draw on established conditional statistics. This is a benchmark and software contribution in progress. We have not established priority or a new regulatory mechanism. See also [earlier prior-work checks](../reliability/PRIOR.md).
