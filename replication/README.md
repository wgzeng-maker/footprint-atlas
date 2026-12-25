# Which relationships repeat in measured mouse DNA?

[Project](../README.md) · [Research log](../PROGRESS.md) · [Public data and molecule filters](../visibility/DATA.md) · [Run on your own libraries](USAGE.md)

**The measured positions often fluctuate together. We could not tell which of those relationships changed between the two DNA versions with confidence.** We also found a way to count exactly how much detail a network of pairs loses in these small samples.

## What gets lost if we draw only the pairs?

Look at the first row. A protected call moves from B to C. The other rows change in a way that leaves every pair's counts unchanged.

![Two patterns with identical pair counts. The left shows four measured rows and the right shows a rearrangement. In row one the protected position switches from B to C.](../docs/same-pairs.svg)

These four rows come from a group of ten mouse fragments. The other six are identical in the two arrangements. We picked this example because it is the **smallest** group with a second solution even after keeping every molecule's total. Offsets are bases from the strain marker along the oriented sequence. The right side illustrates lost information. No DNA was edited.

Across 66 regions, two DNA versions and two libraries, we kept the same four complete positions per region as in the [earlier pilot](../visibility/PILOT.md). A group here means all molecules for one region, version and library. How often could different counts of whole patterns give the same summary?

| Information retained | Groups where more than one answer fits | Groups where the counts are determined |
| --- | ---: | ---: |
| Six pair tables, including the frequency of each individual call | 19 of 264 | 245 |
| Those tables plus how many calls are protected on each molecule | 2 of 264 | 262 |

These numbers come from [exhaustively counting compatible pattern histograms](results/beyond_groups.csv) in two independent ways. Small groups and repeated patterns can make the answer unique by arithmetic alone. **Recovering a sample's counts says nothing about patterns absent from that sample**, how common they are in the underlying cell population, or whether six pairs would suffice with more molecules.

<details>
<summary>Why this limits a model comparison</summary>

Write the four measured calls as A, B, C and D. Six 2×2 tables fix the counts at each position and each joint pair. Four triple intersections and one quadruple intersection are left. [One program](beyond.py) bounds these five remaining counts and uses inclusion–exclusion to recover the 16 pattern counts. [A second](verify_patterns.py) splits the four A/B groups according to C, D and their overlap. Both enumerate exactly the same possibilities on small exhaustive examples and agree on counts, multiplicities and scores here.

If a forecast has only site and pair terms in its log probability, every assignment to labeled molecules with the same six pair tables has equal weight. This follows by summing the log probabilities over molecules. Each site and pair term multiplies a fixed total. The conditional probability of a histogram therefore depends only on how many such assignments it represents. An unrestricted forecast can improve on this reference only in groups with more than one compatible histogram.

Holding per-molecule totals fixed also removes an entire class of genuine differences. For example, a model that prefers an even number of protected positions can have the same pair probabilities as a model that prefers odd counts. Those models are indistinguishable once each molecule's total is given. Our tests verify this loss and a three-position contrast that remains detectable. [Reason for the extra test](BEYOND_PAIRS_PLAN.md) · [Conditional scores](results/beyond.csv)

</details>

## What if we scan all the measured positions?

The count above concerns **four** positions. The next test used every comparable position in the same 2,645 fragments, giving 347,408 possible pairs. At 56,803 pairs there was at least one co-observed fragment. At 9,028 there were at least three per DNA version per library. Positions must have the same centered triplet in B6 and CAST. Missing observations stay unknown. [Coverage by region](results/loci.csv)

Pick one pair per region using library CII. In library CI, does the same direction appear?

| Question | Selected | Could vary in CI | Agreed | Reversed |
| --- | ---: | ---: | ---: | ---: |
| Do the calls at two positions tend to occur together or apart, within a DNA version? | 66 | 64 | 61 | 3 |
| Is their association stronger on one DNA version than the other? | 63 | 36 | 17 | 19 |

The two tests select their own pairs and have different sensitivity. The association test also agreed in 46 of 60 informative regions when limited to pairs selected for the change test, with 10 reversals and 4 exact ties. The two libraries come from one cell clone. A long protected stretch, mixed molecule populations or variable labeling can all create association. These comparisons cannot tell us that two specific proteins cooperate.

For the change question, no single pair could clear the threshold once we fixed the measured single-position counts and the pooled number of double protections. The most favorable attainable p was 0.000258. We needed at most 0.00000554 after correcting for 9,028 tests. Even ignoring the correction, just 37 pairs could reach 0.05 under this particular two-library rule. None did. The overall one-pair-per-region validation gave p = 0.802. The analysis cannot rule out true changes.

[Change test](PLAN.md) · [Association control](CONTROL_PLAN.md) · [All sensitivity checks](results/summary.csv) · [Control results](results/association.csv) · [How to read the statistics](USAGE.md#the-two-library-test)

## What did SMFNet add at the four shared positions?

We fixed each position's frequency and each molecule's total protection, then asked which model assigned greater probability to the observed arrangement. This comparison lets pair counts vary. The first section asks a stricter question by fixing those counts as well.

| Comparison, positive favors the full prediction | Mean gain on CI | Reverse check on CII |
| --- | ---: | ---: |
| Chain using adjacent spacing | +0.306 (0.065 to 0.592) | +0.189 (−0.008 to 0.392) |
| Stronger spacing rule allowing all six pairs | +0.182 (0.031 to 0.347) | +0.087 (−0.006 to 0.188) |
| Keep the model's six pair tables, discard higher-order terms | +0.048 (−0.032 to 0.125) | +0.041 (−0.050 to 0.110) |
| Use one shared prediction for both DNA versions | −0.003 (−0.012 to 0.006) | −0.002 (−0.008 to 0.004) |

Entries are differences in conditional log probability in nats per region with descriptive 95% whole-region bootstrap intervals. Both directions reuse the same regions. Spacing parameters are fit on the other library. Conditioning removes purely additive site and molecule effects. It can also hide real biology. When fitting the stronger rule without the evaluation chromosome, the main interval also crosses zero.

**Interpretation.** There is some evidence for spatial prediction beyond distance alone. We could not establish that matching the particular DNA version improves the result. This reuses an archived four-site prediction from an ONT model on a different assay. The [human comparison](../fiber/README.md) tests a matched assay on denser molecules. Neither analysis validates the earlier simulated mouse edits.

[First comparison](ARRANGEMENT_PLAN.md) · [Compression](CHALLENGE_PLAN.md) · [Six-distance control](SPACING_PLAN.md) · [Scores](results/challenge.csv) · [Shared and swapped results](results/shape.csv)

## Review from a terminal

```sh
python3 -S replication/review.py
python3 -S replication/review.py example
python3 -S replication/review.py pair 22 -55 -37
python3 -S replication/review.py shape
python3 -S replication/run.py --crosscheck
```

The standard-library cross-check reconstructs both aggregate tests from marked fragments, verifies all primary pair tables using factorial counts and independently enumerates the compatible four-site patterns. With NumPy installed, `make replication` regenerates the analyses in a temporary folder. See [reproduction instructions](../docs/reproduce.md).
