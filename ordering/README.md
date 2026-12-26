# Does the answer depend on how we label a molecule?

[Project](../README.md) · [Exact limits](METHODS.md) · [Measured reporter study](REPORTERS.md) · [Reproduce](../docs/reproduce.md#protection-rules)

**Use simple rules first. Keep the underlying reads.** Among 742 simulated single-letter edits, a rule using one position flagged 17 increases. Searching all pairs, with the option to use one site, retained those 17 and added two. Giving the search complete freedom to combine protected positions produced much larger initial differences. None of those more flexible choices passed the later test.

## Read one prediction

![Among 832 draws per sequence, protection at 956 was 11.9% or 50.0% depending on 882. After the simulated edit it was 68.9% or 70.0%.](example.svg)

In region R01, SMFNet predicts that changing G to C at offset 922 makes protection at **either 882 or 956** much more common. The share rises from **34.4% to 92.1%**. Here, either includes both.

Now split those very same draws into two groups. On the original sequence, knowing whether 882 is protected tells us a lot about 956. After the simulated edit, both groups have almost the same fraction protected at 956. The group where 882 was open changed most. The molecules in one sequence sample have no individual counterparts in the other.

| Prediction batch | DNA | Both open | Only 956 protected | Only 882 protected | Both protected |
| --- | --- | ---: | ---: | ---: | ---: |
| First two checks pooled | Original | 87 | 8 | 16 | 17 |
| First two checks pooled | Edited | 16 | 16 | 33 | 63 |
| Additional draws | Original | 546 | 74 | 106 | 106 |
| Additional draws | Edited | 66 | 146 | 186 | 434 |

The figure uses the additional draws. The site numbers are offsets within a model input. A protected call can have multiple biological or technical causes. The graph connects an edit to a rule, its positions and the four patterns. It describes **how often** the patterns appear. It gives no order in time and identifies no protein.

**What is measured here?** Only original DNA. Of 146 original molecules, 102 have both readings. Among complete molecules, protection at 956 goes from 13/74 when 882 is open to 17/28 when it is protected. This difference of 43.1 percentage points could range from −2.5 to +66.7 points if every missing call were filled. Erasing the positive direction would require opposite calls on **at least 42 of the 44 incomplete molecules**. Only 24 of the 102 complete molecules have opposite calls. We do not know whether missing and complete rows behave alike. If you allow at most 22 of the 44 to be opposite, the smallest possible gap is +19.96 points. This is a sensitivity calculation. It supplies neither a probability of error nor a measurement of edited DNA.

### Inspect the evidence

[Download the offline viewer for all 742 edits](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/ordering/explore.html) · [Example network in GraphML](R01-G922C.graphml) · [Screen your own inputs](../footprint_atlas/USAGE.md#compare-protection-rules)

Save the HTML file and open it locally in a recent browser. It makes no network requests. Choose a prediction batch, inspect the conditioning groups, compare rules, then move the limit on incomplete calls. From a checkout the following commands need only Python 3.12.

```sh
python3 -S review.py order
python3 -S review.py order R01-G922C --pair 882 956 --max-opposing 22
python3 -S review.py order R01-G922C --explain sites
python3 -S review.py order W29-C918G --explain more
python3 -S review.py order reporters
```

## How much freedom should the software have?

A rule labels each molecule yes or no. For this test a rule is **increasing** if adding another protected position can never turn a yes into a no. Examples include “either end protected”, “both ends protected” or “at least 20 protected positions”. A footprint that requires **open flanks** can fail that condition. The [reporter analysis](REPORTERS.md) explicitly checks this limitation.

![Mean increases on the first draws and later draws. Any increasing rule falls from 19.3 to 0.3 points. Up to two positions falls from 8.8 to 3.6 points.](selection.svg)

* Across 110 mouse windows the search evaluated 33–205 shared positions apiece after a [fixed coverage and distance filter](EDITS.md). In each direction, pick the best definition on 64 draws per sequence. Freeze it. Evaluate it on two separate comparisons of 64 versus 64 draws. Compare different seed blocks inside each check. The two checks can be dependent.
* A flag requires at least five percentage points every time and both later one-sided Fisher probabilities at or below 0.05 / (8 × 742). A separate, prespecified test required both directions in the same family. No decrease or two-direction result passed. A fraction can decrease without meeting that threshold. The plot averages over **all** 742 edits, including failures. Equal weight per region gives later increases of 4.39, 1.62, 4.49 and 0.42 points for site, threshold, pair and full searches respectively.
* The 19 pair-search flags occur in nine regions. Eighteen rules used “either”, one used a single site. The two additional flags were `R01-C917A` and `W89-G1113C`. The one count-threshold flag was `W22-G942C`. These counts concern prediction repeatability in this selected archive. We cannot estimate how often an arbitrary DNA letter will matter.
* The full search allows every increasing rule. On **each** edit and direction at least one equally good initial rule scored zero or worse on the later draws. This is an exact statement over ties, including unobserved patterns. A large maximum can reflect how many different patterns the search could memorize.

**Primary example.** `W29-C918G` and `W29-G923T` tied at 67.2 points for the largest weaker check among passing rules. Take the first ID alphabetically. “881 or 958 protected” rose from 32/128 to 123/128. Protection at 881 alone went from 18/128 to 106/128. Given the changing individual rates, the pair increase by itself is poor evidence for a changed relationship. The most flexible rule had an initial advantage of 85.9 points. Equally good initial definitions range from **−60.2 to +89.1 points** on later draws.

## How strong is the case for altered pairing?

The test above asks whether a label gets more common. The [dependence check](PAIRING.md) instead holds the frequency of each site in each sequence fixed, as well as the pooled four-pattern counts. It asks whether the **odds ratio** changes. The probability gap in the figure is easier to read and can change even at a fixed odds ratio.

1. On the two initial checks there were 1,360 actual two-site choices across both directions. The remaining 124 choices used one position or a constant. At fixed margins 750 could reach the cutoff in both checks. None did.
2. [Additional predictions](../hidden/DATA.md) exist for a selected subset of 101 single edits from nine regions. Only six of the 19 flagging rules had extra draws. All six were in R01 and retained their frequency flag. Two changes passed the dependence test on these draws using the previously selected pair and direction, correcting over 2 × 742 choices. Both were at **the same letter**, `R01-G922A` and `R01-G922C`, and the same pair, 882 and 956. These are related cases. The second adjusted probability is 0.000127.
3. For the [wider search](ALL_PAIRS.md) restore every eligible pair more than five bases from the focal edit, even if another edit is nearby. Correct for 397,028 edit–pair combinations and both directions. **374,412 could have passed and none did.** `R01-G922C` at 882 and 956 came closest with adjusted p = 0.0682. We chose the opening figure because of this ranking. The [earlier audit](../reliability/DENOMINATORS.md) had also examined these positions. The wider and selected tests use the same extra draws and different search sizes.
4. In its local neighborhood 15 of 22 pairs had a smaller probability gap after the edit and 16 had a smaller odds ratio. Removing each of 52 blocks of 16 predictions in turn left a gap change between −38.5 and −35.4 points at 882 and 956. Across all 1,360 initial nominations, the sign on **measured original molecules** survived arbitrary gap filling for only 27. This count includes reused positions. It makes missingness a central part of interpretation.

**Decision.** Keep pair rules as compact descriptions and the full search as an ambiguity check. The extra predictions give a candidate for a measured comparison. The evidence does not establish altered cooperation, TF identity or a sequence effect in living cells. It gives no reason to launch more inference simply to maximize the early score.

## Files for review

| Question | Evidence |
| --- | --- |
| Which rules did we choose and which tied? | [All rule summaries](results/labels.csv.gz), [families](results/families.csv), [opposing directions](results/opposing.csv), [exact definitions in the viewer](explore.html) |
| What do individual rates explain? | [All nominated pairs](results/pair_effects.csv), [additional rule checks](results/reserve.csv) |
| Did a different pair do better? | [Leaders and testable counts per edit](results/all_pairs.csv), [nearby sites](results/nearby.csv), [leave-one-block-out](results/omit.csv) |
| How much can missing calls change the answer? | [Measured original sensitivity](results/observed.csv), [derivations](METHODS.md) |
| Where do these data come from? | [Mouse archive](../hidden/DATA.md), [reference measurements](../reference/README.md), [original sampling choices](../visibility/SELECTION.md), [credits](../NOTICE.md) |

The archived mouse predictions, reporter measurements and other biological systems have different sampling frames. The incremental tests address separate questions on previously studied data. They do not provide study-wide false-positive control over every exploratory analysis in this repository.
