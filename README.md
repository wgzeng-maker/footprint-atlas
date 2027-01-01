# Footprint Atlas

**When a DNA letter changes, which patterns become more common on single molecules? Which parts of that prediction could the experiment actually see?**

Footprint Atlas compares saved single-molecule footprint predictions or measured reads. It scans positions, pairs, triples and stretches of DNA. Its networks show how common each protection pattern is and what changes inside each group. The maps keep missing measurements visible.

**Research software · 0.1.0** · [Progress and decisions](PROGRESS.md) · [User guide](footprint_atlas/USAGE.md) · [110 windows](docs/windows.md) · [Reproduce](docs/reproduce.md) · [Credits](NOTICE.md)

## Can one change in DNA affect which sites match?

**Yes in the model.** Look at three positions on a single molecule. When the two outer positions disagree about protection, the middle position must match one of them. We can count how often it matches the left.

![At G922C, the predicted left share rises from 15.8% to 84.1%. On the original DNA the measured left share is 22.5% among complete disagreements.](compact/example.svg)

The original measurements favor the right even if every missing reading is filled in the most favorable way for the left. **Only the original sequence was measured.** The two predictions describe separate groups of molecules.

The software searched every eligible trio for each of 742 substitutions. It chose one example for each of 52 edits. We had additional predictions for 24, and 14 met the same cutoff again. All 14 came from two regions. [What repeated and what failed](compact/README.md) · [How much can pairs tell us?](compact/TRIOS.md)

**Would we run more predictions?** Hold for now. The 14 repeats all use [four middle positions](compact/DECISION.md). Against a second method that also uses paired calls, each method won in one region and tied in seven. We need new independent regions to decide which ranking generalizes.

Read the example in a terminal from this checkout with Python 3.12. No install or model run is needed.

```sh
python3 -S review.py compact story
python3 -S review.py compact repeats
python3 -S review.py compact decision
```

[Download the offline network](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/compact/network.html) and choose **Trio example**, or [inspect a six-column map](compact/README.md#what-can-we-fit-on-one-screen) · [GraphML](compact/network.graphml) · [Use your own predictions](footprint_atlas/USAGE.md#build-a-compact-map)

<details>
<summary>Compare replacement letters and plan a smaller prediction run</summary>

## Does it matter which letter replaces A?

![At base 923 in R01, the predicted fraction of molecules with matching states at 889 and 912 is 28% for the original A, 33% with G and 64% with T.](letters/example.svg)

**In this example, yes.** On one predicted molecule, two positions can both look protected or both look accessible. We call either pattern agreement. Even knowing the exact protection rate at each position would leave us unsure **which letter gives more agreement**. [See why in one picture](letters/ambiguity.svg)

We scanned every eligible pair at 195 bases with multiple substitutions. Only three letter contrasts repeated in both later batches at a ten-point cutoff. The bars above use extra predictions for the one repeat with both alternatives available. Only original DNA has experimental readings here.

[Read the result](letters/README.md) · [Download the offline map](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/letters/explore.html) · [Use your own data](footprint_atlas/USAGE.md#compare-replacement-letters)

**With a limited budget, keep letters together.** In the ten regions with many substitutions, giving follow-up predictions to whole bases kept all the alternatives at **139 of 194** bases. Selecting individual edits at almost the same cost kept 108. The grouped plan missed one of 56 flags against the original. [See both trials and misses](triage/README.md) · [Try the planner](footprint_atlas/USAGE.md#plan-a-limited-budget)

```sh
python3 -S review.py letters R01-923
python3 -S review.py triage
```

</details>

<details>
<summary>Explore shared positions and stratified changes across molecules</summary>

## Which edits share a pair of positions?

![Eleven edits in one region select six pairs, all ending at just two positions.](movement/shared.svg)

The network shows **which positions were chosen to read out each edit**. Several edits can lead to the same pair. Each link opens the four pattern counts, the changes inside a group of molecules and the coverage of the original DNA. All 790 mouse edits are model predictions.

[Read the result](movement/README.md) · [Download the offline map](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/movement/explore.html) · [GraphML](movement/network.graphml) · [Try it in a terminal](#try-it-in-a-terminal)

**What did a simpler explanation account for?** Of 42 single edits that needed pairing to establish a repeated shift, 40 fit a model of separate one-way changes at the two positions in both checks. The other two fit in one check. The predictions can reveal a change inside a group without establishing a change in how two proteins interact. [An example in 64 molecules](movement/README.md#start-with-a-single-comparison) · [Math and checks](movement/PROOF.md)

**Can other DNA versions predict the overlap?** We hid the fraction of molecules unmarked at both positions and supplied the two individual percentages. In the measured reporter panel, grouping by whether a motif was intact gave smaller average errors than requiring one ranking across all versions. [See the hidden count](series/README.md) · [Mouse comparison](series/README.md#what-happened-with-the-mouse-edits)

</details>

<details>
<summary>What do paired marks add in measured mouse DNA, predicted edits and human reporters?</summary>

## What do we learn by keeping two marks on the same molecule?

Imagine two DNA positions. We know how often each looks protected. **Among molecules protected on the left, how often is the right side also protected?** The individual percentages can leave this question wide open.

![At known position totals the average error on readable mouse molecules falls from 7.32 to 5.71 percentage points with SMFNet pairing. Missing calls can reverse the comparison.](recheck/score.svg)

* **Measured original mouse DNA.** We hid the overlap at 275 pairs in 82 regions. Adding SMFNet's estimate of pairing improved predictions on molecules where both positions could be read. Every method had the real site totals. For the unreadable calls, we found assignments consistent with the same totals that could give **either method the lead**. [Comparison and proof](recheck/README.md)
* **Predicted mouse edits.** In 42 of 742 edits, a change of at least ten percentage points needed paired information in two later checks. In 19, we needed the pairings from **both** sequences. Eleven of those 19 were in one region. No corresponding edited samples were measured. [Inspect the screen](recheck/README.md#did-predicted-edit-effects-repeat)
* **Measured human-cell reporters.** Across 72 sequence comparisons, separate site totals settled the direction of this within-group change in only two. Keeping both sets of paired readings settled it in 60, allowing every possible value for missing calls. These are different sequences and experiments. [See a case where the overall and within-group changes disagree](swaps/README.md)

**Explore the evidence.** Download the [eight-hour network](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/swaps/network.html) or [comparison to untreated samples](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/swaps/baseline.html) and open it locally. Each link leads to its counts, missing readings and alternatives. Or [use the terminal](#try-it-in-a-terminal). [Bring your own measured pairs](footprint_atlas/USAGE.md#compare-links-in-measured-samples)

The links describe associations on separate sets of molecules. They cannot establish protein identity or the order of binding events. [Research decision](PROGRESS.md) · [Can we reuse a simpler estimate?](reuse/README.md)

</details>

<details>
<summary>Earlier results on double edits, protection patterns, measurement gaps and the original maps</summary>

## Can we forecast two DNA edits from the singles?

Take a group of molecules with two accessible positions. In one mouse example, either edit almost wipes out that group in the SMFNet predictions. **Adding the two decreases gives an impossible negative count.** The saved double edit lets us check what happened.

![In W04 both positions are accessible in 84 of 128 original predictions, zero or one with either single edit, and zero with both.](combinations/group.svg)

The screen covers **9,745** combinations of saved single edits. Only **48** have a saved double for comparison. In eight selected examples, keeping the two-position patterns from the singles lowered average squared forecast error by 9.1% compared with keeping the original pairing odds. The improvement was 0.8% in the other forty. The two sets were selected differently. The edited sequences still lack matching experimental measurements.

```sh
python3 -S review.py combinations
python3 -S review.py combinations W04-C1211G+G1216A
```

**[Read the results and limits](combinations/README.md)** · [Download the offline network](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/combinations/explore.html) · [Analyze your own predictions](footprint_atlas/USAGE.md#combine-two-edits)

## What would we lose by keeping only position averages?

In 39 measured human regions, **13.5%** of molecules on average had low protection in a 15-base stretch. Redistributing the marks among molecules while preserving every position count gives **6.0%**. A lab that saves only the averages loses the information needed to count that group.

![A diagram of two ways to distribute identical totals across four molecules, followed by the measured 13.5 percent and shuffled 6.0 percent comparison.](patches/marks.svg)

**[Read the measured result](patches/README.md)** · [What the calculator proves](patches/METHODS.md) · [Check the two model panels](patches/README.md#can-smfnet-tell-us-where-to-look)

Keeping the links matters for counting patterns. **Screening for differences between DNA versions is a separate question.** Across 236 other human regions, all seven adjusted flags came from the same three regions found by reading one position at a time. These are naturally occurring DNA differences. The mouse edits below are model predictions.

```sh
python3 -S review.py patches links
python3 -S review.py patches 14-11
python3 -S -m footprint_atlas patch --demo --witness
```

## When does one position tell us about another?

In one mouse example, SMFNet predicts that a single DNA change makes protection at position 956 much more common. **Which molecules account for that increase?** Look at position 882 on each predicted molecule.

![With 882 open, predicted protection at 956 rises from 11.9% to 68.9%. With 882 protected, it rises from 50.0% to 70.0%. Only the original DNA was measured.](ordering/example.svg)

This was the strongest candidate in a search of **397,028** edit–pair combinations with additional predictions. None passed the correction for searching every pair in either direction. Only original DNA has matching experimental measurements.

**[Explore the evidence](ordering/README.md)** · [Download the offline viewer](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/ordering/explore.html) · [Check the measured reporters](ordering/REPORTERS.md)

Across **742 simulated edits**, we also asked how much detail a rule needs to spot a repeatable change in protection. Searching all pairs retained all 17 single-position flags and found two more. The most flexible rules looked best initially and failed on later draws. The software shows how much a conclusion depends on the rule, the reads and missing calls.

```sh
python3 -S review.py order
python3 -S review.py order R01-G922C --pair 882 956
python3 -S review.py order R01-G922C --explain sites
```

<details>
<summary>Earlier results on measured human DNA, three-site patterns and mouse predictions</summary>

## Can a striking change already be explained by pairs?

**Yes.** In one measured human region the fraction of molecules protected at three positions was **46% on one DNA version and 24% on the other**. Once we accounted for pair counts and the overall mix of patterns, 12 was the most likely count on the second version. We observed 12.

![Molecules in human region 8-20. The three-site count fell from 24 of 52 to 12 of 50. The expected count on the second version at fixed pairs and pooled patterns was 11.96.](resolution/measured.svg)

**[Check what the counts can tell you](resolution/README.md)** · [Explore all 742 simulated edits offline](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/triples/explore.html) · [Terminal commands](#try-it-in-a-terminal)

Across 236 measured human regions, choosing well-filled groups gave more chances to test an extra three-site relationship. Only three of those choices could reach the study threshold. None passed. This study uses natural DNA versions. The **simulated mouse edits** form a separate screen with no matching measurements.

```sh
python3 -S review.py resolution 8-20
python3 -S review.py triples --filter room --filter repeated
```

<details>
<summary>What pairs can miss and how well the three-site forecasts performed</summary>

**[Can a network of pairs miss a change?](quartets/README.md)** Yes. In the example below, every pair has the same counts on both sides. Look for the one molecule protected at all three sites. The underlying molecule records tell us something the pair map leaves out.

![Two sets of four molecules have identical pair tables. Only the second contains a molecule protected at all three sites.](triples/example.svg)

**[Does that extra detail help?](triples/README.md)** A little on measured mouse DNA. A calibrated three-site forecast cut error by **0.16–0.30%** compared with two pair-based forecasts. On simulated edits, **0 of 742** selected three-site changes passed both checks. Only 48 could reach both cutoffs at the observed pair and pooled counts. Use these maps to inspect predictions. The edits have no matching measurements.

[Download the three-site viewer](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/triples/explore.html) · [Inspect one prediction in a terminal](#try-it-in-a-terminal) · [What we tested and why](PROGRESS.md)

</details>

**[What would two averages hide?](shapes/README.md)** In a mouse prediction, the group protected at one site grew. Inside that group, protection at another site fell from **65% to 57%**. With the same two site totals, it could have risen to **73%**. A simple rule based on the original pairing predicts 59%. The separate experiment on two mouse strains gave no clear advantage to a version-specific pairing forecast.

![One DNA edit is associated with a larger protected group and a lower rate within that group.](shapes/branches.svg)

[Try different pairings offline](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/shapes/within.html) · [Review the measured test](shapes/EVIDENCE.md#what-did-the-measured-fragments-show) · [Read the evidence in a terminal](#try-it-in-a-terminal)

**Earlier study.** [Which predicted changes hold up on another batch?](association/README.md) For 303 single-letter edits, we chose one striking pair of positions per edit. The weighted change in pairing shrank from **19.3 to 2.3 percentage points** when we checked the same links on separate predictions. The new network view keeps the first estimate, two later checks and the original measurement gaps together. The edited mouse DNA remains experimentally untested.

![The interactive report for R01-G922T shows how the fractions in four protection groups change. Most alternative draws fall in the high/high group.](docs/example.png)

**[Download the interactive example](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/docs/example.html)** and open the saved HTML file locally. It contains ten edits and works offline. GitHub's code view displays the source. The entire project can also be reviewed in a terminal.

</details>

## Read one map

For `R01-G922T`, the model predicts high protection on **both sides** in 27 of 128 original draws and 92 of 128 edited draws. That is a jump from 21% to 72%. Among just those high/high molecules, protection farther away averages about 73% before and after the edit. A group can become more common while changing little inside.

Select **Within High / High** under **Protection by position** to look behind that average. At position 534, 23 of 27 original draws and 73 of 92 alternative draws are protected. The small sample makes a single position noisy. The branches show frequencies among different draws. They cannot identify a protein or trace one molecule over time.

[Compare all 50 edits here](docs/windows/R01.svg) · [Inspect the annotation choices](variants/README.md#does-the-choice-of-positions-matter) · [Download the group network](docs/windows/R01.graphml)

## What survived the coverage check?

The simulated edits have no matching experimental measurements. We do have measured molecules from the **original mouse DNA**. With the default labels, only 10,856 of 19,421 measured molecules in 105 supported windows could be assigned to one group with certainty given their recorded calls.

![The model's 50.8-point difference could range from 5.2 to 66.7 with the original gaps. Retaining only rows with calls beyond both flanks narrows that range to 31.1 to 58.0.](docs/measurement-range.png)

We hid predicted calls wherever an original read lacked a measurement. The range shows how much the four group shares could differ if we filled those gaps in every allowable way. Using reads with measurements on both sides gives a narrower range here, but it also changes which reads contribute. [What we assumed and how we checked it](reference/README.md)

**Use the ranking to order a review. Keep the other candidates available.** In a separate test using 28,445 measured human molecules, both ways of ranking regions missed one of three local differences that passed on separate reads. A second assay lacked sufficient coverage at all three positions. [Measured results](field/README.md) · [Second assay](orthogonal/README.md)

</details>

## Try it in a terminal

From the repository root, Python 3.12 alone can read the evidence. These commands work offline.

```sh
python3 -S review.py compact R01-G922C --sides
python3 -S review.py compact R01-A923T --compare
python3 -S review.py compact R04
python3 -S review.py changes
python3 -S review.py changes W50-C1093A
python3 -S review.py changes reporters
python3 -S review.py series
python3 -S review.py series B1-2
python3 -S review.py recheck measured
python3 -S review.py recheck R01-A976T
python3 -S review.py swaps
python3 -S -m footprint_atlas coupling --table swaps/results/eight_hours.csv --edit B1-8to9 --pair 570 591
```

<details>
<summary>More examples, including measured reads and the earlier studies</summary>

```sh
python3 -S review.py order W29-C918G
python3 -S review.py order reporters
python3 -S review.py resolution
python3 -S review.py triples
python3 -S review.py triples W22-C937G --response right
python3 -S review.py quartets W22-G850C
python3 -S review.py within R02-G1404T --joint 1768
python3 -S review.py versions
python3 -S review.py shapes
python3 -S review.py association
python3 -S review.py association W13-G913T
python3 -S review.py association W13-G913T --pair 604 1261
python3 -S review.py pairing
python3 -S review.py links W00
python3 -S review.py matched
python3 -S review.py time
python3 -S review.py spacing
python3 -S review.py exposure
python3 -S review.py masks R01-G922T
python3 -S review.py edit R01-G922T --group HH --site 534
python3 -S review.py validation
```

</details>

To scan the full archive and create new reports, install the package from this checkout. A CPU is sufficient.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install .
footprint-atlas compact --archive --out my_analysis/compact
footprint-atlas show my_analysis/compact R01-G922C --sides
footprint-atlas run --archive --sensitivity --out my_analysis/mouse
footprint-atlas show my_analysis/mouse --window W13
footprint-atlas verify my_analysis/mouse
footprint-atlas within --archive --edit R02-G1404T --out my_analysis/groups
footprint-atlas association --archive --window W13 --out my_analysis/changes
footprint-atlas triples --archive --out my_analysis/triples
footprint-atlas show my_analysis/triples W22-C937G --response right
```

Open `my_analysis/mouse/report.html` for the interactive maps. The same directory contains tables and GraphML networks. For your own data, use the [aligned JSON or SMFNet HDF5 instructions](footprint_atlas/USAGE.md). Run `footprint-atlas run --demo --out my_analysis/demo` to see a constructed example where group-specific changes cancel in every single-site average.

## Where the evidence stands

| Question | Result |
| --- | --- |
| [Would a simpler screen suffice?](association/README.md#what-should-we-spend-compute-on) | On the 100-region panel, a pilot using individual positions kept 71% of the estimated pairing signal at one edit per region. A motif score alone kept 69%. Performance on a denser panel depended heavily on a single region. |
| [What did the screen leave out?](association/METHODS.md#which-mutations-could-we-compare) | Requiring identical readable positions excluded every maximal motif-score disruption for 64 of 164 distinct motif placements. We cannot infer how those missing edits would affect accessibility. |
| [When does keeping both sides paired help?](reference/README.md#does-keeping-the-two-sides-paired-help) | At a ten-point cutoff, pairing added eight edits to the 54 identified by separate flank percentages in complete predictions. Three of the eight had additional predictions. None of those three reached ten points again. Under the stricter coverage check, all 28 could be identified from the separate percentages. |
| [Can we prioritize with fewer draws?](hidden/README.md#what-to-do-with-the-software) | The first 64 draws let us keep 287 of 790 edits. Ranking by mean absolute site change retained all 118 later pair flags. Using the largest site change kept 117 of 118. Of the flagged edits with extra draws, only 22 of 44 repeated at the chosen pair. |
| [What can averages hide?](hidden/RESULTS.md) | At W13-G913T the predicted average over 60 sites shifted by +0.03 percentage points while one site rose by 58.6 points. We checked 2,766,818 edit–pair comparisons. |
| [How much can the maps resolve?](reference/README.md) | Of 790 simulated mouse edits, 719 had enough sites for the default map and 71 were unresolved. Under the stricter coverage selection, 28 of 510 had a group difference of at least ten points even allowing for missing labels. Ten had additional draws. All ten repeated one left-flank contrast at the same locus. |
| [How much detail should we keep?](fiber/README.md#what-the-labels-discard) | In 5,274 human molecules and then 4,818 more from the same study, preserving actual percentages alongside high/low labels slightly improved predictions farther along the molecule. [Transfer to mouse DNA](transfer/README.md) was mixed. |
| [Does the exact DNA version help?](fiber/README.md#what-smfnet-contributed) | For natural human variants, we found no clear improvement from version-specific SMFNet forecasts versus a shared forecast in a masked-read test. |
| [Can a filter hide real evidence?](visibility/README.md) | Keeping only shared positions would hide an accessible mark on **29 of 417** eligible fragments from a separate hybrid mouse study. |

<details>
<summary>Earlier terminal views and specialized tools</summary>

```sh
python3 -S review.py
python3 -S review.py hidden W13-G913T
python3 -S review.py window W13
python3 -S review.py edit R01-G922T
python3 -S review.py pattern 1-30
```

[Compare pair screens](hidden/USAGE.md) · [Export SVG maps](variants/USAGE.md) · [Analyze measured reads](reliability/USAGE.md) · [Compare two libraries](replication/USAGE.md)

</details>

## How can a DNA change hide a measurement?

Single-molecule footprinting uses an enzyme to label accessible DNA at specific sequence patterns. A sequence change can remove one of those patterns. When comparing two versions, an analyst might keep only positions that both versions share. That can discard a useful reading from one version.

Consider a real mouse molecule. The enzyme marked the C at position **755** as accessible. The G next to it makes that C readable. If the G changed to A (`GCT` → `ACT`), the C would stay in place but lose its labeling site. A filter that kept only shared sites would then drop 755 from the original molecule.

We chose 755 because it was the only accessible mark separating two long protected stretches on this read. We tested the filter on a **copy of the original read**. The change to A is hypothetical.

![Only the first row is the recorded mouse molecule. Removing position 755 makes the software join two stretches. Retaining its position with an unknown value allows either answer.](docs/one-reading.svg)

The first row is the measurement. The other two are tests. The software joins the stretches if we delete the position entirely. Keeping the position with a question mark preserves the uncertainty. **We keep the original reading in the analysis.** The default analysis marks a comparison unresolved if the eligible positions change. The optional `--shared` view compares common positions while keeping a record of any lost or gained positions. [How we chose 755](docs/walkthrough.md#one-measurement-can-support-many-links)

<details>
<summary>Earlier studies of measurement limits and pair networks</summary>

Across **1,799** mouse regions with **258,523** distinct read IDs, **13,501 of 51,496** fully observed breaks between long protected stretches (**26.2%**) depended on a single accessible mark. The mark can be correct. This percentage measures reliance on one observation.

The [original network gallery](docs/networks.md) displays 32 selected simulated edits in 14 windows. We checked all **80,968** pair comparisons for those edits. None of the 32 selected links passed the original correction for multiple testing. The [walkthrough](docs/walkthrough.md) explains why counting a different subset of molecules can reverse a result. The [hybrid mouse study](replication/README.md) shows how much can be learned from the six pairs among four positions.

</details>

## What this project adds

The [compact map](compact/README.md) searches all eligible pairs, finds a smallest set that still shows each flagged edit and direction when the exact search succeeds, and tracks what disappears under compression. A [three-position calculation](compact/TRIOS.md) reconstructs four pattern counts exactly from three pair tables on the same complete molecules. The [original DNA check](compact/ORIGINALS.md) asks whether missing readings could change which prediction method performs better.

The [protection rule screen](footprint_atlas/USAGE.md#compare-protection-rules) searches every eligible position. It reports the exact range of later predictions across all definitions tied for the best early score. For two positions it also computes the fewest incomplete readings that would need to support the opposite conclusion. [Mathematics and independent checks](ordering/METHODS.md)

The [resolution calculator](footprint_atlas/USAGE.md#can-the-molecules-test-this-comparison) tells you whether a planned molecule count can possibly meet a cutoff, then checks actual coverage and the patterns observed on individual reads. [Proof and limits](resolution/METHODS.md)

The [SMFNet team](https://github.com/kundajelab/SMFNet) developed the model, sequence perturbation analyses and [footprint classification functions](support/vendor/call_states.py). Footprint Atlas adds a way to trace a network back to individual observations, track the effect of measurement gaps, compare alternative group definitions and test how much predictive information those summaries preserve. The [comparison with the upstream workflow](reference/README.md#how-this-relates-to-smfnet) explains which parts we reuse. The results are exploratory.

[Prior work](reliability/PRIOR.md) · [Measurement audit](visibility/README.md) · [Study report](reliability/REPORT.md) · [Data and attribution](NOTICE.md)

An independent computational biology project by [@wgzeng-maker](https://github.com/wgzeng-maker).
