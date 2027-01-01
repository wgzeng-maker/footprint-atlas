# Research log

[Project home](README.md) · [Mutation gallery](docs/windows.md) · [Terminal commands](footprint_atlas/USAGE.md) · [Reproduce](docs/reproduce.md) · [Study credits](NOTICE.md)

## Current review · 1 January 2027 · How many different examples did we find?

**Keep the viewer. Hold the larger simulation run.** The paired search found 14 repeated edits in two regions. They reduce to four middle positions. Another ranking found fewer edits but more distinct trios. Each method wins in one region and ties in seven. The apparent advantage depends on the question. [Decision and evidence](compact/DECISION.md) · [Review in a terminal](footprint_atlas/USAGE.md#build-a-compact-map)

![The eight repeated edits in R01 use three middle sites. All six in R04 use one.](compact/reuse.svg)

* **What is worth inspecting?** The R01 changes overlap one strong CTCF motif. R04 has no match above our cutoff anywhere in the available crop. We cannot assign a protein to that pattern. The edited DNA has predictions only.
* **What would more compute buy?** More independent predictions could sharpen a single model result. No additional draws in the same two regions can establish transfer to new ones. We [calculated the cost of each question](compact/DEPTH.md) without generating new predictions.
* **How to review.** Run `python3 -S review.py compact story` for one edit, then `python3 -S review.py compact decision` for the comparison. [Study plan and follow-up](compact/DEPTH_PLAN.md) · [Run the checks](docs/reproduce.md#compact-maps-and-trios)

## 1 January 2027 · How much of a molecule can a small map preserve?

**Scan broadly, then shorten the display.** The new viewer keeps the counts behind every eligible pair. A separate search shows how the middle of three positions matches its neighbors. [Walkthrough](compact/README.md) · [Proof and tests](compact/TRIOS.md) · [What the measurements support](compact/ORIGINALS.md)

* **Start here.** Run `python3 -S review.py compact story`. For G922C in R01, the predicted fraction matching the left among outer disagreements rises from 16% to 84%. The measured original favors the right under every completion of its gaps. We cannot check the edited sequence in cells with these data.
* **The specific question matters.** At the same budget of one trio per edit, the paired method found 14 repeated reversals in 101 edits. A site-only rule found two and a shared association model found eleven. The latter also uses edited pairing. All 14 came from two regions and reused seven trios. For the broader question of finding any repeated pair change in a fixed regional list, a [site-based ranking](compact/METHODS.md#which-list-would-we-show) reached more edits.
* **A limit on compression.** Selecting three positions before searching missed many flags in the [pilot trial](triage/SITES.md). After the full search, 78 pairs displayed every flagged direction across 37 regions. Only 16 pairs were indispensable in their smallest maps. Different equally small maps performed differently in additional predictions.
* **Decision.** Use the map to inspect patterns. Keep missing calls visible and keep the full molecular records. Neither the paired advantage across regions nor the response to an edit in cells is established. Repetition alone is weak evidence under conservative assumptions about shared simulation seeds. We used only existing predictions.

**Check-in before more simulation.** A new panel would test whether these choices generalize. A comparison against measured altered DNA would test biological transfer. Those are separate decisions. [Decision criteria](compact/README.md#what-would-change-the-decision)

## 1 January 2027 · Which replacement letters should we keep?

**Keep all supplied letters at any base selected for a network.** Try each substitution briefly first. Then extend the promising bases together. Use the faster individual screen when the only comparison is against the original. [Decision and costs](triage/README.md) · [Letter map study](letters/README.md)

* **A finding to inspect.** At R01-923, agreement at two nearby sites increased from 105/320 for G to 206/320 for T in extra predictions. The group protected at the left site grew. Inside that group, the fraction protected on the right went down. [Counts and diagram](letters/README.md#what-changed-on-a-molecule)
* **A shortcut to avoid.** Trying one substitution per base and keeping the top half of bases in each region missed 11 of 56 flags. Using the largest site change in a short trial of each substitution helped. At similar cost, grouping the selected letters kept 139 complete comparisons versus 108 or 119 in two replays.
* **Why we stopped short of a claim about edited DNA.** The archive contains predictions for edits and measurements for originals. Only three direct letter comparisons repeated, two of them in one region. The results depend on assumptions about simulation noise. The screen also omitted every proposed change at a directly readable cytosine in the dense panel. [What the panel cannot test](triage/README.md#do-changes-at-readable-positions-matter-more)
* **Decision before more inference.** Freeze the rule and evaluate it on new regions with complete alternatives and a comparison against the full screen. Additional predictions could check the software's selection performance. Measuring effects on edited cells needs independent data.

`python3 -S review.py letters R01-923` explains the example. `python3 -S review.py triage R04-G1103A` shows the miss from the first grouped trial. No new SMFNet runs were used in this review.

## 31 December 2026 · Can the other DNA versions fill a gap?

**Use a simple estimate first.** If we know how often each site is unmarked, can we predict how often both are unmarked on the same molecule? Combining several sequences can rule out answers that all separate comparisons allow. The extra mathematical restriction rarely helped on these data. [Results and figure](series/README.md) · [Proof and counterexample](series/PROOF.md)

* Across 72 reporter replacements the extra restriction narrowed ten ranges. The measured overlap fell outside the shared range in 18 comparisons. Grouping the training versions by motif state gave smaller mean absolute errors in all four primary samples.
* When forecasting the **change** with both versions hidden, the motif rule beat both a pooled estimate and a linear trend in both directions in 21 of 24 settings. Requiring it to beat the nearest sequences too left nine. The design links local motif state with total motif count.
* In the ten mouse regions with many edits, averaging the estimated pairing across versions beat the shared ranking in both directions. All methods had access to the edited marginal rates. This cannot decide which edits we can afford to leave unsimulated.

`python3 -S review.py series B1-2` walks through four reporter comparisons. `python3 -S review.py series W50-C1093A` shows a simulated case with all changes at one nucleotide held out.

## 26 December 2026 · Which edits share a readout?

**Keep the network as an inspection tool.** It traces each selected pair back to the individual rates, the four possible patterns and the missing readings. Avoid interpreting an edit-to-pair line as a physical interaction. [Open the study](movement/README.md) · [Inspect one group](movement/counts.svg) · [Check the proof](movement/PROOF.md)

* **A few readouts dominate.** In R04, eleven of the 19 strict single edits selected six pairs. Eight edits chose pairs ending at 1064. The remaining three chose pairs ending at 1088.
* **A change inside a group can have a simple explanation.** Among the 42 single edits needing paired information in both checks, 34 also had a large overall change at the right position in both. For 40, both checks were compatible with one-way shifts at each site. The other two had one compatible check.
* **A direct search found little repeatable evidence against this control.** For each of 742 single edits, we examined every eligible pair and froze at most one choice. Of 692 choices only two had exceptions in the original direction twice. Each required just one exception in 64 draws per check. Neither survived crossing the batches.
* **Measurements change the interpretation.** In a separate reporter experiment 94 of 648 comparisons required exceptions on complete readings. Only 31 required them with all gaps allowed. None agreed in one direction across all four samples. A change in odds ratio can coexist with a shift of thresholds.

The comparison only tests one pair and two DNA versions at a time. Several locally compatible results might fail to fit one shared explanation across all versions. No new SMFNet predictions were generated for this review.

## 26 December 2026 · Which measurements do we need?

**Keep individual molecules and their missing readings. Hold further model runs.** The useful output is a map that tells us which conclusions depend on keeping the original and edited readings paired within molecules. A large change in a pair's frequency alone gives little evidence that the relationship changed.

| Check | What we learned |
|---|---|
| [Original mouse sequences](recheck/README.md) | Supplying the true site totals and adding predicted pairing reduced average error from 7.32 to 5.71 percentage points for 275 pairs with readable measurements. The 110 regions are in the upstream model's validation split. |
| [Unreadable positions](recheck/PROOF.md) | Even fixing every observed call and the same completed total at each position, the advantage on **all** molecules could range from −4.39 to +4.36 points. Neither extreme estimates what happened. |
| [742 predicted single edits](recheck/README.md#did-predicted-edit-effects-repeat) | We scanned 2,610,262 eligible pairs across edits. Of 371 choices, 57 passed the same ten-point cutoff twice. Of these, 42 needed pairing twice, 19 needed both versions twice, and 11 of those 19 came from R04. Exact arithmetic corrected preliminary figures of 58 and 43 to 57 and 42. |
| [Additional predictions](recheck/results/extra.csv) | Only 23 of the 42 had extra draws, all in three regions. Of the 23, 21 repeated. This selective follow-up cannot tell us how many of the other 19 would repeat. |
| [Human reporter measurements](swaps/README.md) | Among 72 comparisons at eight hours, knowing the individual percentages fixed two within-group directions. Restoring both versions' pairs fixed 60. Twenty-four needed both versions. These counts concern the reads in hand and do not include sampling error. |
| [Changing association](swaps/README.md) | Two distant links passed the comparison with untreated samples under an independent-read model. Both were sensitive to small error allowances and neither repeated at 24 hours. |

**Why pause new inference?** With later site totals supplied, copying a noisy estimate of each edited association predicted the within-group change less accurately than using the original association for both versions. [Measured reporters](reuse/README.md) also show that simpler estimates can work about as well for nearby positions. Resolving a direction from observed pairs and forecasting an unknown pairing are different tasks.

**What would change the decision?** Measurements on matched original and edited DNA, with shared readable positions, independent samples and enough reads to distinguish competing forecasts. The reporter data establish the value of retaining pairs in a separate system. They cannot validate these mouse edits.

```sh
python3 -S review.py recheck measured
python3 -S review.py recheck R01-A976T
python3 -S review.py swaps
python3 -S review.py swaps links
python3 -S review.py reuse
```

[Run the new measured comparisons](footprint_atlas/USAGE.md#compare-links-in-measured-samples) · [Rebuild all checks](docs/reproduce.md#evidence-from-paired-readings)

## 26 December 2026 · Two edits together

**Keep the molecule-level information. Hold additional SMFNet runs.** We tested whether predictions for two single edits can tell us where a simple sum would fail. Five combinations passed a statistical screen on later predictions. A much simpler ranking by single-edit effect size captured similar cases.

![How much edited links helped forecasts with equal site frequencies. The error reduction was larger in the eight same-motif examples and near the edited bases.](combinations/gain.svg)

* **Can the screen prioritize costly predictions?** The five passing cases came from eight selected pilot regions. All 39 repeatable warnings involve two changes that weaken the same predicted CTCF motif. Motif scores are a useful baseline. The historical sampling makes a broad ranking claim premature.
* **What did the molecule contribute?** Across 48 available doubles we held the site percentages and training depth fixed. The linked prediction beat the original-odds reference in all eight W examples and 32 of 40 R examples. A stronger reference using aligned simulation seeds won 35 of 40 R cases. Those 40 cases represent ten different regions.
* **Can we interpret the absence of a group?** A missing position can leave the answer unresolved. For W04, 28 of 117 measured original molecules still allow either label. No prediction of a double edit here has a matching measurement.

```sh
python3 -S review.py combinations W04-C1211G+G1216A
python3 -S review.py combinations W04-C1211G+G1216A --family site
python3 -S review.py combinations R01
```

[Decision](combinations/README.md) · [Original plan](combinations/PLAN.md) · [Follow-up](combinations/BALANCE.md) · [Recount the 9,745 searches](docs/reproduce.md#two-edit-combinations)

## 26 December 2026 · When do the links matter?

**Keep the molecules and use a simple first screen.** Across the additional 39 measured regions, the less protected group averaged 13.5% in 15-base stretches. Shuffling marks among molecules with every position total fixed gave 6.0%. A correction for dependence helped predict group size. It gave little advantage over a calibrated average for predicting changes between DNA versions.

![A single call gave the same answer as the whole four-position label on 61 of 62 check molecules.](patches/anchor.svg)

* **236 measured regions.** Seven rules passed, all at the three regions already found by one position. In 7-14 the position totals alone allow the direction of the 15-base change to reverse. In 14-11 they force an increase. The full molecules tell us different amounts in these two cases.
* **44 and 39 regions with saved SMFNet profiles.** The initial advantage of the independent threshold ranking over a position across the variant disappeared on the other 39 regions. We caught numerical cancellation in the long-span calculation and corrected 13 choices. All rankings now agree with exact integer polynomial calculations for the stored inputs.
* **Evidence limit.** Only 31 of 319 selected short spans could reach the all-site follow-up threshold at the observed complete-case constraints. None passed. Changing every missing call in the most favorable or adverse way left the panel decisions intact. This does not establish that site averages explain every biological change.

```sh
python3 -S review.py patches links
python3 -S review.py patches 7-14
python3 -S review.py patches model
```

[Interpretation](patches/README.md) · [Plans and proofs](patches/METHODS.md) · [Your own counts](footprint_atlas/USAGE.md#inspect-a-stretch) · [Recount](docs/reproduce.md#protected-stretches)

## 26 December 2026 · How should we label a molecule?

**Keep the simple screen. Hold new inference.** An automatic search across all eligible positions found 19 repeatable predicted increases when allowed to choose one or two sites. One site alone flagged 17 of those. Both additional hits and the largest apparent effects need a measurement check.

![A rule using up to two positions passed for 19 edits. Giving the search freedom to combine any number of protected positions raised the early score but produced zero passing edits.](ordering/selection.svg)

* **Prediction.** In R01 the model predicts that the call at 882 tells us much less about 956 after the edit. The extra predictions passed a focused test using the pair chosen earlier. Across every eligible pair in the deeper archive the adjusted p value was 0.068. Both tests used the same extra draws. [Example and alternatives](ordering/README.md)
* **Measurement.** Both positions were readable on 102 of 146 original molecules. At least 42 of the other 44 would need opposite calls to erase the observed direction. We have no matched edited molecules. [How the sensitivity control works](ordering/METHODS.md)
* **Independent reporter question.** We recounted marks in eight public libraries from Doughty and colleagues. Adding flanks greatly improved agreement with published TF fractions. In the primary comparison, keeping all four marks on the same read added little beyond the two local distributions. The result depends on probe placement. [Measurement study](ordering/REPORTERS.md)

```sh
python3 -S review.py order
python3 -S review.py order R01-G922C --pair 882 956 --max-opposing 22
python3 -S review.py order R01-G922C --explain sites
python3 -S review.py order reporters
```

[Download the offline rule viewer](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/ordering/explore.html) · [Recount the evidence](docs/reproduce.md#protection-rules) · [Use your own counts](footprint_atlas/USAGE.md#compare-protection-rules)

## 26 December 2026 · Could the molecules answer the question?

**Keep the coverage and evidence checks. Hold additional simulations selected by the largest three-site score.** A negative result can come from a study that could never distinguish the alternatives. We now count the alternatives explicitly.

![A balanced early choice gave more than one possible answer in 132 regions versus 96. At the study cutoff the difference was only 3 versus 1. Neither rule produced a passing result.](resolution/selection.svg)

* **Measured mouse DNA.** In the selected hybrid fragments, 52,483 triples had readings on both versions in a common library. After fixing pairs and pooled patterns only 14 allowed another answer. These 14 were in four regions. The original four positions with model forecasts gave no room to evaluate version specificity.
* **Measured human DNA.** We screened 5.51 billion combinations on early molecules, then checked three selection rules across 236 regions using different molecules. Balanced patterns helped a secondary measure of testability. The gain at the study threshold was small and uncertain. No three-site relationship passed and the early directions did not hold up collectively.
* **Simulated mouse edits.** Of 139 choices whose direction repeated, 19 had a fixed answer in at least one check. Only 15 of the 139 could reach both cutoffs. None did. The [offline gallery](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/triples/explore.html) now covers all 742 single edits, and the CSV, graph and terminal views show the evidence limits.

```sh
python3 -S review.py resolution
python3 -S review.py resolution 8-20
python3 -S review.py triples --filter room --filter repeated --limit 15
```

[Interpret one measured case](resolution/README.md) · [Study design](resolution/HUMAN.md) · [What the strain forecast could test](triples/STRAIN_RESULTS.md) · [Math and limits](resolution/METHODS.md) · [Calculator](footprint_atlas/USAGE.md#can-the-molecules-test-this-comparison) · [Replay](docs/reproduce.md#what-can-the-counts-resolve)

## 26 December 2026 · Does a third position help?

**Keep molecule-level calls. Hold off on buying more simulation time for the largest three-site changes.** The data support a small improvement on measured original mouse DNA. The evidence for individual simulated mutations is much weaker.

![A four-row change preserves all 528 pairs but changes a count inside a group from 51 to 52.](quartets/switch.svg)

| Question | Result | Consequence |
| --- | --- | --- |
| Can every pair agree while a three-site group changes? | Yes. We found exact alternatives in five single-edit samples from three regions. In the illustration one count suffices to reverse a tiny change. | Keep the original rows. The counterexample establishes a limitation of summaries. It says little about the typical size of that limitation. |
| Does the missing detail predict real calls? | On 100 mouse regions, adding one three-site score lowered error by 0.30% with a linear fit and 0.16% with trees. Using raw smoothed frequencies increased error by 8.2% against the linear reference. | Show the calibrated comparison and its modest size. The test concerns unedited DNA. |
| Can we pick a reliable mutation link? | Of 742 spaced choices, 139 kept the sign twice. Only 48 could possibly meet both evidence thresholds and none did. | Mark the map exploratory. A failure under this test leaves biological effects unresolved. |
| Would more draws change our decision? | Of 35 repeaters with unused follow-up draws, 10 repeated twice again. No individual choice passed. The extra draws were concentrated in a few regions. | This selection rule has no demonstrated payoff for a larger campaign. |

```sh
python3 -S review.py triples
python3 -S review.py triples W22-C937G --response right
python3 -S review.py quartets W22-G850C
```

[Walkthrough](triples/README.md) · [Pair-preserving proof](quartets/METHODS.md) · [Checks and limitations](triples/METHODS.md) · [User guide](footprint_atlas/USAGE.md#inspect-three-positions) · [Reproduce](docs/reproduce.md#three-position-patterns)

## Earlier review · 26 December 2026 · What do the individual molecules add?

**Keep the tool for inspecting predictions. Hold a bigger simulation campaign.** In one example a group of molecules grew, but a second mark became less frequent within that group. The site averages alone also allow the opposite conclusion. A simple forecast that preserves the original relationship comes close to the model's actual answer.

![With both edited site totals fixed, the second mark could appear in 28.1% to 72.5% of the protected group. SMFNet predicts 57.3%.](shapes/alternatives.svg)

| Question | Finding | Decision |
| --- | --- | --- |
| How far can we compress? | Keeping only two edits per region made one direction explain 97% of the estimated variation. With the full dense panel the fraction fell to 89%, or 66% omitting the dominant region. | Keep all available DNA versions. Report sensitivity to individual regions. |
| Where do we need individual molecules? | Of four conditional declines supported by independent simulation rows, three were forced by the site totals once the original pairing was given. Only one allowed either direction. No decline passed under the block assumption. | Keep the full counts, the alternative pairings and both uncertainty checks. |
| Does using the correct DNA version help on measured fragments? | Distance helped in both libraries. The shared model relationship gave a smaller gain. Version-specific information had no clear advantage on either library. | Keep mutation effects as predictions. The natural strains cannot validate the individual simulated edits. |

```sh
python3 -S review.py within R02-G1404T --joint 1768
python3 -S review.py versions
```

[Walkthrough](shapes/README.md) · [Proofs and results](shapes/EVIDENCE.md) · [Run the new screen](footprint_atlas/USAGE.md#look-inside-the-groups) · [Reproduce](docs/reproduce.md#changes-inside-groups)

## Earlier review · 26 December 2026 · Which predicted changes hold up?

**Use the maps for inspection. Hold a larger simulation campaign.** The model predicts a repeatable change in how protected marks pair up across the main panel. The strongest individual links are unstable. A simple screen performs well enough here that the extra cost of ranking by pairs has no demonstrated benefit.

![The second W13 link reverses sign between checks. The fifth keeps the same direction.](association/example.svg)

| Decision | What informed it |
| --- | --- |
| Keep all pairs accessible and show later checks beside each highlighted link. | Only 317 of 1,512 W single-edit highlights repeated the original direction in both later batches. |
| Keep the comparison with an upstream edit. Limit claims about CTCF. | The motif change produced the larger estimate in 42 of 61 regions. Five regions accounted for 96% of the net contrast. |
| Retain simple motif and single-position baselines. | With one edit per W window, the original motif score retained 69% of estimated pairing signal and a 16-draw site pilot retained 71%. The denser R panel was sensitive to R01. |
| Separate effects from detectability. | The assay-grid restriction excluded all strongest score losses in 64 of 164 motif placements. We only have measurements on the original DNA. |

The command below works in a checkout with Python 3.12 alone.

```sh
python3 -S review.py association W13-G913T
```

[Illustrated review](association/README.md) · [Evidence and assumptions](association/METHODS.md) · [Export networks](footprint_atlas/USAGE.md#check-changes-in-pairing)

## Earlier review · 26 December 2026 · Which links would we pick twice?

**Use the network to choose what to examine. Keep the strength of the evidence visible.** We found a small benefit from keeping the model's pair information on original DNA and a large cost to choosing and scoring links with the same draws.

![Five highlighted comparisons in the original W00 mouse window. Position 849 has no measurements.](pairing/nominations.svg)

| Question | What we found | Decision |
| --- | --- | --- |
| Does the joint prediction help on original mouse DNA? | The best controlled comparison lowered average squared error by **0.36%**, improving 68 of 100 regions. | Retain the pair information alongside individual sites. |
| Should we trust the top five disagreements? | At 64 draws there were 41 exact repeats in 1,000 opportunities on two later batches. Using different draws to score the initial picks reduced error. | Show coverage and uncertainty. Separate selection and scoring. |
| Does the model predict which relationships change between DNA versions? | A different mouse experiment left only **15.7%** power for the specific prediction after fixing site totals. Neither pooled test established the change. | Hold biological claims about edited DNA. A larger simulated screen cannot supply missing measured comparisons. |

The new [terminal and network views](pairing/METHODS.md#read-a-network) keep unsupported pairs. The main application's Site pairs tab also shows how two molecules with identical percentages can carry different patterns. Both work from saved records.

```sh
python3 -S review.py pairing
python3 -S review.py links W00 --pair 849 1014
python3 -S review.py links W65 --pair 851 992
```

[Read the short result](pairing/README.md) · [Study design](pairing/PLAN.md) · [Which questions are mathematically underpowered?](pairing/POWER.md) · [Reproduce](docs/reproduce.md#paired-positions)

## Earlier comparison · 26 December 2026 · When do two molecules match?

**Keep the count, positions and missing marks together.** Matching on fewer features gives more comparisons. It also groups together molecules that differ in ways we can measure.

![On the seven-motif example, matching by count accepts many disagreements about position. The more detailed comparison admits a reversal in the shorter experiment.](mixtures/matched.svg)

We went back to the same 12 sequencing libraries and retained partial calls. Matching on which motifs had two unmarked edges still left more promoter marking at 48 hours across all ways of filling the gaps. The minimum increase on this selected design was at least **2.61 percentage points**. With every edge recorded separately, the lower limit fell to **0.33 points**. In one mapping of the second replicate, [15 targeted changes](mixtures/READING.md#how-many-called-marks-would-have-to-be-wrong) after filling gaps could erase the difference. We have no evidence that these particular calls were wrong.

The results concern the recorded reads. Neither detailed view passed the technical sampling check consistently. A separate 24-hour comparison allows **both signs** with every edge retained. We can demonstrate that ambiguity with two different completions of the same data.

```sh
python3 -S review.py matched
python3 -S scripts/check_matched.py
python3 -m footprint_atlas match mixtures/results/matched_example.csv --consistent
```

[Read the result](mixtures/README.md#what-counts-as-the-same-pattern) · [How the proof works](mixtures/READING.md) · [Try your own table](footprint_atlas/USAGE.md#match-partially-observed-patterns)

## Earlier comparison · 26 December 2026 · What gets lost when we label a molecule?

**Keep the software and the measurement checks. Hold the mechanism claim and further simulations.**

Imagine two batches of identical reporter DNA, collected at 2 and 48 hours. Can we tell which batch a molecule came from? The authors' promoter label did better on one reporter than the best possible lookup of all seven transcription factor (TF) calls. When we recounted a few chemical marks at the promoter and motif edges, that lead disappeared. The promoter region still changed.

![The inferred promoter label did better than all seven TF calls. The result depended on which measurements were retained.](mixtures/time.svg)

1. **Why this matters for the software.** Choosing a configuration changes what the analysis can see. Keep the original measurements, the assigned labels and the missing calls available together. The new [two-sample comparison](footprint_atlas/USAGE.md#compare-two-mixtures) separates a change within shared patterns from the rest. The [multi-sample comparison](footprint_atlas/USAGE.md#test-a-fixed-response-across-samples) tests whether a fixed probability per pattern can reproduce every sample's outcome.
2. **How far the result goes.** Across twelve designs, a comparison fixed in the first replicate established at least 2.7 percentage points of average worst-time error in the second. Omitting one DNA background reduced that bound to 1.1. Giving the analysis inferred nucleosome positions weakened the result. [How the test works](mixtures/README.md)
3. **Why keep controls.** A labeling-time difference of six points shrank to about one point after subtracting the change on control DNA. The main treatment differences survived this subtraction. A local three-position signature from sorted cells failed to repeat across other treatments. [Chemical comparisons](exposure/README.md)

These are secondary analyses of two studies, with two biological replicates per main comparison. The raw files span 54 public libraries and 20,824,336 read pairs after counting shared libraries once. A read pair is a unit of sequencing depth. The experiments sampled different cells at each time. We can challenge a static description without knowing the path of any molecule.

```sh
python3 -S review.py time       # The figure above as text
python3 -S review.py spacing    # How a nucleosome call changes the comparison
python3 -S review.py exposure   # Drug and dose comparisons
make reporter-check           # Check the main results from integer counts
```

[Interpretation and prior work](activation/PRIOR.md) · [Full evidence](mixtures/METHODS.md) · [Reproduction](docs/reproduce.md#reporter-studies)

## Earlier review · 25 December 2026 · Two tests on measured reporters

**Stop the clustering forecast. Keep the comparison of DNA regions as an exploratory result. Hold a standalone manuscript.** The two studies answer different questions. Neither tests a simulated edit. No further SMFNet runs were needed.

### Does early binding predict later promoter activity?

In [Doughty and colleagues' time course](activation/README.md), the model uses summaries of individual binding frequencies and the promoter fraction at 2 hours. Does it help to know whether binding sites were occupied together on each molecule? Adding that summary made the average 8-hour error **worse**, from 4.11 to 4.58 percentage points in the main series and 4.87 to 5.23 in other samples. A simple equation driven by mean occupancy did better in both. The promoter label comes from footprints.

There were too few well-matched reporter designs to isolate the biology of clustering. We also found an [unresolved difference between a figure caption and the fitted rates](activation/METHODS.md#checking-the-published-curve). The held forecasts used their own training data.

### What is gained by reading more of the molecule?

The [second study](expression/README.md) used one DNA reporter sorted into On and Off expression groups at four drug doses. Given an On read and an Off read at the same dose, how often did the model rank On higher?

| What the model sees | Ranking score |
| --- | ---: |
| Marks at the 14 motif edges and their total | 55.6% |
| Add all 91 pairs among those positions | 59.0% |
| Keep three counts covering the 14 edges, 13 intervening sites and 26 outer sites | **62.6%** |
| Use all 53 sites, count terms and 1,378 pairs | 64.3% |

The difference between the expression groups depends on dose. Even after matching the number of marks at motif edges and on the whole molecule, On samples had more marks between motifs at each dose. Compare low-dose On with higher-dose Off and the direction reversed in both replicates.

**The same model can look good or nearly useless depending on which samples we compare.** On the left, look at the shaded cells. The model ranked On higher 52.3% of the time when On got less drug and 75.4% when On got more. A model using only the first 11 positions was less sensitive to dose. [The neighboring DNA carried a weak signal](expression/README.md#does-reading-all-53-positions-solve-the-dose-problem) even when we compared equal numbers of positions.

![Changing which group received more drug changed the same model's ranking. The four comparisons reuse held samples from one reporter.](expression/transfer.svg)

An independent reporter with both expression groups measured at multiple matched doses could change the decision. [Prior work and decision](activation/PRIOR.md) · [Source checks](expression/METHODS.md#which-symbol-means-accessible) · [Reproduce](docs/reproduce.md#reporter-studies)

```sh
python3 -S review.py reporters
```

## Earlier review · 25 December 2026 · Version 0.1.0

**Use the software for screening. Keep every candidate available for review. Hold further simulations.**

The [offline package](footprint_atlas/USAGE.md) takes saved calls through ranking, audit selection, all-site and pair comparisons, adjustable group maps and inspection of individual positions within a group. You can compare windows, inspect excluded positions and download numerical tables and GraphML. Run `python3 -S review.py masks R01-G922T` for the example below. The browser [example file](docs/example.html) works locally after download.

### What we learned

1. **The map can look more certain than the assay.** Of 19,421 original mouse molecules in supported windows, 10,856 had one possible label. The rest fit more than one group. On original DNA, [checking the four shares jointly](reference/README.md) revealed five discrepancies that checking the groups separately missed. Sampling error remains.
2. **Which reads enter the analysis matters.** In the predictions, 62 of 719 supported edits shifted the four group shares by at least ten percentage points in total variation. Applying all the original missing-call patterns left zero guaranteed to clear that size. Limiting the check to reads with calls beyond both flanks gave 28 out of 510. This second question concerns selected molecules and selected windows. [Results and assumptions](reference/README.md#what-if-the-reads-cover-both-sides)
3. **The ten repeat cases point to one flank in one window.** All ten with more predictions showed a repeating increase in high left-side protection at R01. Each used the same group contrast chosen earlier. The observation does not require a new relationship between left and right. All the edited DNA results remain model predictions.
4. **Regional scores can bury local evidence.** In [236 further human regions](field/README.md), neither site nor pair ranking clearly beat random selection on the regional outcome. A local comparison on separate molecules found three single-site differences after correction. Both 86-region lists would have missed 7-14. [Two DNase datasets](orthogonal/README.md) were too shallow at these locations to confirm or refute the result.
5. **The changed base itself can be unreadable.** Among 258 human regions passing the earlier quality check, 24 had no target at the changed base on either DNA version. [Differences farther away](field/README.md#can-a-variant-be-ignored-if-the-assay-cannot-read-its-own-base) did not clearly differ from the other 234. Keep these positions eligible for sequence perturbations. A missing readout on the changed base says little about the rest of the molecule.

![The third of three human single-site findings was outside both lists.](docs/held-sites.svg)

### What does the same molecule add?

At a ten-point cutoff, the paired labels added eight candidates in complete predictions. Only three had more predictions, and none reached the threshold again. Under the restricted coverage rule, separate flank percentages found all 28 candidates. This [simpler comparison](reference/README.md#does-keeping-the-two-sides-paired-help) is now included for every supported map. Select **Only paired flanks ≥10 pp** or try `python3 -S review.py masks R01-C930A`.

### Review before spending more compute

The operational question is whether a new batch would answer something the current panel cannot. More variants near R01 would still share one sequence context. Evidence across unrelated loci or a public study measuring both sequence versions under comparable conditions would change what we could claim. The strongest immediate application is comparing the robustness of candidate effects to the assay and the grouping rule.

```sh
python3 -S review.py masks
python3 -S review.py edit R01-G922T --group HH --site 534
python3 -S review.py validation
```

[Mouse coverage](reference/README.md) · [Measured human shortlist](field/README.md) · [External measurement limits](orthogonal/README.md) · [Installation and complete outputs](footprint_atlas/USAGE.md) · [Study verification](docs/reproduce.md)

## Previous review · Which predicted differences can a shortlist miss?

**Continue the screen and audit the edits it sets aside. Hold larger simulation runs.** We can spot large predicted changes without giving every sequence the same sampling budget. We still need an independent test of how that works on real DNA.

### Can an edit hide in the averages?

**In one window average, yes.** At [W13-G913T](docs/window-cancellation.svg) the predicted change averaged just +0.03 percentage points across 60 sites. Protection at one site rose by 58.6 points. Increases and decreases canceled.

**Across every individual site, still unresolved.** We tested 2,766,818 edit–pair combinations. Five edits had a pair that changed by at least ten points in both samples while each endpoint moved by at most five. In [all five](hidden/networks/links.csv) a different site moved more. The [uncertainty analysis](hidden/METHODS.md) explains why zero qualifying edits leaves considerable room for missed effects.

![The W17 pair screen shows two nearby sites with nearly identical calls. Both links point to the same third site and the largest site change lies elsewhere.](docs/quiet-pairs.svg)

### What changed our decision

| Evidence | Decision |
| --- | --- |
| [First 64 draws](hidden/results/budget.csv) · With 287 slots, ranking by mean absolute site change retained all 118 later flags. The best pair-based ranking tied it on these data. | Start with site changes. Preserve joint calls. Include a pair check and a random audit because [planted hidden changes](hidden/results/controls.csv) can escape a site-only rule. |
| [Deeper predictions](hidden/RESULTS.md#4-how-reliable-are-the-flags) · Of 44 flagged edits with extra draws, 22 repeated at the chosen pair and ten cleared a stricter size check. All ten came from R01. [Wider masks](hidden/results/guards.csv) still gave strong predictions for three edits at different pairs. | Inspect R01 in detail. Treat neighboring substitutions at one locus as related evidence. |
| [Nine windows](hidden/results/forecast_summary.csv) · A shared relationship fitted to the two versions predicted later agreement better than separate fitting in eight windows. | Use the shared relationship as a baseline. A large agreement change can follow from ordinary site changes. |

```sh
python3 -S review.py hidden
python3 -S review.py hidden W17-C924G --pair 1068 1115
python3 -S review.py hidden R01-G922A
```

[Read the short review](hidden/README.md) · [Run on your data](hidden/USAGE.md) · [Review the original plan](hidden/PLAN.md) · [Check the calculations](hidden/METHODS.md)

## Previous review · Group maps and measured molecules

**Continue the software. Hold larger simulation runs.** We can now screen a set of predictions, flag gaps and display how each pattern changes. Fine detail can be useful when describing measured molecules. Using it to rank untested mutations still needs stronger evidence.

### What to look at first

1. **[One simulated edit](variants/README.md#one-edit-two-questions)** shows a pattern becoming much more common while its outside protection barely moves. [Changing which sites enter the labels](docs/buffer.svg) shifts the estimate from 51 to 19 percentage points.
2. **[One measured region](fiber/README.md#read-a-measured-map)** shows a pattern on 14 of 65 molecules from one natural DNA version and 0 of 67 from the other. The size depends on the annotation. This is a different species, assay and comparison from the edit.
3. **[What the labels miss](transfer/README.md)** tests two molecules with the same labels and the same total number of protected sites. Which side carries more can still help predict what lies farther away.

```sh
python3 -S review.py
python3 -S review.py window W13
python3 -S review.py edit R01-G922T
python3 -S review.py pattern 1-30
python3 -S review.py detail
```

### Decisions from this milestone

| Decision | Evidence | Check |
| --- | --- | --- |
| Screen cheaply, inspect deeply | The [790 simulated edits](variants/README.md) gave 719 supported maps and 71 unresolved. In 96 windows with few choices, ranking by site averages picked the later group-frequency winner 56 times. | `python3 -S review.py screening` |
| Keep group detail exploratory | Across 94 windows, using the early estimates of group-specific spatial changes at full size lost against predicting zero in every window. [Reducing their size](variants/results/shrink.csv) helped by just 0.35% on average, with an interval spanning zero. | `make variants` |
| Retain percentages alongside labels | In [measured human DNA](fiber/README.md#what-the-labels-discard), the placement error fell by 0.75% in the initial regions and 0.70% in the additional ones. [Mouse transfer](transfer/README.md) helped in background regions. The result in active regions was inconclusive. | `python3 -S review.py detail` |
| Keep candidates at unreadable positions | Only **4 of 83** human regions had [no target at the changed letter on either version](fiber/README.md#can-we-skip-dna-changes-at-unreadable-bases). That was too few to test whether such sites tend to matter less. | `python3 -S review.py targets` |
| Keep DNA-only predictions separate | On the first 5,274 human molecules, SMFNet predicted hidden calls well versus spacing alone. The benefit of giving it the correct DNA version over a shared forecast was unclear. A [separate test](fiber/HOLDOUT_PLAN.md) on 4,818 additional molecules also gave no clear improvement in predicting where the versions differed. Both sets came from the same study. | `python3 -S review.py scores` and `python3 -S review.py sites` |
| Avoid overinterpreting short fragments | In the [four-position mouse analysis](replication/README.md), the six pair counts fixed the entire pattern histogram in **245 of 264** small groups. Too few alternatives were left to test richer models there. Changes in association agreed across libraries in only 17 of 36 informative regions. | `make replication` |

### What would change the decision?

The bottleneck is a fair experimental test. We need predictions and independent measured molecules for **the same DNA changes** in a compatible assay and cell system. Use an untouched set of regions. Require comparable coverage, independent libraries and sufficient power before testing. Compare a pattern-based forecast against one that updates individual site frequencies while preserving reference associations. Keep all reads from a region together when estimating uncertainty.

The [human benchmark](fiber/README.md) is a step toward this question. It tests naturally occurring DNA differences, with possible linked effects. It cannot validate the mouse edits. Until then, use the [software](variants/USAGE.md) for prioritization and measurement checks. Keep causal claims and transition rates outside the current scope.

---

## Earlier measurement audit

| What to review | What we learned |
| --- | --- |
| [A real measurement](visibility/README.md#2-what-happens-when-we-use-real-genetic-differences) | A shared list of sites can hide the only accessible mark between two protected positions. |
| [Which mutations we skipped](visibility/SELECTION.md) | In the first ten regions, 296 of 735 single changes would change where the experiment can read the DNA. We excluded them before running the model. |
| [Whether joint predictions helped](visibility/PILOT.md) | In a four-site test on 66 mouse regions, predicting changes in relationships between sites gave no clear advantage over updating site frequencies. |
| [A prediction to treat cautiously](docs/networks.md#r06) | For one selected edit, the predicted direction depends on how much we trust one position. |

### Evidence behind the audit

* **Measured mouse DNA.** We first illustrated the problem by [hiding position 755 in a copy](docs/walkthrough.md#one-measurement-can-support-many-links). We then tested the filter on two natural DNA versions. Of 2,645 fragments, 417 had a version-specific site between two shared protected marks. Filtering would hide a recorded accessible mark in **29 of 417** across 18 regions. A stricter alignment check found 24 of 349.
* **What remains unresolved.** Only seven of the 29 fragments had enough flanking information to estimate both stretch lengths. None showed two stretches meeting our 70-base cutoff. We cannot estimate how often filtering merges long footprints in these cells.
* **Four-site test.** We independently recalculated the earlier comparison on these same fragments. The joint prediction outscored the frequency update in 36 of 66 regions. The interval for the average difference includes zero. This small test used natural genetic differences and cannot validate the simulated edits.
* **Simulated edits.** All 790 saved edits preserved the set of readable positions by design. Six of the 32 featured edits changed which enzyme could mark a retained position. At [R06](docs/networks.md#r06), the predicted decrease becomes uncertain if we withhold that position on both DNA versions. A wider check affects five of 32 directions, including R06. [Check the assumptions](visibility/README.md#3-did-the-earlier-smfnet-screen-have-this-problem).

![Two fragments illustrate when a wider choice of enzyme targets recovers a reading and when it does not.](docs/fragment-filters.svg)

**A correction worth keeping.** Our [first analysis](visibility/PLAN.md) used a subset of GpC targets. It found 14 cases among 179 eligible fragments. The source experiment used **two enzymes**. [Rechecking the same fragments with both](visibility/BOTH_PLAN.md) changed which observations were available and which fragments qualified. Ten cases overlap. The 29 above replace the narrower result for the main review.

### Review the earlier audit in a terminal

Run these from the repository root. The first prints the summary. The rest show which changes were simulated, the prediction test, the two fragments in the figure and the flagged network.

```sh
python3 -S visibility/review.py
python3 -S visibility/review.py design
python3 -S visibility/review.py pilot
python3 -S visibility/review.py fragment 1815
python3 -S visibility/review.py fragment 2445
python3 -S visibility/review.py network R06
```

[Original sources and saved inputs](visibility/DATA.md) · [Rebuild the results](docs/reproduce.md) · [Inspect the counts](visibility/results/dual_fragments.csv)

## What changed along the way?

| Question | Evidence | Decision |
| --- | --- | --- |
| Can snapshots tell us the order of binding events? | Different histories can give the same distribution of snapshots. | Set transition inference aside. The network links edits to patterns. |
| Can we look beyond hand-picked positions? | The [scanner](reliability/USAGE.md) checked all 80,968 pairs across 32 selected model comparisons. | Keep the full scan and distinguish selected examples from the search space. |
| Can a large network exaggerate the evidence? | [14 reads accounted for 214 overlapping pairs](docs/walkthrough.md#one-measurement-can-support-many-links) at one locus. | Display distinct supporting reads alongside pairs. |
| Does a predicted change depend on which molecules we count? | At [R01](docs/walkthrough.md#why-the-denominator-matters) the joined fraction rose overall and fell among molecules protected at both positions. | Report both denominators. |
| Do the simulated edits have independent support? | None of the 32 selected links passed the earlier correction for multiple testing. No matched edited measurements are included. | Keep the predictions exploratory. |

This page tracks reviewed milestones. Each result should link to its evidence, explain which decision it changes and include a way to check it.
