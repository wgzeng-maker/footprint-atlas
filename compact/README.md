# Which side matches the middle of three positions?

[Project](../README.md) · [Run the software](../footprint_atlas/USAGE.md#build-a-compact-map) · [How the count works](TRIOS.md) · [Map construction](METHODS.md) · [Measured originals](ORIGINALS.md) · [Reproduce](../docs/reproduce.md#compact-maps-and-trios)

**Keep the paired readings.** One question they can answer exactly, even after we compress the complete three-site records, is how often the middle matches the left when the two outer positions disagree.

![At positions 889, 916 and 1230 the measured original favors the right. G922C is predicted to favor the left.](example.svg)

## Read the example

Imagine a mouse DNA molecule with an accessible call at 889 and a protected call at 1230. If 916 looks accessible too, it matches the left. If it looks protected, it matches the right. The same idea works with the outer calls reversed. These positions are offsets in the model input, with zero as the first base.

* **Measured original.** We have 146 molecules. All three calls are readable on 100. The outer positions disagree on 71 of those. The middle matches the left on 16 and the right on 55. Even giving the missing calls every possible advantage, the left share is at most 48.6% in this finite sample.
* **Predicted original.** In 832 additional SMFNet draws, the outer positions disagree on 544. The middle matches the left on 86 of them (16%).
* **Predicted G922C.** Now the outer positions disagree on 339 of 832. The middle matches the left on 285 of those (84%). A simple estimate that treats the sites as independent gives 53% on these same edited site percentages.

The fraction of disagreements changed too. We compare different groups of molecules. No individual molecule has been followed through time. We have **no experimental measurement of G922C** in this panel. An accessible or protected call here describes a footprinting signal. Protein identity and direct physical contact remain open.

```sh
python3 -S review.py compact story
python3 -S review.py compact repeats
python3 -S review.py compact decision
python3 -S review.py compact R01-G922C --sides
```

Or [download the network](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/compact/network.html) and open it offline. Choose **Trio example**. The right panel shows the counts. Choose **Site percentages** to see what another method would have picked.

## Did the search find more examples?

The software considers every eligible trio after excluding positions within five bases of the edit. It asks if the original favors one side and the edit favors the other. To avoid a large ratio driven by a tiny group, the excess matches must reach **ten per hundred of all predictions** in each direction. The rule must hold in both search batches. Only the strongest trio for each edit advances. Later comparisons keep its positions and direction fixed.

| What we checked | Count |
| --- | ---: |
| Single substitutions in 110 regions | 742 |
| Eligible combinations of an edit and three positions | 88,405,415 |
| Edits that passed the search | 52 |
| Of those, edits with extra predictions | 24 |
| Same result above the cutoff in both extra halves | 14 |
| Distinct trios among those 14 | 7 |
| Regions containing them | 2 |

The original measurements favored the predicted side on complete rows for all seven. Only **two distinct trios** retained that direction under every assignment of the missing calls. Counting shared originals multiple times would exaggerate that evidence.

**How useful is the pairing?** We also gave each method one choice for every one of the 101 single edits with extra predictions, even if its first choice was weak. Paired calls found 14 repeats. A site-only estimate found two. Using the relationship learned on the original and the edited percentages found four. A model that fits a common relationship to both sets of paired predictions found eleven. It did better than separate pairing in R01 and worse in R04.

These are selected predictions from a model. We already knew this archive and noticed one example before defining the test. All 14 repeats required a nearby readout. After searching again using only positions more than 50 bases away, no example repeated. Allowing arbitrary dependence among predictions from one simulation seed also left **zero** cases with statistical support for both ten-point leads under our conservative check. [Search choices and timing](TRIOS_PLAN.md) · [Full controls and proof](TRIOS.md) · [All nominations, including failures](results/side_choices.csv.gz)

## What can we fit on one screen?

The network asks a second question. **For which pairs do the two calls agree more often or less often after each edit?** There were 13,357 links across 96 edits. A link requires at least ten percentage points of change in the same direction twice. A small display can keep an example of every qualifying direction after the full search.

![A six-column matrix for R04 shows each of 23 edits and every passing direction. The count at right includes pairs outside the display.](matrix.svg)

The six columns are enough for R04. Across all regions, 78 of the 7,672 distinct pairs with a link suffice. Only 16 must appear in every minimum solution for their own region. There are many ties. [GraphML with the displayed links](network.graphml) · [How we certify a minimum](METHODS.md)

**Use the small map to review a completed search.** When we left out one edited base at a time and built the map without any of its replacements, the remaining columns showed only 66 of 94 omitted directions in the dense panel and 21 of 70 in the sparse one. And even for the original search, 14 directions with support in pooled additional predictions had that support only on links outside the display. The viewer keeps those links available under **Off-map support**.

## Would a simpler list work?

![At 923 the compact list includes decreases. The list ranked by site percentages shows six increases.](comparison.svg)

For this test we used the same number of columns per region. On the 82 edits with extra predictions in regions with a map, the site-based list showed a repeated change on **25** edits, compared with **21** on the compact display. Each showed 31 directions. Only 19 were shared. The site-based list can outperform the map if the goal is to spot any large change. The map retains both directions of the initial search. [All six rankings](METHODS.md#which-list-would-we-show)

```sh
python3 -S review.py compact R04
python3 -S review.py compact R01-A923T --compare
python3 -S review.py compact R01-A923T --pair 916 1230
```

## What would change the decision?

**Hold a larger run.** Of the 14 repeated predictions, eight involve one strong CTCF motif and six share middle position 1069 in another region. The two leading methods tie at four examples apiece when we require different edited bases and disjoint readouts. [See the overlap diagram and decision](DECISION.md) · [How much would a fresh test cost?](DEPTH.md)

Use this version for retrospective inspection. Keep the full scans and the molecule records. The [small pilot](../triage/SITES.md) missed many flags when it chose just three sites up front. The [original measurements](ORIGINALS.md) also show how greatly the verdict depends on which positions a molecule covers.

For another prediction round, freeze the search and all controls before seeing new regions. Include complete sets of replacements, keep edits that alter the measurement grid in a separate analysis, split by region, and reserve enough independent seeds to test the selected leads. Compare equal numbers of nominations per edit and weight regions equally. If the advantage disappears outside R01 and R04, retain the visualization and drop the claim that this particular search generalizes.

A biological test needs matched original and altered sequences measured under comparable conditions with replicates and adequate coverage at the same three positions. Extra predictions can only test the model. Neither test establishes a transition network.
