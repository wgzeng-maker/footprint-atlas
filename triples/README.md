# Does a third position change the answer?

[Project](../README.md) · [Why pairs can miss a change](../quartets/README.md) · [Mouse strains](STRAIN_RESULTS.md) · [Methods](METHODS.md) · [Guide](../footprint_atlas/USAGE.md#inspect-three-positions) · [Tables](results)

**Keep the molecule records. Use the maps to inspect hypotheses.** On measured mouse DNA, a third position helped us make a slightly better prediction. When we tried to pick one convincing three-position change per simulated mutation, **none of the 742 choices passed**. We have no experimental measurements for those mutations.

## Read a single example

For the simulated edit `W22-C937G`, group the molecules by two positions, 918 and 974. Focus on the group protected at both. Then look at a third position, 1034.

| Question | Original prediction | Edited prediction |
| --- | ---: | ---: |
| How big is this group? | 17 of 128 (13%) | 53 of 128 (41%) |
| Inside this group, how often is 1034 protected? | 11 of 17 (65%) | 34 of 53 (64%) |

The group grew. Inside it the fraction hardly changed. All three protected calls together became more common, even though the conditional fraction slightly decreased. The numbers describe **separate samples**. They cannot tell us what an individual molecule did over time.

Try this in a checkout with Python 3.12 alone.

```sh
python3 -S review.py triples W22-C937G --response right
python3 -S review.py triples W00-C620G
python3 -S review.py triples
```

Or [download the 742-edit viewer](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/triples/explore.html) and open the saved HTML offline. Pick the spaced example for `W22-C937G` and set the response to the right position. Change the joint count to try other arrangements with the same three pair tables. Switch to `W00-C620G` to see a choice with **zero** original molecules called at all three sites. The first six edits were chosen for illustration after the analysis. All 742 single edits are available, with one selection per spacing class. [W22 network](W22.graphml) · [All choices](results/links.csv)

### Why a repeated direction can still be inconclusive

Use **Later checks** in the viewer, or try the same filters in a terminal.

```sh
python3 -S review.py triples W22 --filter all
python3 -S review.py triples --filter fixed --filter repeated
python3 -S review.py triples --filter room --filter repeated --limit 15
```

| What was possible in the two checks? | Filter | All spaced choices | Direction repeated twice |
| --- | --- | ---: | ---: |
| At least one check allowed only one answer | `fixed` | 77 | 19 |
| Both allowed several answers but the study cutoff was out of reach in at least one | `limited` | 617 | 105 |
| Both could reach the cutoff | `room` | 48 | 15 |
| Total | `all` | 742 | 139 |

In `W13-G913T`, the two checks allow four possible counts and one possible count. In `W22-C937G` they allow four and two. We fix all local pair counts in each version and the combined three-position counts. A real difference in group size can coexist with an unanswered question about what the third site adds. None of the 48 passed both checks. These counts describe statistical resolution **within the saved predictions**. [Measurement study](../resolution/README.md)

## What did we learn on actual molecules?

![Four molecules in each of two groups show the same combinations at every pair. Only the second group has a molecule with all three sites protected.](example.svg)

Imagine finding four measured molecules where the pair counts agree with the illustration. We ask whether they look like A or B. We can count how often that happens directly. We compare forecasts made from SMFNet predictions, fitting on one chromosome and scoring on the other.

![The three-site score lowered error by 0.30 percent with a linear fit and by 0.16 percent with trees.](measured.svg)

For 100 mouse regions, the extra score reduced squared probability error from **0.24473 to 0.24399**, a relative improvement of **0.30%**. A more flexible comparison gave **0.16%**. The gain shrank when every triple had equal weight or when we required similar protection elsewhere on the molecule. The separate ten-region panel was inconclusive.

This is a narrow result. The reference forecasts use positions, single-site rates and features of all predicted pairs. We tried two ways of fitting them. Other ways could close the gap. The unsupervised shortcut of taking the smoothed model frequencies directly **increased** error by 8.2% relative to the linear reference. Calibration matters.

## Can we use that signal to pick mutations?

![Out of 742 first choices, 139 repeated the direction twice. Only 48 could possibly pass both tests. None passed.](edits.svg)

We scanned **81,376,368** combinations of a single edit and three retained positions. The first search picked one spaced triple for each edit. Each of its two gaps had to span at least 50 bases. The shorter cases have their own results. We used fresh batches from the archive to check whether the change in the three-way relationship held up after allowing single and pair counts to differ.

* **Selection exaggerated the change.** With signs aligned to the initial choice, the mean ranking score fell from 1.48 to 0.009. Even a repeated direction gave weak evidence. The example above repeats direction twice and still falls far short.
* **The test had little power.** For 694 of 742 choices even the strongest possible evidence under the observed margins would fall short on at least one check. We cannot infer that all 742 effects are zero.
* **Pooling helps only a little.** Across all informative spaced triples in the main panel, adding the three-site score to the local pair forecast reduced error by about 0.002%. Compared with always predicting zero change, the full forecast improved just 28 of 100 regions. Omit the five biggest gains and the average advantage over zero disappears. This task has a different outcome and scale from the original-DNA test.
* **A deeper check was possible for a subset.** Of the 35 repeaters with extra saved draws, 10 repeated twice again. Those ten came from just four regions. Follow-up coverage varied and the subset was selected in earlier work.

**Decision.** Keep the full calls and their missingness. Use the group viewer to see what a summary hides. Hold off on a larger mutation campaign based on the largest three-site changes. The simulated links do not establish TF identity, binding kinetics, or causal effects in cells.

[Measured comparison](PLAN.md) · [Edit screen](CHANGES.md) · [Extra draws](RESERVE.md) · [Data and selection](../hidden/DATA.md) · [Recompute](../docs/reproduce.md#three-position-patterns)
