# What can a complete pair map miss?

[Home](../README.md) · [How the proof works](METHODS.md) · [Measured test](../triples/README.md) · [Tables](results)

**Keep the molecule calls behind the map.** In this mouse example the entire network of 528 pairs is identical in both pictures. Even the total number of protected positions on each molecule stays fixed. Yet one group changes.

![Four saved draws on the left and rearranged calls on the right. The protected count inside one group is 51 on the left and 52 on the right.](switch.svg)

## Read the picture

1. Look at the first two circles on each line. Find the row where both circles are filled. It is B on the left and D on the right.
2. Look at the last circle on that row, position 1228. It is empty on the left and filled on the right.
3. The other 124 draws stay exactly the same. This changes one count in the whole sample. Every two-position table across all 33 retained positions still agrees.

This is a constructed alternative to a saved **prediction**, selected after looking at the results. It is possible under the pair counts. We have no evidence that the model would assign the alternative the same probability. The tiny change from 91.4% to 91.1% would be far too small to interpret as biology. The point is that even the *sign* can change if we discard the original molecules.

[Download this example](https://raw.githubusercontent.com/wgzeng-maker/footprint-atlas/main/quartets/compare.html) and open the saved HTML offline. With the right position as response, change the count from **51 to 52**. The [proof](METHODS.md) covers that particular move across all 528 pairs. The other slider choices preserve only the three pair tables in view. We have no proof that they can keep the rest of the window unchanged.

## How often did we find an example?

| Table type | Tables checked | Four-row proof | Six-row family | Either |
| --- | ---: | ---: | ---: | ---: |
| Measured original DNA | 110 | 0 | 0 | 0 |
| Predictions for original DNA | 110 | 1 | 1 | 2 |
| Single-edit predictions | 742 | 5 | 3 | 5 |

The five edits come from just W22, W28 and W69. The six-row search added one original prediction and no new edit. Of 719 [previously selected pairs](../shapes/results/nominated.csv), two allowed examples involving those same two positions and a third. Both were in W22 and used positions 950 and 955. Across these examples, five conditional counts moved by one. All five comparisons with the original kept their direction. The large diagram uses another edit for which the earlier pilot did **not** select a pair.

A blank search leaves open larger rearrangements and other families of changes. More positions can make it **harder** to change an exact finite table while preserving all pairs. That is a different question from whether a three-site forecast can improve predictions about new molecules. We checked the latter [with measured data](../triples/README.md).

## Recheck directly

These commands use Python 3.12 without an installation or network connection. The detailed example rebuilds the alternative from the saved predictions and recounts every pair.

```sh
python3 -S review.py quartets
python3 -S review.py quartets W22-G850C
python3 -S review.py quartets W22-C937G
python3 -S -m quartets.check
```

[Four-row plan](PLAN.md) · [Six-row extension](SIX.md) · [Full inventory](results/matrices.csv) · [Six-row inventory](results/six.csv) · [Earlier pair examples](results/anchors.csv)
