# Which mutations did the screen leave out?

[Project status](../PROGRESS.md) · [Measurement audit](README.md) · [All 735 decisions](results/design.csv)

**We filtered whole mutations before running SMFNet.** This differs from the [position 755 illustration](README.md#why-position-755), where we hid a measured value in a copy to show the consequence of a shorter site list. The original measured data remain intact in both analyses.

## Read one DNA interval

Each column shows an original DNA letter. Each row proposes a replacement. For example, at position 720, moving from the G in the top row to the A row gives `G720A`. The substitution would remove the enzyme target at **721**.

![The R00 mutation grid. All replacements of G720 or C721 remove a target. A725G instead adds targets without removing one.](../docs/selection.svg)

* **G720A** would turn `GCC` into `ACC`. It changes a G with no direct readout and removes its neighbor's labeling site.
* **C721G** would remove the original target at 721 and create a different one at 722. Equal target counts can conceal a change in location.
* **A725G** would add two readable Cs, at 724 and 726. The original measurement list would survive a comparison using only shared sites, but the new sites would be excluded from the comparison.
* **A725T** preserves all target positions. It went into the model screen.

These are decisions about **which measurements are comparable**. They say nothing about the size of the biological effects of those edits.

## How many substitutions were left out?

In the first ten regions (R00–R09), the earlier design chose two motif intervals per region. We reconsidered all three alternatives at each of their 245 original bases. The screen required exactly the same list of readable positions.

| Effect on the measurement list | Single substitutions | Included in the simulation? |
| --- | ---: | --- |
| Same positions | 439 | Yes |
| Add positions only | 170 | No |
| Lose positions only | 112 | No |
| Lose and gain positions | 14 | No |
| **Total** | **735** | **439 kept, 296 excluded** |

All **66** substitutions at a directly readable C were excluded. The screen also excluded 230 changes at other bases. This selection prevents us from using these predictions to compare the biological effects of mutating a readable C versus another base.

## What would the shared list hide on reference DNA?

For each excluded substitution we held the original molecule fixed and calculated what readings would disappear under a shared-position filter. We did not generate edited data.

* **170** changes would only add sites. The reference would lose nothing. We do not know what the extra sites would show on edited DNA.
* **126** changes at **42** original bases would remove at least one position. In 75 of those changes, at 25 bases, at least one original molecule would lose an accessible mark between protected neighbors.
* Only **six** substitutions would hide a fully observed break between two stretches at least 70 bases long. All six map to **one mark on one molecule**, R00 read 83 at position 721, between protected positions 713 and 773. They are the three possible replacements of G720 and the three replacements of C721 in the diagram.

This audit is retrospective. R00 illustrates the one affected long break in these ten regions. The intervals were selected for strong motif matches and measurable positions. The results do not estimate a genome-wide frequency. The other 100 windows and double edits are outside this denominator.

## Check the result

```sh
python3 -S visibility/review.py design
python3 visibility/audit.py --region chr16:42769484-42771598 --edit G720A
python3 visibility/audit.py --region chr16:42769484-42771598 --edit C721G
```

The first command uses Python alone. The other commands use NumPy to inspect the reference reads. [Input and selection history](DATA.md#smfnet-mouse-demonstration-panel) · [Selection code](design.py) · [Whole-panel test](METHODS.md#all-single-substitutions-on-the-original-mouse-panel)
