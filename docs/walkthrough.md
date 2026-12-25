# Read a footprint and an edit network

[Project overview](../README.md) · [Command reference](../reliability/USAGE.md) · [Study report](../reliability/REPORT.md)

## One measurement can support many links

Single-molecule footprinting records chemical marks at certain DNA positions. This assay uses cytosines in CpG or GpC contexts. The marks tell us where DNA was accessible to a labeling enzyme. Missing measurements, brief binding events and incomplete labeling all limit the interpretation.

**Why choose 755?** We looked for a position where several molecules depended on one mark. In each region, the scanner found the position that was most often the only accessible mark separating two long protected stretches. Position 755 in this region led both panels with 14 such reads. We show the first qualifying read. This deliberately sensitive example explains the mechanism. The [full count](../reliability/REPORT.md#how-common-was-this) tells us how common single-mark breaks were.

**Why delete it in a copy?** At positions 754–756 the original sequence reads `GCT`. If the G at 754 changed to A, the new sequence would read `ACT`. Its C at 755 would lack the neighboring G required for this assay. Keeping only sites shared by both versions would throw away the real reading at 755. We simulated that filtering decision on a copy of one measured molecule. A failed reading at a known site is a separate situation, shown in the last row.

A filled dot is a protected call. An open dot is an accessible call. The numbers are zero-based positions within the model input. The spacing in the diagram is schematic.

![The interpretation of two protected stretches on one mouse molecule depends on how position 755 is represented.](one-reading.svg)

The footprint caller groups consecutive protected calls and estimates a length using the spacing between sites. Here the threshold for a long stretch is 70 bases. Three different questions give three different answers.

| Input to the caller | What the data support at 702 and 808 |
| --- | --- |
| Accessible call recorded at 755 | Two separate long stretches |
| Column 755 omitted from the position list | One stretch under the shorter list of sites |
| Position 755 retained and its value withheld | Both are possible on the original list |

With position 755 omitted, 105 bases between the two positions lack a listed measurement. Marking the reading as unknown preserves the ambiguity. Even a fully recorded site list can leave unsampled DNA between its positions.

Run the scanner on the entire measured region with NumPy installed.

```sh
python3 reliability/screen.py --region chr17:33513079-33515193 --rank breaks --show 3
```

Among the 141 measured rows with 52 listed positions, the reading at 755 was the only recorded break for **214 pairs on 14 distinct rows**. Counting every pair as a separate replication would greatly overstate the evidence. This region was chosen to illustrate that overlap. [The larger study](../reliability/REPORT.md) reports the distribution across regions and the limits imposed by incomplete reads.

## Read a simulated network

![Selected predictions in W13. Two edits connect to the same pair, while another connects to a different pair.](networks/W13.svg)

```sh
python3 reliability/view.py network --window W13
python3 reliability/view.py edit W13 C908G
```

* **Left.** The DNA changes supplied to SMFNet. `C908G` replaces a C with a G at input position 908.
* **Middle.** The readout pair specifies two positions on the same simulated molecule. The colored number gives the change in the percentage joined, among draws with long protection at both positions.
* **Right.** The dashed connection identifies a position where intentionally hiding enough readings could erase that direction. It does not show an interaction between proteins.

For C908G, the joined fraction fell from 33/44 to 24/59, a change of −34.3 percentage points. The same selected pair for G913T and the double edit does not establish cooperation. These comparisons can reuse the original draws. All three are simulated. [See every selected network](networks.md).

## Why the denominator matters

At a different locus, look at the two readout positions 882 and 956 after the simulated edit G922T. Count the same joined stretches twice, changing only the denominator.

| Saved model draws at R01 | Original | G922T |
| --- | ---: | ---: |
| All draws | 320 | 320 |
| Long protection at both positions | 43 | 155 |
| Both positions in the same long stretch | 40 | 131 |
| Joined among all draws | **12.5%** | **40.9%** |
| Joined among draws long at both positions | **93.0%** | **84.5%** |

More draws have one joined stretch after the edit. The group with two long labels grows even faster. Within that larger group the joined percentage falls. Reporting only one percentage would hide part of the prediction.

```sh
python3 reliability/branches.py --window R01 --edit G922T --additional --pair 882 956
```

**How stable are striking changes?** In a retrospective split of the saved predictions, 24 edits had a selected pair moving at least ten percentage points in opposite directions on the first half. Only 10 repeated both directions at that size on the other half. The additional draws above come from one selected locus. [Read the denominator study](../reliability/DENOMINATORS.md) for the criteria and caveats.

## Why R06 has two different site numbers

The [R06 diagram](networks.md#r06) shows **1178** in the right column and **1300** in a warning. Both concern the same predicted change at the pair 1175 and 1307. They come from two different questions.

* The dashed line comes from searching the measured positions in the model output for a place where missing values could change the direction. The result was 1178.
* The warning starts from the DNA sequence. The edit `G1299T` changes `GCG` to `TCG` around 1300. The C remains readable, but it loses one of two labeling routes. If we withhold 1300 on both versions the direction becomes uncertain. Withholding it only on the edited sequence still gives a decrease.

```sh
python3 -S visibility/review.py network R06
```

We cannot tell from these checks that any recorded call is wrong. The [measurement audit](../visibility/README.md#3-did-the-earlier-smfnet-screen-have-this-problem) shows how much each assumption matters.

## What to do with a flagged result

Inspect the site list, the local gaps, the supporting read count and both denominators. Keep ambiguous molecules in the analysis. Discarding all uncertain calls can bias the estimate. The [mathematical bounds](../reliability/METHODS.md) describe what is compatible with missing marks under the specified rule. They cannot reconstruct an unmeasured protein or a molecular trajectory.
