# Footprint Atlas

**When a DNA sequence changes, which patterns of protection change together on the same molecule?**

Footprint Atlas screens the effects of DNA edits using [SMFNet](https://github.com/kundajelab/SMFNet). It scans all pairs of readable positions, draws a network of the changes, and checks how much evidence supports each pattern. The goal is to help a researcher decide which predictions deserve an experiment.

**Research prototype** · [Project status and decisions](PROGRESS.md) · [Walkthrough](docs/walkthrough.md) · [Data and attribution](reliability/DATA.md)

## Where the project stands

* **Working now.** [Explore 14 networks](docs/networks.md) built from 32 selected simulated edits. A link shows a predicted change in how often two positions fall in one long protected stretch. The edited DNA has yet to be measured experimentally.
* **What we learned.** On measured mouse DNA, about one in four fully observed breaks between long protected stretches depended on one accessible mark. Counting every pair that crosses a break can make one observation look like many independent discoveries.
* **Current question.** A DNA change can also change where the experiment can measure accessibility. How often would comparing only positions readable on both versions hide a real observation? [Follow this test](PROGRESS.md).

## Why would we hide a measurement?

Single-molecule footprinting uses an enzyme to label accessible DNA at specific sequence patterns. A sequence change can remove one of those patterns. When comparing two versions, an analyst might keep only positions that both versions share. That can discard a useful reading from one version.

We tested that risk on **one unchanged mouse DNA molecule**. The experiment recorded position 755 as accessible. We picked it because it was the only accessible mark between two long protected stretches on this read. Then we deliberately hid it in a copy to see what the software would conclude.

![Only the first row is the recorded mouse molecule. Removing position 755 makes the software join two stretches. Retaining its position with an unknown value allows either answer.](docs/one-reading.svg)

The first row is the measurement. The other two are tests. The software joins the stretches if we delete the position entirely. Keeping the position with a question mark preserves the uncertainty. **We keep the original reading in the analysis.** The edit comparison skips mismatched site lists unless the user explicitly chooses to keep shared positions with `--project`. [How we chose 755](docs/walkthrough.md#one-measurement-can-support-many-links)

## Try it in a terminal

From the project root, these commands work offline with Python alone.

```sh
python3 reliability/view.py example
python3 reliability/view.py network --window W13
python3 reliability/run.py
```

The first command prints the measured example above. The second shows three simulated edits. The third checks the archived files against their recorded hashes. No GPU or model download is required.

## What the analysis found

**Measured DNA.** Across 1,799 regions and 258,523 distinct read IDs from two mouse embryonic stem cell panels, **13,501 of 51,496 fully observed breaks (26.2%)** between neighboring long protected stretches rested on a single accessible mark. A lone reading can be correct. This percentage measures dependence on one observation. It does not estimate error or identify the protein.

**Predicted edits.** The software checked all **80,968 site-pair comparisons** across 32 previously selected SMFNet edit contrasts. For some pairs, a joined stretch became more common overall while becoming less common among molecules with long protection at both positions. [The worked example](docs/walkthrough.md#why-the-denominator-matters) shows how both answers can be true.

![Three simulated sequence edits at W13 connect to two readout pairs and to positions where missing calls could change the result.](docs/networks/W13.svg)

**[Browse all 14 networks and their counts](docs/networks.md)** · [How to read this diagram](docs/walkthrough.md#read-a-simulated-network)

These are exploratory predictions. None of the 32 previously selected links passed the original multiple-testing correction. No edited molecules were experimentally measured here. The network describes associations in snapshots and cannot establish binding order or transition rates.

## Run the analysis

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r reliability/requirements.txt

python3 reliability/screen.py --region chr17:33513079-33515193 --rank breaks --show 3
python3 reliability/branches.py --window R01 --edit G922T --additional --pair 882 956
make check
```

The screen checks all 1,326 pairs in that region. `--show 3` limits the printed results. The second example compares the two percentages for one edit. NumPy powers the calculations. h5py enables the original HDF5 input format and its tests.

For a full offline replay, run `python3 reliability/run.py --replay --networks`. Allow roughly 10–13 minutes on two CPU cores. The command rebuilds 63 study outputs and three network exports from the included measurement grids and saved model draws. [Reproducibility notes](docs/reproduce.md) explain how to verify the original data and where the replay starts.

## What this project adds

The [SMFNet team](https://github.com/kundajelab/SMFNet) provides the model, data and [footprint classification functions](support/vendor/call_states.py). Footprint Atlas keeps their labels and adds three checks.

* **Missing readings.** Which conclusions hold for every possible assignment of unknown calls at the listed positions?
* **Shared evidence.** How many distinct molecules support a pattern when many pairs depend on the same measurement?
* **Edit comparisons.** Do both sequences have the same readable sites, and does the conclusion change when the group of molecules being counted changes?

[Scientific report](reliability/REPORT.md) · [Methods](reliability/METHODS.md) · [Use your own data](reliability/USAGE.md) · [Related work](reliability/PRIOR.md) · [Credits and reuse](NOTICE.md)

An independent computational biology project by [@wgzeng-maker](https://github.com/wgzeng-maker). Development is ongoing. The next biological test requires independent measurements of matched reference and edited sequences.
