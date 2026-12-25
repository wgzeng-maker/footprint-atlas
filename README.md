# Footprint Atlas

**When a DNA sequence changes, which patterns of protection change together on the same molecule?**

Footprint Atlas screens the effects of DNA edits using [SMFNet](https://github.com/kundajelab/SMFNet). It scans all pairs of readable positions, draws a network of the changes, and checks how much evidence supports each pattern. The goal is to help a researcher decide which predictions deserve an experiment.

**Research prototype** · [Latest results and decisions](PROGRESS.md) · [Walkthrough](docs/walkthrough.md) · [Data and attribution](NOTICE.md)

## Where the project stands

* **Measured DNA.** We compared two natural DNA versions from the same mouse cell line. Keeping only positions readable on both would hide an accessible mark on **29 of 417** fragments that could answer this question. [See two real examples](visibility/README.md#2-what-happens-when-we-use-real-genetic-differences).
* **Model predictions.** [Explore 14 networks](docs/networks.md) built from 32 selected simulated edits. A link shows a predicted change in how often two positions fall in one long protected stretch. At [R06](docs/networks.md#r06), even the direction becomes uncertain if we withhold one position on both DNA versions.
* **Biological validation.** A [four-site test on 66 mouse regions](visibility/PILOT.md) found no clear benefit from predicting changes in site relationships beyond changes in each site's frequency. That test used natural DNA differences. The simulated edits still lack matched experimental measurements. [Review the next step](PROGRESS.md).

## How can a DNA change hide a measurement?

Single-molecule footprinting uses an enzyme to label accessible DNA at specific sequence patterns. A sequence change can remove one of those patterns. When comparing two versions, an analyst might keep only positions that both versions share. That can discard a useful reading from one version.

Consider a real mouse molecule. The enzyme marked the C at position **755** as accessible. The G next to it makes that C readable. If the G changed to A (`GCT` → `ACT`), the C would stay in place but lose its labeling site. A filter that kept only shared sites would then drop 755 from the original molecule.

We chose 755 because it was the only accessible mark separating two long protected stretches on this read. We tested the filter on a **copy of the original read**. The change to A is hypothetical.

![Only the first row is the recorded mouse molecule. Removing position 755 makes the software join two stretches. Retaining its position with an unknown value allows either answer.](docs/one-reading.svg)

The first row is the measurement. The other two are tests. The software joins the stretches if we delete the position entirely. Keeping the position with a question mark preserves the uncertainty. **We keep the original reading in the analysis.** The edit comparison skips mismatched site lists unless the user explicitly chooses to keep shared positions with `--project`. [How we chose 755](docs/walkthrough.md#one-measurement-can-support-many-links)

## Try it in a terminal

From the project root, these commands work offline with Python alone.

```sh
python3 -S visibility/review.py
python3 -S visibility/review.py example
python3 -S visibility/review.py network R06
```

The commands print the current findings, the example above and the prediction that depends on one position. No GPU or model download is required.

## What the analysis found

**Measured DNA.** Across 1,799 regions and 258,523 distinct read IDs from two mouse embryonic stem cell panels, **13,501 of 51,496 fully observed breaks (26.2%)** between neighboring long protected stretches rested on a single accessible mark. A lone reading can be correct. This percentage measures dependence on one observation. It does not estimate error or identify the protein.

**Predicted edits.** The software checked all **80,968 site-pair comparisons** across 32 previously selected SMFNet edit contrasts. The earlier screen [excluded mutations that changed the readable positions](visibility/SELECTION.md). For some pairs, a joined stretch became more common overall while becoming less common among molecules with long protection at both positions. [The worked example](docs/walkthrough.md#why-the-denominator-matters) shows how both answers can be true.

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

Run `make audit` to reproduce the [measurement checks](visibility/README.md) in about a minute. For the full offline replay, run `make reproduce`. Allow roughly 11–14 minutes on two CPU cores. The [reproducibility notes](docs/reproduce.md) explain how to verify the original data and where the replay starts.

## What this project adds

The [SMFNet team](https://github.com/kundajelab/SMFNet) provides the model, data and [footprint classification functions](support/vendor/call_states.py). Footprint Atlas keeps their labels and adds three checks.

* **Missing readings.** Which conclusions hold for every possible assignment of unknown calls at the listed positions?
* **Shared evidence.** How many distinct molecules support a pattern when many pairs depend on the same measurement?
* **Edit comparisons.** [Which readings would a shared list discard?](visibility/README.md) Can the prediction change direction if we withhold readings whose local sequence changed? What happens when we count a different group of molecules?

[Scientific report](reliability/REPORT.md) · [Methods](reliability/METHODS.md) · [Use your own data](reliability/USAGE.md) · [Related work](reliability/PRIOR.md) · [Credits and reuse](NOTICE.md)

An independent computational biology project by [@wgzeng-maker](https://github.com/wgzeng-maker). Development is ongoing. The next biological test requires independent measurements of matched reference and edited sequences.
