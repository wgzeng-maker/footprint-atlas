# Footprint Atlas

**How much of a chromatin footprint depends on a single measurement?**

Footprint Atlas checks the evidence behind patterns of protected DNA on individual molecules. It scans every pair of readable positions in a region, flags conclusions that depend on missing calls, and shows how predicted patterns change after a DNA edit.

**Research prototype** · Python 3.12 · [Walkthrough](docs/walkthrough.md) · [Methods](reliability/METHODS.md) · [Data and attribution](reliability/DATA.md)

![Measured mouse DNA. Position 755 separates two protected stretches. Dropping that position makes them look joined. Keeping it as unknown allows both answers.](docs/one-reading.svg)

On this mouse DNA molecule, a single accessible mark at position 755 separates two long protected stretches. Omit its position and the software joins them. Keep the position and mark its reading as unknown, and **both interpretations fit**. The DNA stayed the same.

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

**[Browse all 14 networks and their counts](docs/networks.md)**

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

[Scientific report](reliability/REPORT.md) · [Use your own data](reliability/USAGE.md) · [Related work](reliability/PRIOR.md) · [Credits and reuse](NOTICE.md)

An independent computational biology project by [@wgzeng-maker](https://github.com/wgzeng-maker). Development is ongoing. The next biological test requires independent measurements of matched reference and edited sequences.
