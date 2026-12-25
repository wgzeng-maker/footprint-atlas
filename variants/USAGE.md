# Run a batch of prediction maps

[Examples and interpretation](README.md) · [Summary in a terminal](../review.py) · [Reproduce](../docs/reproduce.md)

Run from the repository root with NumPy installed. The scanner reads binary predictions you already have. It never runs a neural network or alters the input. Give each run a new output directory.

## Try a known answer first

```sh
python3 variants/scan.py --demo --maps all --out my_analysis/test
python3 -S review.py window test --results my_analysis/test
python3 -S review.py edit test-reverse --results my_analysis/test
python3 -S review.py edit test-lost --results my_analysis/test
```

The artificial example has two equally frequent groups. In `test-reverse` the outside pattern flips within both groups. **Every individual site average and both group fractions stay the same.** The change appears in `check_within` and the group means. The group-specific *location* statistic is zero because the shift within each group is uniform. `test-same` preserves all calls. `test-lost` removes a target. `test-incomplete` has a missing prediction. Both latter cases stay unresolved.

## Use the included SMFNet predictions

```sh
python3 variants/scan.py --maps R01-G922T --out my_analysis/one
python3 variants/scan.py --maps all --out my_analysis/archive
python3 -S review.py window R01 --results my_analysis/archive
python3 variants/scan.py --radius 128 --threshold 65 --guard -1 --out my_analysis/alternative
python3 -S review.py edit R01-G922T --results my_analysis/alternative
```

`--maps` writes SVG and undirected GraphML for either one edit or every edit. Omit it to write only the tables. All comparisons enter the tables even when you request one picture. A complete map export for the archive takes roughly 42 MB here. GraphML edges carry counts, proportions and supported outside means and standard deviations. Empty groups have a node and zero counts. An unresolved comparison gets no links.

`--maps all` also creates `windows/index.csv` with one overview and one combined network per window. Each graph includes the original once. Unsupported edits stay visible as unconnected nodes. The color chart shows edited minus original in percentage points for the four group proportions and the four outside means. Open [the gallery](../docs/windows.md) to see all 110 default results. Run `python3 -S variants/overview.py --out my_analysis/overviews` to generate just the window files offline. Supply `--results` with a scan directory to use different data.

The center is the integer midpoint rounded down between the first and last changed DNA positions in the entire window's input list. This includes unresolved versions. Adding an edit can therefore change every comparison in that window. Keep the list fixed across sensitivity runs.

| Setting | Default | Meaning |
| --- | ---: | --- |
| `--radius` | 192 | Width of each flank in bases. Left ends before the center. Right starts at the center. Range 1–1024 |
| `--threshold` | 50 | Minimum percentage protected on each side for a high label. Range 1–100 |
| `--guard` | 5 | Mask each changed position and positions up to this distance on either side. Use 0 for just the changed positions or −1 to keep every target |

Distances use original zero-based DNA positions. A far-off-center set of edits may leave only one side contributing to the outside average. The ledger shows the counts on each side. The [human maps](../fiber/README.md) use a different assay and require outside support on both sides.

## Use your own predictions

```sh
python3 variants/scan.py --input my_analysis/panel.json --maps all --out my_analysis/run1
python3 -S review.py edit mywindow-myedit --results my_analysis/run1
```

Follow the [aligned JSON format](../whole/INPUT.md). Replace `mywindow-myedit` with one `region` code from your run's `edits.csv`.

* Include WT and one or more equal-length substituted versions in each window. The program finds substitutions by comparing the actual strings, regardless of sample names. Use distinct window-version codes, including when read without case. Their combined length with the separator may be at most 180 characters. Only the original two-enzyme cytosine assay is supported by this input path.
* Supply `model` with at least 192 binary draws per sequence. Draws 1–64 rank candidates. Draws 65–192 provide the later comparison and the maps. Any further draws are ignored. Use aligned, independent batches of 16, or independent draws. Repeated or correlated batches can make the scores misleading. The software cannot verify independence from the binary strings.
* The input uses `0` for accessible, `1` for protected and `?` for unknown. Missing eligible columns are restored as unknown. Experimental `observed` rows never substitute for model draws. For sparse measured reads use the [measurement scanner](../reliability/USAGE.md) or the [two-library exporter](../replication/USAGE.md).
* Use [whole/demo.json](../whole/demo.json) as a tiny example of a changed readout grid. Running it here gives a useful unresolved record. The example is too short for a supported comparison. To inspect a full synthetic input, print `eligibility.demo()` from [the adapter](eligibility.py).

When a comparison fails multiple checks, `reason` reports the first in this order. `grid_changed` means different eligible positions. `few_draws` means too few predictions. `missing_calls` means an unknown prediction in either first set of 192. `few_sites` means fewer than five retained sites on a flank or outside the flanks combined. Skipping an edit leaves its positions in the coverage tables. We never infer that its effect was zero.

## Read the tables

| File | Unit and meaning |
| --- | --- |
| `edits.csv` | One row per edit. Grid counts describe WT. For an incompatible grid use `edited_sites` and `sites.csv` too. `screen_*` uses the early batch and `check_*` uses the later one. The three scores have different scales. Negative scores reflect disagreement between halves |
| `patterns.csv` | Four rows per supported edit. `p_ref` and `p_alt` are fractions of the 128 draws per version. `outer_*` and `sd_*` summarize each draw's mean outside the flanks in that group. Blank means fewer than five observations |
| `sites.csv` | Union of the two versions' eligible positions. Shows the side, distance to the nearest change in the whole list, buffer, eligibility and actual use. Raw mean protection is shown separately for each version with 128 complete later calls, including excluded positions |
| `visibility.csv` | All possible placements of 15, 30, 50 and 147 bases with zero, one or more targets. Original and edited use their own grids. Comparison uses retained positions on supported maps. Zero placements means the span does not fit. These are coverage counts, never binding detection rates |
| `within_sites.csv` | Every outside position by group and batch on each usable map. Counts and supported conditional means show where changes occur. Differences are edited minus original. Tiny groups keep counts and blank means |
| `detail.csv` | Can a group-specific effect repeat? The `level` part tests a uniform shift and `shape` tests the spatial remainder. `few_groups` means insufficient overlapping groups. See [the contrast plan](DETAIL_PLAN.md) |
| `choices.csv` | One choice per target per window with at least two usable single substitutions. Multiple changes are mapped but excluded from ranking. Ties use the version name |
| `ranking.csv` | Archive only. Window-level comparisons of the R and W collections |

**Sign convention.** In the shared [group decomposition](../fiber/PATTERN_PLAN.md), `delta`, `difference`, `within` and `remaining` use original minus edited. The edit terminal view, `within_sites.csv` and the high/high example display edited minus original. `within` is one average over the supported overlap. It can cancel across labels. `check_within` compares conditional position profiles using a separate [split score](PLAN.md).

## Provenance and replay

The compact [archive](draws.csv.gz) contains 900 sequence versions in 110 mouse windows. Each row contains the positions and the first 192 simulated binary draws in draw-major order, packed with the least significant bit first and stored as hex. [pack.py](pack.py) records the one-time extraction from five files listed in the [historical manifest](../support/inputs.sha256). Those working files are outside the public checkout. The [source notes](../reliability/DATA.md) describe the original checkpoint, coordinates, selection, seed blocks and separate later draws.

Run `make variants` offline. The scanner checks the archive hash and edit inventory, verifies the 128 evaluation draws against all 32 previous comparisons, and replays the two fixed settings and their follow-ups. A new run with `--out` adds the coverage and per-position ledgers. It does not recalibrate the chromosome check on a new input.
