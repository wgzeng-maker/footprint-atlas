# Which footprint calls depend on a single reading?

**Keep the authors' footprint caller. Add a warning when the interpretation is fragile.** Start with [one page for the terminal](brief.txt) or the [research report](REPORT.md). The measurement study uses public data from mouse embryonic stem cells. A separate section examines simulated edits.

## Try one example

From the project folder or the extracted folder, use Python 3.12. These five views have no package dependencies.

```sh
python3 reliability/view.py example
python3 reliability/view.py ranges
python3 reliability/view.py network --window W13
python3 reliability/view.py edit R06 G1299T
python3 reliability/view.py loss R06 G1299T
```

The [measurement example](brief.txt) has two long stretches separated by an accessible mark. Omit the mark, and the two look joined. The network shows 32 selected model comparisons. Its branches represent sensitivity to sequence and measurement choices. They have no time direction.

## Compare edits

These examples use NumPy. First see how the count can rise while the percentage inside a group falls. Then compare every site pair across all 32 saved contrasts. The last command checks the directions using separate blocks of saved predictions.

```sh
python3 reliability/branches.py --window R01 --edit G922T --additional --pair 882 956
python3 reliability/branches.py --out my_networks
python3 reliability/branch_check.py --verify-scan
```

The scan produces [two files per batch](USAGE.md) with all comparisons, including cases with uncertain directions. The same workflow can take new SMFNet files or Atlas JSON. [Why two percentages matter](DENOMINATORS.md) shows where the two directions agree and where they diverge. The additional predictions come from a single locus.

The supplied [edit summaries](exports/summary.csv), [network of 80,968 edit–pair rows](exports/links.csv.gz) and [repeat checks](exports/checks.csv) are ready to inspect. These are 32 previously selected edit comparisons in 14 windows, including nine double substitutions. They do not represent an unbiased genome-wide sample. Run `python3 reliability/run.py --networks` to rebuild the three exports and check the counts directly against the labels. Allow about 25 seconds on one CPU.

## Scan every site in a region

Use [NumPy](requirements.txt) for calculations. These examples work with the supplied tables.

```sh
python3 reliability/screen.py --region chr17:33513079-33515193 --rank breaks
python3 reliability/screen.py --region chr17:33513079-33515193 --pair 702 808
python3 reliability/screen.py --archive background --region chr11:54910000-54912114 --rank breaks --sites sites.csv --csv links.csv
python3 reliability/inspect_case.py --lost chr11:54910000-54912114 --group background
python3 reliability/inspect_case.py --all
```

`screen.py` scans every pair, including neighbors, by default. `--show` limits the display only. A **site** is one listed cytosine. A **link** compares two positions on the same molecule. The question is whether they share one long protected stretch or lie in separate long stretches. Each site report counts individual rows once per site, even when many pairs rely on the same reading. The [command guide](USAGE.md) covers the caller settings, network fields, arbitrary input matrices and official HDF5 files.

## Verify

```sh
python3 reliability/run.py
python3 -m unittest discover -s reliability -q
python3 reliability/run.py --replay
```

The first command checks the evidence and code hashes. The second includes brute-force mathematical checks. The HDF5 tests need h5py and are skipped when h5py is absent. The third rebuilds all 63 main result files offline in a temporary directory and compares them with the supplied release. Allow about 10–13 minutes on two CPU cores. Use `--workers 1` for one core, or `--out NEW_DIRECTORY` to keep the results. A GPU, model weights and network access are unnecessary for those commands. To package the verified files locally use `python3 reliability/release.py NEW.zip`.

For a separate check against public data use `python3 reliability/run.py --source PATH_TO_DEMO_FILES`. Add `--fetch` to download absent files into memory from the pinned Hugging Face revision. See [data sources](DATA.md). Processing the original files needs h5py. The supplied compact data already include the derived measurement grids and saved simulation draws.

## Evidence and scope

* [Research report](REPORT.md) and [detailed results](BENCHMARK.md) separate the recorded labels, uncertainty from missing marks and risks of an incomplete site list.
* [Methods and proofs](METHODS.md) cover the additional all-zero pass, sharp proportion bounds, whole-molecule dynamic programming and exact missing-reading counts.
* [Existing software and related work](PRIOR.md) explains reuse and the scope of the contribution. [Files and definitions](FILES.md) describes the evidence tables. [Random loss](SITE_LOSS.md) uses original mouse coverage at the locations of the simulated edits.
* [Primary protocol](PLAN.md) and [secondary tests](FOLLOWUP.md) were frozen with the active data before evaluating the background data. [Grid thinning](GAPS.md), [single-position loss](ONE_SITE.md), [spacing](GEOMETRY.md), [boundary counts](BOUNDARIES.md), [whole reads](WHOLE_READ.md) and [the edit challenge](EDIT_CHECK.md) are exploratory follow-ups.
