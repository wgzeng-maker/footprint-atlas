# Terminal guide

Run commands from the project root. Start with `python3 reliability/view.py`. All examples use local files. NumPy is needed for the scanner, with h5py for HDF5. The short views use only the Python standard library.

For a simulated sequence change try `python3 reliability/view.py edit R06 G1299T` and then `python3 reliability/view.py loss R06 G1299T`. The former hides the minimum number of selected marks. The latter considers the number of gaps seen at the same positions on original DNA and a hypothetical random loss model applied to that column alone. No mouse measurement of the edit is available.

## Two views of evidence

```sh
python3 reliability/screen.py --region chr17:33513079-33515193 --rank breaks --show 3
python3 reliability/screen.py --region chr17:33513079-33515193 --pair 702 808
python3 reliability/screen.py --region chr17:33513079-33515193 --pair 702 808 --direct
```

The default archive is `active`. Add `--archive background` for the second panel. Use an original region ID from the corresponding [active](inputs/active.csv) or [background](inputs/background.csv) ledger with status `kept`. The default region when no argument is supplied is the active example on chromosome 12. Its main display uses all 143 retained rows. In contrast, `python3 reliability/inspect_case.py --all` restricts that same region to 20 locally measured reference rows and hides known values. These different populations give different percentages.

A **proposal** is a read with each anchor directly protected and labeled long, and three or more measurements on that row. A proposed link is joined when it has no recorded zero inside. Otherwise the two stretches are separate. A **checked** proposal holds under all completions of the unknown marks at listed coordinates. **Held** is the number of proposals that depend on an unknown. These are decisions about marks at listed coordinates only. **No proposal** can mean insufficient information, another footprint class, or a directly accessible endpoint. In particular it does not imply no protein.

The proposed percentage uses all proposals, including the held ones. The possible range considers the original set of rows and every allowed completion. Its denominator counts the rows with two long labels **under that completion**. The denominator can change. `--direct` restricts this range to rows with two observed protected endpoints, potentially changing the scientific question. An asterisk warns that an empty group is possible. A blank percentage or `--` means undefined. The range is a sensitivity calculation. It is not a confidence or credibility interval around the proposed percentage.

## Settings and export

```sh
python3 reliability/screen.py --min-span 20 --max-span 250 --interior 1 --rank breaks --alert-gap 15 --csv links.csv --sites sites.csv
python3 reliability/screen.py --region chr17:33513079-33515193 --cutoff 80 --border 50 --fast
```

* By default both exports use **all pairs**. The first command illustrates the distance settings used in the benchmark. `--pair` selects exactly two listed coordinates. `--show` affects the terminal only. `--rank held` and `--rank breaks` sort by uncertainty or the number of fully bracketed single-mark separations. Pairs with at least one interior measurement site have display priority. The table of site counts, when shown, ranks by distinct rows.
* `--alert-gap K` prints `!` when at least K bases in succession between the two anchors have no listed site. This warning does not filter rows or determine biological occupancy. A gap below this threshold can still hide a shorter event. Check both the list of positions and the actual per-read completeness.
* The defaults are a 70-base long threshold and a 50-base edge threshold. The proof needs the long threshold at least as high as the protected edge threshold. `--fast` uses the original labels and one additional pass. It omits population ranges.
* CSV paths must be new files in an existing directory. `links.csv` contains the whole scanned network as one undirected edge per pair. `sites.csv` contains one row per coordinate, including sites with no qualifying break. Results include the site list convention and cutoffs. A row at a site counts once in `reads_with_single_break` even when dozens of pairs pass through it. `pair_occurrences` shows that overlap. The calculations apply to the chosen pair range only.
* Supplied archives are deduplicated by read ID. Other input rows are analyzed as provided. To interpret distinct rows as distinct molecules, handle duplicate identifiers consistently before analysis.

## Original file formats

For one official raw or native v2 HDF5 record use the existing reader and select a source. A classic HDF5 file supplies one `smf_mat` matrix per region. A native v2 file can have separate observed and predicted matrices.

```sh
python3 reliability/screen.py --h5 ONT_mESC_acRegions.h5 --region chr10:1-2115 --show 4
python3 reliability/screen.py --h5 samples.h5 --region REGION_ID --group predicted --expand-cg --csv predictions.csv
```

The HDF5 route uses the listed grid and coordinates in **that file**, without applying the archived demo crop or deduplication. Its classic reader automatically handles unambiguous orientation. Choose `--axis positions-by-reads` for a square transposed classic matrix. V2 records use reads by positions. The optional `--expand-cg` checks v2 two-enzyme DNA and restores known omitted CpG/GpC sites as unknown. This changes the grid and may change the original midpoint labels. The output DNA does not reveal unknown flanking bases or sequences represented by N. Classic files lack embedded DNA for the sequence check. The raw marks are necessary because labels alone can conceal uncalled columns.

For a custom matrix use a NumPy archive with keys `x` and `p`. Each row of `x` is one molecule. Each column is one position in the strictly increasing integer vector `p`. Values must be −1 for missing, 0 for accessible or 1 for protected. Supply at least three positions, including all relevant omitted sites as unknown columns if that is the desired definition.

```python
import numpy as np

np.savez("mydata.npz",
         p=[0, 10, 65, 100, 135, 190, 200],
         x=[[0, 1, 1, 1, 1, 1, 0],
            [0, 1, -1, -1, -1, 1, 0]])
```

```sh
python3 reliability/screen.py --npz mydata.npz --pair 10 190
```

The original proposal on this artificial example gives 100% joined. The possible range spans 50–100%. For programmatic use from the `reliability` directory, `from readout import Links, SiteIndex, scan`. `Links(x,p).at(i,j)` takes zero-based column indices. `scan(x,p,pair=(10,190))` takes coordinates. The scanner streams pairs, with temporary arrays batched, keeping one region's full row matrix in memory. Work grows quadratically in the number of positions when requesting every link. The software neither imputes a best hidden value nor changes the source file.

## Compare changes across an entire set of edits

For an individual event try the first two commands. The third scans every pair for all 32 archived contrasts and writes an edge table plus a summary. The fourth runs a separate descriptive check on the extra samples. Only the export commands write files.

```sh
python3 reliability/branches.py --window W44 --edit G913A --selected
python3 reliability/branches.py --window R01 --edit G922T --additional --pair 882 956
python3 reliability/branches.py --out all_links
python3 reliability/branch_check.py
```

`--selected` shows the earlier selected link for each comparison. `--additional` uses the separate later R01 draws. In either sample `--pair LEFT RIGHT` displays the requested coordinates for each matching comparison. Use `--window` and `--edit` to narrow the query. By default every pair including adjacent anchors is scanned without effect, motif or group-size thresholds. `--cutoff` and `--border` tune the original caller. Keep threshold choices and denominator definitions the same across the comparison.

The two percentages divide the count of joined runs by **all rows** and by **only rows with two long labels**, respectively. Each chromosome interval is summarized on the listed grid. For partly recorded data, the program displays possible ranges across all fillings separately for each metric. Their endpoints need not occur together. An empty group is flagged even if the conditional percentage happens to agree across the remaining possibilities.

For your own series use [the earlier input convention](../whole/INPUT.md). The following first two examples use a supplied artificial file. It contains an edit changing which columns can be read. The final example illustrates a native v2 file with a mapping provided by the user.

```sh
python3 reliability/branches.py --input whole/demo.json --source predicted
python3 reliability/branches.py --input whole/demo.json --source predicted --project --out shared
python3 reliability/branches.py --input samples.h5 --map names.tsv --source predicted --out my_analysis
```

The HDF5 mapping must be tab-separated, with a header of `window`, `version`, `region_id` in that order. Every region ID appears exactly once. Each window requires a `WT` and at least one other version. One example is

```text
window	version	region_id
L1	WT	original_record
L1	alternative	edited_record
```

The mapping asserts that the sequences are aligned at the same locus. The [existing importer](../support/compare.py) compares v2 region metadata and checks eligible sites against the supplied DNA. It does not align insertions or deletions. Use `--source observed` only for an actual set of matched measurements. In particular the supplying lab must have measured each variant you want to compare. Observed and predicted data cannot be mixed. The native v2 format uses positions relative to the output DNA in that file. Atlas JSON uses positions within the supplied input string. Caller parameters must be appropriate for the measurement chemistry and spacing.

Mismatched site lists and known omissions in native v2 files are reported and skipped by default. JSON restores eligible but omitted sites as unknown columns. `--project` explicitly requests the intersection of listed coordinates and a new classification on that shorter grid. The loss of a separator can change the result. Projection is a distinct question. Incomplete crop context limits the ability to establish sites at the two outer bases. Failed alignment, unknown DNA or absent observations cannot be fixed by projection.

### Reading the two exported files

* `summary.csv` contains input IDs, settings, exclusion reasons, requested positions when applicable, counts by outcome and the strongest opposing pair. For external series it also records the grid comparison. A skipped comparison remains in this table even when there are no link rows.
* `links.csv.gz` records one row per edit–pair combination. `wt_*` and `alt_*` report total rows, recorded coverage, possible counts and the conditional share for each sequence. `overall_low/high` are limits for the edited minus original joined fraction among all rows. `group_low/high` measure change in the share of rows with two long labels. `within_low/high` measure change in the conditional joined share when both groups exist. Fractions use units of one. Multiply differences by 100 for percentage points.
* `opposite` and `same_direction` require strict directions for both measures, invariant to missing values. `within_only` or `overall_only` requires one share to be exactly unchanged in this sample. `both_flat` means both are fixed and unchanged. `unresolved` is used when at least one direction is uncertain. `may_be_empty` flags a possibly undefined group and `no_group` an impossible one.
* `opposing_margin` is the smaller guaranteed absolute change across the two opposing shares. The strongest pair maximizes it, breaking ties by the first coordinates. `Max pp` displays that score in percentage points. A score close to zero may reflect one draw. These ranks ignore model calibration, dependence between draws and sampling noise and carry no significance claim. See [the repeat check](DENOMINATORS.md).
