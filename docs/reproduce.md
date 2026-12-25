# Reproduce the analysis

Use Python 3.12 from the project root. The default workflow uses saved mouse measurement grids, selected hybrid mouse fragments, a list of 790 edits, 32 saved SMFNet contrasts and five additional sets of model draws. Everything runs locally on the CPU. No training data, GPU or inference service is required.

## Choose the level of verification

| Goal | Command | Dependencies |
| --- | --- | --- |
| Read the examples | `make demo` | Python standard library |
| Check the measurement audit and independently recount the main examples | `python3 -S visibility/run.py --crosscheck` | Python standard library |
| Rebuild 31 tables including the mutation inventory and four-site pilot | `make audit` | NumPy |
| Check the frozen protocol, dependencies and study files | `python3 reliability/run.py` | Python standard library |
| Check tests, figures, counts and links | `make check` | NumPy, h5py for the HDF5 tests |
| Rebuild the three network exports | `python3 reliability/run.py --networks` | NumPy |
| Rebuild the audit, 63 study files and three network exports | `make reproduce` | NumPy |
| Regenerate the diagrams and network gallery | `make figures` | NumPy |

The [Makefile](../Makefile) lists the Python commands for systems without Make. The examples are terminal friendly. The figure generator writes plain SVG and has no plotting dependencies.

## Install the pinned packages

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r reliability/requirements.txt
make check
```

The tests include small problems where every possible assignment of missing readings is checked directly. This tests the mathematical bounds against enumeration. The figures are regenerated in memory and compared byte for byte. The report check recounts the measured breaks and simulated comparisons and checks local document links.

## Rebuild the evidence

For the latest [measurement audit](../visibility/README.md), run `make audit`. Allow about a minute. The audit starts from the bundled tables and existing model draws. Its [data notes](../visibility/DATA.md) describe additional checks using the published reference and locally staged alignments. The default workflow never downloads raw reads.

Run `make reproduce` for the audit and the earlier study together. For the earlier study alone, run the following command.

```sh
python3 reliability/run.py --replay --networks
```

Allow about 10–13 minutes on two CPU cores. Use `--workers 1` on a single core. The replay writes to a temporary directory and leaves the supplied evidence untouched. Adding `--out outputs` keeps the 63 study files in a new directory. To retain fresh network exports separately, choose new paths.

```sh
python3 reliability/branches.py --out my_networks
python3 reliability/branch_check.py --verify-scan --out my_networks/checks.csv
```

The replay compares file contents exactly and checks decompressed bytes separately if a gzip encoder differs. The [file guide](../reliability/FILES.md) describes each table. The [protocol](../reliability/PLAN.md) and [secondary checks](../reliability/FOLLOWUP.md) are preserved with their original hash inventory. The repository packages a curated study snapshot. The frozen hashes identify those files and do not independently certify the date of the protocol.

## Where the replay starts

**Measured molecules.** The archive includes derived calls from public mouse embryonic stem cell data. To check the conversion against your own copies of the four [specified source files](../reliability/DATA.md), run `python3 reliability/run.py --source /path/to/demo`. Optionally, `python3 reliability/run.py --fetch` downloads the public demonstration files for the comparison. This is the only replay option that requires network access. Both checks need h5py.

**Simulated edits.** The included data contain the saved draws used in the reported analyses. The initial variant search and the original model inference are outside the replay. The historical records in [support](../support/) document selection, software versions and data provenance. Some refer to the earlier working archive. The current commands use the compact inputs under [reliability/inputs](../reliability/inputs/).

**New data.** See [the scanner instructions](../reliability/USAGE.md) for external HDF5 samples and [the alignment example](../whole/INPUT.md) for edits that change which sites can be measured.
