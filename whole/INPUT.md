# Comparing aligned DNA sequences

Try the small synthetic [demo.json](demo.json) from the project root with NumPy installed.

```sh
python3 reliability/branches.py --input whole/demo.json --source predicted
python3 reliability/branches.py --input whole/demo.json --source predicted --project
```

Both sequences have seven columns. A substitution removes the readout at position 1 and another creates one at position 7. The first command reports `grid_changed` and skips the comparison. With `--project` the program uses only the six shared positions and checks all 15 pairs. All are uncertain under the default length threshold. This 28-base example illustrates alignment and cannot support conclusions about long footprints.

## JSON format

* Give a nonempty `windows` list. Each entry has a distinct `name`, an optional zero-based `interval` with its end excluded, and a `samples` object with one `WT` and at least one other version. Use letters, digits, dots, underscores, plus and minus in names, starting with a letter or digit.
* Supply an aligned `dna` string of A, C, G and T per sample. Keep lengths equal within a window. The software handles substitutions. Indels and rearrangements require a different alignment model. Include flanks around the interval to determine sequence context at its boundaries.
* In this two-enzyme example, a cytosine is eligible when the previous or next base is G. Count GCG once. List the strictly increasing, distinct, zero-based coordinates in `positions` for **each sequence**. If omitted, all eligible cytosines in the interval are assumed in sequence order. Known eligible positions missing from the list are restored as unknowns.
* Supply `model` for simulated draws or `observed` for experimental reads. Each string represents one molecule, with one character per listed position. Use `0` for accessible, `1` for protected and `?` for missing. Keep measured and predicted rows separate. Choose `--source predicted` or `--source observed` consistently for both samples.

See [the scanner guide](../reliability/USAGE.md) for native SMFNet HDF5 input, projection caveats, thresholds and CSV output.
