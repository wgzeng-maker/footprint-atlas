# Reporter comparisons and reproduction

[Overview](README.md) · [Evidence for each edge](PROOF.md) · [Other reporter analyses](../activation/METHODS.md) · [Software](../footprint_atlas/USAGE.md)

## Data and scope

We used the public [Doughty et al. study](https://doi.org/10.1038/s41586-024-08219-w), its [Table 3 metadata](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08219-w/MediaObjects/41586_2024_8219_MOESM4_ESM.zip), [ENA PRJNA1071686](https://www.ebi.ac.uk/ena/browser/view/PRJNA1071686) read pairs and the [authors' reporter sequences](https://github.com/GreenleafLab/amplicon-smf/blob/3f31d39bb1395fb7f9acf047680017836a005a2c/example_files/opJS45.amplicon.fa). We reprojected marks from paired reads to study co-occurrence, retaining partial calls. The study's inferred TF and promoter states are used elsewhere in the repository. They are not required to count these marks.

| Ledger | Collections | Runs | Read pairs before selection |
|---|---|---:|---:|
| [Original series](../mixtures/time_libraries.csv) | Main 2, 8 and 48 h, drug study without inhibitor 2, 8 and 24 h | 12 | 5,105,160 |
| [Follow-up](libraries.csv) | Main untreated, pilot untreated, seven doses at 24 h | 18 | 6,647,850 |
| [Other main samples](timepoints.csv) | Spin-down, 10 min, 30 min, 24 h | 8 | 9,287,726 |
| [Protein and labeling checks](context.csv) | Induced pilot, rTetR only, three rTetR-only labeling durations | 10 | 2,869,764 |
| Total | Two replicate labels per collection | **48** | **23,910,500** |

Each accession occurs once in this ledger. Other studies in this repository reuse some libraries. Replicate labels index samples and do not link individual molecules. We use the study's sample names where a drug-series biological replicate field is inconsistent, as in the [sample audit](../mixtures/source.py). Pilot samples used a different pool from the main measurements. The table codes spin-down as one minute without establishing the precise elapsed time. Values 3.25, 15 and 30 in the label series are **labeling minutes** at a 24-hour collection. The concentrations in the dose series were 1, 4, 16, 64, 250, 1,000 and 4,000 ng/mL.

## From sequence to paired calls

1. Project the published reporter onto its 630-base orientation. Offsets are zero-based. Resolve the known templates using the [shared alignment rules](../exposure/ALIGNMENT.md). The short and long mates have different coverage. The design assignment uses the long mate. The expected lengths, assignment gap and conversion filter are checked in [panel_reads.py](../exposure/panel_reads.py). The gapped and relaxed views use the same reads with edit distance limits 9/15 and 12/19 on the two mates.
2. Enumerate the cytosine in `GC(?!G)` within covered offsets 32–601 for each reporter separately. This excludes a cytosine followed by G. The [sequence audit](raw.py) verifies every replacement occurs between the two conserved edge sites, affects 12–17 letters and removes two internal probes. It adds none. The edge coordinates are `274 + 37(k−1)` and 21 bases later for block `k`. This assay differs from the mouse SMFNet measurement protocol.
3. On retained converted rows record C as marked, T as unmarked and other or deleted bases as unknown. Use 0, 1 and 2 internally. The joint readout here is **two unmarked positions**. Mark absence can reflect poor labeling as well as physical protection. Methylation, conversion, base calls, alignment and assignment of similar reporters all introduce uncertainty beyond missing calls.
4. The primary archive covers all pairs and all positions in backgrounds 1 and 2 at every motif count. For every combination of series, collection, replicate, projection and reporter, [pairs.py](pairs.py) reconstructs the complete 3 by 3 tables from margins and four intersections, checking their consistency. The 960 projections include two additional views restricted to rows complete on the design's own grid, once with multiplicities and once with one vote per distinct complete pattern. Collapsing can merge independent molecules and retaining copies can overweight PCR duplicates. The grid changes between reporters, so completion and collapse can themselves change the sample.
5. The other libraries archive all nine block-edge pairs for each construct and view. The [expanded probe check](neighbor_counts.py) retains aggregate four-site counts for additional scrambled blocks and summaries of the other blocks. Run labels are public accession numbers. No FASTQ files, read identifiers or individual cell labels are distributed here.

## Outcomes

Only jointly readable rows enter a point estimate. For unmarked fractions `x,y` and their observed overlap `z`, compare `z`, `z/x`, `z/y` and `z−xy`. Subtract the value in the reporter with `k−1` intact sites from the value with `k`. The word earlier in this comparison indexes the sequence ladder. Both constructs come from the same collection. The group on one sequence can differ substantially in size and membership from that on the other.

[limits.py](limits.py) recomputes exact achievable limits on retained records given three information sets. The first supplies only separate positive, negative and missing counts at each position. The second restores pairs on the first DNA version. The third restores both pair tables. Complete counts obey the overlap bounds in the [mouse proof](../recheck/PROOF.md). With unknown calls, [pair_evidence.py](../footprint_atlas/pair_evidence.py) and [pair_limits.py](../footprint_atlas/pair_limits.py) also allow the conditioning group to change. Only an interval strictly to one side of zero establishes the direction. Each pair gets its own worst case. We do not assume that every pair's worst completion can occur simultaneously.

For the dose check we also envelop two-sided exact binomial intervals over allowed successes and failures. For the protected-left group, the smallest rate has minimum successes and maximum failures. The largest rate has maximum successes and minimum failures. These two cases also give the most extreme Clopper–Pearson limits. Treat a possibly empty group as unresolved. We split 0.05 across 16 proportions for the two backgrounds, two versions, two replicate labels and two endpoints per dose and mapping. In the main time series, the separate within-group comparison at a fixed block uses 64 proportions. Take differences with opposite endpoints. These are **conditional sensitivity analyses under independent read sampling**. They do not account for design selection, unobserved clones, other mapping mistakes, choosing the block after the first search or between-experiment variation.

The [forecast](forecast.py) uses true target site frequencies, and association from the opposite replicate. Add one half to each cell to estimate log odds. Reconstruct the joint frequency from log odds by the [fixed-margin equation](../reuse/README.md#how-to-reproduce-it). Compute change first, then score it. Equal weight goes to each replacement and background, keeping libraries separate. The within-group [secondary comparison](inside.py) also includes forecasts given the measured first-version overlap, which have more information than a transfer across replicates.

## How to read the two networks

A placement is a DNA background, one of nine replacements and one of nine measurement blocks. This gives 162 placements including 144 at a different block. Requiring a common direction in every selected library is a test of consistent evidence across those libraries. It does not require treating placements as independent.

**Eight-hour comparison.** At a given placement, condition on site margins in each of the two reporters and the pooled overlap. Test equality of the odds ratios. Compute the largest exact inclusive one-sided probability over possible missing calls, separately for each direction. Require the same direction at `0.05 / (2 × 162)` in each of the two replicate labels of both series. Keep the relaxed mapping as a second required check. The [downloadable viewer](network.html) shows the primary mapping, cross-checked against the full [comparison table](results/edges.csv).

The single retained case, 8 to 9 at position pair 570/591 in background 1, also passed in the main untreated samples. It survived an allowance of 1% potentially wrong rows per table and failed at 2%. Its first failing common allowance on the primary mapping was 3/248. The [complete-pattern and collapsed views](results/edge_checks.csv.gz) did not clear the same threshold. [Exact budgets](results/fragility.csv) · [Other collections](results/edge_controls.csv)

**Relative to untreated.** Repeat with four tables, one per combination of collection and reporter. Now condition on the lower-order margins to test whether the **change in association between reporters** differs between untreated and eight hours. Use each main replicate label separately. Keep the same correction and alternate mapping requirement. The [viewer](baseline.html) uses the main gapped tables only. We applied these rules after seeing the original association analysis. The correction covers the stated family, without claiming error control for choosing a new question across all studies.

* At 8 h, background 1 had two increases relative to untreated, replacing block 4 at the readout of block 9 and replacing block 5 at the readout of block 7. The separations were 185 and 74 bases. Both targets were still scrambled in both reporters. The adjusted values on the primary mapping were about 0.029 and 0.0075. These contrasts did not reappear in the same background at 24 h. [All comparisons](results/baseline.csv.gz)
* [Error budgets](results/error_controls.csv) give the smallest allowed fractions at which one or more samples could fail. A budget `r` permits up to `floor(r n)` whole rows per table of size `n` to be misclassified, in addition to all unknown calls. A single table may be enough to break the shared-direction rule. The fractions do not estimate actual error.
* The [522-placement analysis](results/neighbors.csv) adds five more pairs for each of 72 unchanged scrambled blocks. Several internal pairs give a different sign of the association contrast. In the two selected comparisons we also [matched](results/context_check.csv) on protection at the other seven blocks or the two internal calls. Much of the odds contrast remained. This matching changes which reads contribute and can itself induce association. With measured margins, even a single common log odds from the other replicate estimated joint fractions within one point on average in each of the four unstratified checks. Large changes on the odds scale can have a small impact on the absolute frequency.
* The [conditional resolution calculation](results/resolution.csv.gz) freezes the readable counts and pooled overlap, tilts the conditional law towards a ratio of odds ratios of 2, 4 or 8, and computes the exact probability of clearing the threshold. The minimum across the required libraries is an upper bound on simultaneous detection. This is a check at fixed margins, with no guarantee about another experiment or unobserved rows. [Exclusions](results/exclude.csv) and [proof](PROOF.md)

The tests assume independent categorical draws in each table. They do not identify a binding mechanism. Replicate discordance, dosage, changes in the protein present, measurement errors and sample depth remain alternative explanations.

## Replay

For a repository checkout, install the [analysis requirements](../activation/requirements.txt) and run the following. The default checks compare saved tables without overwriting them.

```sh
make evidence-check
make evidence-reporters
```

To reproduce selected raw-data checks, the separate [alignment dependencies](../exposure/requirements.txt) are required. The zip must match the [source digest](../activation/extract.py). These metadata checks query ENA.

```sh
python3 -m pip install -r exposure/requirements.txt
python3 -m mixtures.time_source "$ARCHIVE"
python3 -m swaps.additional --archive "$ARCHIVE"
python3 -m swaps.times --archive "$ARCHIVE"
python3 -m swaps.context --archive "$ARCHIVE"
```

With the reference FASTA and ENA files already in a directory, use the local check. `READS` contains files named by the ENA basenames, for example `SRR27838900_1.fastq.gz` and `SRR27838900_2.fastq.gz`. The same reference and selectors apply to the other groups.

```sh
python3 -m swaps.source --run SRR27838900 --directory "$READS" --reference "$FASTA"
for module in source additional times context neighbor_counts
do
    python3 -m "swaps.$module" --directory "$READS" --reference "$FASTA"
done
```

The 48 distinct paired libraries total 2,520,769,590 compressed bytes. The final four-library check rereads selected inputs. Each module also accepts `--download` in place of the local paths. Expect appreciable transfer and alignment time. Repeating a downloaded run does not create a new biological replicate.

## Decision record

[Time reuse](../reuse/PLAN.md) · [Sequence comparisons](PLAN.md) · [Limits](AFTER.md) · [Dose and pilot](HOLDOUT.md) · [Timing](TIMING.md) · [Context](CONTEXT.md) · [Association](LINKS.md) · [Power and errors](DEPTH.md) · [Untreated baseline](BASELINE.md) · [Neighboring marks](NEIGHBORS.md)
