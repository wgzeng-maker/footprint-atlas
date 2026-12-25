# Reproduce the measurement audit

[Project status](../PROGRESS.md) · [Main review](README.md) · [Methods](METHODS.md) · [Upstream credits](../NOTICE.md)

## Run from the repository root

The default review uses local files. The hashes in [contents.sha256](contents.sha256) refer to **uncompressed** CSV contents, so gzip metadata do not affect comparison. No model, network access, raw download or GPU is needed for the normal replay.

```sh
python3 -S visibility/run.py
python3 -S visibility/run.py --crosscheck
python3 -m unittest discover -s visibility -q
python3 visibility/run.py --replay
```

The first two commands use the Python standard library. The second independently decodes the archived ONT matrices, counts interruptions on the hybrid fragments and reconstructs which edits were eligible for the first ten windows. The tests and replay also use NumPy. We used Python 3.12 and NumPy 2.3.5. [Install the project dependencies](../docs/reproduce.md). The replay regenerates 31 result tables in a temporary directory and compares every table to its release fingerprint. Allow about a minute on a CPU. Existing files stay intact.

## SMFNet mouse demonstration panel

Kundaje Lab, [mouse embryonic stem cell ONT data](https://huggingface.co/datasets/kundajelab/smfnet-data-ont-mesc/tree/a96ada63892c4834156d5942abca198527293516/demo), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We reused the project's [deduplicated measured calls](../reliability/DATA.md). The [context file](inputs/contexts.csv.gz) contains the 1,024 central DNA bases plus two bases on each side. We cropped the reference, relabeled intervals using the existing data mapping, and retained no original read names. Coordinates of readout positions are zero-based within the 2,048-base model input. To check the contexts against the published reference, download the pinned `demo.fa` from that dataset and run `python3 visibility/run.py --fasta demo.fa`.

[Screen inventory](inputs/screen.csv.gz) lists the earlier 742 single and 48 double substitutions, with their 110 window identifiers and original mouse intervals. It records the chosen substitutions, without redoing the process that chose them. Four edits are outside even the short sequence cache. By position alone they cannot affect a central eligible site or fall within five bases of one. All 790 comparisons preserve the eligible positions. The 32 selected comparisons use the [actual archived draws](../reliability/inputs/candidates.csv.gz) and earlier pair choices. Replaying this audit does not regenerate model draws. The [checkpoint, input convention and selection limits](../reliability/DATA.md) are documented separately.

[Original design](inputs/design.csv.gz) is a projection of the earlier ten-window edit manifest. We retained the region code, single substitution and inclusion flag for every non-reference single edit. We excluded double edits, removed scores and internal identifiers, and sorted the records by window and edit text. This input preserves the earlier choices of two motif intervals per region. [Rechecking the selection](SELECTION.md) takes these intervals as given. [Code](design.py) verifies all three alternatives per base, checks the 439 included singles against the 790-edit inventory, and computes positions lost or gained directly from reference DNA. Excluded substitutions have no saved predictions.

## The four-position pilot

[Saved probabilities](inputs/pilot.csv.gz) come from an earlier restricted query of the [mouse ONT checkpoint](https://huggingface.co/kundajelab/smfnet-ont-mesc/tree/939917ca46b4cc75b8bd1ce4b13771156fca1219) on the reconstructed B6 and CAST sequences described below. The [training data card](https://huggingface.co/datasets/kundajelab/smfnet-data-ont-mesc/tree/a96ada63892c4834156d5942abca198527293516) identifies chromosomes 1, 3 and 6 as test chromosomes. We did not audit training logs. Of the 71 initially queried loci the 66 that passed the earlier coverage and alignment filters are included here. We use the original locus indices. Their numbering has gaps.

The earlier query used the reverse strand, the strain marker at input position 1,024, and four shared positions given by their offsets from that marker. It summed over the possible orders of revealing those four positions and their possible binary outcomes. Other measurements remained masked. The columns `p0000` through `p1111` follow increasing position order, with 1 protected and 0 accessible. This restricted query differs from full-window sampling. Reproduction begins with the 132 saved probability tables and the measured calls. It does not repeat model inference.

We checked each row against the corresponding coordinates, assay sites and strain. Counts rebuilt from the expanded grid matched the previous four-position counts exactly. The new [scoring implementation](pilot.py) uses iterative proportional fitting in place of the earlier numerical optimizer. All 132 region-by-library gains agree with the earlier scores to within 0.000000006 nats per pair. The replay uses NumPy with seed 819 and a shared region resample for the three controls. Its interval endpoints differ slightly from the earlier implementation, which used separate random draws per comparison. [Results and limitations](PILOT.md)

## Hybrid mouse data

Baderna and colleagues, [Cumulative transcription factor binding and p300-mediated histone acetylation drive enhancer activation frequency](https://doi.org/10.1038/s41588-026-02703-x). [BioStudies E-MTAB-14460](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14460) describes bait-capture SMF with both a CpG and a GpC methyltransferase. See [ENA ERP164177](https://www.ebi.ac.uk/ena/browser/view/ERP164177). We used the B6 × CAST DNMT triple-knockout mouse embryonic stem cell subset. The four libraries refer to the same hybrid clone. This is a different system from the SMFNet B6 × SPRET work and from the ONT illustration.

| ENA run | Library | End length | First paired spots in original screen | Role |
| --- | --- | ---: | ---: | --- |
| [ERR13661184](https://www.ebi.ac.uk/ena/browser/view/ERR13661184) | CII | 150 | 9,500,000 | Primary |
| [ERR13661185](https://www.ebi.ac.uk/ena/browser/view/ERR13661185) | CI | 150 | 15,000,000 | Primary |
| [ERR13661182](https://www.ebi.ac.uk/ena/browser/view/ERR13661182) | CIII | 100 | 5,500,000 | Additional |
| [ERR13661187](https://www.ebi.ac.uk/ena/browser/view/ERR13661187) | CIV | 100 | 4,000,000 | Additional |

### How the panel was selected

1. We used the first paired spots listed above for computational economy. They are not a random subsample. The initial work read prefixes from partial SRA files using Toolkit 3.2.1. We did not verify the checksum of each entire archive. The local preparation code can use complete SRA files and checks the resulting mapped subsets against the original hashes.
2. The earlier custom alignment targeted mm10 CpG islands with 500-base flanks on chromosomes 1, 3 and 6, using two or more agreeing 24-base converted matches per mate. Only reverse-oriented fragments were retained after endpoint deduplication within a library. Overlaps were merged at their midpoint. This custom alignment and selected, CpG-rich coverage limit generalization. The extraction did not use sequencing quality scores.
3. Recurrent A/G markers in oriented fragments identify the two versions. We took the 120 markers ranked highest by their smaller alternate coverage across the primary libraries. We checked high-confidence homozygous CAST substitutions against the [Sanger mouse strain variant file](https://hgdownload.soe.ucsc.edu/gbdb/mm10/mouseStrains/). The two local reference sequences use mm10 and the high-confidence CAST substitutions. We did not model indels, private mutations or all possible strain differences. The oriented marker at offset 0 is an A/G difference. On the forward reference the same difference is C/T.
4. Four nearby identical GCH sites spaced by at least five bases supplied the original control calls. Require at least three complete fragments per library and version and an initial minor fraction of at least 15%. Screen windows were at least 2,048 bases apart. Require matching marker and control sites in overlapping mates, at most four mismatches to the assigned version after allowing C-to-T conversion, and at least two nonoverlapping converted 24-base matches per mate present on both local versions and unique across mm10. The primary panel retains 66 of the initial 71 regions. The stricter check requires at most one mismatch and no N in the assembled fragment.
5. Reconstruct all readouts on the selected fragments, excluding the first and last five bases. Require C or T and mate agreement when the position lies in an overlap. A retained C is an accessible call, a converted T a protected call. Unknowns stay unresolved. The original table of 28,966 identical-triplet GCH readings was regenerated exactly. Adding CpG and remaining GpC targets gives 49,568 identical-triplet readings plus 482 common-coordinate readings with different triplets. Restriction of the expanded grid to GCH recovers every prior row.
6. The additional libraries supply 255 fragments with all four original control readings and 234 more with a marker and at least two measured shared GCH positions. The expanded study keeps precisely the same fragments. Analyses requiring both flanking measurements filter these rows again. The selection excludes fragments where only the two-enzyme expansion would supply adequate coverage.

### Interpreting the files

The narrow and expanded representations are stored in `inputs/sites.csv.gz` and `inputs/fragments.csv.gz`, and the matching `dual_` files. Each fragment has an analysis-specific ordinal ID. There are no raw read names. The call string follows the ordered union of targets at that locus. The meaning of each symbol is in [Methods](METHODS.md#a-chemistry-rule-and-a-filtering-rule). Each B6 and CAST triplet is centered on the candidate position. The reference coordinate is `tag0 − offset` on the forward strand of mm10, zero-based. The oriented tag sits at zero. The two representations have different column lists. Join by position and fragment, never by column index.

| File under `results/` | Unit and scope |
| --- | --- |
| `ont_summary.csv` and `ont_windows.csv.gz` | Panel and window counts of hypothetical single substitutions |
| `ont_events.csv.gz` | Affected reference break by edited position and read. All three alternatives give the same deleted positions. |
| `design.csv` | Kept and excluded single changes in the first ten regions. Lost and gained sites are zero-based coordinates. The final columns count affected rows or breaks in fixed reference measurements. |
| `fragments.csv`, `intervals.csv`, `local.csv` | GCH counts by analysis, observed interval and library. `dual_` files use both targets. The interval export also retains rows that fail the primary comparison. |
| `eligibility.csv` and `follow.csv` | Comparison of filters and the 14 original affected fragments followed at fixed endpoints |
| `contexts_by_target.csv`, `protected_targets.csv` and `lost_contexts.csv` | Target denominators and sequence context. The last file includes the shorter libraries. |
| `comparisons.csv`, `pairs.csv.gz` and `denominators.csv.gz` | Aggregate, co-observed pair and library-by-version counts. `dual_` files use both targets. `min_n` is the smallest of four group sizes. |
| `loss_evidence.csv` and `dual_loss_evidence.csv` | Links back from each pair to each affected fragment. Filter `result` to `erased` to distinguish definite interruptions from missing values. |
| `dual_tight_reversals.csv` | Paired counts for the stricter alignment check |
| `screen.csv.gz`, `selected.csv`, `sides.csv` and `prediction_summary.csv` | Context changes, selected prediction bounds, one-sided tests and sensitivity counts |
| `baseline.csv` | Measured, unedited reference bounds for the 21 distinct featured pairs |
| `pilot.csv` and `pilot_libraries.csv` | Four-site pilot score gains by control and by region and library. CII and CI use the same 66 regions. |

## Optional hybrid reconstruction from public inputs

[Rebuild script](staging/rebuild.sh) · [Source hashes](staging/staging.sha256) · [Fragment extraction](recover.py)

Use Python 3.12 with NumPy and pandas, a little-endian Linux environment with Bash, GNU utilities and g++ with C++17 support. The optional raw route also uses `vdb-dump` from SRA Toolkit 3.2.1. These scripts read local files only. The raw files and the original staging folder are not distributed in the repository. This is a much larger job than the ordinary replay.

Supply the following files in an input directory.

* [mm10.2bit](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.2bit) and [cpgIslandExt.txt.gz](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/cpgIslandExt.txt.gz), named `mm10.2bit` and `island.gz`.
* [Strain VCF](https://hgdownload.soe.ucsc.edu/gbdb/mm10/mouseStrains/mgpV5MergedSNPsAlldbSNP142.vcf.gz) and [index](https://hgdownload.soe.ucsc.edu/gbdb/mm10/mouseStrains/mgpV5MergedSNPsAlldbSNP142.vcf.gz.tbi), named `strains.vcf.gz` and `strains.tbi`. A local cache of the exact compressed blocks used in the original analysis is also supported in place of the full VCF.
* For the raw route, all four paired runs in local SRA format with names such as `ERR13661184.sra`. For the mapped route, the original `mapped82.gz`, `mapped84.gz`, `mapped85.gz` and `mapped87.gz`. Use a new empty destination name. Keep the source directory available while using the staging directory.

```sh
bash visibility/staging/rebuild.sh raw /path/to/input new-stage
# Alternatively, with the existing mapped extracts
bash visibility/staging/rebuild.sh mapped /path/to/input new-stage-mapped
# Recheck an already prepared directory
python3 visibility/run.py --staging new-stage-mapped
```

The direct review starts at the included derived matrices. Rebuilding from mapped files adds checks of reference processing, marker selection, uniqueness, alignment filters and derived grids. We tested the mapped route against the archived inputs and separately checked the mapper on known mapped fragments. We did not perform a fresh end-to-end run from the complete SRA downloads for this release. Source revisions, compression or library versions can change file digests. The script stops on a mismatch.
