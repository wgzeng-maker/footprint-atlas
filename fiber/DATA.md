# Reproducing the human comparison

[Results](README.md) · [Selection](SELECTION.md) · [Scoring plan](PLAN.md) · [Files, URLs and checksums](sources.py)

## What the files represent

* **Measured.** Vollger and colleagues' public [GM12878 FIRE data](https://stergachislab.github.io/Fiber-seq-publication-data/papers/FIRE/Vollger_et_al_2025_FIRE.html) supply the pooled peak coordinates and the chromosome-tagged, single-molecule Fiber-seq alignments. See [the study](https://pubmed.ncbi.nlm.nih.gov/42880232/) for the original analysis of haplotype-selective accessibility and non-genetic differences in chromatin. The experiments label exposed adenines on both DNA strands. With a plus-strand reference, A and T are candidate positions. A mark and a protection call are assay readouts. Neither identifies a protein.
* **Sequence.** The reference is [UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit). [Genome in a Bottle HG001 v4.2.1](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/) supplies the confident BED, small variants and index for the corresponding reference cell line. The [public S3 mirror](https://giab.s3.amazonaws.com/?list-type=2&prefix=release/NA12878_HG001/NISTv4.2.1/GRCh38/) supplies the bytes. The second input is the reference with the focal benchmark allele substituted. This only approximates the two biological copies. Differences outside the 2,048-base window, structural variation, clonal divergence and imperfect phasing can remain.
* **Predicted.** The [GM12878 checkpoint](https://huggingface.co/kundajelab/smfnet-fiberseq-gm12878/tree/c87faa400715c0b4f7d0fbab2d24e40bf0d1f7ba) was trained on this assay and cell line. The split is by chromosome. The example windows on chr20 do not enter the test. The test uses chr1, chr3 and chr6. This is an evaluation within one published study. We use the upstream [Fiber-seq decoder](https://github.com/kundajelab/SMFNet/tree/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/data_preparation/fiberseq) and [CNN](https://github.com/kundajelab/SMFNet/blob/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/src/smf_net/cnn.py). The CPU query loads the original weights strictly and reuses the DNA embedding for repeated calls. A fully masked query follows their [profile ISM convention](https://github.com/kundajelab/SMFNet/blob/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/src/smf_net/evaluation/ism.py). The alternating masks and conditional allocation scores are specific to this benchmark.

## Offline review

From the project root, Python 3.12 can check the published aggregate files. The second command also needs NumPy.

```sh
python3 -S fiber/run.py
python3 fiber/run.py --reaggregate
```

This checks counts and selected exact probabilities, then recalculates whole-region summaries from the small CSVs. It also checks the saved group maps, numerical uncertainty near the screening threshold, compression folds and matched-pair summaries. Recomputing the 43 output tables from individual molecules requires the public sources below.

## Full reproduction from source

Use a fresh directory **outside** the checkout. This keeps public but large genomic inputs and model weights out of version control. Use a machine with Python 3.12, Git, curl, HTTPS access to the sources and a CPU build of PyTorch. The environment here used Linux x86-64, FP32 inference and one PyTorch thread. Packages are in [requirements.txt](requirements.txt).

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cpu
python3 -m pip install -r fiber/requirements.txt
git clone https://github.com/kundajelab/SMFNet.git ../atlas-upstream
git -C ../atlas-upstream checkout --detach c53dcf2ddd42cc224476fe781f8d957d0a24ffc1
python3 fiber/rebuild.py --smfnet ../atlas-upstream --cache ../atlas-data --stage development
python3 fiber/rebuild.py --smfnet ../atlas-upstream --cache ../atlas-data --stage all
python3 fiber/run.py --compare ../atlas-data/aggregate
```

The first run processes the four development regions. The second reuses finished windows, retrieves both test panels and evaluates the checkpoint. Allow roughly 0.8–1 GB of network transfer for the data and checkpoint, plus packages and upstream code. The initial test panel used about 231 MiB of BAM ranges and the additional panel about 206 MiB. Each took under four minutes to retrieve here. Allow roughly 30–45 minutes on a comparable CPU for inference and scoring. Network and CPU times vary.

The data step requests indexed ranges of the 326 GB BAM and hg38 twoBit. It aborts if a range response or object tag is wrong. BAM slices are temporary. Reference windows, scored call matrices and predictions are cached locally. For clean reproduction choose an empty cache. Completed windows can be reused after an interruption. Use `--stage data` for extraction only, `--stage model` for inference on extracted calls, or `python3 fiber/rebuild.py --cache ../atlas-data --stage score` to re-evaluate saved predictions offline.

## Sample accounting

Only the first three columns of the pooled FIRE peaks enter selection. There were 9 eligible isolated centers on chr20 and 36, 27 and 28 on chr1, chr3 and chr6 respectively. The hash rule selected 4 for development, then 16 per test chromosome. The region codes in [coverage.csv](results/coverage.csv) give the chromosome followed by the selection rank. These local labels stand in for genomic coordinates. The repository excludes human genotypes, native read names, raw sequences and molecule matrices.

The [additional panel](results/holdout_coverage.csv) continues the same ordering. One of the remaining 43 centers failed the 50 kb spacing rule on chr3. That left 20, 10 and 12 centers respectively. We checked the original selection prefix, distances and molecule identifiers before use. We retained 39 of 42 new regions. The second test queries the fully masked DNA profile only. Its faster batching agreed exactly with the saved forecasts at all four development windows on this machine.

* `overlap` counts alignments overlapping the input, `mapped` counts those surviving mapping quality and flags, and `spanning` also requires central coverage and modification tags.
* `tagged` requires a read base matching one of the two versions at the center and HP 1 or 2. `matched` also requires agreement with the inferred orientation of the haplotype tags. `smaller_group` and `min_agreement` implement the depth and concordance checks in the plan. A row with `pass=0` remains visible but contributes no forecast score.
* `shared` counts common A/T opportunities away from the focal base. `targets` removes ten more bases on each side. `before_calls` and `calls` count readable entries among matched reads before and after this exclusion. A covered column need not be informative for a particular comparison. The [permutation test](MEASUREMENT_PLAN.md) deliberately uses only columns observed on every retained molecule. The single-site, all-pairs and model comparisons allow different masks.
* Starting the alignment extraction one 16 kb tile earlier returned the same complete record lists at all four development loci. Their CIGAR maps, per-base modification scores and final calls agreed with an independent htslib/pysam decoding path. The code checks read uniqueness across selected windows. These checks verify parsing, not assay accuracy.

## Which outputs can I audit?

| Files under [results](results/) | Contents |
| --- | --- |
| `test.csv`, `test_regions.csv` | Matched, shared, swapped, spatial and uniform allocation scores, plus site comparisons |
| `development.csv`, `development_regions.csv`, `distance.csv` | Engineering checks and fit of the distance control |
| `observed.csv`, `local.csv`, `local_examples.csv` | Number of candidate tests, attainable thresholds and the minimum p per region and level. Extreme examples are diagnostic, including failures |
| `permutations.csv`, `stability.csv`, `stability_regions.csv` | Molecule-label shuffle, analytical expectation, decomposition and orientation checks |
| `ranking.csv`, `ranking_regions.csv` | Frozen top-quarter prioritization and corrected endpoint |
| `scales.csv`, `scales_regions.csv` | Nonoverlapping contributions from successively finer position summaries |
| `specificity.csv`, `specificity_regions.csv`, `specificity_null.csv` | [Follow-up](PROFILE_PLAN.md) measuring forced-choice accuracy and the contribution beyond distance, base identity and average model profile |
| `holdout_coverage.csv`, `holdout.csv`, `holdout_regions.csv` | Coverage and results of the [separate test](HOLDOUT_PLAN.md) on new regions. The one decision row uses `far_log_vs_constant` over all regions |
| `holdout_scales*.csv`, `holdout_ranking*.csv` | Descriptive resolution and prioritization checks on the new regions |
| `regional.csv`, `blocks.csv` | Four [whole-region tests](SCREEN_PLAN.md) per region with strand and omission checks, plus 64-base summaries for display |
| `precision.csv`, `radius.csv` | [Numerical audit](NUMERICS.md) of twelve tests on three regions and [distance controls](RADIUS_PLAN.md) on all regions. Use `precision` to resolve close calls in the original screen |
| `remove_first.csv` | Recheck of the top quarter with and without the highest DNA-only prediction |
| `patterns.csv`, `states.csv` | [Coverage and group counts](PATTERN_PLAN.md) by radius and threshold. Blank conditional summaries mean insufficient support |
| `compression_folds.csv`, `compression.csv` | The [original local models](COMPRESSION_PLAN.md) evaluated in 332 technical folds and summarized by panel |
| `pool_coefficients.csv`, `pool_folds.csv`, `pool.csv` | [Shared spatial corrections](POOL_PLAN.md), held-out errors beyond 128 and 256 bases and aggregate comparisons |
| `matched_regions.csv`, `matched_bands.csv`, `matched.csv`, `matched_shuffle.csv` | [Matched measurements](MATCH_PLAN.md), transferred slopes, error comparisons and shuffle results |
| `targets.csv` | [Labeling opportunities](TARGET_PLAN.md) at the focal substitution and spatial agreement beyond 32 bases. Contains class totals only |

For `local_examples.csv` a site has the four counts accessible and protected on the reference, then accessible and protected on the alternative. A pair has `oo,oP,Po,PP` for each version in that order. Offsets are in bases relative to the benchmark substitution. The p-value is unadjusted. Use `passed` for a local decision. For profile results the unit is squared difference in protection frequency. For allocation forecasts it is natural log probability per paired set of reads. Site predictions use log probability per discordant comparison. These units are not interchangeable.

The methods and plans were saved sequentially as the project developed. [The original test](PLAN.md) preceded extraction of the initial test panel. [The measurement and triage plan](MEASUREMENT_PLAN.md) followed read QC. [Stability](STABILITY_PLAN.md) and [resolution](SCALE_PLAN.md) followed inspection of aggregate measured differences. The [profile checks](PROFILE_PLAN.md) followed the initial model results. We saved the [second test plan](HOLDOUT_PLAN.md) before extracting any new test reads. These are internal records without external preregistration.
