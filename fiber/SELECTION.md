# A denser assay as a second test

The mouse comparison has too few informative fragments for its per-pair replication rule. Can we study natural sequence differences where many more positions can be read? Check the public GM12878 Fiber-seq data used by the SMFNet team, with the human model's own chromosome split. The original method, labeling chemistry and cell type differ from the mouse panel. Never mix the two samples.

## Selection before measuring differences

The choice of source followed inspection of published pooled peak depths, the BAM header, and two example windows on chromosome 20 for retrieval and tags. No allele differences were scored. Use only the following inputs for **selection**.

1. [FIRE pooled peaks](https://stergachislab.github.io/Fiber-seq-publication-data/papers/FIRE/Vollger_et_al_2025_FIRE.html), first three columns. Ignore all footprint scores, allele scores and depth columns. Each anchor is the integer floor of (peak start + peak end)/2 in hg38, zero-based coordinates.
2. [GIAB HG001 v4.2.1](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/) small variant benchmark. Within 35 bases of an anchor, take a PASS biallelic heterozygous single-base substitution. Use the substitution as the center. Require the entire 2,048-base input window in a single confident BED interval. Exclude any other benchmark record overlapping the window, even a homozygous variant. Keep all substitution types. This only establishes isolation in that call set and window. It cannot rule out other differences affecting the locus. Deduplicate identical centers.
3. Rank by SHA-256 of `atlas-fiber-1|chrN|zero-based-position` in ascending hex order per chromosome. Require at least 50 kb between retained centers. Reserve the first four eligible centers on chr20 for engineering and timing. On the three [SMFNet test chromosomes](https://huggingface.co/kundajelab/smfnet-fiberseq-gm12878), take at most 16 each on chr1, chr3 and chr6, with **no replacements for failures**. Do not choose examples by the size or direction of an allele effect.

## Checks before using the test chromosomes

* Verify the reference base, variant identity on individual molecules, alignment quality, concordance of the supplied haplotype tags with the two bases, coverage of shared A/T positions, and reference range retrieval. Compare BAM extraction starting a tile earlier at development loci. Respect uncalled or unobservable positions. Use the authors' base-modification decoder.
* Freeze the molecule criteria, forecast, controls and averaging rules after the development check and before scoring test data. All tests here are local research records, without external preregistration. Keep development and test summaries separate. Stop the forecast comparison if sufficient coverage, model compatibility or identity cannot be verified.
* These are public cell-line data. Commit code, checksums and aggregate statistics only. Keep alignments, raw sequence, per-read calls, native identifiers, actual genotypes and model weights out of the review repository. A random hash order is for reproducibility, not anonymization.

These regions have pooled evidence of activity from the same assay. They are neither representative of all DNA nor independent of how the assay detects activity. Haplotype tags and sequencing movie groups do not establish independent biological replicates. A natural allele comparison does not measure an experimentally introduced edit.
