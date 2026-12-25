# Do the differences point in the same direction in another assay?

This is an exploratory follow-up to the [three local findings](../field/FOLLOWUP.md). We have seen the Fiber-seq results. We selected external sources by assay, cell line, accessibility of the files and availability of read-level information. So far we inspected only the file metadata, index availability and reads at the very start of the alignment files. The three findings do not enter any search for better coordinates or thresholds.

## Data and physical prediction

Use the legacy hg19 ENCODE GM12878 DNase-seq collections at UCSC. Include both UW files (wgEncodeEH000492) and all five Duke files (wgEncodeEH000534). The files provide seven partitions, not seven independent biological replicates. The target is a version imbalance among retained DNase fragments crossing a natural variant. A simpler expectation is fewer such fragments from the version with higher protection. DNase cuts and the earlier adenine measurements occur at different positions. Enzyme bias, altered protein footprints within an otherwise open region and other differences between cell preparations can violate that expectation.

## Selection and safeguards

1. Use all 236 supported Fiber-seq regions. Match hg38 to hg19 and back uniquely over an unbroken 71-base interval centered at the variant. Keep the same chromosome and orientation. Require identical reference sequence there. Preserve all exclusions.
2. Retain high-quality, primary unpaired alignments with positive MAPQ, unambiguous consecutive 20 (Duke) or 36 (UW) aligned bases and a focal quality at least 20. Exclude flagged duplicates, failures and supplementary alignments. Require the entire read to match one local sequence exactly. The 5′ end must be at least six bases away from the variant to reduce cut-sequence bias. These rules also have costs in lost events and potential selection bias.
3. Check both DNA versions of each read against both strands of the 24 primary hg19 chromosomes. Require exactly one placement within one mismatch for each version. Ignore reference intervals containing N. This is a check on the two possible read strings. It cannot recover a read dropped by the original aligner. Check duplicates by grouping on file, start and strand. Count one fragment per group with consistent allele calls, omit conflicting groups. Count each lab separately.
4. Include relaxed results without the six-base cut buffer, without the two-version uniqueness restriction, before collapsing ends, and using MAPQ at least 20. Include the counts of excluded reads and conflicting groups. Keep all DNA strings, genotypes, absolute coordinates, alignments and identifiers out of the repository.

## Readout and limits

For each of the three selected sites show the held Fiber-seq counts and direction alongside the two DNase counts per version in each lab. Report agreement only for a lab with at least ten retained ends in the region, and require both labs to have enough and point in the same expected direction to call directional support across labs. Give coverage and counts even when this is impossible. Do not label these outcomes as independent validation of a single binding site.

For context across all 236 regions, compare the difference in held protection at the pilot-nominated single site (alternative minus reference, averaging orientations equally) with the alternative fraction of counted DNase fragments. Report the correlation separately per lab on regions with at least ten ends and the result without the three strongest local findings. The expected sign is negative. Give whole-chromosome uncertainty and check influence by dropping a chromosome. Counts can be biased toward the reference, including when both alleles map uniquely under the idealized check. No local claim of causality or formal replication can follow. A measurement at a real sequence variant cannot validate the mouse predictions.
