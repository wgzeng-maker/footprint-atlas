# Can a second assay judge the three human observations?

[Project](../README.md) · [First assay](../field/README.md) · [Plan](PLAN.md) · [Pinned alignments](libraries.json)

**Unresolved at all three locations.** We required ten retained DNase fragment ends per lab before comparing directions. No location reached ten in either lab, including in any of four sensitivity checks. A zero in this table means no evidence survived the stated filters. It cannot establish zero accessibility.

| Region | Held Fiber-seq protected, reference → alternative | Duke DNase ends, ref / alt | UW DNase ends, ref / alt |
| --- | --- | ---: | ---: |
| 14-11 | 9/31 → 29/31 | 0 / 0 | 7 / 0 |
| 14-08 | 4/27 → 17/22 | 3 / 0 | 3 / 0 |
| 7-14 | 43/51 → 21/48 | 0 / 0 | 0 / 0 |

Each DNase fragment overlaps the variant so we can assign it to a version. The comparison is indirect. The Fiber-seq call lies 40 to 69 bases from the variant and the short DNase reads are 20 or 36 bases long. More local protection might correspond to fewer nearby DNase cuts on that version. Sequence bias, the position of cuts relative to a footprint and the cell preparation can all alter that relationship.

## How much evidence was available?

All 236 regions had unique reciprocal chromosome mappings and matching 71-base reference sequences. **Mapping a region to a different assembly does not imply that short reads can be assigned uniquely.** For 36 regions, no 20-base start overlapping the variant passed our two-version uniqueness rule. For 36-base reads, six regions had this limitation.

| Primary count | Duke | UW |
| --- | ---: | ---: |
| Overlapping reads considered | 3,492 | 1,856 |
| Quality filters and exactly one of the local strings | 2,990 | 1,573 |
| Cut at least six bases from variant | 2,048 | 1,290 |
| Both possible read sequences uniquely placeable | 1,277 | 1,268 |
| Reads in groups with contradictory allele calls | 342 | 241 |
| Extra copies of consistent ends | 320 | 100 |
| Retained ends | 615 | 927 |
| Regions reaching ten retained ends | 14 | 25 |

Across those eligible regions, we compared the alternative fraction of retained ends with the difference in Fiber-seq protection at the pilot-selected position. Each region had equal weight. The expected correlation was negative. Duke yielded **+0.098** (descriptive 95% interval −0.501 to +0.642) and UW **+0.011** (−0.167 to +0.200). Both signs changed when deleting one chromosome at a time. The three focal regions were already absent from these estimates, so omitting them gave identical results. Only ten chromosomes contributed data for Duke and twelve for UW. The interval resamples the 18 panel chromosomes, including empty contributions, 10,000 times with seed 75114. Exclusion by coverage limits generalization.

**A mapping warning.** The alternative fraction of all retained Duke ends was 55.6% by the planned filter. It fell to 26.8% requiring MAPQ at least 20, and to 40.9% removing the two-version placement check alone. Allele balance is sensitive to which alignments survive. These pooled percentages also combine different regions and depths. They cannot identify the reason for the imbalance.

[Focal counts](results/focal.csv) · [Filter totals](results/counts.csv) · [Correlations](results/correlation.csv) · [Exclusions per file and region](results/exclusions.csv)

## Processing

We used the ENCODE project’s [Duke open chromatin DNase archive](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeOpenChromDnase/files.txt) (wgEncodeEH000534, GSM816665, files 1–5) and [UW DNase archive](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeUwDnase/files.txt) (wgEncodeEH000492, GSM736496 and GSM736620, files 1–2). These are public, legacy GM12878 alignments distributed by UCSC. The seven files are partitions of two laboratory datasets. We make no claim of seven independent cultures.

1. Use the hg19 distribution even where the UCSC metadata note an older original assembly. The BAM headers have hg19 chromosome 1 length. Require reciprocal, same-chromosome, same-strand mapping covering the whole interval in one alignment block, then verify the 71 bases against hg19. [Chains](source.py) and the [reference](genome.py) have pinned digests.
2. Retrieve small indexed BAM ranges. Start 35 bases before the variant at the earliest. Keep primary unpaired alignments of the expected contiguous length with positive mapping quality and focal base quality at least 20. Exclude flagged duplicates, failed QC, secondary and supplementary mappings. The whole aligned read must exactly match one local version. No selected read had the reserved MAPQ value 255. Require the 5′ end at least six bases away.
3. For each possible start, count placements within one substitution for **both** possible read sequences on both strands of the 24 assembled chromosomes. Ignore windows containing unknown bases. The C++ check indexes the two disjoint 10-base ends of the query. With at most one mismatch, at least one end must be exact. Check candidates in full, cap the count at two, and count opposite strands separately. Exclude possible starts unless both counts are one. This check covers no alternate contigs or gapped alignments. It cannot restore reads lost to an earlier aligner.
4. Collapse identical starts and strands within each file and region. Drop groups with disagreeing versions. A genuine repeated cut can be lost this way. Pool files within laboratory only. Repeat after changing one decision at a time. [Settings](run.py) are `primary`, `no_cut`, `no_unique`, `uncollapsed` and `mapq20`.

The exclusion ledger contains **cumulative survivors** through `mapq`. Subtract `conflict_reads` and `duplicates` from that column to recover `wt + alt`. `conflicts` counts groups, not reads. `starts` counts geometrically eligible starts before the end buffer. These columns repeat across sensitivity settings. Use one setting at a time.

## Reproduce

```sh
python3 orthogonal/run.py
python3 -m unittest discover -s orthogonal
```

The offline calculation starts at the count ledger. The optional C++17 test compares the fast placement count with direct enumeration, including unknown bases, both orientations and all single-mismatch offsets. To retrieve source data, first [rebuild the Fiber-seq cache](../field/DATA.md#rebuild-from-the-public-archive). Then run from the repository root with a C++17 compiler available.

```sh
python3 orthogonal/reads.py --fibers ../atlas-field --cache ../atlas-dnase --workers 3
python3 orthogonal/genome.py --fibers ../atlas-field --cache ../atlas-dnase
python3 orthogonal/run.py --fibers ../atlas-field --cache ../atlas-dnase
```

The source check uses about 230 MiB of alignment ranges, seven indexes, two chain files and a streamed 816 MB hg19 twoBit object. Allow about 2 GB of free memory and several minutes on a comparable CPU. Individual reads and sequences stay outside the project. Use a fresh cache to repeat retrieval. The extraction checks the first region of each file from an earlier index tile. We also independently retrieved the three focal regions from earlier tiles in all seven files and recovered the same raw and matched counts.

**Interpretation boundary.** The independent assay checks regional imbalance in a human cell line. It cannot establish the identity or binding dynamics of a specific protein, causality for a natural substitution or experimental validation of the edited mouse sequences.
