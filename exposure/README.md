# What do the marks mean when the treatment changes?

[Project](../README.md) · [Earlier expression study](../expression/README.md) · [Methods](METHODS.md) · [Data and checks](../docs/reproduce.md#reporter-studies)

**We would keep the location of a mark. We would drop the idea that one region reliably indicates expression across conditions.**

A [published reporter experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC13622456/) separated cells by whether they expressed a gene. Another [published study](https://doi.org/10.1038/s41586-024-08219-w) used the same stretch of DNA and varied induction or inhibited transcription. That gave us a way to challenge the interpretation of a mark. These are measured reporter samples, separate from the mouse sequence predictions.

## Looking at the same DNA in different experiments

The reporter has seven binding motifs. We counted chemical marks between them, and separately at seven readable positions downstream of the transcription start. A mark suggests that the labeling enzyme could reach that position on that molecule.

Pick one read from each of two samples. If their counts rank randomly, the first wins half the time. Below, the first sample was the higher dose or the control without inhibitor.

![The downstream and between-motif ranks are close for dose. With 90 minutes of flavopiridol, untreated reads rank higher downstream and lower between motifs.](perturbations.svg)

We predicted that the positions between motifs would do better at separating doses. **They didn't.** Both inhibitor comparisons favored the downstream marks. With flavopiridol, the two regions even pointed in opposite directions. A score trained to distinguish the expression groups in the earlier study ranked the untreated sample higher only 46.6% of the time in this comparison. We have no expression-group labels here to grade it as an expression predictor. [First plan](PLAN.md) · [Every rank](results/paired.csv)

## What happens in the same sample tube?

The authors included reporters with no target motifs. The downstream sequence was identical. We asked how much more the marking fraction changed on designs with five to eight motifs than on a zero-site control in the same library.

| First sample compared with second | With 5–8 motifs | No motifs | Difference |
| --- | ---: | ---: | ---: |
| High versus low dose | +9.3 | −0.7 | **+10.0** |
| Control versus 6 hours of α-amanitin | +21.0 | +0.9 | **+20.1** |
| Control versus 90 minutes of flavopiridol | +9.2 | +0.6 | **+8.6** |
| 30 versus 3.25 minutes of chemical labeling | +6.1 | +5.0 | +1.1 |

Values are percentage points, averaged equally over designs, DNA backgrounds and the two replicate numbers. Unlike the figure, this table describes average marking. All three main differences had the same sign in each background and replicate. The last comparison used a different protein construct. It shows how much the assay itself can move the readout. It cannot calibrate the other rows. [All groups](results/controls.csv) · [With and without seven-site designs](results/panel.csv)

## Can we see change within a configuration?

Yes, for some **measured** configurations. Group reads by the same three marks at the promoter. Compare downstream marking within each group and give that difference the weight shared by both samples. On one seven-site reporter, the control and α-amanitin samples differed by **17.7 points**. **10.6** of those points came from the shared groups. The remaining **7.1** came from the unmatched portions of the samples.

```sh
python3 -S review.py exposure
python3 -S -m footprint_atlas mixture exposure/results/example.csv
```

That example uses one replicate and one design. Matching the same three-mark patterns across both treatments **and** a zero-site reporter often left too little overlap for a supported estimate. We keep that failure visible. [What the weights mean](WITHIN.md) · [All two-sample results](results/within.csv)

## Two checks that limit the interpretation

* The sorted experiment also had control DNA with identical sequence across this segment. Subtracting its On–Off difference left an average of **+4.8 points** for the reporter. Only seven of eight matched comparisons were positive in the authors' deduplicated data. That failed the rule we had set.
* Three positions in a previously annotated interval stood out in the sorted samples. They did **not** stand out in the same direction across the other experiment's treatments. A footprint here cannot identify which protein was present.

The authors already studied dose, inhibition and regional footprint patterns. This work asks which summaries travel across the comparisons and where the data leave interpretation open. [Controls and limitations](METHODS.md#same-position-control-in-the-sorted-data) · [Related test across time](../mixtures/README.md)
