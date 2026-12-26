# Does the model know which marks occur together?

[Project status](../PROGRESS.md) · [Forecast methods](METHODS.md) · [Conditional power](POWER.md) · [All tables](results/)

**A little, on the original DNA.** The pair information in SMFNet's simulated molecules improved a strong forecast of how two marks occur together. Its average squared error fell by **0.36%**. The benefit was much less clear when we picked the five pairs where the forecasts disagreed most.

**Use separate draws to score a shortlist.** Keep a record of the positions you selected, how often another batch would choose them and how much the unmeasured parts of each molecule could change the answer.

## What the two sites tell us

![Two pairs of molecules with the same site frequencies can have both protected positions together or split. In W00 only 78 of 138 reads have both calls.](pairing.svg)

In the illustration, looking at one position at a time gives exactly the same answer on both sides. To tell the patterns apart, pick two reads that differ at **both** positions. Count how often both protected calls belong to the same read. These comparisons reuse molecules. The count of comparisons is much larger than the sample size.

We used **18,446 measured molecules** from 100 mouse DNA windows and predicted the pairing outcome from simulations of the original sequences. We trained a statistical correction on one chromosome and evaluated it on the other, then swapped. The SMFNet authors used these chromosomes for validation. We have used the same regions in earlier analyses.

| What the comparison already knew | Relative reduction in squared error from adding the direct pair | Windows improved |
| --- | ---: | ---: |
| Distance and the predicted percentage profile | 1.32% | 94 / 100 |
| Also neighboring pairs and overall protection | 1.11% | 88 / 100 |
| Same controls with a richer nonlinear model | **0.36%** | 68 / 100 |

The last comparison fell from 0.23290 to 0.23206. Feeding the raw simulated pair probability straight into the score gave slightly higher error than the first profile model. The gain depends on calibration and on what the comparison knows. [Details and checks](METHODS.md#predicting-the-pair) · [Linear fits](results/contrasts.csv) · [Nonlinear fits](results/tree_checks.csv)

## Why the network needs a coverage label

![Arcs connect five pairs in W00. The third, at positions 849 and 1014, has no reads with both calls.](nominations.svg)

The third pair looks testable from the prediction alone. The measured grid lacks position 849. No amount of reanalysis can supply its direct reading on these molecules.

In each region we chose five pairs where the two nonlinear forecasts disagreed most, with no position used twice. The version with pair information won in **51 of 100** regions. Weighting the rank by measured coverage made all 500 nominations scorable, but the richer forecast then won in **48 of 100**. The mean advantage changed sign between chromosomes for both rankings. Data at a selected pair can be noisy even if both positions are readable. [All nominations](results/links.csv) · [Two ranking rules](results/link_scores.csv) · [W00 network](W00.graphml)

## What happens if we choose again?

![Exact pairs rarely repeat among the top five. Holding the picks fixed and using a different batch to score them helps.](repeatability.svg)

We split the same 192 predictions into three batches of 64 and recalculated the forecasts at that depth. Using the first batch to choose the five pairs, there were **41 repeats in 1,000 opportunities** across the other two batches. Only 47 of 500 initial adjustments kept at least half their size in the same direction in both later batches.

The figure rotates the choice of first batch. An exact match occurred 4.5% of the time, compared with 0.24% of the available pairs covered by a typical list. There is some consistency despite the turnover. Allowing the two ends to move by 147 bases covers a large part of the available space. It can join different biological features.

We then held each list fixed. Using another 64 draws to score the same links reduced error by 0.01128. Averaging predictions from two other batches reduced it a further 0.00248. A simple midpoint between the original two forecasts was competitive. These are retrospective results on the original DNA. We cannot recommend extra inference on the strength of this comparison alone. [Fixed lists](results/repeat.csv) · [Rotations](results/selection.csv) · [Nearby sites](results/nearby.csv)

## What about a change in DNA?

![For two natural mouse DNA versions the best conditional tests have about 78%, 15.7% and 5% power depending on which features are held fixed.](power.svg)

A second public experiment has measurements for two natural DNA versions. We asked whether differences in four-site patterns followed SMFNet's specific forecast. The measurements **neither established nor ruled out** that prediction in the pooled tests.

The figure asks how often we could detect the forecast **if it were true**, conditional on the recorded totals. After accounting for changes at each site, even the best test at a 5% false-positive rate has only **15.7%** power here. Once the six pair totals are also fixed, there is exactly one compatible allocation per region and library. In this comparison there is literally no remaining choice for a test to distinguish.

The two versions can differ at several bases. The assay and restricted query also differ from the original mouse demonstration. No measurement here validates the 790 simulated edits. [What is proven and what is assumed](POWER.md)

## Open the evidence

From the repository root, Python 3.12 can display the results offline.

```sh
python3 -S review.py pairing
python3 -S review.py links W00
python3 -S review.py links W00 --pair 849 1014
python3 -S review.py links W65 --pair 851 992
python3 -S -m pairing.network all --out my_analysis/pairing
python3 -S scripts/check_pairing.py
```

In W65 the called rows favor the richer forecast in a sampling test. Allowing the missing values to vary could reverse that conclusion. [How to read the graph and terminal](METHODS.md#read-a-network) · [Reproduction](../docs/reproduce.md#paired-positions)
