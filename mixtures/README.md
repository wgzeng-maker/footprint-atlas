# Can the binding pattern explain the promoter?

[Project](../README.md) · [Research decisions](../PROGRESS.md) · [Methods and assumptions](METHODS.md) · [All results](results) · [Reproduce](../docs/reproduce.md#reporter-studies)

**Keeping every called binding site still left something out.** In one synthetic reporter the promoter label told us more about when the sample was collected than all seven transcription factor (TF) calls together. The result depends on how a footprint is interpreted. A direct check with a few chemical marks gave a weaker answer.

## A way to see what is missing

[Doughty and colleagues](https://doi.org/10.1038/s41586-024-08219-w) measured individual DNA molecules in human K562 cells at several times after inducing binding. They used the chemical pattern to infer which TF sites looked occupied and whether the promoter looked active. The paper already reports a delay between binding and promoter activation.

Imagine flipping a coin to choose the 2-hour or 48-hour sample and drawing one molecule. You want to guess which time it came from.

* With seven TF sites there are **128** possible binding patterns. We give each pattern the best answer for the recorded frequencies. Even an arbitrarily complex classifier that sees only that pattern cannot score higher on those tables.
* With the promoter label, simply guess 48 hours if active and 2 hours otherwise.

![Timing accuracy on one seven-site construct. The inferred promoter beats the best TF lookup in both replicates. With a direct chemical summary, the two scores are much closer and the promoter trails.](time.svg)

**Why does that matter?** Suppose each binding pattern had a fixed probability of an active promoter. If you knew the pattern, you could use that probability to imitate the promoter's guess. The best possible guess from the pattern must then do at least as well. In the top comparison it does worse. Even giving each of the 128 patterns its own rule cannot explain the change in the two promoter fractions exactly.

The bottom comparison asks a different question. It uses marks directly at three promoter positions and two positions per motif. It keeps reads with all 17 calls. The promoter marks changed substantially, yet they lost their lead over the motif-edge patterns. More positions, different classification rules and which reads qualify all matter. The experiment does **not** establish a hidden regulator, biological memory or a particular transition.

## How far does the result travel?

The example above was chosen after seeing results. We also fixed a comparison in replicate 1 and applied it to replicate 2 across all 12 designs with five to eight sites in three DNA backgrounds. Each design was allowed its own rule and could change that rule between replicates. Only variation with sample time within a replicate was forbidden.

| Information retained for each molecule | Minimum error we can establish in replicate 2 | Also positive in both shorter control series? |
| --- | ---: | --- |
| How many TF sites look occupied | 4.40 points | Yes |
| Exactly which sites look occupied | **2.71 points** | Yes |
| Which sites look occupied and which appear blocked by nucleosomes | 1.30 points | No |

These are **lower bounds** on the average, over designs, of the worst error at any of seven times. They use the empirical fractions. A smaller bound leaves more explanations open. It does not tell us how much a particular feature explains. Removing background 1 reduced the TF pattern result to **1.07 points**. A comparison across doses at a common harvest time gave no positive transferred bound. There were only two biological replicates. [Replicate results](results/response_means.csv) · [Sensitivity](results/sensitivity.csv) · [Direct marks](results/time_decision.csv)

## How annotation changes the story

Two occupied sites often look like neighbors. This is easy to overinterpret. If a nucleosome blocks a stretch of DNA, even randomly placed factors can end up close to each other.

![A six-site example. Random placement amongst the inferred available sites brings expected adjacency much closer to the observed values.](spacing.svg)

Across 12 designs at 8 hours, random placement among sites left available by the nucleosome calls reproduced **93% and 90%** of the excess neighboring pairs in the two replicates. A more permissive rule for overlap reduced that to **78% and 77%**. Both sets of labels were assigned by the same software. We cannot separate physical exclusion from a restriction built into that software. [All designs](results/available.csv) · [Control using separate chemical positions](METHODS.md#neighboring-marks-without-the-tf-caller)

## Why a peak alone is ambiguous

A separate check asked if only the proportions of two fixed populations of patterns had changed. A third sample sometimes contained more partially bound molecules than either endpoint. For one eight-site reporter the **count** alone was enough to rule out a mixture of the other two samples, whichever sample we put in the middle.

![The one-to-three group increases then decreases. Independent binding also generates this peak but predicts too many molecules in it.](counts.svg)

An ordinary rise in the probability of binding at independent sites can also create a peak. It predicts the size poorly here. The peak cannot tell us how many real states exist or which molecules passed through them. [Test and alternatives](METHODS.md#two-fixed-populations)

## Run locally

From the repository root, with Python 3.12 or later, the first three commands only read saved results or integer counts.

```sh
python3 -S review.py time
python3 -S review.py spacing
python3 -S scripts/check_mixtures.py
```

To test other data, the [response command](../footprint_atlas/USAGE.md#test-a-fixed-response-across-samples) accepts one row per sample and one count per observed pattern. The [companion study](../exposure/README.md) shows how to compare marks within the same pattern. These are public reporter analyses. They do not validate any predicted DNA edit.
