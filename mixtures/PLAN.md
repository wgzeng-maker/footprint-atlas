# Could two fixed distributions of molecular patterns explain the samples?

This is a retrospective test after inspecting the [time course](../activation/README.md) and [sorted reporter](../exposure/SPIKE.md). We know many of the marginal contrasts in both replicates. We have yet to search for the three-sample violations below. This plan defines the choices before that search.

## Model and scope

Allow two arbitrary probability distributions over observed single-molecule configurations for one reporter sequence. Any dependencies between positions are allowed within each distribution. Their relative abundance can vary freely across samples. Within one biological replicate the two underlying distributions must be fixed. They can differ across replicates and designs. Under this model all the samples fall on a single line segment. For any three samples one of them must be a mixture of the other two. A repeated deviation can motivate looking for a missing regulatory or measurement process. Even a perfect rejection would not count physical states or identify transitions.

This is a test of a reduction one might use to describe the data. Neither paper requires its binding or expression model to imply this two-distribution restriction.

## Inputs

* **Expression sorts.** Eight samples per biological replicate, four doses with On and Off groups. Use the same 14 positions measured on the reporter and spike-in. Include every complete 14-position pattern in the authors' deduplicated matrices. Check the same choices on their full matrices. Also compare the independent read processing rules when available.
* **Time course.** The 5–8 motif variants in three DNA backgrounds, analyzed one design at a time. Use [Doughty Table 4 frequencies](../activation/panel.csv) of the inferred TF configurations at 1, 10, 30, 120, 480, 1,440 and 2,880 minutes. There is no positive binding outcome on a zero-site construct with this annotation. No equivalent technical subtraction is possible here.

## Selection

Use biological replicate 1 for selection. For each representation, select **one** design and triple of samples with the largest violation over that series. Do not average different reporters into a single trajectory. Break ties by the order of designs and samples. Repeat the analysis in reverse as a check. Only 1 to 2 is the main direction.

* Use the best linear combination of the individual binary positions with absolute coefficients summing to at most one. This includes each individual site. A constant may be added so the read score lies between zero and one.
* Use a histogram of the total number of marked or bound positions.
* Use the entire pattern histogram, including all observed combinations.
* For the expression sorts also keep three coarse indicators. Mark the downstream, core and other four positions as high if at least half of their positions have a mark. Compare the three individual frequencies with the eight-bin joint histogram.

For each of the three possible middle samples, find a bounded read score giving it the greatest advantage over **both** others. The summary for the triple is the smallest of the three advantages. A positive value rules out each possible middle in the empirical distributions. Measure the frozen scores on the other replicate, with their original orientations and sample labels. No refitting signs, choosing another time, or substituting an unseen pattern's observed outcome.

## What would be convincing?

Require every one of the six held differences to be above two percentage points in the original comparison. For expression sorts require this condition in both counting modes and after subtracting the same score contrast on the paired control. A subtraction assumes a common additive effect. Retain the unadjusted results as well. Check the selected triple on the original paired reads separately. A processing-sensitive result stays exploratory.

For a read-sampling check, use a conservative one-sided Hoeffding penalty for each held difference. Split a total error budget of 0.05 over all 18 main TF differences and the 120 expression differences (five representations, two modes, raw and adjusted, six differences). Require the penalized minimum above zero separately. The calculation assumes independent reads within and between samples and fixed score selection independent of the held data. These are idealizations. Duplicate removal, shared culture, prior analyses, classification errors and systematic sample differences limit their interpretation. This is not a biological confidence interval or a confirmatory significance test.

For any apparent advantage of joint information, compute the best description using just the marginal frequencies on that **same** held triple, even allowing it to optimize on the held data. Require the frozen joint margin to exceed it by at least two percentage points before emphasizing an extra benefit. These thresholds are choices made here. Failure is inconclusive about more subtle effects.

No new SMFNet inference and no fitted kinetic model enter this test.
