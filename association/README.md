# Do predicted changes in pairing hold up?

[Project home](../README.md) · [Review the data](#try-it-offline) · [How we checked](METHODS.md) · [Results](results) · [Reproduce](../docs/reproduce.md#changes-in-pairing)

**Use the network to inspect a prediction. Keep the short list provisional.** Changing one letter can reproducibly change how marks pair up inside SMFNet. The links that look most dramatic on a small sample often shrink or reverse on another sample. We have no experimental measurements of these edits.

## Read one network

Take two molecules that differ at both marked positions. Are the two protected marks on the same molecule or split between them? [See the two possibilities](../pairing/pairing.svg). For each DNA version we estimate the fraction together. A negative change means the model puts the two protected marks on separate molecules more often among such comparisons.

![At W13, two links after the same edit show different degrees of repeatability. Link 2 drops and then rises. Link 5 drops in both checks.](example.svg)

The arcs span the model's central 1,024 bases. Tick marks are the 60 eligible positions retained after excluding sites within five bases of the edit. Of 1,770 possible pairs, 1,582 are at least 50 bases apart. We chose five of those for display using the first 64 model draws per sequence. We kept the same five for both checks.

* **Link 2** looked striking initially. The next batches gave a 36-point drop and a 40-point rise. The sign is uncertain.
* **Link 5** fell by 27 and 41 points on those same checks. It deserves a closer look within the model.
* For link 5, only **76 of 117** measured original molecules have both calls. Among informative comparisons, 52.9% put both protected marks together. Filling the missing calls in different ways permits **11.4% to 88.4%**. This range addresses missing calls only. It says nothing about how edited DNA would behave in cells.

The [ordinary edit map](../docs/windows/W13.svg) asks a different question, about protection on opposite sides of the edited region. These arcs describe co-occurrence, with no direction of time or assumed protein identity.

## Look across many edits

![Choosing a single pair per edit yielded a weighted 19.3 point early change and a 2.3 point change on later predictions. Only 317 of 1,512 highlighted links moved in the original direction twice.](selection.svg)

Across 303 substitutions in 100 regions, we estimated a repeatable **2.22 percentage point** change in pairing on a weighted root mean square scale. The first batch alone predicted the sizes so poorly that **assuming no change beat the raw forecast in all 100 regions**. A fitted adjustment helped on average, mostly in a few regions with strong CTCF matches. It lost on average when applied to a separate set of nine regions with extra predictions. [Forecast checks and limitations](METHODS.md#can-we-predict-the-change)

## Would a motif score find the same thing?

![In the comparison with the identical letter change upstream, five regions account for 96 percent of the net effect.](concentration.svg)

For each of 61 regions we compared a CTCF motif edit with the **same letter change** at another position upstream. We used identical readout positions across all three sequences. The motif edit produced the larger estimated change in 42 regions. Excluding the closest 50 bases around both mutations still gave a positive average. The overall size depends heavily on a handful of regions. The comparison in a second panel of motif pairs was inconclusive.

We also found a selection problem. Across 164 distinct motif placements, **64** lost every substitution tied for the largest drop in motif score when we required an unchanged assay grid. We verified which edits the rule excluded. Their effects on real molecules are unknown. [Design audit](METHODS.md#which-mutations-could-we-compare)

## What should we spend compute on?

![One candidate per region retained about 71 percent of estimated signal using either individual sites or pairs. A motif score alone kept about 69 percent and random choice about 37 percent.](budget.svg)

**Start with a simple screen and audit what it leaves out.** On this panel, the 64-draw site screen selected 100 edits and retained 71% of the estimated pairing signal. Keeping the largest average pair change offered no clear gain. A motif score alone came close and a 16-draw pilot cost much less. We have too little evidence to promise comparable performance elsewhere. In a harder test with 37 to 57 substitutions per region, a single region carried most of the result.

The percentages are shares of an estimated model signal. They are **not** fractions of binding events detected. The [budget comparison](METHODS.md#which-screen-is-worth-using) shows why we would hold a bigger inference run.

## Try it offline

From a checkout, these commands need only Python 3.12.

```sh
python3 -S review.py association
python3 -S review.py association W13-G913T
python3 -S review.py association W13-G913T --pair 604 1261
python3 -S review.py association R01
```

The specific pair command recounts any retained pair from the packed predictions and recorded original calls. All 790 edits are available. For custom data and export, install [Footprint Atlas](../footprint_atlas/USAGE.md#check-changes-in-pairing).

```sh
footprint-atlas association --archive --window W13 --out my_analysis/W13
footprint-atlas show my_analysis/W13 W13-G913T --pair 837 939
footprint-atlas verify my_analysis/W13
```

**How this extends the earlier work.** The SMFNet team developed the model, sequence perturbations and footprint analysis. We use their predictions to test what a limited sample can support. We separate changes in the odds of pairing from ordinary agreement, test links on different draws, trace coverage back to original molecules and compare equal-size shortlists. We make no priority claim for these statistical tools. [Attribution](../NOTICE.md) · [Upstream overlap](../reliability/PRIOR.md) · [Original DNA benchmark](../pairing/README.md)
