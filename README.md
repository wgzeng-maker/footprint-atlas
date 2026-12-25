# Footprint Atlas

**When one DNA letter changes, which protection patterns become more common on individual molecules? What changes inside those patterns?**

Footprint Atlas screens simulated DNA edits and draws networks connecting each DNA version to the patterns found on it. It also checks what the experiment could actually measure. Use it to review candidates, inspect the underlying counts and see when a conclusion depends on how you grouped the molecules.

**Research prototype** · [Current results and decisions](PROGRESS.md) · [Browse 110 windows](docs/windows.md) · [Screen your predictions](variants/USAGE.md) · [Reproduce](docs/reproduce.md) · [Credits](NOTICE.md)

**[Latest result · What can averages hide?](hidden/README.md)** In one simulated edit the average over 60 sites barely moved, yet protection at one site rose by 58.6 percentage points. We searched all 790 edits for a harder case, where every site stayed nearly unchanged but a pair behaved differently. [See what repeated and what we could have missed](hidden/RESULTS.md).

## Read one prediction

![A simulated edit increases the high/high group from 27 to 92 of 128 draws while outside protection in that group stays near 73 percent.](docs/edit-R01-G922T.svg)

Read the bottom row. The model predicts high protection on **both** sides in 27 of 128 original draws and 92 of 128 edited draws. In that group, average protection farther away stays near 73%. A group can become much more common while changing little inside.

The branches describe group frequencies. The diagram cannot tell us how one molecule moved between groups, which protein protected it or what would happen in an experiment. [See how the size of this prediction changes with the site filter](variants/README.md#does-the-choice-of-positions-matter).

**[Compare all 50 edits in this window](docs/windows/R01.svg)** · [Start with a smaller example](docs/windows.md) · [Download the R01 network](docs/windows/R01.graphml)

## Try it in a terminal

Run from the project root. These views work offline with Python 3.12 alone.

```sh
python3 -S review.py
python3 -S review.py hidden W13-G913T
python3 -S review.py window W13
python3 -S review.py edit R01-G922T
python3 -S review.py pattern 1-30
```

These commands print the project summary, the W13 pair counts, a four-edit comparison, the simulated edit above and [an example measured in human cells](fiber/README.md#read-a-measured-map).

## Where the evidence stands

| Question | Result |
| --- | --- |
| [Can we prioritize with fewer draws?](hidden/README.md#what-to-do-with-the-software) | The first 64 draws let us keep 287 of 790 edits and capture 117 of 118 later pair flags using the largest site change. Ranking by mean absolute change kept all 118. Only 22 of 44 checked further repeated the same shift at extra depth. |
| [Can we screen many edits?](variants/README.md) | Of 790 simulated mouse edits, 719 had enough positions for the default map. We marked 71 unresolved. Ranking by changes in site averages was a useful first pass. |
| [How much detail should we keep?](fiber/README.md#what-the-labels-discard) | In 5,274 human molecules and then 4,818 more from the same study, preserving the actual percentages alongside high/low labels slightly improved predictions farther along the molecule. [Transfer to mouse DNA](transfer/README.md) was mixed. |
| [Does the model predict differences between DNA versions?](fiber/README.md#what-smfnet-contributed) | For natural human variants, we found no clear improvement from giving SMFNet the exact DNA version versus a shared forecast in a masked-read test. The simulated mouse edits still have no matched experimental validation. |
| [Can a filter hide real evidence?](visibility/README.md) | Keeping only shared positions would hide an accessible mark on **29 of 417** eligible fragments from a separate hybrid mouse study. |

## Use the software

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r reliability/requirements.txt
python3 variants/scan.py --demo --maps all --out my_analysis/test
python3 -S review.py edit test-reverse --results my_analysis/test
make check
```

The demo has a known answer. Every site average stays the same while the pattern inside each group reverses. Try the [64-draw first pass and pair network exporter](hidden/USAGE.md) or the [batch scanner](variants/USAGE.md) on your own predictions. The [measured-read scanner](reliability/USAGE.md) and [two-library comparison](replication/USAGE.md) accept experimental calls. No GPU is needed for these workflows.

## How can a DNA change hide a measurement?

Single-molecule footprinting uses an enzyme to label accessible DNA at specific sequence patterns. A sequence change can remove one of those patterns. When comparing two versions, an analyst might keep only positions that both versions share. That can discard a useful reading from one version.

Consider a real mouse molecule. The enzyme marked the C at position **755** as accessible. The G next to it makes that C readable. If the G changed to A (`GCT` → `ACT`), the C would stay in place but lose its labeling site. A filter that kept only shared sites would then drop 755 from the original molecule.

We chose 755 because it was the only accessible mark separating two long protected stretches on this read. We tested the filter on a **copy of the original read**. The change to A is hypothetical.

![Only the first row is the recorded mouse molecule. Removing position 755 makes the software join two stretches. Retaining its position with an unknown value allows either answer.](docs/one-reading.svg)

The first row is the measurement. The other two are tests. The software joins the stretches if we delete the position entirely. Keeping the position with a question mark preserves the uncertainty. **We keep the original reading in the analysis.** The batch scanner marks mismatched grids unresolved. Only the older [pair scanner](whole/INPUT.md) offers an explicit `--project` option. [How we chose 755](docs/walkthrough.md#one-measurement-can-support-many-links)

<details>
<summary>Earlier studies of measurement limits and pair networks</summary>

Across **1,799** mouse regions with **258,523** distinct read IDs, **13,501 of 51,496** fully observed breaks between long protected stretches (**26.2%**) depended on a single accessible mark. The mark can be correct. This percentage measures reliance on one observation.

The [original network gallery](docs/networks.md) displays 32 selected simulated edits in 14 windows. We checked all **80,968** pair comparisons for those edits. None of the 32 selected links passed the original correction for multiple testing. The [walkthrough](docs/walkthrough.md) explains why counting a different subset of molecules can reverse a result. The [hybrid mouse study](replication/README.md) shows how much can be learned from the six pairs among four positions.

</details>

## What this project adds

The [SMFNet team](https://github.com/kundajelab/SMFNet) developed the model, sequence perturbation analyses and [footprint classification functions](support/vendor/call_states.py). Footprint Atlas adds a way to trace a network back to individual observations, track the effect of measurement gaps, compare alternative group definitions and test how much predictive information those summaries preserve. The results are exploratory.

[Prior work](reliability/PRIOR.md) · [Measurement audit](visibility/README.md) · [Study report](reliability/REPORT.md) · [Data and attribution](NOTICE.md)

An independent computational biology project by [@wgzeng-maker](https://github.com/wgzeng-maker).
