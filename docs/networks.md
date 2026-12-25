# Selected SMFNet edit networks

[Project](../README.md) · [How to read a link](walkthrough.md) · [Selection and limits](../reliability/EDIT_CHECK.md)

The earlier screen selected one pair per edit based on the change in the joined share among draws with long protection at both positions. Each diagram connects that edit to its selected pair and a site where losing readings could change the direction. The site can lie outside the pair because nearby marks also determine footprint length.

**Each table gives both denominators.** The first fraction uses all draws. The second uses only draws with long protection at both positions. The last column gives the smallest number of deliberately hidden calls at the indicated site that allows a tie or reversal. A smaller number means the direction requires fewer missing calls to challenge. It does not estimate how likely that loss is.

**The sequence check asks a separate question.** Which predictions would lose their direction if readings near the edit were uncertain on both versions? The first check uses retained sites where the available labeling routes change, for example from both CpG and GpC to CpG alone. The wider check uses all sites within five bases of an edit. The diagram flags either loss of direction. The dashed line still shows a site chosen by the earlier sensitivity analysis. [What these warnings mean](../visibility/README.md#3-did-the-earlier-smfnet-screen-have-this-problem) · [Why R06 has two different site numbers](walkthrough.md#why-r06-has-two-different-site-numbers)

The 32 comparisons are exploratory. None passed the original multiple-testing correction. Positions are local to each input. Coordinates identify the measured reference region. No edited DNA was measured.

[R01](#r01) · [R03](#r03) · [R06](#r06) · [W04](#w04) · [W13](#w13) · [W14](#w14) · [W22](#w22) · [W29](#w29) · [W35](#w35) · [W40](#w40) · [W44](#w44) · [W48](#w48) · [W66](#w66) · [W91](#w91)

## R01

`chr16:91022621-91024735` · `python3 reliability/view.py network --window R01`

![Simulated edit links at R01. Counts are listed below.](networks/R01.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C917G` | 1295 / 1377 | 23/128 → 34/128 | 23/53 → 34/54 | 11 at 1307 |
| `C917T` | 667 / 800 | 24/128 → 33/128 | 24/61 → 33/58 | 11 at 687 |
| `G922T` | 667 / 800 | 24/128 → 37/128 | 24/61 → 37/62 | 13 at 687 |
| `G922A` | 667 / 724 | 30/128 → 62/128 | 30/50 → 62/71 | 16 at 596 |
| `G924A` | 1201 / 1307 | 25/128 → 20/128 | 25/32 → 20/34 | 7 at 1206 |

* **Labeling context** for `C917G` assumes unknown readings at 916 on both sequences. The direction holds.

## R03

`chr8:71456422-71458536` · `python3 reliability/view.py network --window R03`

![Simulated edit links at R03. Counts are listed below.](networks/R03.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `A1341T+C1365T` | 1200 / 1298 | 37/128 → 36/128 | 37/45 → 36/56 | 9 at 1213 |
| `A1341T+C1366A` | 1200 / 1298 | 37/128 → 38/128 | 37/45 → 38/55 | 6 at 1213 |
| `C1334T+C1365T` | 1200 / 1304 | 25/128 → 28/128 | 25/36 → 28/48 | 4 at 1213 |

* **Wider check** for `C1334T+C1365T` assumes unknown readings at 1331, 1362, 1364 on both sequences. The change can range from -35.4 to +23.9 percentage points.

## R06

`chr8:10153049-10155163` · `python3 reliability/view.py network --window R06`

![Simulated edit links at R06. Counts are listed below.](networks/R06.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `G1299T` | 1175 / 1307 | 13/128 → 11/128 | 13/33 → 11/38 | 4 at 1178 |

* **Labeling context** for `G1299T` assumes unknown readings at 1300 on both sequences. The change can range from -51.6 to +33.3 percentage points.

## W04

`chr16:17270092-17272206` · `python3 reliability/view.py network --window W04`

![Simulated edit links at W04. Counts are listed below.](networks/W04.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C1211G` | 1305 / 1399 | 36/128 → 17/128 | 36/43 → 17/59 | 30 at 1361 |
| `G1216A` | 1305 / 1399 | 36/128 → 17/128 | 36/43 → 17/57 | 30 at 1361 |
| `C1211G+G1216A` | 1305 / 1399 | 36/128 → 17/128 | 36/43 → 17/58 | 30 at 1361 |

## W13

`chr16:34118613-34120727` · `python3 reliability/view.py network --window W13`

![Simulated edit links at W13. Counts are listed below.](networks/W13.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C908G` | 1176 / 1308 | 33/128 → 24/128 | 33/44 → 24/59 | 16 at 1246 |
| `G913T` | 1123 / 1176 | 25/128 → 58/128 | 25/65 → 58/70 | 35 at 1086 |
| `C908G+G913T` | 1123 / 1176 | 25/128 → 59/128 | 25/65 → 59/72 | 35 at 1086 |

* **Labeling context** for `C908G` assumes unknown readings at 907 on both sequences. The direction holds.

* **Labeling context** for `C908G+G913T` assumes unknown readings at 907 on both sequences. The direction holds.

## W14

`chr16:34966872-34968986` · `python3 reliability/view.py network --window W14`

![Simulated edit links at W14. Counts are listed below.](networks/W14.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C778A` | 1031 / 1281 | 22/128 → 20/128 | 22/39 → 20/54 | 8 at 1055 |

## W22

`chr16:44241822-44243936` · `python3 reliability/view.py network --window W22`

![Simulated edit links at W22. Counts are listed below.](networks/W22.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C937G` | 1326 / 1492 | 46/128 → 64/128 | 46/79 → 64/80 | 18 at 1359 |
| `G942C` | 1140 / 1228 | 34/128 → 55/128 | 34/83 → 55/74 | 25 at 1145 |
| `G942C+C937G` | 1140 / 1228 | 34/128 → 56/128 | 34/83 → 56/73 | 27 at 1145 |

* **Labeling context** for `C937G` assumes unknown readings at 936 on both sequences. The direction holds.

* **Labeling context** for `G942C+C937G` assumes unknown readings at 936 on both sequences. The direction holds.

## W29

`chr16:59400327-59402441` · `python3 reliability/view.py network --window W29`

![Simulated edit links at W29. Counts are listed below.](networks/W29.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C918G` | 522 / 646 | 42/128 → 26/128 | 42/43 → 26/44 | 17 at 601 |
| `C918G+G923T` | 522 / 646 | 42/128 → 25/128 | 42/43 → 25/43 | 17 at 601 |
| `G923T` | 522 / 646 | 42/128 → 26/128 | 42/43 → 26/41 | 15 at 544 |

## W35

`chr16:78357150-78359264` · `python3 reliability/view.py network --window W35`

![Simulated edit links at W35. Counts are listed below.](networks/W35.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `G782C` | 522 / 677 | 30/128 → 21/128 | 30/46 → 21/51 | 12 at 592 |

## W40

`chr8:105595677-105597791` · `python3 reliability/view.py network --window W40`

![Simulated edit links at W40. Counts are listed below.](networks/W40.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `G1243A` | 1350 / 1440 | 46/128 → 31/128 | 46/61 → 31/61 | 15 at 1410 |

## W44

`chr8:107647189-107649303` · `python3 reliability/view.py network --window W44`

![Simulated edit links at W44. Counts are listed below.](networks/W44.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C908A` | 968 / 1079 | 17/128 → 16/128 | 17/38 → 16/55 | 6 at 981 |
| `G913A` | 968 / 1079 | 17/128 → 17/128 | 17/38 → 17/55 | 6 at 981 |
| `G913A+C908A` | 968 / 1079 | 17/128 → 16/128 | 17/38 → 16/57 | 7 at 981 |

* **Wider check** for `C908A` assumes unknown readings at 911 on both sequences. The change can range from -44.8 to +5.3 percentage points.

* **Wider check** for `G913A` assumes unknown readings at 911 on both sequences. The change can range from -43.0 to +6.8 percentage points.

* **Wider check** for `G913A+C908A` assumes unknown readings at 911 on both sequences. The change can range from -45.8 to +5.3 percentage points.

## W48

`chr8:11418623-11420737` · `python3 reliability/view.py network --window W48`

![Simulated edit links at W48. Counts are listed below.](networks/W48.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C1202T` | 1016 / 1106 | 52/128 → 32/128 | 52/54 → 32/51 | 31 at 1019 |
| `G1207C` | 1016 / 1106 | 52/128 → 36/128 | 52/54 → 36/54 | 27 at 1019 |
| `G1207C+C1202T` | 1016 / 1129 | 33/128 → 28/128 | 33/39 → 28/68 | 25 at 1019 |

## W66

`chr8:18953151-18955265` · `python3 reliability/view.py network --window W66`

![Simulated edit links at W66. Counts are listed below.](networks/W66.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C916T` | 561 / 648 | 51/128 → 28/128 | 51/55 → 28/44 | 14 at 550 |

## W91

`chr8:84578966-84581080` · `python3 reliability/view.py network --window W91`

![Simulated edit links at W91. Counts are listed below.](networks/W91.svg)

| Edit | Readout pair | Joined / all, original → edited | Joined / both long, original → edited | Calls hidden at site |
| --- | --- | --- | --- | --- |
| `C820T` | 608 / 745 | 30/128 → 25/128 | 30/32 → 25/47 | 13 at 638 |

[Selected results](../reliability/results/edit_links.csv) · [All pair summaries](../reliability/exports/summary.csv) · [Missing readings](../reliability/SITE_LOSS.md)
