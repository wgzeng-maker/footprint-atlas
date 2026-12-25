# Browse the mutation screen

[Project](../README.md) · [Why the settings matter](../variants/README.md) · [Export new maps](../variants/USAGE.md) · [Earlier pair diagrams](networks.md)

Open a window to compare all its simulated edits with the same original. Start with **[W13](windows/W13.svg)** for four edits or **[R01](windows/R01.svg)** for fifty. All entries come from SMFNet predictions. No edited sequences were measured.

![One row per simulated edit in W13. The four left columns show changes in the fractions of draws and the four right columns show changes in outside protection.](windows/W13.svg)

**Read across a row.** On the left, each number is the change in how common that left/right pattern is. On the right, ask how much protection changed farther away inside that group. A dash means fewer than five draws in the group on one or both DNA versions. The same draw contributes to one group per comparison.

In W13, C908G and G913T each raise the high/high fraction from 43 of 128 draws to about 100 of 128. Their double substitution gives 103 of 128. Adding the two individual increases to the original would exceed 100%. This comparison alone cannot distinguish a biological interaction from the limits of the percentage scale or the model.

### Use the tables

* **Window** opens the default chart. **Graph** links to a GraphML file containing the counts, proportions and supported outside means and standard deviations. Each version connects to its groups. Each graph represents the original once, regardless of how many edits were compared.
* **Sites** counts retained positions out of all predicted positions. **Default** and **All sites** give the number of supported edits with the five-base buffer and with no buffer. An unresolved edit stays in the index even if it has no edges.
* **First choice** is the single substitution selected using site averages in the first 64 draws. Each chart shows the next 128 draws. A choice is a lead for review. No threshold for biological activity was used.

```sh
python3 -S review.py window W13
python3 -S review.py edit W13-C908G
python3 -S review.py window W13 --results variants/results/full
```

[R windows](#r-windows) · [W windows](#w-windows)

## R windows

| Window | Edits | Sites | Default | All sites | First choice | Graph |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| [R00](windows/R00.svg) | 42 | 44/46 | 42 | 42 | T681C | [GraphML](windows/R00.graphml) |
| [R01](windows/R01.svg) | 50 | 48/53 | 50 | 50 | G922T | [GraphML](windows/R01.graphml) |
| [R02](windows/R02.svg) | 61 | 73/75 | 61 | 61 | C1396A | [GraphML](windows/R02.graphml) |
| [R03](windows/R03.svg) | 50 | 107/111 | 50 | 50 | C1365A | [GraphML](windows/R03.graphml) |
| [R04](windows/R04.svg) | 41 | 136/140 | 41 | 41 | T1107G | [GraphML](windows/R04.graphml) |
| [R05](windows/R05.svg) | 46 | 62/67 | 46 | 46 | C1021A | [GraphML](windows/R05.graphml) |
| [R06](windows/R06.svg) | 43 | 112/116 | 43 | 43 | G1304T | [GraphML](windows/R06.graphml) |
| [R07](windows/R07.svg) | 46 | 80/83 | 46 | 46 | C854T | [GraphML](windows/R07.graphml) |
| [R08](windows/R08.svg) | 59 | 44/46 | 0 | 59 | Unresolved | [GraphML](windows/R08.graphml) |
| [R09](windows/R09.svg) | 41 | 66/69 | 41 | 41 | G1183A | [GraphML](windows/R09.graphml) |

## W windows

| Window | Edits | Sites | Default | All sites | First choice | Graph |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| [W00](windows/W00.svg) | 2 | 63/65 | 2 | 2 | C724G | [GraphML](windows/W00.graphml) |
| [W01](windows/W01.svg) | 2 | 58/60 | 2 | 2 | C1156T | [GraphML](windows/W01.graphml) |
| [W02](windows/W02.svg) | 3 | 99/103 | 3 | 3 | T1185G | [GraphML](windows/W02.graphml) |
| [W03](windows/W03.svg) | 2 | 53/54 | 2 | 2 | G745C | [GraphML](windows/W03.graphml) |
| [W04](windows/W04.svg) | 4 | 77/81 | 4 | 4 | C1211G | [GraphML](windows/W04.graphml) |
| [W05](windows/W05.svg) | 5 | 78/80 | 5 | 5 | A762T | [GraphML](windows/W05.graphml) |
| [W06](windows/W06.svg) | 2 | 59/60 | 2 | 2 | G1398C | [GraphML](windows/W06.graphml) |
| [W07](windows/W07.svg) | 5 | 77/81 | 5 | 5 | G1140C | [GraphML](windows/W07.graphml) |
| [W08](windows/W08.svg) | 2 | 63/64 | 2 | 2 | G1009C | [GraphML](windows/W08.graphml) |
| [W09](windows/W09.svg) | 2 | 66/67 | 2 | 2 | C697G | [GraphML](windows/W09.graphml) |
| [W10](windows/W10.svg) | 2 | 79/79 | 2 | 2 | G1253C | [GraphML](windows/W10.graphml) |
| [W11](windows/W11.svg) | 3 | 57/58 | 3 | 3 | T1405G | [GraphML](windows/W11.graphml) |
| [W12](windows/W12.svg) | 2 | 73/75 | 0 | 0 | Unresolved | [GraphML](windows/W12.graphml) |
| [W13](windows/W13.svg) | 4 | 59/61 | 4 | 4 | C908G | [GraphML](windows/W13.graphml) |
| [W14](windows/W14.svg) | 5 | 70/74 | 5 | 5 | C778A | [GraphML](windows/W14.graphml) |
| [W15](windows/W15.svg) | 2 | 60/63 | 2 | 2 | G711A | [GraphML](windows/W15.graphml) |
| [W16](windows/W16.svg) | 4 | 48/51 | 4 | 4 | G921A | [GraphML](windows/W16.graphml) |
| [W17](windows/W17.svg) | 2 | 108/112 | 2 | 2 | C924G | [GraphML](windows/W17.graphml) |
| [W18](windows/W18.svg) | 2 | 81/82 | 2 | 2 | C768G | [GraphML](windows/W18.graphml) |
| [W19](windows/W19.svg) | 5 | 48/53 | 5 | 5 | C816T | [GraphML](windows/W19.graphml) |
| [W20](windows/W20.svg) | 2 | 56/56 | 2 | 2 | G1398C | [GraphML](windows/W20.graphml) |
| [W21](windows/W21.svg) | 2 | 58/59 | 2 | 2 | G834C | [GraphML](windows/W21.graphml) |
| [W22](windows/W22.svg) | 4 | 33/34 | 0 | 0 | Unresolved | [GraphML](windows/W22.graphml) |
| [W23](windows/W23.svg) | 3 | 114/119 | 3 | 3 | A738C | [GraphML](windows/W23.graphml) |
| [W24](windows/W24.svg) | 5 | 55/60 | 5 | 5 | G572T | [GraphML](windows/W24.graphml) |
| [W25](windows/W25.svg) | 3 | 92/98 | 3 | 3 | C799A | [GraphML](windows/W25.graphml) |
| [W26](windows/W26.svg) | 3 | 47/50 | 0 | 3 | Unresolved | [GraphML](windows/W26.graphml) |
| [W27](windows/W27.svg) | 2 | 175/178 | 2 | 2 | C747G | [GraphML](windows/W27.graphml) |
| [W28](windows/W28.svg) | 2 | 38/38 | 2 | 2 | G1039C | [GraphML](windows/W28.graphml) |
| [W29](windows/W29.svg) | 4 | 50/52 | 4 | 4 | G923T | [GraphML](windows/W29.graphml) |
| [W30](windows/W30.svg) | 2 | 57/58 | 2 | 2 | G772C | [GraphML](windows/W30.graphml) |
| [W31](windows/W31.svg) | 3 | 67/69 | 3 | 3 | T667G | [GraphML](windows/W31.graphml) |
| [W32](windows/W32.svg) | 5 | 70/74 | 5 | 5 | C1181G | [GraphML](windows/W32.graphml) |
| [W33](windows/W33.svg) | 3 | 64/66 | 3 | 3 | A939T | [GraphML](windows/W33.graphml) |
| [W34](windows/W34.svg) | 2 | 58/60 | 2 | 2 | G1069C | [GraphML](windows/W34.graphml) |
| [W35](windows/W35.svg) | 2 | 56/57 | 2 | 2 | G782C | [GraphML](windows/W35.graphml) |
| [W36](windows/W36.svg) | 5 | 151/159 | 5 | 5 | G1122C | [GraphML](windows/W36.graphml) |
| [W37](windows/W37.svg) | 2 | 78/79 | 2 | 2 | C1174G | [GraphML](windows/W37.graphml) |
| [W38](windows/W38.svg) | 2 | 185/188 | 2 | 2 | G959C | [GraphML](windows/W38.graphml) |
| [W39](windows/W39.svg) | 5 | 60/65 | 5 | 5 | A848G | [GraphML](windows/W39.graphml) |
| [W40](windows/W40.svg) | 2 | 67/67 | 2 | 2 | G1243A | [GraphML](windows/W40.graphml) |
| [W41](windows/W41.svg) | 2 | 67/67 | 2 | 2 | C1043T | [GraphML](windows/W41.graphml) |
| [W42](windows/W42.svg) | 5 | 63/67 | 5 | 5 | C1443G | [GraphML](windows/W42.graphml) |
| [W43](windows/W43.svg) | 5 | 65/67 | 5 | 5 | A817G | [GraphML](windows/W43.graphml) |
| [W44](windows/W44.svg) | 4 | 69/71 | 4 | 4 | G913A | [GraphML](windows/W44.graphml) |
| [W45](windows/W45.svg) | 3 | 78/82 | 3 | 3 | T1164G | [GraphML](windows/W45.graphml) |
| [W46](windows/W46.svg) | 5 | 64/68 | 5 | 5 | C1003G | [GraphML](windows/W46.graphml) |
| [W47](windows/W47.svg) | 5 | 66/73 | 5 | 5 | G1320A | [GraphML](windows/W47.graphml) |
| [W48](windows/W48.svg) | 4 | 72/74 | 4 | 4 | C1202T | [GraphML](windows/W48.graphml) |
| [W49](windows/W49.svg) | 3 | 167/175 | 3 | 3 | C1081T | [GraphML](windows/W49.graphml) |
| [W50](windows/W50.svg) | 5 | 73/82 | 5 | 5 | C1069T | [GraphML](windows/W50.graphml) |
| [W51](windows/W51.svg) | 3 | 75/80 | 3 | 3 | T1241G | [GraphML](windows/W51.graphml) |
| [W52](windows/W52.svg) | 2 | 74/76 | 2 | 2 | C941T | [GraphML](windows/W52.graphml) |
| [W53](windows/W53.svg) | 5 | 86/91 | 5 | 5 | C568A | [GraphML](windows/W53.graphml) |
| [W54](windows/W54.svg) | 5 | 99/105 | 5 | 5 | G821A | [GraphML](windows/W54.graphml) |
| [W55](windows/W55.svg) | 2 | 113/114 | 2 | 2 | C986G | [GraphML](windows/W55.graphml) |
| [W56](windows/W56.svg) | 2 | 77/79 | 2 | 2 | G1283C | [GraphML](windows/W56.graphml) |
| [W57](windows/W57.svg) | 2 | 71/71 | 2 | 2 | G784C | [GraphML](windows/W57.graphml) |
| [W58](windows/W58.svg) | 2 | 71/71 | 2 | 2 | C750T | [GraphML](windows/W58.graphml) |
| [W59](windows/W59.svg) | 2 | 99/104 | 2 | 2 | C987G | [GraphML](windows/W59.graphml) |
| [W60](windows/W60.svg) | 3 | 205/216 | 3 | 3 | C899A | [GraphML](windows/W60.graphml) |
| [W61](windows/W61.svg) | 2 | 98/99 | 2 | 2 | G1375A | [GraphML](windows/W61.graphml) |
| [W62](windows/W62.svg) | 5 | 62/66 | 5 | 5 | T1086G | [GraphML](windows/W62.graphml) |
| [W63](windows/W63.svg) | 2 | 97/98 | 2 | 2 | C882G | [GraphML](windows/W63.graphml) |
| [W64](windows/W64.svg) | 5 | 106/108 | 5 | 5 | T988C | [GraphML](windows/W64.graphml) |
| [W65](windows/W65.svg) | 3 | 59/60 | 3 | 3 | A1273G | [GraphML](windows/W65.graphml) |
| [W66](windows/W66.svg) | 2 | 69/70 | 2 | 2 | C916T | [GraphML](windows/W66.graphml) |
| [W67](windows/W67.svg) | 5 | 90/95 | 5 | 5 | C1236G | [GraphML](windows/W67.graphml) |
| [W68](windows/W68.svg) | 3 | 52/54 | 3 | 3 | G1011C | [GraphML](windows/W68.graphml) |
| [W69](windows/W69.svg) | 3 | 51/53 | 3 | 3 | A1114C | [GraphML](windows/W69.graphml) |
| [W70](windows/W70.svg) | 3 | 57/59 | 3 | 3 | C1390T | [GraphML](windows/W70.graphml) |
| [W71](windows/W71.svg) | 2 | 178/181 | 2 | 2 | C1031T | [GraphML](windows/W71.graphml) |
| [W72](windows/W72.svg) | 2 | 81/82 | 2 | 2 | G1007C | [GraphML](windows/W72.graphml) |
| [W73](windows/W73.svg) | 3 | 58/60 | 3 | 3 | A1031G | [GraphML](windows/W73.graphml) |
| [W74](windows/W74.svg) | 2 | 85/86 | 2 | 2 | C628T | [GraphML](windows/W74.graphml) |
| [W75](windows/W75.svg) | 3 | 47/49 | 3 | 3 | A898C | [GraphML](windows/W75.graphml) |
| [W76](windows/W76.svg) | 3 | 88/91 | 3 | 3 | T943G | [GraphML](windows/W76.graphml) |
| [W77](windows/W77.svg) | 3 | 128/138 | 3 | 3 | G1201T | [GraphML](windows/W77.graphml) |
| [W78](windows/W78.svg) | 3 | 106/109 | 3 | 3 | T622G | [GraphML](windows/W78.graphml) |
| [W79](windows/W79.svg) | 3 | 96/98 | 3 | 3 | G857T | [GraphML](windows/W79.graphml) |
| [W80](windows/W80.svg) | 5 | 73/74 | 5 | 5 | G1391C | [GraphML](windows/W80.graphml) |
| [W81](windows/W81.svg) | 5 | 49/53 | 5 | 5 | T1082G | [GraphML](windows/W81.graphml) |
| [W82](windows/W82.svg) | 5 | 92/99 | 5 | 5 | G1064T | [GraphML](windows/W82.graphml) |
| [W83](windows/W83.svg) | 2 | 107/111 | 2 | 2 | C1176A | [GraphML](windows/W83.graphml) |
| [W84](windows/W84.svg) | 2 | 48/49 | 2 | 2 | C1105G | [GraphML](windows/W84.graphml) |
| [W85](windows/W85.svg) | 2 | 95/98 | 2 | 2 | G1032C | [GraphML](windows/W85.graphml) |
| [W86](windows/W86.svg) | 3 | 72/72 | 0 | 0 | Unresolved | [GraphML](windows/W86.graphml) |
| [W87](windows/W87.svg) | 2 | 88/90 | 2 | 2 | C551G | [GraphML](windows/W87.graphml) |
| [W88](windows/W88.svg) | 3 | 62/66 | 3 | 3 | C902G | [GraphML](windows/W88.graphml) |
| [W89](windows/W89.svg) | 2 | 48/49 | 2 | 2 | G1113C | [GraphML](windows/W89.graphml) |
| [W90](windows/W90.svg) | 2 | 124/127 | 2 | 2 | G1128A | [GraphML](windows/W90.graphml) |
| [W91](windows/W91.svg) | 5 | 84/87 | 5 | 5 | C820T | [GraphML](windows/W91.graphml) |
| [W92](windows/W92.svg) | 2 | 54/54 | 2 | 2 | G1109C | [GraphML](windows/W92.graphml) |
| [W93](windows/W93.svg) | 2 | 94/99 | 2 | 2 | C842T | [GraphML](windows/W93.graphml) |
| [W94](windows/W94.svg) | 3 | 50/53 | 3 | 3 | A953T | [GraphML](windows/W94.graphml) |
| [W95](windows/W95.svg) | 3 | 80/83 | 3 | 3 | A1265C | [GraphML](windows/W95.graphml) |
| [W96](windows/W96.svg) | 3 | 50/54 | 3 | 3 | C762A | [GraphML](windows/W96.graphml) |
| [W97](windows/W97.svg) | 5 | 62/63 | 5 | 5 | C711G | [GraphML](windows/W97.graphml) |
| [W98](windows/W98.svg) | 2 | 71/74 | 2 | 2 | G938T | [GraphML](windows/W98.graphml) |
| [W99](windows/W99.svg) | 4 | 79/83 | 4 | 4 | G1260T | [GraphML](windows/W99.graphml) |
