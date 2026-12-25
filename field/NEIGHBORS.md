# Local context check

The three supported sites were selected after looking at the same data. The independent DNase files have too little coverage. Before looking at neighboring positions, specify a descriptive check on the existing Fiber-seq rows. This cannot add independent evidence or modify the original decisions.

For each of those three, keep the held sample, the 32-base exclusion zone and the original orientation split. Check the original site with MAPQ at least 60, with all eligible calls present within 32 bases of the nominated site, and with any previously excluded spanning rows with a recognizable version added back to the check. Use each change alone. Never transfer a pilot row into the check. Report observed counts, including the remaining number of missing calls.

Compare the difference at the selected position with the average over other jointly measured positions within 15 bases of it. Include distances 16–64 and greater than 64 as context. Use the intersection of sites fully observed across the held rows. Average over sites and molecules by orientation, then average the two differences. Keep sites and orientations visible. These distances describe local context. They cannot identify a TF or separate all possible changes in labeling, alignment or sequence.
