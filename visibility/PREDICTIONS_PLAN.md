# Check the saved model comparisons

The original saved edits were chosen to preserve measurement positions. Reconstruct the eligible positions in all 790 edit contrasts and check them against the original positions and the 32 saved prediction grids. Preliminary sequence-only checks showed that all positions survive, while 65 edits change the eligibility context of at least one retained cytosine. This includes six of the 32 featured comparisons. The existing work has tested general site sensitivity and a different 11-base filter during pattern discovery. This test chooses the positions using the sequence alone and applies uncertainty to the already selected footprint comparisons.

Hold fixed the original two endpoints per selected edit and all 128 archived draws on each side. Keep the positions in the list, then replace readings on **both versions** with unknowns under each of these rules.

1. Only where eligibility changes between CpG, GpC and both labels.
2. Everywhere that the centered three-base sequence changed, including when eligibility stays the same.
3. Everywhere that the centered 11-base sequence changed. This is a broader sensitivity check, not a claim of an 11-base chemical effect.

Use the existing exact bounds on the change in the joined share among all draws and among draws with two long endpoints. Compare strictly determined directions against the existing result. Report undecidable directions and possibly empty groups. Confirm the first rule by direct enumeration for the six flagged contrasts. No re-selection, new predictions or multiple-testing claims. This tests dependence on the readings at selected positions. Effects propagated by a model to other coordinates, or uncertainty elsewhere, could survive these checks.
