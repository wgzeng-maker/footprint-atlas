# Can changes in the separate positions account for the paired patterns?

Recorded after the conditional screen and the reporter comparisons. This is a new descriptive diagnostic on a previously inspected dataset. Record the choices before tallying this diagnostic. Use only existing draws and count tables.

## Question

For one pair, suppose each site has a continuous susceptibility ranking in a common population. A DNA edit can move each site's positive threshold up or down by any amount. A molecule can gain a mark at one position and lose it at the other. The two positions can have different rankings, arbitrarily dependent. Can the four measured pattern frequencies on the two sequences fit any such model? This is an existence question. There is no claim that two draws are a tracked molecule or that this model is a realistic description of chromatin.

Compute the smallest fraction of mass that must violate one of the two one-way changes under the best matching. Allow every missing call to take either value independently and try all four directions. For two binary sites this should be the smallest of the four absolute cell changes when 00 and 11 rise and 01 and 10 fall, or vice versa. It should be zero otherwise. Test this against enumeration of completions and independent matching, including ties and unequal depths. Report the sign as which diagonal increases. Check how many records would need to change to break the result.

## Mouse panel

1. First reuse the 371 pairs selected from 742 single edits in the [conditional screen](../recheck/README.md). Do not replace a pair that fails. Within these, distinguish the 42 that needed linkage twice and the 19 strictly needing both versions twice. Give the same count for all three groups. Show what a change in the right rate alone would predict for the change in right protection among left-protected molecules. Never label a prediction as measured.
2. Separately search every eligible pair at every single edit using the original measurement grid and guard. Choose the largest strictly positive minimum fraction from the first 64 draws per version. Break ties by increasing left then right position. Keep its direction and identity. Include all edits with no candidate. Compare with both subsequent 64-draw blocks. Count any strictly positive result in the same direction twice, then require at least 5 and 10 percentage points in both checks. Repeat the comparison with crossed blocks to avoid matching random seeds across versions. Recount with the available additional predictions at matched depth. Results across edits share original rows, seed blocks and regions.
3. Look across windows and repeated readouts. For original experimental molecules show coverage at the selected positions. Do not treat coverage as validation of an edited prediction. Expose the full table of choices and failures.

## Measured reporters

Use all 162 edit and pair combinations in [the eight-hour panel](../swaps/README.md), including all 72 altered-block contrast and sample rows. Report the smallest possible exception fraction across all completions and the version using only complete records. These measure different populations. Check whether a common direction holds across the four samples. Compare with the earlier odds ratio check. For a simultaneous statistical screen, assume independent reads in each table and use the maximum of the four directional exact cell tails and of the sample tails. Correct for both directions and 162 choices. No independence assumption between edges is required. Limit conclusions to these samples. Discuss sampling and assay errors in all cases.

## Interpretation

The measured association screen and the conditional screen have different targets. A common threshold model can change a conditional probability and even an odds ratio. Failure to rule it out does not establish that it generated the change. One positive pair rules out a joint model that would imply the same property for every pair. The reverse implication requires proof and is not assumed.

## Missingness and alternative checks

In addition to the least departure over all completions, calculate the largest possible signed departure in either direction. A strictly positive lower bound in one direction forces an exception. If a gap can admit or erase a departure, keep the comparison ambiguous. If even the maximum is zero, the tables are compatible with one-way movements under every completion. Sign concordance with the pilot is required for the separate search. For the existing conditional screen the pilot chose a conditional sign, so tally agreement between the two check directions separately.
