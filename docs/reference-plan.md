# Can missing readings reconcile the original mouse groups?

This retrospective diagnostic uses already explored data. The default grouping and mouse archive have been used in other analyses. We wrote this comparison down before computing the following summaries. It is a local protocol, with no external registration.

## Scope

Use the original mouse measurements in the [active panel](../reliability/DATA.md) for the 110 archived windows. Use the measured calls directly, including unknowns. Compare with the original sequence only, using the same 128 later draws as the [default group map](../variants/PLAN.md). These observations do not validate the effect of any simulated edit. Training overlap, panel selection, technical noise and finite samples can all affect comparisons. Use one row per window, regardless of how many edits were simulated.

## Specify the diagnostic

* Report the original coverage for all 110 windows, separately by footprint size (15, 30, 50 and 147 bases). Count placements with no target and placements with zero, one or multiple actual calls, pooling all possible starts and all observed rows. Also report the median across windows. No threshold here identifies binding.
* For group summaries require the same two flanks and outside support as the archived default map. Count every observed row compatible with each nonempty subset of LL, LH, HL and HH. A set is a list of possible labels for that row. Report the fraction with one possible label, pooled and by window, and counts for each group that are definite or possible.
* Compare the complete original model draws with the partial observations. Over every subset of the four labels find how much the fraction of predicted draws in the subset exceeds the fraction of observed rows that can enter that subset at all. Use the largest positive discrepancy or zero. Also count discrepancies invisible when looking at the four individual groups separately. Recount with an independent flow algorithm. Compare integer products of counts to avoid rounding ties.
* This is the smallest total variation distance allowing measured rows to split mass among their possible labels. It is an optimistic bound. A positive distance is an empirical discrepancy. A zero permits a fractional explanation and cannot prove a correct prediction. Neither is a significance test. Use the median per window and count exact zeros. Report the same comparison with the first 64 original draws and with the two model batches against each other for context. These are different sample sizes, without a calibrated null distribution.
* Show the five-base guard, radius 192, 50 percent cutoff and minimum five positions as primary. Repeat changing only the guard to none or ten, the radius to 64 or 128 and the cutoff to 35 or 65 percent. Keep unresolved windows visible. Compare changes on the intersection with the default, since a new filter can change which windows qualify. There is no search for a winning setting.

The full measurement ledger, examples and proof belong with the released report. The check uses no new model draws or raw identifiers.
