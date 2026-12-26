# Can changes in the pairing of marks survive another model batch?

**Evidence in scope.** Simulated substitutions only. The [original-DNA comparison](../pairing/README.md) found a modest benefit from joint information. Rankings were unstable. The [agreement screen](../hidden/README.md) found no large repeated pair effect with every site quiet. The [earlier odds comparison](../hidden/ASSOCIATION.md) favored partial sharing over fitting the edited version separately. None answers the question below by itself.

## Separate three questions

1. **Signal.** Over all the usable pairs, does the **same predicted change in odds** recur across disjoint model batches? This can happen even when every single pair is too noisy to highlight confidently. It is a statement about the checkpoint.
2. **Prediction.** Can one small batch usefully predict those changes? Compare estimating the entire change against assuming no change, shrinking toward no change, and using individual site shifts. Test the contribution of the early change in pair odds beyond single-site information and a baseline that also knows original pair association. The target is a future independent batch of predictions. Do not call this experimental verification.
3. **Display.** Would a list of the strongest predicted pairing changes exaggerate their size? Compare the first block with later blocks at a fixed pair without choosing again. Keep unsupported decisions, alternative signs and other pairs in the export.

## Data and splits fixed before calculating

* The primary set is all 303 W single substitutions in 100 windows. Others came from a different selection process or involve two edits. Use all retained pairs at least 50 bases apart on the original grid. Omit sites within five bases of the altered position. No distance-to-edit or effect cutoff beyond this guard. Give pairs equal weight within each edit, then edits equal weight within each window and windows equal weight. Describe W doubles separately. Give checks for pairs closer than 50, for distances 50–149, 150–299 and ≥300, and for primary pairs with ≥20 recorded joint calls and an informative comparison in original DNA. This last mask cannot verify any edited calls.
* Use disjoint 64-draw sections A, B and C of each 192-draw archive in its recorded order. Simultaneous original/alternate draws use common random numbers. Take independent seed blocks of 16 as the units for forming products. A supplies predictors. B and C supply two estimates of the target. Keep all three roles distinct. Reuse of original draws across edits and of sites across comparisons is deliberate. No random resampling of individual pairs or edits.
* For a separate cross-check take the first 192 draws **after** the initial 192 in every R comparison with that many additional draws. The extra archive is selective. It excludes most edits and shares seeds between windows. Report only descriptive results for the additional data and state which edits lack depth. Apply the W fits with the matching chromosome held out. Do not use R for tuning, uncertainty or a depth trend.
* No new inference. No independent experimental test of these edits. The archive was selected during earlier exploration. The calculations below describe these archived predictions, without claiming a prospective evaluation.

## Target and noise control

For two sites, put $T=p_{00}p_{11}$, $U=p_{01}p_{10}$ and $V=T+U$ within each DNA version. The probability that both protected calls fall on one read among reads differing at both sites is $Q=T/V$. Write subscripts $a$ for alternative and $w$ for original. Define

$$D=T_aU_w-U_aT_w,\qquad H=V_aV_w.$$

Then $D=H(Q_a-Q_w)$ when defined. The contrast is zero for a common odds ratio even if both site marginals move. If one version supplies no informative comparisons then $H=D=0$. The target is a weighted root mean square change in $Q$. Its **squared** value is $\operatorname{mean}(D^2)/\operatorname{mean}(H^2)$. The denominator downweights poorly supported and nearly constant pairs. This target does not describe every pair equally. Retain the sign of the estimated numerator even if it is negative. Never take the absolute value to create a positive result.

Each product for $D$ and $H$ contains four factors. Within a 64-draw section assign each factor to a **different** seed block of 16, multiply the four proportions and average over all 24 assignments. If the four blocks are independent and identically distributed, each term has the right expectation even if original and alternative outcomes inside one seed block are dependent. Across sections estimate $D^2$ by $D_B D_C$ and $H^2$ by $H_B H_C$. Here and below the subscript on a capital denotes a block-based estimate. Under these assumptions the two components are unbiased on a fixed panel. Their ratio need not be unbiased. Prior selection using outputs can also introduce bias.

For a fixed forecast $f$ of $Q_a-Q_w$ from A, estimate reduction in squared loss over a zero-change forecast by averaging

$$f(D_BH_C+D_CH_B)-f^2H_BH_C$$

and dividing by the average $H_BH_C$. Use the same aggregation order. The expected numerator is $H^2[2f(Q_a-Q_w)-f^2]$ conditional on A. Thus a real underlying change and an unusably noisy forecast can coexist. Report results in squared percentage points and keep sign. Report the weighted amount of variation left under each model separately from the change in loss.

## Forecasts and controls

1. Zero change. Direct change in smoothed $Q$ on section A, adding 0.5 per cell to each two-site table. Also the same contrast multiplied by a single coefficient estimated on the opposite chromosome to minimize the specified loss, clipped to [0,1].
2. A linear forecast using only the individual percentages in A. Allow a function of the two endpoint rates plus broad context. Use differences between versions of the symmetric mean, absolute gap, product and sum of squared centered rates at both endpoints, interactions of these four with the original values, mean over the retained sites, the intervening mean, and the local means within 32 bases. Include distance interactions decaying over 80 and 300 bases. All sequence terms must vanish for identical profiles.
3. Give that comparison the original smoothed $Q$ through its centered product with each of the four endpoint terms. Then add the direct early change in $Q$ and its distance interactions to measure value beyond those controls. Use weighted linear least squares, scaling each column by training root mean square, no intercept, a fixed penalty of 0.01 on the average weighted loss and predictions clipped to [−1,1]. Fit only on primary W examples on the opposite chromosome. Keep the controls, predictions and weights the same in all follow-ups. No hyperparameter tuning.
4. For illustration, choose one candidate per edit using the largest absolute $D_A$ at ≥50 bases. Break ties by ascending coordinates. If the maximum is zero keep the decision unresolved. Record its independent B and C contributions, sign, original coverage and residual variation across all candidates. Show this as a selection diagnostic. It carries no individual significance guarantee.

## Decision rules

Resample whole W windows 10,000 times within chromosome with the calibration fixed. Require a positive lower descriptive 95% limit, positive averages on each chromosome and all leave-one-window-out averages positive to describe a repeatable panel result. Apply this separately to the signal and predictive claims, including advantage of the full fit over each nested control. Qualify any result dominated by a few regions, dependent on coverage, altered by excluding doubles or not visible in the secondary data. A positive pooled signal alone is insufficient reason to use the adjusted predictions to rank individual edits. Report failures and do not turn pair association into evidence of molecular contact, a protein identity, causation in cells or a temporal transition.

## Interpretation guardrail

A change in a **marginal** pair odds ratio can arise entirely from reweighting a third position with pre-existing correlations. For example, suppose A and B are independent conditional on a binary context. Both have probability 0.1 of protection in one context and 0.9 in the other. Changing just the mixture of contexts changes the marginal pair odds even though conditional independence is preserved in each component. This screen can detect that change. It cannot by itself establish an interaction or rule out all models built from changes at individual sites. The indicator pair is a lead for inspection.

In the specified site-only fit use the symmetrized neighborhood mean at the two endpoints. The interactions with the original profile multiply each endpoint term by its own original value. Use the same half count per cell as the original pairing study, equivalent to one count per binary outcome for estimating a marginal percentage. The ridge penalty is defined on weighted mean squared error. Record unnormalized components as well as contrasts. A screening hit has no direct implication for measured edited DNA.
