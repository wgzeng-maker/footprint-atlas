# Challenge the apparent advantage of pairs

The fixed [screen](PLAN.md) improved mean AUROC from 0.5564 to 0.5896 at matched doses. Little came from the two sites on a single motif. The benefit did not extend to the preprint's examples across doses. In the initial exploratory inspection, On rows with seven protected positions switched between accessible and protected more often in every held group. Sites on opposite sides of the 19-base inter-motif gap also looked particularly informative relative to the conditional allocation. All of the following are **post hoc**, even with the original fold boundaries.

## Does wider coverage explain it?

Test whether the pair benefit survives a more informative baseline. Use the same held libraries, weights and logistic penalty on all deduplicated reporter rows complete at **all 53** represented sites. Record exclusions and repeat on full matrices if feasible. Fit each comparator separately.

1. Retain the baseline's 14 site terms and complete motif count histogram. Add the other 39 site terms and a categorical effect for the total protected count over the 53 positions. Compare before and after adding the original 91 centered motif products.
2. Also retain the exact four-position pattern at each of the seven motifs (the two flanks and the nearest measurable position outside on either side), plus a categorical effect for the longest uninterrupted protected run in the enhancer, scored from sites 250 through 554. This accounts for local footprints and long blocks without asking a classifier to name the protein. Compare before and after adding **between-motif** products. Within-motif terms are already functions of the local patterns.
3. Use the original screening sizes of 0.005 bits and 0.01 AUROC as reference points. A smaller difference may be real, but would weaken the argument for adding a complex network on top of ordinary local measurements. Unmeasured bases within a run can still be accessible. This is a check on alternative descriptions of the same reads.

## Can a simple description capture the difference?

Use the original 14 positions. Report adjacent changes, within-motif and between-neighbor changes separately, and a model pooling products by physical distance. Evaluate these summaries in the existing held groups and both counting modes. Compare the observed labels to the maximum-entropy allocation at every distance. Inspect all protection counts, including the extreme ones, without selecting a "significant" position. Reusing the same reporters cannot establish generality or a preferred biological mechanism.

## Broader alternatives after seeing the wider comparison

The motif-pair gain diminished with all 53 sites. A mean profile suggested that sites between motifs might be especially useful. We therefore tried adding a single number to the motif model, the count of marks at the 13 intervening positions, then revisited the paper's cross-dose examples. All of these are exploratory. We also found a conflict between GEO's description of the call direction and the matrix-generating code. We will use companion methylation counts to determine the orientation and report both run conventions.

The final extension asks whether pair terms **elsewhere** in the reporter add value. Use all complete rows. Fit balanced logistic regression on additive site effects with unrestricted total count and motif count effects. Compare with one block containing every centered two-site product, including the 91 motif pairs. Give the entire site block and the entire pair block unit scale before centering, sharing weight equally among positions and among pairs. Keep the penalty and held groups fixed. Score the spike DNA with its matching pseudo-sites and compare the gain to the original practical cutoffs. This tests a different family of classifiers. The coefficient of a pair does not establish a physical contact.

## Is it simply a general increase in marks?

After the all-pair results, we saw that On samples were more marked across much of the amplicon, including the positions outside the repeated sequence. This last descriptive check addresses that alternative and how far a scientist can compress these data. Three counts partition the reporter, with 14 motif edges, 13 positions between and 26 exterior positions. Use complete rows for every comparison, in both counting modes.

* Within a dose and replicate, compare On and Off rows with **identical motif counts and identical total counts**. For each matched stratum, compare the mean number of marked positions between motifs and the probability an On row has more there, giving ties half credit. Weight by the smaller of the two normalized library masses in each stratum. Report their sum as the overlap and also check weighting by the product of masses. A higher count between motifs forces a lower count outside at fixed totals. This measures the location of marks. Conditioning on an outcome of the same process can induce associations.
* Compare a classifier using only total and motif count categories with the same model plus one linear gap count, then all three regional count categories. Use the same penalties, matched folds and cross-dose checks. Report the gap to the previous all-position and all-pair comparisons without tuning to close it.
* Check the analogous conditional comparison on the 46-position spike DNA, taking the original 14 pseudo-sites and 13 evenly dispersed indices among the remaining 32 as a technical comparison. These groups have no motif interpretation. This is a check on spatial structure that might be present in controls. It cannot rule out reporter-specific biases.
* Treat all these checks as exploratory even if each of the eight comparisons points in the same direction. They reuse the same reporter and libraries. A fresh test would require an independent series.

## Final transfer check

The reversal in mark location survived exact matching and a common distribution of counts across all samples. The motif and count classifiers failed on the low-dose On versus higher-dose Off examples. That finding leaves a question about the most detailed model. We have seen the same-dose results, the three-count scores and the profiles. This is a deliberately post hoc challenge.

For each test replicate reserve both 2 and 4 ng/mL together, then both 2 and 5. Train the unchanged all-pair model on the remaining two doses and the other replicate. With the **same fitted parameters** score all four ways to compare On and Off in each held pair of doses, including both matched doses and the reverse direction across doses. Primary contrast for this check is the four 2-On versus 4/5-Off scores. Other contrasts share samples. They help separate changing the dose from changing the training set.

Use the entire 53-position reporter. Then remove the 11 promoter positions, keeping the same rows. Compare to the promoter alone and the 46-position spike control. Fit the additive and all-pair versions with identical scaling and penalties. Use total and motif count categories when the motif is present and total counts alone on the promoter. Use both counting modes. Compare the rank **and** log loss to chance, separately from the marginal gain of using pairs. Do not choose a winning collection of sites or interpret a classifier as a measure of gene activation.

A consistent rescue would require positive ranking relative to chance and loss below one bit in all four target comparisons under both counting modes, and a benefit over the corresponding control averages. A contribution from pair features would also have to clear the original average thresholds for both scores in both counting modes. These are practical checks on this case study. A result on this one reporter would still require an independent series.

### Which part of the 11-position block?

The deduplicated cross-dose results above favor the short block. Before fitting smaller subsets, we checked the assay coordinates. The JS082 reporter aligns exactly to the reverse complement of the 630-base opJS45 example starting at zero-based offset seven. The lab's approximate 136–195 promoter window maps to 129–188, covering **three** of the 11 positions. Seven are below this window. One lies just beyond it at 191.

Compare the mapped three with the other eight and all 11. Also include 191 with the three and show the remaining seven separately as a boundary sensitivity check. Fit count, additive and all-pair models to each subset using the complete 11-position histograms, which include rows missing a call elsewhere. Report the original same-dose and low-On versus higher-Off tests. Check the 11-position results against the earlier holdouts. Do not search for a best boundary or interpret this comparison as a functional promoter map. These comparisons are exploratory.
