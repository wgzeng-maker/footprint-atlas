# What remains visible if the prediction has the experiment's missing calls?

The first [original-molecule audit](../docs/reference-plan.md) found many ambiguous labels, and even long spans without readings. This motivates two descriptive checks on saved calls. Our data and examples have been examined before. We recorded these choices before computing these particular checks. They are not independent tests on fresh data.

## Where are empty intervals?

Use every in-window start of widths 15, 30, 50 and 147 in each of the 110 mouse windows. Cross each start with every original measured row in that window. Partition spans without a reading as follows.

1. The span has no sequence target.
2. It has targets but no reading, with at least one call on either side of the entire span.
3. It has targets but no reading, with a call on at most one side.

Report fractions of all placement–row combinations. Also report the fraction empty among spans strictly bracketed by calls, requiring a call outside the span on both sides, even if it has a call inside. The first or last observed mark is only a proxy for coverage. Without the raw alignment we cannot distinguish a read ending from failures to call marks at its ends.

## Which predicted changes would remain unavoidable?

Use the same 128 later predictions, eligible group positions and settings as the [primary original audit](../docs/reference-plan.md). Include all 719 supported maps including doubles. The other 71 stay unresolved. Use one common measurement pattern distribution per window. Pair each original and alternative model draw with every observed original call mask in that window. Keep a model bit if the measured site is called. Discard the observed values themselves. This is a finite Cartesian product with no newly simulated draws.

Before and after hiding calls, compare the two four-group distributions. Use the minimum and maximum total variation compatible with the labels. For the masked calculation, distribute the missing values freely, with arbitrary completions in the two versions. Count the edits whose complete and minimum masked distances reach 10 percentage points. Report the number of windows represented, the number with strictly positive lower bounds and the medians, also giving each window equal weight in a separate summary. Repeat for the earlier guard, radius and threshold choices. Inspect R01-G922T as the existing illustration. Check the minimum by an independent matching calculation and verify that the complete distance lies in the new range.

This is a deliberately demanding question. An exact unconditional frequency difference that remains necessary under every allowed assignment is stronger than a difference detectable by assuming random missingness and fitting a model. The calculation **assumes** masks sampled independently of the predicted state and transferable from original to alternative DNA. It then asks what can be concluded from the resulting partial labels **without using** that independence to fill gaps. In reality read length, mapping, allele, chemistry and state may affect missingness. The cross product increases no sample size. These results provide neither sensitivity to true protein binding nor experimental evidence that a specific edit works.
