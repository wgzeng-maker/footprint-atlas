# Does averaging over sites hide a local change?

The [six budgets](FRONTIER_PLAN.md) all missed R02-A1392C and R02-A1392T. We saw that the T version shifts one site by three out of 16 draws, yet its mean absolute change over 75 sites is 7/1,200. The original panel already has [pilot benchmarks at 64 draws](../hidden/BUDGET.md). This last 16-draw check asks if a change in the ranking measure resolves the practical decision. We will not tune more rules on these labels.

Use the same 75% cap, outcomes, zero-denominator rule, re-ranking after one R omission, and tie order as the [global comparison](FRONTIER_PLAN.md). Test two policies. The first trials one replacement per base, the choice with largest absolute CTCF change. The second trials every replacement and promotes edits individually. Include W for the second policy. Test three scores.

* Mean absolute site change, the previous comparison.
* Largest absolute change at any one site.
* Sum of the two largest fractions of **paired simulator rows** whose calls differ at a site. Cap this sum at one. It bounds the absolute agreement change at **any** pair in the trial sample, even when individual percentages do not change. The bound follows by counting rows where either endpoint changed. An upper bound can be loose. It is useful as a ranking heuristic only if the later counts support it.

Break ties first by mean absolute site change and then by window, numerical offset and edit label. Use the first 16 draws and separately rows 49–64. These are two 16-draw trials in this replay. We would need both to work across the entire R check including omissions before considering prospective use. The same two evaluation batches are used in both analyses. Report both and keep all failures. Draw pairing always means common random numbers. There is no paired observation of an edited biological molecule.
