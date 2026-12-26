# Which part actually requires joint predictions on edited DNA?

This check follows [the direct scan](WITHIN.md). We know that the only row-based candidate was R02-G1404T with 3,520 evaluation draws. This is the deepest edit by far. It was a case study with four different readouts in earlier project work. The screen here chose positions 1435 and 1480 in a fresh analysis of **the same simulations**. The full project history makes this a retrospective sensitivity test.

## What can be inferred exactly at the observed frequencies?

Let $a_v$ and $b_v$ be frequencies of the chosen X and Y events. Let $r_{vg}$ be the Y frequency conditional on $X=g$ in version $v$. Subscripts 0 and 1 on versions mean original and edited. Require a fixed readout site and label in both versions.

* If given only $(a_0,a_1,b_0,b_1)$ with $a_1\ne a_0$, unchanged conditional rates must satisfy $r_1-r_0=(b_1-b_0)/(a_1-a_0)$ and $r_0=b_0-a_0(r_1-r_0)$. A rate outside [0,1] rules this out. If both rates are valid, they construct a possible explanation of these frequencies.
* If the original molecule table is also given, it fixes both original conditional rates. The change expected by reweighting them is $c=(a_1-a_0)(r_{01}-r_{00})$. The residual $w=b_1-b_0-c$ equals the change inside the two groups averaged with the **edited** group shares. Neither scalar needs the edited joint table. This split holds the original rates fixed. The [four-version check](RESERVE.md) used the symmetric alternative, which averages the two choices of reference.
* If the edited molecules are available, both changes $r_{1g}-r_{0g}$ can be calculated. With the edited margins alone the joint fraction $p_{11}$ can range from $\max(0,a_1+b_1-1)$ to $\min(a_1,b_1)$. Calculate the corresponding range for each group and construct both endpoint tables. On R02-G1404T also keep the original pair odds ratio fixed and solve for a compatible edited joint probability. Compare that conditional prediction with the actual point estimates. Check pair odds on opposite seed halves using the earlier conditional test. Compare the preferred pair with the exact original coverage limits.

## Can we resolve the group given corresponding simulation rows?

Test a **decrease** in the chosen Y event separately in each group, for every one of the pilot-selected single changes. For each edit, at both the original 128 rows and the longest evaluation prefix, use the same pilot-selected events as the screen, without filtering on its evaluation results. The group-specific correction covers 742 edits, two groups and five possible lengths. Do not reuse the best result to select the grouping or betting rate.

For one group let $I_0,I_1$ be the group indicators for a paired row, $Y_0,Y_1$ its binary events, and $q_0,q_1$ the two conditional event probabilities. Suppose $q_0-q_1\le d$ for $0\le d<1$. Then some $t\in[0,1-d]$ satisfies $q_0\le t+d$ and $q_1\ge t$. Let $u,v$ be the two pilot weights. Each is the smaller pilot group count divided by its own pilot group count, so both are in [0,1]. The score

$$Z(t)=u I_0(Y_0-t-d)+v I_1(t-Y_1)$$

has nonpositive expectation at this $t$, even if the original and edited elements of a row are dependent. For each fixed $\eta$ in 1/16, 1/8, 1/4 and 1/2, the product over independent rows of $1+\eta Z(t)$ is nonnegative with expectation at most one at this $t$. The log of the product is concave in $t$. Its minimum is at an endpoint. The **smaller** endpoint product is therefore a valid e-value (a nonnegative statistic whose expectation under the null is at most one). Use the average of the four minima and invert by Markov's inequality. Equivalently, reject when the average exceeds the family size divided by 0.05. Both endpoint products decrease or stay constant as $d$ increases. Invert for a lower limit on the decrease. Repeat using the average score within each 16-row block before taking the product. If the data contain no rows in a required group, report it as unresolved.

Test the procedure on exact small examples, including dependent versions with different group sizes and equal conditional rates. Check implementation against explicit row products. Include each depth comparison at the fixed R02 pair as a diagnostic, the final 2,560 simulation rows separately, and how often disjoint batches of 128, 320, 512 and 960 draws reproduce the signs or pass the direct sign criterion. These overlap earlier work. Do not interpret their fractions as prospective power.

## How demanding is the block assumption?

Let one independent score be the signed mean change in a block, bounded in [−1,1]. For any law P with positive oriented mean $\mu$, a competing law Q that samples P with probability $1/(1+\mu)$ and otherwise emits a score of −1 has mean zero. Under $B$ independent repetitions, Q reproduces P on all blocks with probability at least $(1+\mu)^{-B}$. A level $\alpha$ procedure valid against unrestricted mean-zero blocks has power at most $\min(1,\alpha(1+\mu)^B)$ against P. This applies to the change alone, allowing adversarial within-block dependence. Evaluate at the observed small shift as a scale illustration. This is a restriction on procedures that insist on this very weak assumption. It does not describe the sampler as adversarial.
