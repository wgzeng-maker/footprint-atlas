# Secondary checks before opening the background file

The active challenge has already shown that most original double-long cases in the fully recorded subset are joined. The shortcut agreed with the exact procedure. A considerable number of correct claims were deferred. The stronger interval narrowed the range and resolved some additional majorities, with smaller gains on naturally incomplete data. These observations motivated the checks below. Treat them as exploratory on active data. The background file has not been scored.

## Should we discard the uncertain links to make an estimate?

Use the same pairs, cohorts and hidden readings as in the primary analysis. For each eligible pair compare the original recorded proportion with the following guesses.

* Everyone is joined. Also record the share of cases with a true majority in each direction or a tie.
* The fraction from the proposed connections on the masked data. As before we require protected readings at both endpoints. This is our defined statistic using the authors' caller.
* The fraction after keeping only claims with both flanks and everything inside measured.
* The fraction after keeping only guaranteed claims.
* The midpoint of the stronger conservative interval and the midpoint of the exact interval. These minimize worst-case absolute error on their respective intervals. Neither has a probabilistic interpretation.

Count undefined results for each. Give absolute and signed error for all where defined. Compare methods on a common set where both proposals and guaranteed claims exist. On that set report paired differences in absolute error and the fraction of estimates outside the sharp interval. An answer can be guaranteed for one row yet unrepresentative of the original group. Report results split by whether the reference contains at least one separated case as a diagnostic only. That split uses the true answer and cannot guide predictions.

## Are the apparent gains trivial consequences of nearby positions?

Evaluate the primary majority decisions on all pairs and the fixed distance bands 20–69, 70–139 and 140–250 bases, including the native cohort. Record decisions above half and below half separately. Point out what the fully observed reference requirement selects. Never claim to validate a numerical estimator on native missing entries.

## Will a decision carry over to fresh rows?

On the **original incomplete data**, use a deterministic random half of each region's rows for selection and the rest for replication, with an independent seed. On the first half consider all pairs with at least 20 total rows and 10 forced double-long rows. Choose one pair per region for which the exact interval alone decides a strict majority above one half relative to the stronger gap rule. Choose the largest margin over one half, then the largest guaranteed double-long count, then the leftmost positions. The other direction cannot improve because the upper endpoints are identical.

On the remaining rows use the same eligibility requirement independently. Count attrition explicitly. Report how often the majority recurs, how often it still requires the exact procedure, how often it reverses, and how often the range includes a tie. Count all selected regions as well as the eligible subset. These are descriptive repeat checks on different read IDs in the same experiment. No claim of statistical significance for an individual locus. This tests whether a decision transfers within regions. It does not turn a finite-sample interval into a confidence interval.

## Data export note

On the first run the internal zeros for unscored outcomes on the native data were exported as numbers. They were changed to blanks before creating the rate tables. The replay must reproduce the amended CSV and all numerical results.

## Endpoint visibility as a harder baseline

The largest donor challenge failure of the two-outcome-per-row approximation on the active file was at 704 and 797 in chr12:105086496-105088610. All five separated rows lost both endpoint readings, including one because its donor had no calls at all. It is therefore a deliberately severe illustration. To check the practical relevance beyond this case, repeat the donor population test requiring **both protected endpoints to remain directly measured** and the donor to retain at least half of its grid calls. Keep the original thresholds of 20 locally complete reference rows and 10 original double-long rows in this smaller cohort. Also report the same selection with only the endpoint requirement. This changes the target cohort. The reference and the analysis always use the same rows for a given pair.

For the native data also assess the target conditional on **both endpoints directly observed as protected**, requiring 20 such rows and 10 forced double-long rows. This is an alternative estimand. Compare the practical thresholds again, including the gain over the stronger comparator and its direction. No indicator of disagreement is computable on natural gaps. Keep this separate from the original population target.

These refinements follow inspection of active examples. They precede scoring the background set.
