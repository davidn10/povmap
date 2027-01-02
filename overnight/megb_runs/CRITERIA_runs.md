# Is 1 run enough in megb(), and should it sample 75 percent of the covariates?

Written January 2, 2027, 7:50 AM ET, before any result. Made-up data only, run on one computer. (Moved from the cloud to a server at 8:00 AM, before any result, to use more cores.) Nothing is rerun and no default changes because of it.

**What the code does.** In unsampled areas a run averages its 10 fold models. In sampled areas a run uses one fold model, the one that left the area out, plus the area effect. So the reason "one run already averages many models" holds only in unsampled areas. Sampled areas are therefore judged separately.

**Samples.** The last 6 made-up samples of each of the seven designs of the depth check, 42 in all. Some designs are also part of earlier tests, which did not compare runs.

**Arms.** megb() with the shared search at depth 6 and at most 3 settings, with all covariates or 75 percent, each with 1 and with 5 runs for every setting. For a given seed, 1 and 5 runs use the same chosen settings. Each arm is fitted with three seeds. The second seed changes the search and the runs. The third keeps the chosen settings of the first and changes only the runs.

**Measures**, as percent of the RMSE of the design with all covariates and 1 run. Averages weigh the seven designs equally.
- **Accuracy:** RMSE against the truth, averaged over the three seeds, paired by sample.
- **Movement:** the standard deviation between seeds, from the root mean squared difference between two seeds divided by the square root of 2. The RMSE against the truth stands in for the SE.

**Rule for the runs, with all covariates.** 1 run is enough if both conditions hold in all, in sampled and in unsampled areas.
1. 5 runs lower the RMSE by less than 0.5 percent on average, or by at most 2 standard errors. 0.5 percent is the smallest loss that 1 run caused in xgb().
2. With 1 run, the movement when only the runs change is at most 10 percent of the RMSE on average.

The same rule is read for 75 percent of the covariates, to see whether column sampling calls for more runs.

**Rule for the covariates, with 1 run and with 5 runs.**
- 75 percent is a candidate if its RMSE is at most 0.5 percent higher on average in all, sampled and unsampled areas, and at most 5 percent higher in every design. Then the same share as in xgb() has no clear cost on made-up data, and a short country test would come next. In xgb() made-up data and country data did not agree on this, so made-up data alone do not decide.
- All covariates stay if 75 percent is worse by more than 0.5 percent and more than 2 standard errors in any of the three groups, or by more than 5 percent in a design.
- Anything else is reported as open.
