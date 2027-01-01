# Random splits, and all rows and covariates, in xgb(), written January 1, 2027, 11:50 AM ET, before any result beyond a trial of the script on two samples

David asked at 11:38 AM ET to test random splits in xgb() again, and at 11:46 AM ET to test all rows and covariates with its present trees. Either could make the tuning search the same in both functions.

**What is compared.** xgb()'s current candidate is the faster search with 50 settings at depth 6, sampling 75 percent of rows and covariates, with up to eight settings averaged and five runs each.

- **Random splits, "both".** LightGBM with random splits, depths 1, 2, 3, 4 and 6, no sampling. This is the search confirmed for megb(), setting by setting, so one search would serve both functions. This is the main version.
- **Random splits, "old", "depth" and "full".** The same trees with depth 6 or sampling kept. They separate the effects, on the first 36 samples. "full" is read on 39 more.
- **F50.** XGBoost trees at depth 6, with all rows and covariates.
- **G50.** As F50 with the mixed depths, on the first 36 samples only.
- Each random splits version is read with up to eight and up to three settings, and with the final fits of ../same_final_fits.

**Samples.** Rows 1 to 75 and 82 to 141, 135 samples over six designs. "both" and F50 were chosen before any result, so all 135 count. The first 36 and the other 99 are also shown apart.

**Rule.** Error is RMSE as a percent of the current candidate's mean RMSE in the design, with equal weight for each design.

1. A version passes if it is at most 2 percent worse on average and at most 5 percent worse in any one design. It must pass over all areas and in sampled areas alone, because the earlier losses were there.
2. If "both" passes, it is preferred, because the search is then the same in both functions. If only F50 passes, sampling can match and the trees and depths stay different. If neither passes, xgb() keeps its current candidate.
3. If the error of a version that passes is clearly higher than now, by more than two standard errors, the cost is stated and David decides whether consistency is worth it.
4. A limit within one standard error of the result is a close call and goes to David.

**Caution.** On December 28 all columns helped on made-up data and hurt in Colombia, without tuning. A version that passes here still needs its own arm in the short country tests.

**Cost.** About 6 core-hours.
