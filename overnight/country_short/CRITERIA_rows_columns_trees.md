# How the follow-up on rows and columns will be read

Written January 1, 2027, 3:22 PM ET, before any result of it. David approved the follow-up the same day. Country results are not put on this branch.

All versions of xgb() have the same search, the fixed and the simple setting, the same faster final fits and up to eight settings averaged. Only the shares of rows and covariates used in each tree differ. The version without sampling (xgb_new8_simple of the first test) is not run again. Error is RMSE over all areas.

1. Effect of sampling rows. It is the average of two differences, r75c100 minus no sampling, and r75c75 minus r100c75.
2. Effect of sampling covariates. It is the average of r100c75 minus no sampling, and r75c75 minus r75c100.
3. A share stays at 75% if its effect lowers the error by more than two standard errors in at least one project, and does not raise it by more than two in the other. Otherwise it goes back to 100%, as in megb().
4. Normal or faster final trees. r75c75 is fitted both ways after the same search. The faster trees stay unless they are worse by more than two standard errors on average in either project, or by more than 5% in any outcome. This point was added at 3:23 PM ET, at the suggestion of David, before any result.
5. The version that follows from points 3 and 4 replaces the earlier candidate (xgb_earlier) unless it is worse than that candidate by more than two standard errors on average in either project, or by more than 5% in any outcome. In that case the earlier candidate stays.
6. Results with up to three settings, the results for sampled and unsampled areas, and the look at the saved searches are for information.
7. Time per fit is reported. David makes the final choice.
