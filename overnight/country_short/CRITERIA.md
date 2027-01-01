# How the short country test will be read

Written January 1, 2027, 1:34 PM ET, before any country result. David approved the test the same day. Country results are not put on this branch.

Error is RMSE over all areas, as a percent of the comparison's mean RMSE in the same outcome. A limit is broken if the error is more than 2% higher on average or more than 5% higher in any outcome. Sampled and unsampled areas are reported separately and do not decide alone.

1. xgb(). The main version is the new search with all rows and covariates, the simple setting, and up to eight settings (xgb_new8_simple). It is chosen if it breaks no limit against the saved full search or the fixed settings, in either project.
2. It gives way to the earlier candidate with 75% sampling (xgb_earlier) if it is worse than that candidate by more than two standard errors on average in either project, or by more than 5% in any outcome.
3. megb(). The main version is the new search with up to three settings (megb_new3_simple). It is chosen if it breaks no limit against today's megb(). In Colombia that is the saved run tuned once, and in RESTAT it is megb() tuned on each sample.
4. The version with fewer rounds (megb_new3_rounds) is used only if the main version fails, or if David prefers its speed.
5. The versions without the simple setting, and with three settings in xgb(), are reported for information.
6. Time per fit is reported next to the error. David makes the final choice.
