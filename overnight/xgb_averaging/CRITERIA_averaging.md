# Choice between the two averaging versions, written January 1, 2027, 5:50 AM ET, before any result of either version on the made-up samples

David approved the tests at 5:40 AM ET. The fixed settings become one more candidate beside the 50 random settings, with no special status.

- **A, equal weights.** The settings within one paired standard error of the best score, at most eight, best first.
- **B, gradual weights.** The sampled areas are redrawn with replacement 1,000 times. The weight of a setting is the share of redraws in which it has the lowest error, among the settings that finished all folds. Shares below 1 percent are dropped and the rest add up to one.
- **Today's rule.** The fixed settings stay unless the best tuned setting beats them by more than one paired standard error.

All three are read from the same searches. Error is RMSE over all areas, as a percent of the design's mean RMSE, with equal weight for each design. One early-cut rule is used for all. The fixed settings are scored on every fold here, and a second reading drops them where the cuts would have dropped them.

**Jumps.** The same sample is tuned with four tuning seeds and the same seed for the final fit. The measure is the standard deviation over tuning seeds of an area's estimate, as the root mean square over areas, divided by the RMSE of today's rule in that design. Samples are 1 to 18, three for each of six designs.

**Choice.**
1. A version qualifies only if its error is at most 2 percent above today's rule on average and at most 5 percent in any one design, in the 39 samples of the confirmation run and in megb().
2. B is taken if it qualifies and its jumps are smaller than A's by more than two standard errors in xgb(), and not larger than A's in megb() by more than two standard errors.
3. Otherwise A is taken if it qualifies.
4. Otherwise today's rule stays and David decides.
5. One version is chosen for both functions.

The version chosen is then compared once with today's rule on 60 new made-up samples, with the same limits. The one-sided 95 percent upper end of its average loss must also be at most 2 percent.
