# How the interval tests of xgb() with at most 3 settings will be read

Written January 2, 2027, 7:45 AM ET, before any result. Nothing runs until David sends the texts.

**Question.** Do xgb()'s SEs and intervals stay as good when the shared search averages at most 3 settings instead of 8?

**Comparison.** The decisive comparison is with the saved fits of the January 1 interval tests, which averaged up to 8 settings. Data, samples, seeds, build and search are the same. The 3 settings are the best 3 of the same list, so only the number of averaged settings differs. A January 1 fit that averaged 3 or fewer settings is the same under both limits. It is copied and not run again.

**Like for like.** Both versions use the same percentile rule and the same number of draws.

**The limit of 3 passes in a project if all of these hold in sampled and in unsampled areas.** They are the conditions of January 1, now against the version with up to 8 settings.
1. Coverage is on average at most 1.5 points further from 95 percent.
2. The interval score is at most 2 percent worse on average and at most 5 percent worse in any outcome or setting.
3. The ratio of estimated to actual MSE is on average at most 0.10 further from 1.
4. The rank correlation of estimated and actual MSE across areas is not lower by more than 0.05. A larger drop counts only if it also exceeds two standard errors.

**Decision.** If both projects pass, the intervals are no obstacle to 3 settings. If a project fails, the limit of 8 stays until David decides. A failure by less than one standard error is named as such, but it still counts as a failure.

**Point estimates.** They were compared separately before. This test does not reopen that.

**Also reported, without a role in the rule.** The comparison with the older saved runs of January 1, and the running time with 3 and with 8 settings. A pass here says nothing new about the comparison of January 1.

**Not tested.** xgb() fits each setting 5 times and megb() once. The test keeps the 5 fits in xgb(). Changing that is a separate choice, which David has not made.
