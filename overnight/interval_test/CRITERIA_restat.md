# How the RESTAT interval test of xgb() will be read

Written January 1, 2027, 6:15 PM ET, before any result. Nothing runs until David approves it.

**Question.** Do xgb()'s SEs and intervals stay as good when the shared tuning search picks the settings in each sample and averages up to eight of them?

**Design.** The four settings and samples 2 to 11 of the December 30 check of simulation intervals, which makes 40 fits. Each fit uses 100 draws and the same seed as on December 30. The comparison is the saved rows of that check with the fixed settings. Nothing old is run again.

**Like for like.** The December 30 bounds use R's default percentile rule, and the draws were not saved. The test therefore computes the new bounds with the same rule from the new draws. This rule gives intervals that are somewhat too narrow with 100 draws, equally in both versions. Coverage under the package's present rule is shown beside it.

**The new version passes if all of these hold in sampled and in unsampled areas, on average over the four settings.** They are the conditions of the Colombia test.
1. Coverage is at most 1.5 points further from 95 percent than that of December 30.
2. The interval score is at most 2 percent worse on average and at most 5 percent worse in any setting.
3. The ratio of estimated to actual MSE is at most 0.10 further from 1.
4. The rank correlation of estimated and actual MSE across areas is not lower by more than 0.05. A larger drop counts only if it also exceeds two standard errors.

**Caution.** Ten samples are few. Actual MSE is noisy, so condition 4 is weak evidence here, and Colombia's 30 samples say more. Changes and their standard errors are reported for every setting. If a condition fails by less than one standard error, this is said, but it still counts as a failure, and David decides.
