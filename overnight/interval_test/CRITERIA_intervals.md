# How the interval test will be read

Written January 1, 2027, 3:55 PM ET, before any result. Nothing runs on country data until David approves it.

**Question.** Are the SEs and intervals still right when megb() and xgb() use the shared tuning search and average several settings?

**Data.** Colombia, covariate set S46, six outcomes, with census truth. megb() is judged first, because Ethiopia and Nigeria use it. xgb() follows after its final settings are chosen.

**Design.**
- Point estimates on replicates 2 to 31. They give the actual MSE of each municipality.
- Bootstrap SEs and intervals on replicates 2 to 11, with the project's own B, noise variance and bootstrap choices.
- The comparison is the saved current run on the same replicates. Nothing old is run again.

**Measures**, for sampled and unsampled municipalities separately, by outcome and averaged over the six outcomes.
1. Coverage of the 95 percent interval.
2. Mean width and interval score.
3. Estimated MSE divided by actual MSE, both averaged over municipalities.
4. Rank correlation of estimated and actual MSE across municipalities. Both methods use the same replicates.

**How high the correlation can be.** The actual MSE rests on 30 replicates and is noisy. The saved run has 250 replicates. The rank correlation between its actual MSE on these 30 replicates and on its other replicates is reported beside the results as the practical ceiling.

**The new version passes if, on average over the six outcomes, all of these hold in sampled and in unsampled municipalities.**
1. Coverage is at most 1.5 points further from 95 percent than that of the current version.
2. The interval score is at most 2 percent worse on average and at most 5 percent worse in any outcome.
3. The MSE ratio is at most 0.10 further from 1 than that of the current version.
4. The rank correlation is not lower by more than 0.05. A larger drop counts only if it also exceeds two standard errors, from resampling the replicates.

If a condition fails, no rerun starts with the new version, and David decides. Every result is reported, also the worse ones.

**What it cannot show.** Ethiopia and Nigeria have no census truth here. Their models are benchmarked and some of their rates are low, which Colombia does not test.
