# Area weights based on the EA variance in the tuning score, written January 1, 2027, 7:25 AM ET, before any result

David approved one step at 7:24 AM ET. The saved made-up samples are scored again with new area weights, without new fits. It runs after today's tests settle the shared design.

**Weights.** An area's weight is 1 / (model error variance + sampling variance of its direct estimate), instead of its number of sample rows.

- Sampling variance is the pooled variance between EAs of the prediction residuals, times the sum of squared EA weight shares in the area. Areas with one EA use the pooled variance.
- Model error variance is the average over areas of the squared error minus the sampling variance, and zero if that is negative. It uses the average over all settings that finished the folds, so every setting gets the same weights.
- The saved files hold errors by area, not by EA. The pooled variance therefore comes from the sample itself. The outcome and the covariates are averaged by EA and centered within areas. The variance is that of the residuals of a linear regression on those centered means. This may be slightly larger than the variance of the tree model's residuals. No tree model is fitted.

**What is compared.** The early cuts and the finishers stay as saved. Only the choice and the averaging among the finishers change. Averaging uses the version chosen today. The first reading uses the 60 new samples and the 39 confirmation samples, with the search chosen today.

**Rule.** Error is RMSE over all areas, as a percent of the design's mean RMSE, with equal weight for each design.

1. The new weights go on to the next step only if their error is lower than with sample-size weights by more than two standard errors, and no design loses more than 5 percent.
2. If not, sample-size weights stay.
3. How often the choice changes is reported, and so are results for sampled and unsampled areas. They do not enter the rule.
4. The later steps are fresh samples, megb() and the country data. Each needs its own yes from David.
