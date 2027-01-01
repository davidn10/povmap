# Two runs for the random effect and four settings for the trees, written January 1, 2027, 10:44 AM ET, before any result

David asked at 10:37 AM ET for a version that averages the random effect over two runs and the trees over four. At 10:38 AM ET he asked to have it tested before the main decision. He also said that a change to fastmegb is not a big deal, so the need for one does not count against it.

**What is compared.** All final fits use the faster trees, with twice the learning rate and half the rounds. Each setting has one run. The settings come from the search with 50 random settings, best first.

- **New version.** The best two settings are fitted in full. The mean of their area effects is shared. The third and fourth settings start from it and take two steps. The four fits are averaged. If fewer than four settings are within one standard error of the best, fewer are averaged.
- **Comparison.** The best three settings are fitted separately and averaged.
- One and two separate settings are read from the same fits at no cost.

**Samples.** The 39 made-up samples of the earlier tests, and the 20 new samples in ../wide_design. Rows 37 to 54 are 18 samples, three for each design. They are repeated with four seeds, with new folds, random settings and fits each time. This shows how much the estimates jump.

**What is measured.**
1. Error is RMSE over all areas, as a percent of the design's mean RMSE, with equal weight for each design.
2. Jumps are the spread of an area's estimate between seeds, as a percent of today's RMSE.
3. The area variance is that of the two shared runs, or the mean over the three separate ones. Its spread between seeds is measured in logs. The new version averages two estimates instead of three, so it starts with a small disadvantage here.
4. Time includes the search and all fits.

**Rule.**
- The new version **qualifies** if its error is at most 1 percent above the three separate settings on average and at most 2 percent above them in any one design. The limits of 2 and 5 percent against today's megb() also apply, as for every version.
- It **replaces** the three separate settings if it qualifies and is clearly better, by more than two standard errors, on jumps, error or area variance, and not clearly worse on any of them. It also replaces them if it takes at least 10 percent less time and is not clearly worse on any.
- Otherwise the three separate settings stay, because they are simpler.
- A limit within one standard error of the result is a close call and goes to David.

All versions here use the shared search that missed the limit in the design with few rows and many covariates. The comparison of averaging versions is read anyway, because it does not depend much on the search.
