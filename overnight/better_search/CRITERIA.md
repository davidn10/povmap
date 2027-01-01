# Better searches for megb(), written January 1, 2027, 11:01 AM ET, before any result from the 36 samples

The shared search is 5.6 percent worse than today's megb() in the design with few rows and many covariates (../wide_design). A look at the tuning errors of four older samples of that design (ea_wide, seeds 301 to 304) suggests two causes. The search only tries trees of depth 6. It also samples rows and covariates, although the trees already have random splits. Without sampling the tuning error was lower at nearly every depth.

**What is compared.** All versions keep the 50 random settings, the fixed settings as one more candidate, the folds, the cuts and the score of the shared search. The best three settings get one run each with the faster trees.

- **old.** Depth 6 and sampling shares of .75, as tested so far.
- **depth.** Depths 1, 2, 3, 4 and 6 mixed among the candidates, shares of .75.
- **full.** Depth 6 and no sampling.
- **both.** The same depths and no sampling.
- **xgb() with mixed depths.** The same candidates as "depth", to see whether xgb() can share them. It is compared with the saved search at depth 6.

**Step 1, choice.** Rows 1 to 36, six samples for each of six designs. Error is RMSE over all areas against today's megb(), as a percent of the design's mean RMSE, with equal weight for each design. The saved runs of today's megb() are the baseline.
1. A version stays in if it is at most 2 percent worse on average and at most 5 percent worse in any one design.
2. The one with the lowest average error is taken. If others are within one standard error of it, the one with the lowest error in its worst design is taken.
3. xgb() shares the mixed depths if it is at most 1 percent worse than at depth 6 on average and at most 3 percent in any one design. If not, tree depth is a difference between the functions, and David decides.

**Step 2, confirmation.** The chosen version is run on the 39 other samples, rows 37 to 75, and on the 20 new samples of ../wide_design. The same limits of 2 and 5 percent against today's megb() apply, and the 20 new samples give the figure for their design. The result of step 1 does not count here. If xgb() shares the depths, it is confirmed on its own 39 and 60 samples.

**Cost.** About 7 core-hours for step 1 and about 6 for step 2, with a limit of 15 in all.

**Number of settings.** The test in ../two_effects_four_trees is in. Three separate settings gave the smallest jumps between seeds, and the version with a shared random effect was clearly worse on jumps. Three settings are therefore the main version, and one and two are read as well.

**Step 1 result and step 2, added 11:25 AM ET, before any result from step 2.** "both" has the lowest error on average (0.75 percent, standard error 0.40) and in its worst design (1.8 percent), so it is taken. Mixed depths made xgb() 1.8 percent worse on average and 8.5 percent worse in one design, so xgb() keeps depth 6. "full" also stays within the limits (1.24 and 3.5 percent). It differs from xgb() in the sampling only, so it is confirmed next to "both" as the version closer to xgb(). David decides between them if both pass.
