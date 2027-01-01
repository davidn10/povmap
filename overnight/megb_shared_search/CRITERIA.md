# The shared search in megb(), written January 1, 2027, 6:36 AM ET, before any result

David approved this test at 6:13 AM ET, with about 10 core-hours and a limit of 15. At 6:15 AM ET he noted that the search should use megb()'s random splits, because that is an intentional difference. He is right, and the main arm now does.

**What is compared.** Each arm searches on the trees alone, without the random effect. It uses the candidates, folds, cuts and score of xgb()'s faster search. The settings with weight are then fitted as full megb() models with every round kept, and averaged.

- **L, main arm.** The search uses megb()'s own trees, which are LightGBM with random splits. It is run on the 39 confirmation samples, rows 37 to 75.
- **X, second arm.** The search is the saved one from xgboost. It is run on rows 37 to 54, three samples for each of six designs. It only shows whether the search needs random splits.
- **Baseline.** Today's megb() with its own tuning, on the same samples.

Each arm is read with 50 and with 25 random settings, under version A (equal weights) and version B (gradual weights).

**Pass rule.** Error is RMSE over all areas, as a percent of the design's mean RMSE, with equal weight for each design. A combination passes if its error is at most 2 percent above today's megb() on average and at most 5 percent in any one design. The one-sided 95 percent upper end of the average is reported. If it is above 2 percent, the pass is called provisional.

**Order of preference.**
1. L is preferred. X replaces it only if L's error is higher than X's by more than two standard errors on the same samples.
2. The averaging version is chosen by CRITERIA_averaging.md, with L standing in for the earlier averaging test on megb()'s own grid. That test is dropped, because the shared design would replace the grid.
3. The number of settings is chosen by CRITERIA_cheaper.md from xgb(). megb() uses the same number if that combination passes here. If only the other number passes here, David decides.

If no combination of L passes, the shared search is not proposed for megb(). David then chooses between a slower search and a deliberate difference in megb()'s candidates.

Run time is reported for the search and for the final fits.
