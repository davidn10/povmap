# The same final fits in xgb() and megb(), written January 1, 2027, 11:38 AM ET, before any result

The searches of the two functions now differ in the trees, the depths and the sampling only. David agreed at 11:35 AM ET to test whether the steps after the search can match too, and whether the fixed settings need their own sampling in megb().

**Part 1, final fits of xgb().** megb() averages at most three settings, with one run for each and faster trees (twice the learning rate and half the rounds). xgb() averages up to eight, with five runs for each and the chosen values. Each change is read alone and together, with the saved faster search of 50 settings. The samples are the 39 and the 60 of the earlier confirmations. Every version is fitted with two seeds.

1. Error is RMSE over all areas, as a percent of the design's mean RMSE, with equal weight for each design.
2. A version qualifies if its error is at most 1 percent above up to eight settings with five runs on average, and at most 3 percent in any one design.
3. The spread of an area's estimate between two seeds of the final fits is reported. A version that more than doubles it is not recommended without saying so.
4. If all three changes together qualify, they are recommended, because the functions then match. If not, the version with the most changes that qualifies is recommended.
5. A limit within one standard error of the result is a close call and goes to David.

**Part 2, the fixed settings in megb().** They are one of the 51 candidates and keep their own sampling of rows (.577) and covariates (.749). "plain" is the search called "both" in ../better_search with no sampling for the fixed settings either. It is run on the same 36, 39 and 20 samples. Fits that do not change are taken from the saved files.

1. "plain" replaces "both" if its error is not higher by more than one standard error on average, and not by more than 1 percent in any one design. It is then preferred because nothing in megb() is sampled.
2. The limits of 2 and 5 percent against today's megb() must still hold.

**Cost.** About 1.5 core-hours for part 1 and about 1 for part 2, with a limit of 5 in all. Made-up samples only.
