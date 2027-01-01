# The random effect estimated once and shared, written January 1, 2027, 9:20 AM ET, before any result

David approved this test at 9:16 AM ET, with about 2 to 3 core-hours and a limit of 4, on the same 39 made-up samples.

**What is compared.** A quick untuned megb() fit estimates the area effects once. Each averaged setting then starts from them and takes one step or two steps, instead of 7 or more. The settings are those of the saved search with 50 random settings, at most 8. There are at least 5 runs in all, as in the full version. Fewer settings with one run each are also read.

**Second arm, added 9:25 AM ET, before any result from the 39 samples.** David asked at 9:17 AM ET for an arm with normal trees. The random effect then comes from one full run of the setting with the lowest tuning error. The other settings start from it. That full run counts as the first run of its setting. At 9:19 AM ET he allowed the test to go over 4 core-hours.

**Rule.** Error is RMSE over all areas, as a percent of the design's mean RMSE, with equal weight for each design.

1. A version passes if its error is at most 1 percent above the full version on average. It must also be at most 2 percent above today's megb() on average, and at most 5 percent in any one design.
2. It must also pass the limits of 2 and 5 percent against today's megb() in sampled areas alone, because the random effect matters most there.
3. One step is preferred to two if both pass. The quick-tree arm is preferred to the normal-tree arm if both pass.
4. If a limit lies within one standard error of the result, the result is a close call and goes to David.
5. The variance of the random effect and of the error are compared with those of a full fit of the best setting. An average difference above 10 percent is reported as a problem for the intervals. It does not decide the point estimates.

If it passes, it competes with the versions with fewer settings on total time.
