# Averaging fewer settings, written January 1, 2027, 8:30 AM ET, before any result by cap

David asked at 8:23 AM ET whether fewer models can be averaged. The reason is run time, mostly in megb()'s final fits.

**What is compared.** Equal weights within one paired standard error of the best, with at most 1, 2, 3, 5 or 8 settings, best first. Eight is the version under test today.

- **xgb().** The caps are read from saved results on the 39 confirmation samples and the 60 new samples. Each setting keeps its five boosters. No new fits.
- **megb().** Time depends on the total number of runs, so each cap is read with one and with two runs for each setting. A single setting is also read with five runs. Twelve of the 39 samples save every run. The other 27 need new fits, which wait for David's yes.

**Rule.** Error is RMSE over all areas, as a percent of the design's mean RMSE, with equal weight for each design.

1. A cap qualifies in a function if its error is at most 1 percent above the cap of 8 on average. It must also be at most 2 percent above today's procedure of that function on average, and at most 5 percent in any one design.
2. The cap is shared, so it must qualify in both functions.
3. Among the qualifying versions, the one with the least total time for a sample in megb() is taken. A tie goes to the larger cap.
4. If the limit in point 1 lies within one standard error of the result, it is a close call. It goes to David with both numbers.
5. Until megb() has been read, the xgb() result alone changes nothing.

The same search is used as in the procedure chosen today.

Addition of 8:30 AM ET, still before any result by cap. David approved both megb() tests at 8:25 AM ET, with a limit of 12 core-hours.

- The megb() versions are 1 setting with 1, 2 or 5 runs, 2 or 3 settings with 1 or 2 runs each, and 5 or 8 settings with 1 run each. The baseline "cap of 8" is the saved average with at least 5 runs in all.
- Each version is also read with faster trees in the final fits, at twice the learning rate and half the rounds. It follows the same rule. At equal qualification the time decides.
- The settings come from the search with 50 random settings. They are the same for every version.
- A single setting picked by its score is allowed to win. So is a version with fewer runs.
