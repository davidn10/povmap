# Do deeper trees and fewer covariates per tree help xgb()? Rule

Written January 1, 2027, 10:30 PM ET, before any result.

**Why.** A run tuned once on another sample was more accurate in sampled areas than the new search. Its settings had depths of 7, 9 and 12 and used 32 to 49 percent of the covariates per tree. The new search offers random settings of depth 6 and 75 percent only. A free search over depths 1 to 12 did not close this gap in December, so the test leaves out shallow trees.

**The change.** Arm `xgbdeep` is xgb() as chosen, but its 50 random settings have depth 6, 8 or 10 and 50 or 75 percent of the covariates, in all six combinations. Everything else stays, including the fixed and the simple setting. Each sample is tuned on itself.

**The comparison.** The saved `r100c75_simple8`, on the same outcomes, samples and inputs.

**Rule.** xgb() takes the change if all of these hold.
1. The average error falls by more than two standard errors in sampled areas or in all areas, in at least one project.
2. The average error in all areas rises by more than two standard errors in neither project.
3. No limit breaks in all, sampled or unsampled areas. The limits are a rise of 2 percent on average and 5 percent in one outcome.
4. Search and fits together take at most twice as long.

Otherwise xgb() keeps depth 6 and 75 percent. We make no further change to its search before the release, whatever the result.

**Consequence.** If xgb() takes the change, its interval tests must be repeated before any rerun.

**What it cannot show.** The idea came from Colombia's settings, so a gain in Colombia alone is weaker evidence than a gain in RESTAT.
