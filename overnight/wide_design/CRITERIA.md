# New samples of the design that missed the 5 percent limit, written January 1, 2027, 10:07 AM ET, before any result

The shared search in megb() met the limit of 2 percent on average, but it was 5.8 percent worse than today's megb() in the design with few rows and many covariates (ea_wide). That design had only four samples. David agreed at 10:05 AM ET to run new samples of that one design, to see whether the miss is real.

**Samples.** Twenty new samples, with seeds 501 to 520. No test has used them. The number is fixed, and no samples are added after the result is seen. If one sample differs from today's megb() by about 5 percent from another, the standard error is about 1.1 points. A true loss of 5 percent would then be more than four standard errors from zero.

**The original four do not count.** They are the reason for this test, so counting them would bias the result upward. They are shown next to the new ones, and a figure over all 24 is given for information only.

**What is compared, all with 50 random settings and equal weights.**
1. Today's megb() with its own tuning, as the baseline.
2. The shared search as tested.
3. Each faster version that still meets the rules of ../fewer_settings or ../shared_effect, apart from the limit for this design. These use the saved search and runs of the same 20 samples, and they start once those two tests are read.

**Rule.** Error is RMSE over all areas, as a percent of today's mean RMSE over the 20 samples. The result replaces the one from the original four samples in the limit of 5 percent for any one design.

- A version **fails** if its average error is more than 5 percent above today's megb().
- It **passes clearly** if the one-sided 95 percent upper end is also below 5 percent.
- It **passes provisionally** if the average is at most 5 percent but the upper end is not below it. David then decides.
- The average over the six designs is computed again with the new result for this design. It must still be at most 2 percent.
- A version with a shared random effect must meet the same limits in sampled areas alone, as in its own rule.
- Each faster version is judged by itself. If the shared search as tested passes and a faster version fails, the faster version is dropped.

**Cost.** About 7 core-hours for the first two and about 3 for the faster versions, with a limit of 10 in all.

**Faster versions taken over, added 10:08 AM ET, before any result from the new samples.** The test of fewer settings is in. All its versions stayed within 1 percent of the full version on average. The ones carried over use one run each of the best one, two or three settings, with faster trees in the final fits (twice the learning rate, half the rounds). The same versions with the normal trees come from the saved runs at no cost. Any version with a shared random effect is added here when that test is read.
