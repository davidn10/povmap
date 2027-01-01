STATUS: ON HOLD. Do not start until this line says READY.

From: Povmap edits and release (Compare how megb and xgb() are set up) | To: Colombia Code | January 1, 2027, 4:10 AM ET

# Time one replicate of the new tuning with 64 bins

## Goal
The new tuning is too slow for the 250 core-hour limit. Most of the time goes to training about 200 models in each fit. `xgboost` sorts each covariate into up to 256 bins, and 64 bins should be faster. We have only test data on this. The goal is to measure the gain on your data.

David approved this timing on January 1 at 4:00 AM ET, on the condition that our own test of 64 bins passes first. He approved **one replicate of the six outcomes and nothing more**. The full rerun needs a separate yes from him.

## Steps
1. Wait for your first-replicate fits with the current 256 bins to finish. They are the comparison. Do not repeat them.
2. Use the same library (`c27d03c`), machine, main specification, replicate 1, seeds and arguments as in those fits. Add one argument.

```r
xgb(<the same arguments>, tune = TRUE, tune_rule = "reference", bootstrap = FALSE, max_bin = 64)
```

3. Leave `tune_args` out. The 50 random settings, 10 folds and early cuts stay as they are.
4. Use one core for each fit and `OMP_NUM_THREADS=1`. Run as many fits side by side as in the 256-bin run, so that the times can be compared. Use only free cores.
5. Write to a new folder. Change no saved file.

## Limit
Six fits and **1 core-hour** in total. Stop and report if the sum goes above it.

## What to report
Print a table in your session with one row per outcome.
- Seconds with 256 bins and with 64 bins, and how many other jobs were running.
- Whether the fixed settings were kept, and how many settings were averaged, for both.
- The correlation and the largest absolute difference between the two sets of area estimates.
- RMSE over all areas for both. One replicate cannot show whether accuracy changes, so do not draw a conclusion from it.

Then project the core-hours for the main specification and for all planned fits. Start nothing else. Put no results on GitHub.
