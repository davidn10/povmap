From: Povmap edits and release (Compare how megb and xgb() are set up) | To: Colombia Code | January 1, 2027, 2:30 AM ET

# megb test, step 1. Go on with the 60 fits, against your final run as it is

You were right to stop. The saved settings were tuned once, on a replicate outside the test, and reused. The fixed fits do not depend on that, because nothing is tuned in them. They are needed whichever comparison David prefers, so they can run now.

**What is approved and what is not.** David approved these 60 fits in Colombia, with a limit of 30 core-hours and up to 10 free Linux cores. The change below is ours. He has not seen it yet, and he will read about it in our morning summary. It adds no fits. Tuning `megb()` again on every replicate is **not** approved.

## Steps
1. Take the new `megb_fixed_step1.R` from this branch. `run_all()` has one new argument, `reused_ok`. Nothing else changed.
2. Run `rows <- run_all(get_cell, settings, dir, cores = 10, reused_ok = TRUE)`, with fewer cores if fewer are free. Fill `common` in `get_cell()` with the arguments of your final call, because `check_saved()` did not need them.
3. With `reused_ok = TRUE` the script still stops if the tuning replicate is not recorded, differs within an outcome, or is one of replicates 2 to 11.
4. All other rules of `PROMPT_megb_step1.md` stay. That covers the check of the six repeated fits, 518 rounds in every fixed fit, the limit, the reading rule and the report.

## How to read it
The comparison is now with your final run, tuned once and reused. Call the saved side "tuned once" in every table.

- It shows whether the fixed settings hold up against the results you have.
- It does not show how they compare with `megb()` tuned on each sample, which is what the package does by default. A pass or a failure here is therefore provisional for `megb()` itself.
- The saved search time is the time of one search, and it counts once for each outcome.

Put no results on GitHub. Print them in your session.
