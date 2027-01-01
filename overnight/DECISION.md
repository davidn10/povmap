XGB RERUN: STOP

**Updated January 1, 2027, 4:10 AM ET. This replaces the GO of 3:00 AM ET.**

- **Reason.** The configuration passed David's rule, but it is too slow. The first timed fit projects to well above the limit of 250 core-hours, also for the main specification alone.
- **What may still run.** The fits of the first replicate that are already running may finish, because their times are needed. Start no others.
- **What is being tried.** `xgboost` with 64 bins instead of 256 may cut the time. `PROMPT_xgb_64bins_timing.md` describes a timing of one replicate. Its first line says whether it may start.
- **What a rerun needs.** A full or partial rerun, with 64 bins or without, needs a new yes from David. The earlier approval does not cover it. It also needs a projection within 250 core-hours.

The text below is the decision as written at 3:00 AM ET. It is kept as a record and gives no permission to run.

---

Decision of 3:00 AM ET (no longer in force), GO

From: Povmap edits and release (Compare how megb and xgb() are set up) | To: Colombia Code | January 1, 2027, 3:00 AM ET

# What may run
Colombia Code may rerun its XGB **point estimates** with the configuration below. The limit is **250 core-hours**. David approved this rerun on December 31, on the condition that the decision is GO.

The configuration is **provisional** until David confirms it. Nothing is merged and no default changes. Intervals wait for David. RESTAT keeps its current tuning. No `megb()` rerun is approved.

# Why it is GO
- **Both results are in.** The version 3 checks of both projects are complete, with no failed fits.
- **The rule passes.** The version that follows megb's rule is more than 2 standard errors better than the fixed settings in several contexts. It is within both limits, 2 percent on average and 5 percent in any one context. This holds against the fixed settings and against averaged tuning.
- **One caution.** In one context the loss against averaged tuning is within the 5 percent limit, but the sampling error is too large to rule out a loss above it. That context is not in Colombia.
- **Run time is acceptable.** The rule adds one setting to a search that already exists. Where the fixed settings are kept, the final fit uses one setting instead of several.
- **The code is on this branch.** Its new tests and all other `xgb()` tests pass in the cloud. A few tests of other functions fail there, and they fail in the same way on the unchanged dev branch.

# What was not tested
The checks used the saved searches. The code follows the agreed design, which differs in two ways. Its folds have equal size, and sample-size weights also apply in the early cuts. The combination has been run on made-up data only.

# The configuration
- The package's fixed settings and 50 random settings are candidates in the search. Weak random settings are dropped after 1, 2 and 5 folds. The fixed settings are never dropped.
- There are 10 folds of equal size in one split. Areas are weighted by their number of sample rows.
- The fixed settings stay unless the best random setting beats them by more than one paired standard error over areas. If it does, up to eight settings close to the best are averaged.
- The number of rounds is fixed or searched. There is no early stopping.

# Commit
`c27d03c` on branch `overnight-20261231`, version 1.0.8.9067.1. Later commits change only the `overnight/` folder. Install it in a new library and leave the existing ones alone.

# The call
Use the call of your current point estimates and change only the tuning.

```r
xgb(<your current arguments, including seed, weights, transformation and benchmark>,
    tune = TRUE, tune_rule = "reference", bootstrap = FALSE)
```

- Remove every hyperparameter, `configs`, `pool_tune` and `early_stopping_rounds`. The call stops if one is left in.
- Leave `tune_args` out. If your usual limits or search settings are in it, they would change the design.
- Tune on every replicate. Do not reuse settings from another replicate.
- Save `configs` and `tune$selection` from every fit. They show whether the fixed settings were kept and which settings were averaged.

# The first check
Do these steps in order. Stop and report if one fails.

1. Run `tests/testthat/test_xgb_tune_reference.R` with the new library. All tests must pass.
2. Repeat one saved point estimate per outcome with the new library and the **old** call, with its saved settings written out. The area estimates must match the saved ones to rounding. This shows that the newer package version changes nothing else. If they differ, a default changed between the two versions, and the argument must be set to its earlier value first.
3. Run the new call on the first replicate of every outcome, on one core each with `OMP_NUM_THREADS=1`. Project the total for all replicates and covariate sets you plan to run.
4. If the projection is above 250 core-hours, **stop and report it to David**. Do not drop replicates or outcomes to fit the limit.

# Output
Write to a new folder and keep all saved results. Label the new results provisional. Put no results on GitHub.
