# Do xgb() and megb() need different tree depths? Predictions and rules

Written January 1, 2027, 6:20 PM ET, before any result of this test.

**Question.** The shared search tries depths 1, 2, 3, 4 and 6 in megb() and depth 6 in xgb(). David's rule is that the functions agree unless there is a clear reason. Is there one here?

**The explanation under test.** xgb() has no area effect, so its trees must learn differences between areas themselves, and this takes depth. The tuning score judges only left-out areas, so it cannot see what depth is worth in sampled areas. With mixed depths it may then choose trees that are too shallow. megb() has an area effect, so it should lose nothing.

**Other explanations.** Shallow settings may win by chance, because the score is noisy and mixed depths offer more candidates. Shallow trees may also miss interactions between covariates. Both would hurt unsampled areas as well, and neither would depend on the size of the area effect.

**A reason for doubt.** Both searches already include the fixed setting with depth 8 and the simple setting with depth 2. In earlier made-up data the loss of xgb() from mixed depths was 1.8 percent on average, but 8.5 percent in one design. That is one design, and it may be chance.

## Part A, country data
- xgb() as chosen, but with mixed depths, against the saved runs with depth 6 (`r100c75_simple8`).
- megb() as chosen, but with depth 6 only, against the saved runs with mixed depths (`megb_new3_simple`).
- The same outcomes, samples and inputs as in the saved runs. Colombia has 60 cells for each function. RESTAT has 80 for xgb() and 40 for megb().

**Prediction.** xgb() gets worse in sampled areas and changes little in unsampled areas. megb() with depth 6 gets worse in unsampled areas, or does not change.

**Rule.** A version is clearly worse if its average error rises by more than two standard errors, in all areas or in sampled or unsampled areas, or if it breaks a limit of 2 percent on average or 5 percent in one outcome.
1. If mixed depths are clearly worse in xgb() in at least one project, and not clearly better in the other, the difference stays and has evidence from country data.
2. If mixed depths are clearly worse in neither project, xgb() takes the mixed depths, because the functions should then agree.
3. If rule 2 does not apply, but depth 6 is clearly worse for megb() in neither project, both functions could use depth 6. David then chooses between one depth for both and the difference.
4. If the projects disagree, David decides.

With two functions, three groups of areas and two projects, one result beyond two standard errors can occur by chance. A rise that shows up in one group of one project only is reported as weak evidence.

## Part B, the mechanism, on made-up data
100 areas, 65 of them sampled with 8 EAs each. The standard deviation of the area effect is 0 or 0.4, against 0.32 for the EAs. Each is run without and with three covariates that are constant within an area and unrelated to the outcome, which let trees tell areas apart. Both functions are fitted with depth 6 and with mixed depths on the same 36 samples. Changes are measured in mean squared error, because in percent of the RMSE a large area effect would hide them. Percent changes are shown beside them.

**Prediction.** The loss of xgb() from mixed depths in sampled areas is near zero without an area effect and rises with it. The rise is larger with the area covariates. megb() shows no such rise.

**Rule.** The explanation is supported if both hold by more than two standard errors, paired over samples.
1. The loss of xgb() in sampled areas rises from no area effect to the largest one.
2. This rise is larger than megb()'s.

If only the first holds, the explanation is not specific to xgb(). If neither holds, we drop the explanation and say so, and only part A counts for the choice of depth. Part B alone never changes a setting.
