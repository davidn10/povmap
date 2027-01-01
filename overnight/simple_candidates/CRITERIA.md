# Cheap ways to help megb(), written January 1, 2027, 11:50 AM ET, before any result beyond a trial of the script on one sample

The corrected search ("both" in ../better_search) is 2.1 percent worse than today's megb() in the design with few rows and many covariates. David asked at 11:41 AM ET for cheap ways to do better there.

**What is compared.** All finalists of the saved search are fitted once, so that many rules can be read without new fits. Three ideas are tested alone and together.

- **A simple candidate.** Depth 2, leaf weight 10, learning rate .025 and 600 rounds (.05 and 300 in the fits). It is close to megb()'s own default and is never dropped by the early cuts. It joins the pool, replaces the fixed settings, is always one of the three, or gets half the weight.
- **Fewer rounds.** Each finalist is also scored at a quarter, half and three quarters of its rounds, and the best share is used.
- **Leaning to simple trees.** Of the settings within one standard error of the best, the three shallowest are averaged.

**Step 1, choice, on rows 1 to 36.** Error is RMSE over all areas against today's megb(), with equal weight for each design.
1. A rule stays in if it is not worse than "both" by more than one standard error on average, and not by more than 1 percent in any one design.
2. Of those, the rule with the lowest average error is taken. Rules within half a standard error of it count as ties, and the simplest is taken.
3. If no rule is better than "both", nothing is added.

**Step 2, confirmation.** The chosen rule is run on rows 37 to 75, on 20 fresh samples of the design in question (seeds 521 to 540) and compared with "both" and with today's megb() on the same samples. It is adopted if it is at most as bad as "both" on average and better in that design. The limits of 2 and 5 percent against today still apply.

**Cost.** About 5 core-hours for step 1 and about 4 for step 2.

**Step 1 result and step 2, added 12:18 PM ET, before any result from step 2.** "simple+rounds" has the lowest error. It is 0.35 percent above today's megb() (standard error 0.34), 0.41 percent below "both" (0.17), and lower than "both" in every design. No other rule is within half a standard error of it. It takes .41 of today's time. In the design in question it gains 0.4 percent. The simple candidate alone did best there (1.6 percent below "both") but lost 15 percent in another design, so it can't be used by itself. Step 2 compares "simple+rounds" with "both" and today's megb(), and only the fits these rules need are made.
