# Low rates with weak covariates: fixed trees of depth 2 or the shared search in megb()?

Written January 2, 2027, 10:28 AM ET, before any result of the full test. One trial sample was fitted to measure time, and it is not part of the evidence on its own. Made-up data only. No default changes because of it.

**Changed January 2, 2027, 11:10 AM ET, before any comparison of the two methods on the new design.** The first design was stopped after 7 fits of one method. Its signal was too weak. The fixed method kept only 1 to 21 rounds. Each sub-area now has 30 persons instead of 12, and the two signal strengths are higher. All samples are new. The methods and the rules are unchanged.

**Question.** David trusts comparisons with the truth more than held-out tests. In a made-up case with a low rate and weak covariates, which method is closer to the truth, and do its SEs cover the truth?

**Data.** 400 areas, 360 of them sampled with 3 sub-areas of 30 persons. The rate is near 5 percent. There are 46 related covariates. Four designs combine two ways of making the truth with two strengths of the signal. "Smooth" adds up smooth effects of single factors. "Interactions" gets most of its signal from pairs and triples of factors. Neither form is meant to favor one depth. 40 samples of each design, 160 in all.

**Methods.** The fixed method uses fastmegb's own values without tuning (depth 2, learning rate 0.3, at most 1,000 rounds with early stopping, five runs). The new method is the shared search at depth 6 with at most 3 settings and 1 run each. Both give SEs with 100 bootstrap draws.

**Rule for the error**, RMSE against the truth, paired by sample, as percent of the fixed method's RMSE. It is read for sampled and for unsampled areas.
- The new method holds if it is at most 2 percent worse on average over the four designs and at most 5 percent worse in each, the limits that David set.
- A method is called clearly better if the average difference exceeds 2 standard errors.

**Rule for the SEs**, for each method. They cover the truth if the 95 percent intervals cover between 93 and 97 percent of the areas on average over the designs, and at least 90 percent in every design. Otherwise the miss is reported, and the two methods are compared.

**Also reported.** The correlation between the two methods, and the share of areas where they differ by more than one SE..

**What it cannot show.** The designs are invented. They can show that a method fails in such a case, not that it is right in a given country.
