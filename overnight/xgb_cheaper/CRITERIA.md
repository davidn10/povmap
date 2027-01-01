# What counts as passing for the cheaper xgb() searches, written January 1, 2027, about 4:40 AM ET, before any fit of these searches

David approved the plan at 4:37 AM ET. Cloud and saved test samples only.

Searches, all with 64 bins in the search and 256 bins in the final fit, depth 6, row sampling 0.75 and column sampling 0.75 for the 50 random settings. The package's fixed settings stay a candidate with their own values.
- A. The other four parameters are searched.
- B. As A, but every candidate, the fixed settings included, is searched at twice its learning rate and half its rounds. The final fit uses the original values.

Each is read with its first 50, 35 and 25 settings. The early cuts keep the same shares. So there are six arms.

**Screen, the first six samples of each of the six designs (36 pairs).** The comparison is today's reference rule with 256 bins and 50 settings. The measure is the percent change in RMSE over all areas relative to the design's mean RMSE, with equal weight for each design. An arm passes if
1. its average loss is at most 1 percent,
2. the one-sided 95 percent upper end is at most 2 percent, and
3. no design loses more than 5 percent on average.

The fastest arm that passes goes on, judged by the mean over designs of its time as a share of today's. It must take at least 10 percent less time than the 64-bin search with all seven parameters. Otherwise that version stays.

**Confirm, the other 39 samples, once, whole xgb() calls for today's rule and the chosen search.** It passes if the average loss is at most 2 percent, its one-sided 95 percent upper end is at most 2 percent, and no design loses more than 5 percent. If it fails, we fall back to the 64-bin result of the first test. No second arm is tried.

**Colombia-like made-up case.** It is fixed before any shortcut is run on it. The chosen search must then lose at most 2 percent on average there, and at most 5 percent in any one version of the case.

# Added January 1, 2027, 5:22 AM ET, before any fit of the 36 samples

David agreed at 5:18 AM ET that the screen and the confirmation run on his Linux server. Only one sample (syn 301) has been run, in the cloud, to check the script. Today's rule and the 64-bin search with all seven parameters are refitted there too, so that every error and time comes from one machine. Time is the sum of the search fits and the final fit. Nothing else changes.

# Added January 1, 2027, 5:28 AM ET, before any result of the screen

The 64-bin search with all seven parameters did not pass its own test, so the fallback is today's search. That version is also run on the 39 other samples, as information for David. It is not a second chance under the first test.
