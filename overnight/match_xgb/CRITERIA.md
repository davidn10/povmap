# xgb() matched to megb() except for the trees and the depths

Written January 1, 2027, 12:37 PM ET, after a trial on samples 1 and 5 only, before any other result.

Random splits failed in xgb() (see ../random_splits_xgb). This test keeps XGBoost trees with depth 6. Everything else follows megb(). All rows and covariates are used. The final fits use at most three settings, one run each, and the faster trees.

All 135 samples are used, and xgb()'s current candidate is the comparison.

1. A version passes if its error is at most 2% higher on average and at most 5% higher in any design, for all areas and for sampled areas alone.
2. "match" is the main version.
3. "simple+rounds" is used if it passes and megb() adopts it, because the search then stays the same in both functions. It must also be no more than one standard error worse than "match". The other versions only explain the result.
4. The share of designs and the run time are reported next to the error. David makes the final choice.
