# Result, January 1, 2027, 12:45 PM ET

All 135 made-up samples finished without failures. Errors are percent differences from the current candidate of xgb(), with standard errors in parentheses.

| Version | All areas | Worst design | Sampled areas |
| --- | --- | --- | --- |
| match, up to three settings | 0.55 (0.34) | 2.3 | 0.49 (0.40) |
| match8, up to eight settings | 0.03 (0.32) | 2.0 | -0.10 (0.37) |
| simple, adds the simple candidate | 0.38 (0.33) | 1.6 | 0.68 (0.39) |
| rounds, allows fewer rounds | 1.05 (0.36) | 2.3 | 1.26 (0.42) |
| simple+rounds | 0.95 (0.35) | 2.6 | 1.56 (0.40) |
| normal, chosen values in the final fits | 0.61 (0.34) | 2.4 | 0.56 (0.40) |

- "match" passes the rule.
- "simple+rounds" is within the two limits. It is 0.40 (0.18) worse than "match", which is more than one standard error, so the rule does not choose it for xgb().
- Fewer rounds cause the loss, 0.50 (0.14) against "match". The simple candidate alone makes no clear difference, -0.16 (0.12).
- Averaging up to eight settings is 0.52 (0.17) better than up to three.
- The search takes 38 seconds on average, and the final fits take 2 seconds for three settings and 4 for eight.
