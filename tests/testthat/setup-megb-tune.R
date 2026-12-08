# megb() tunes the xgboost parameters by default (about 120 extra fits). The tests
# turn it off, apart from the tuning tests, which set tune = TRUE themselves.
options(megb.tune = FALSE)
