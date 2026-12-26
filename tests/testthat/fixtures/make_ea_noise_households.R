# Makes ea_noise_households.csv: 12 invented EAs with 1 to 8 sampled households each. Every value is a random draw.
# Nothing comes from a survey. y is a 0/1 household outcome, count a number of persons out of persons.
set.seed(20261226)
n <- c(1, 1, 2, 2, 3, 4, 5, 5, 6, 7, 8, 8)
d <- data.frame(ea = rep(sprintf("E%02d", seq_along(n)), n), weight = round(runif(sum(n), 20, 200), 1))
p <- rep(c(0, .2, .5, .1, 0, .3, .2, .1, .4, .2, .1, 0), n)
d$y <- rbinom(nrow(d), 1, p)
d$persons <- sample(0:6, nrow(d), TRUE, prob = c(.05, .15, .2, .2, .2, .1, .1))
d$persons[!duplicated(d$ea)] <- 3L                     # every EA keeps at least one household with persons
d$count <- rbinom(nrow(d), d$persons, p)
write.csv(d, "ea_noise_households.csv", row.names = FALSE, quote = FALSE)
