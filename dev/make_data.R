# Writes the simulated sample panels in data/ (run from the module folder: Rscript dev/make_data.R).
# Model: y = 1 + 0.5 x1 - 0.3 x2 + alpha_i + e_it, where x1 is correlated with alpha_i
# (so pooled OLS is biased, fixed and random effects differ, and the Hausman test should reject).
set.seed(20261215)
N <- 60
Tn <- 12
firm <- rep(seq_len(N), each = Tn)
year <- rep(2011:(2010 + Tn), times = N)
alpha <- rnorm(N, 0, 1)
x1 <- 0.6 * alpha[firm] + rnorm(N * Tn)
x2 <- rnorm(N * Tn, 0, 1)
y <- 1 + 0.5 * x1 - 0.3 * x2 + alpha[firm] + rnorm(N * Tn, 0, 0.7)
balanced <- data.frame(firm = firm, year = year, y = round(y, 4), x1 = round(x1, 4), x2 = round(x2, 4))
write.csv(balanced, file.path("data", "sim_panel.csv"), row.names = FALSE)

# Unbalanced version: about 15% of the rows are dropped at random, and firm 7 is observed in 3 years only.
drop <- sample(nrow(balanced), round(0.15 * nrow(balanced)))
unbal <- balanced[-drop, ]
unbal <- unbal[!(unbal$firm == 7 & !(unbal$year %in% 2011:2013)), ]
unbal <- unbal[order(unbal$firm, unbal$year), ]
write.csv(unbal, file.path("data", "sim_panel_unbalanced.csv"), row.names = FALSE)
cat("rows:", nrow(balanced), nrow(unbal), "\n")
