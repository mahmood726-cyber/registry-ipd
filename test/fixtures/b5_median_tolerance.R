## b5_median_tolerance.R - reference for test/b5_median_tolerance.spec.js (R 4.6.0, survival 3.8.6).
## Two events, at t = 2 and t = 12, weighted so that the Kaplan-Meier value at 2 is 0.5 + delta and at 12 is 0.
## survfit's median is the midpoint 7 when |S(2) - 0.5| < sqrt(.Machine$double.eps), else 12.
suppressPackageStartupMessages(library(survival))
for (d in c(0, 1e-9, 1.4e-8, 1.5e-8, 2e-8, 1e-6, -1e-9, -1.4e-8)) {
  w2 <- (0.5 + d) / (0.5 - d)
  f <- survfit(Surv(c(2, 12), c(1, 1)) ~ 1, weights = c(1, w2))
  cat(sprintf("delta %.17g median %.17g\n", d, unname(summary(f)$table["median"])))
}
