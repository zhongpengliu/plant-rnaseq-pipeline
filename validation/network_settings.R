source("scripts/lib/network.R")
for (type in c("signed", "unsigned", "signed hybrid")) {
  x <- network_settings(type, estimate = 7)
  stopifnot(x$type == type, x$tom == if (type == "unsigned") "unsigned" else "signed", x$power == 7)
}
stopifnot(inherits(try(network_settings("signed", "unsigned", estimate = 3), silent = TRUE), "try-error"),
          network_settings("signed", "unsigned", power = "4")$power == 4)
set.seed(25)
signal <- rnorm(22)
x <- cbind(signal, -signal, signal, signal)
me <- cbind(MEred = signal)
color <- c("red", "red", "red", "grey")
s <- eigengene_stability(x, color, me, TRUE)
stopifnot(nrow(s) == 1L, s$valid_folds == 22, s$min_abs_cor > 0.99999,
          nrow(eigengene_stability(x, rep("grey",4), me, TRUE)) == 0L,
          !eigengene_stability(x, color, me, FALSE)$evaluated)
cat("PASS: network settings, mixed-power rejection and leave-one-out diagnostics\n")
