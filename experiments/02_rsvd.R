# Experiment 2: randomized SVD (Option A) versus the baseline.
#   Rscript experiments/02_rsvd.R          (run from the Project folder)
#
#   (a) accuracy vs k for q = 0, 1, 2 over 10 random seeds
#   (b) effect of the oversampling p (k = 50)
#   (c) runtime vs k on a fixed image
#   (d) Eckart-Young check: spectral error of rsvd vs sigma_{k+1}/sigma_1
#
# Outputs: results/tables/rsvd_*.csv, results/figures/rsvd_*.png

source("R/load_all.R"); load_project(".")
source("experiments/plot_helpers.R")
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

SEEDS  <- 1:10
images <- c(kodim23 = "data/kodak/kodim23.png",
            kodim13 = "data/kodak/kodim13.png")
ks <- c(5, 10, 20, 30, 50, 75, 100)

# (a) accuracy vs k ---------------------------------------------------------
acc <- list()
for (name in names(images)) {
  A <- load_gray(images[[name]])
  full <- my_svd(A)
  for (k in ks) {
    base <- evaluate_fit(A, tsvd_compress(A, k, full))
    for (q in 0:2) for (s in SEEDS) {
      f <- rsvd_compress(A, k, p = 10, q = q, seed = s)
      r <- evaluate_fit(A, f)
      acc[[length(acc) + 1]] <- data.frame(
        image = name, k = k, q = q, seed = s,
        rel_err = r$rel_err, psnr_db = r$psnr_db,
        tsvd_rel_err = base$rel_err, tsvd_psnr = base$psnr_db,
        excess_pct = 100 * (r$rel_err / base$rel_err - 1))
    }
  }
  cat("accuracy done:", name, "\n")
}
acc <- do.call(rbind, acc)
write.csv(acc, "results/tables/rsvd_accuracy_raw.csv", row.names = FALSE)
acc_sum <- aggregate(cbind(rel_err, psnr_db, excess_pct) ~ image + k + q, acc,
                     function(v) c(mean = mean(v), sd = sd(v)))
acc_sum <- do.call(data.frame, acc_sum)
write.csv(acc_sum, "results/tables/rsvd_accuracy_summary.csv", row.names = FALSE)

fig_png("results/figures/rsvd_excess_error.png", w = 7.16, h = 2.5)
par(mfrow = c(1, 2))
for (name in names(images)) {
  d <- acc_sum[acc_sum$image == name, ]
  frame_plot(range(ks), c(0.01, 100), "Rank k",
             "Extra error vs. baseline (%)",
             main = sprintf("%s: randomized SVD, p = 10, 10 seeds", name),
             log = "y")
  for (q in 0:2) {
    dq <- d[d$q == q, ]
    m <- pmax(dq$excess_pct.mean, 0.01)
    lo <- pmax(dq$excess_pct.mean - dq$excess_pct.sd, 0.01)
    hi <- dq$excess_pct.mean + dq$excess_pct.sd
    arrows(dq$k, lo, dq$k, hi, angle = 90, code = 3, length = 0.02,
           col = ORANGE3[q + 1], lwd = 1)
    add_series(dq$k, m, ORANGE3[q + 1])
  }
  legend_box("bottomright", paste("q =", 0:2), ORANGE3, ncol = 3)
}
dev.off()

# (b) oversampling p -----------------------------------------------------------
A <- load_gray(images[["kodim23"]]); full <- my_svd(A); k <- 50
base_err <- rel_fro_error(A, reconstruct(tsvd_compress(A, k, full)))
ps <- c(0, 5, 10, 20, 40)
over <- do.call(rbind, lapply(ps, function(p) do.call(rbind, lapply(0:2, function(q) {
  e <- sapply(SEEDS, function(s) rel_fro_error(A, reconstruct(
    rsvd_compress(A, k, p = p, q = q, seed = s))))
  data.frame(p = p, q = q, excess_pct_mean = 100 * (mean(e) / base_err - 1),
             excess_pct_sd = 100 * sd(e) / base_err)
}))))
write.csv(over, "results/tables/rsvd_oversampling.csv", row.names = FALSE)

fig_png("results/figures/rsvd_oversampling.png")
frame_plot(range(ps), c(0.05, 100), "Oversampling p",
           "Extra error vs. baseline (%)", main = "kodim23, k = 50", log = "y")
for (q in 0:2) add_series(ps, pmax(over$excess_pct_mean[over$q == q], 0.05),
                          ORANGE3[q + 1])
legend_box("topright", paste("q =", 0:2), ORANGE3)
dev.off()

# (c) runtime vs k ----------------------------------------------------------
reps <- 3
t_full <- time_it(function() tsvd_compress(A, 50), reps = 1)$seconds
t_ref  <- time_it(function() reference_svd_compress(A, 50), reps = reps)$seconds
times <- do.call(rbind, lapply(ks, function(k) data.frame(
  k = k,
  tsvd_own    = t_full,           # full SVD: independent of k
  rsvd_own    = time_it(function() rsvd_compress(A, k, seed = 1), reps = reps)$seconds,
  rsvd_lapack = time_it(function() rsvd_compress(A, k, seed = 1, backend = "lapack"),
                        reps = reps)$seconds,
  svd_lapack  = t_ref)))
write.csv(times, "results/tables/rsvd_time_vs_k.csv", row.names = FALSE)
print(times, digits = 3)

fig_png("results/figures/rsvd_time_vs_k.png")
frame_plot(range(ks), range(c(0.01, unlist(times[, -1]))) * c(0.8, 1.5),
           "Rank k", "Time (s)", main = "kodim23 (512 x 768), q = 2, p = 10",
           log = "y")
add_series(ks, times$tsvd_own, PAL["tsvd"])
add_series(ks, times$rsvd_own, PAL["rsvd"])
add_series(ks, times$rsvd_lapack, PAL["rsvd"], lty = 2, pch = 1)
add_series(ks, times$svd_lapack, PAL["reference"], lty = 2, pch = 1)
legend_box("bottomright", c("Truncated SVD (ours)", "Randomized SVD (ours)",
                      "Randomized SVD (LAPACK QR/SVD)", "base::svd (LAPACK)"),
           c(PAL["tsvd"], PAL["rsvd"], PAL["rsvd"], PAL["reference"]),
           lty = c(1, 1, 2, 2), pch = c(19, 19, 1, 1), cex = 0.85)
dev.off()

# (d) Eckart-Young check ----------------------------------------------------------
ey <- do.call(rbind, lapply(c(10, 50, 100), function(k) {
  f <- rsvd_compress(A, k, seed = 1)
  data.frame(k = k, sigma_ratio = full$d[k + 1] / full$d[1],
             rsvd_spec_err = spectral_rel_error(A, reconstruct(f)),
             tsvd_spec_err = spectral_rel_error(A, reconstruct(tsvd_compress(A, k, full))))
}))
write.csv(ey, "results/tables/rsvd_spectral_check.csv", row.names = FALSE)
print(ey, digits = 4)

print(acc_sum[acc_sum$k %in% c(10, 50, 100), ], digits = 3)
cat("\nDone.\n")
