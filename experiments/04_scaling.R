# Experiment 4: runtime and memory vs image size.
#   Rscript experiments/04_scaling.R          (run from the Project folder)
#
# Square centre crops n x n (n = 128 ... 1024) of the 1024 x 1024 SIPI image
# 5.3.01. Fixed k = 50 (randomized: p = 10, q = 2); block method b = 64 with
# the budget of a rank-50 SVD. Every timing covers the whole method.
# The slope of log(time) vs log(n) estimates the exponent of the cost:
#   truncated SVD (full SVD then truncate)  O(n^3)
#   randomized SVD (k fixed)                 O(n^2 k)
#   block SVD (b fixed)                      O(n^2 b)
#
# Outputs: results/tables/scaling_*.csv, results/figures/scaling_time.png

source("R/load_all.R"); load_project(".")
source("experiments/plot_helpers.R")
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

big <- load_gray("data/misc/5.3.01.tiff")
ns <- c(128, 256, 384, 512, 768, 1024)
k <- 50; b <- 64

rows <- list()
if (Sys.getenv("REPLOT") == "1") ns_run <- integer(0) else ns_run <- ns
for (n in ns_run) {
  A <- crop_center(big, n)
  reps <- if (n <= 512) 3 else 1
  budget <- budget_for_rank(A, k)
  t <- c(
    tsvd        = time_it(function() tsvd_compress(A, k), reps = reps)$seconds,
    rsvd        = time_it(function() rsvd_compress(A, k, seed = 1), reps = reps)$seconds,
    block_adaptive = time_it(function() block_svd_compress(A, b, budget, "adaptive"),
                             reps = reps)$seconds,
    rsvd_lapack = time_it(function() rsvd_compress(A, k, seed = 1, backend = "lapack"),
                          reps = 3)$seconds,
    svd_lapack  = time_it(function() reference_svd_compress(A, k), reps = 3)$seconds)
  rows[[length(rows) + 1]] <- data.frame(n = n, t(t))
  cat(sprintf("n = %4d  %s\n", n, paste(sprintf("%s %.3fs", names(t), t), collapse = "  ")))
}
if (length(rows)) {
  tm <- do.call(rbind, rows)
  write.csv(tm, "results/tables/scaling_time.csv", row.names = FALSE)
} else tm <- read.csv("results/tables/scaling_time.csv")   # REPLOT=1: reuse timings

# Fitted exponents on n >= 256 (small sizes are dominated by overheads)
fit_slope <- function(m) {
  sub <- tm[tm$n >= 256, ]
  unname(coef(lm(log(sub[[m]]) ~ log(sub$n)))[2])
}
slopes <- data.frame(method = names(tm)[-1],
                     slope = sapply(names(tm)[-1], fit_slope),
                     theory = c("3", "2 (k fixed)", "2 (b fixed)", "2 (k fixed)", "3"))
write.csv(slopes, "results/tables/scaling_slopes.csv", row.names = FALSE)
print(slopes, digits = 3)

fig_png("results/figures/scaling_time.png", w = 3.5, h = 2.8)
yl <- range(unlist(tm[, -1])) * c(0.7, 1.5)
frame_plot(range(ns), yl, "Image size n (n x n)", "Time (s)",
           main = "Runtime vs size (k = 50)", log = "xy", xat = ns)
add_series(tm$n, tm$tsvd, PAL["tsvd"])
add_series(tm$n, tm$block_adaptive, PAL["block_adaptive"])
add_series(tm$n, tm$rsvd, PAL["rsvd"])
add_series(tm$n, tm$rsvd_lapack, PAL["rsvd"], lty = 2, pch = 1)
add_series(tm$n, tm$svd_lapack, PAL["reference"], lty = 2, pch = 1)
lab <- function(m, txt) text(max(ns), tm[[m]][length(ns)], txt, pos = 2, cex = 0.8,
                             col = INK, offset = 0.6)
legend_box("topleft",
           c(sprintf("Truncated SVD, ours (slope %.1f)", slopes$slope[1]),
             sprintf("Block SVD b=64, ours (slope %.1f)", slopes$slope[3]),
             sprintf("Randomized SVD, ours (slope %.1f)", slopes$slope[2]),
             "Randomized SVD, LAPACK QR/SVD", "base::svd (LAPACK)"),
           PAL[c("tsvd", "block_adaptive", "rsvd", "rsvd", "reference")],
           lty = c(1, 1, 1, 2, 2), pch = c(19, 19, 19, 1, 1), cex = 0.75)
dev.off()

# Working memory (numbers held at the peak, doubles), analytic, m = n:
#   truncated SVD : A (n^2) + A^T A (n^2) + eigenvectors (n^2) + U (n^2)
#   randomized    : A (n^2) + Omega, Y/Q, Z (3 n l) + B (l n) + small SVD
#   block (ours)  : A (n^2) + factors of every block (about 2 n^2, kept so
#                   the allocation can be re-run for any budget)
mem <- do.call(rbind, lapply(ns, function(n) {
  l <- k + 10
  data.frame(n = n,
             tsvd_MB  = 4 * n^2 * 8 / 2^20,
             rsvd_MB  = (n^2 + 4 * n * l + l^2) * 8 / 2^20,
             block_MB = (n^2 + 2 * n^2 + (n / b)^2 * b) * 8 / 2^20,
             input_MB = n^2 * 8 / 2^20)
}))
write.csv(mem, "results/tables/scaling_memory.csv", row.names = FALSE)
print(tm, digits = 3); print(mem, digits = 3)
cat("\nDone.\n")
