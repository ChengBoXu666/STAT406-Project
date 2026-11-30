# Experiment 5: all methods on six images at the same storage (about 10 %).
#   Rscript experiments/05_summary.R          (run from the Project folder)
#
# k is chosen per image so that (m + n) k / (m n) is about 0.10; block
# methods get exactly that budget. Randomized SVD: mean over 5 seeds.
# Output: results/tables/summary.csv, results/figures/summary_psnr.png

source("R/load_all.R"); load_project(".")
source("experiments/plot_helpers.R")

images <- c(kodim03  = "data/kodak/kodim03.png",
            kodim08  = "data/kodak/kodim08.png",
            kodim13  = "data/kodak/kodim13.png",
            kodim23  = "data/kodak/kodim23.png",
            mandrill = "data/misc/4.2.03.tiff",
            airplane = "data/misc/7.2.01.tiff")
b <- 64

rows <- list()
for (name in names(images)) {
  A <- load_gray(images[[name]])
  k <- round(0.10 * prod(dim(A)) / sum(dim(A)))
  budget <- budget_for_rank(A, k)

  t <- time_it(function() tsvd_compress(A, k), reps = 1)
  rows[[length(rows) + 1]] <- cbind(image = name, k = k, evaluate_fit(A, t$result, t$seconds))

  r <- lapply(1:5, function(s) {
    t <- time_it(function() rsvd_compress(A, k, seed = s), reps = 1)
    evaluate_fit(A, t$result, t$seconds)
  })
  r <- do.call(rbind, r)
  rr <- r[1, ]; rr[, c("rel_err", "psnr_db", "seconds")] <- colMeans(r[, c("rel_err", "psnr_db", "seconds")])
  rows[[length(rows) + 1]] <- cbind(image = name, k = k, rr)

  t <- time_it(function() block_svds(A, b), reps = 1); bs <- t$result
  for (al in c("uniform", "adaptive")) {
    ta <- time_it(function() block_svd_compress(A, b, budget, al, bs = bs), reps = 1)
    rows[[length(rows) + 1]] <- cbind(image = name, k = k,
      evaluate_fit(A, ta$result, t$seconds + ta$seconds))
  }
  cat("done:", name, dim(A), "k =", k, "\n")
}
tab <- do.call(rbind, rows)
tab <- tab[, c("image", "k", "method", "psnr_db", "rel_err", "seconds",
               "stored_numbers", "storage_ratio")]
write.csv(tab, "results/tables/summary.csv", row.names = FALSE)
print(tab, digits = 4)

# Grouped dot plot: PSNR per image and method
meths <- c("tsvd", "rsvd", "block_uniform", "block_adaptive")
fig_png("results/figures/summary_psnr.png", w = 3.5, h = 2.8)
par(mar = c(3.2, 4.6, 1.6, 0.8))
yl <- c(0.5, length(images) + 0.5)
xl <- range(tab$psnr_db) + c(-0.5, 0.5)
plot(NA, xlim = xl, ylim = yl, axes = FALSE, xlab = "PSNR (dB) at 10 % storage", ylab = "")
abline(v = axTicks(1), col = GRID, lwd = 0.8)
axis(1, lwd = 0, lwd.ticks = 0.6)
axis(2, at = seq_along(images), labels = rev(names(images)), lwd = 0, las = 1)
title("All methods, equal storage", adj = 0, font.main = 1, cex.main = 1.05, line = 0.5)
off <- c(0.24, 0.08, -0.08, -0.24)
for (i in seq_along(images)) {
  y <- length(images) - i + 1
  d <- tab[tab$image == names(images)[i], ]
  for (j in seq_along(meths)) {
    v <- d$psnr_db[d$method == meths[j]]
    points(v, y + off[j], pch = 19, col = PAL[meths[j]], cex = 1)
  }
}
legend(x = 22.2, y = 4.1, legend = METHOD_LABEL[meths], col = PAL[meths], pch = 19,
       bty = "n", cex = 0.7, text.col = INK)
dev.off()
cat("\nDone.\n")
