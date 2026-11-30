# Experiment 3: blockwise SVD with adaptive rank allocation (Option C).
#   Rscript experiments/03_block.R          (run from the Project folder)
#
# All methods are compared at the SAME storage budget: the budget of a
# whole-image rank-k SVD, k(m + n) numbers. Block methods pay for their
# metadata (one rank per block) out of that budget.
#
#   (a) PSNR vs storage: baseline vs uniform vs adaptive (b = 64), 4 images
#   (b) effect of the block size b on the adaptive method
#   (c) where the ranks go: rank map of the adaptive allocation
#   (d) block-boundary artifacts: zoomed crops + boundary/interior MSE ratio
#   (e) runtime of the block SVDs vs the whole-image SVD
#
# Outputs: results/tables/block_*.csv, results/figures/block_*.png

source("R/load_all.R"); load_project(".")
source("experiments/plot_helpers.R")
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

images <- c(kodim23  = "data/kodak/kodim23.png",
            kodim03  = "data/kodak/kodim03.png",
            kodim13  = "data/kodak/kodim13.png",
            mandrill = "data/misc/4.2.03.tiff")
ks <- c(5, 10, 20, 30, 50, 75, 100)
bsizes <- c(16, 32, 64, 128)

# Boundary/interior error ratio for block size b. Boundary pixels are those
# in the first or last row/column of a block; a ratio well above 1 means the
# error concentrates on the seams (visible blocking).
seam_ratio <- function(A, A_hat, b) {
  on_edge <- function(len) { i <- seq_len(len); (i %% b == 0) | (i %% b == 1) }
  mask <- outer(on_edge(nrow(A)), on_edge(ncol(A)), "|")
  E2 <- (A - A_hat)^2
  mean(E2[mask]) / mean(E2[!mask])
}

# (a) + (b) quality vs storage ----------------------------------------------
res <- list(); timing <- list()
cache <- list()
for (name in names(images)) {
  A <- load_gray(images[[name]])
  tf <- time_it(function() my_svd(A), reps = 1); full <- tf$result
  bss <- list()
  for (b in bsizes) {
    tb <- time_it(function() block_svds(A, b), reps = 1)
    bss[[as.character(b)]] <- tb$result
    timing[[length(timing) + 1]] <- data.frame(
      image = name, method = paste0("block SVDs, b = ", b), seconds = tb$seconds)
  }
  timing[[length(timing) + 1]] <- data.frame(image = name,
    method = "whole-image SVD (baseline)", seconds = tf$seconds)
  cache[[name]] <- list(A = A, full = full, bss = bss)

  for (k in ks) {
    budget <- budget_for_rank(A, k)
    f <- tsvd_compress(A, k, full)
    r <- evaluate_fit(A, f)
    res[[length(res) + 1]] <- data.frame(image = name, k = k, b = NA,
      method = "tsvd", psnr_db = r$psnr_db, rel_err = r$rel_err,
      storage = r$stored_numbers, storage_ratio = r$storage_ratio,
      metadata = 0, zero_rank_blocks = NA, seam = seam_ratio(A, reconstruct(f), 64))
    for (b in bsizes) for (al in c("uniform", "adaptive")) {
      f <- block_svd_compress(A, b, budget, al, bs = bss[[as.character(b)]])
      Ah <- reconstruct(f)
      res[[length(res) + 1]] <- data.frame(image = name, k = k, b = b,
        method = paste0("block_", al), psnr_db = psnr(A, Ah),
        rel_err = rel_fro_error(A, Ah), storage = storage_numbers(f),
        storage_ratio = storage_numbers(f) / prod(dim(A)),
        metadata = length(f$blocks), zero_rank_blocks = sum(block_ranks(f) == 0),
        seam = seam_ratio(A, Ah, b))
    }
  }
  cat("done:", name, "\n")
}
res <- do.call(rbind, res)
timing <- do.call(rbind, timing)
write.csv(res, "results/tables/block_quality.csv", row.names = FALSE)
write.csv(timing, "results/tables/block_timing.csv", row.names = FALSE)

# Figure (a): PSNR vs storage ratio, b = 64
fig_png("results/figures/block_psnr_vs_storage.png", w = 7.16, h = 4.4)
par(mfrow = c(2, 2))
for (name in names(images)) {
  d <- res[res$image == name, ]
  base <- d[d$method == "tsvd", ]
  uni  <- d[d$method == "block_uniform"  & d$b %in% 64, ]
  ada  <- d[d$method == "block_adaptive" & d$b %in% 64, ]
  yl <- range(c(base$psnr_db, uni$psnr_db, ada$psnr_db))
  xl <- range(100 * c(base$storage_ratio, uni$storage_ratio, ada$storage_ratio))
  frame_plot(xl, yl, "Storage ratio (m+n)k/(mn), %",
             "PSNR (dB)", main = name)
  add_series(100 * base$storage_ratio, base$psnr_db, PAL["tsvd"])
  add_series(100 * uni$storage_ratio,  uni$psnr_db,  PAL["block_uniform"])
  add_series(100 * ada$storage_ratio,  ada$psnr_db,  PAL["block_adaptive"])
  if (name == names(images)[1])
    legend_box("bottomright", c("Truncated SVD (baseline)",
               "Block SVD, uniform (b = 64)", "Block SVD, adaptive (b = 64)"),
               PAL[c("tsvd", "block_uniform", "block_adaptive")], cex = 0.9)
}
dev.off()

# Figure (b): gain of the adaptive method over the baseline, per block size
fig_png("results/figures/block_size_effect.png", w = 7.16, h = 2.5)
par(mfrow = c(1, 2))
for (name in c("kodim23", "kodim13")) {
  d <- res[res$image == name, ]
  base <- d[d$method == "tsvd", ]
  gains <- lapply(bsizes, function(b) {
    a <- d[d$method == "block_adaptive" & d$b %in% b, ]
    a$psnr_db - base$psnr_db
  })
  yl <- range(c(-3, unlist(gains)))
  yl[1] <- max(yl[1], -8)
  frame_plot(range(ks), yl, "Budget = storage of rank-k SVD, k",
             "PSNR gain over baseline (dB)",
             main = sprintf("%s (values below %d dB clipped)", name, yl[1]))
  abline(h = 0, col = PAL["tsvd"], lwd = 1.5, lty = 2)
  for (i in seq_along(bsizes)) add_series(ks, pmax(gains[[i]], yl[1]), BLUES4[i])
  legend_box("bottomright", paste("b =", bsizes), BLUES4, ncol = 2)
}
dev.off()

# (c) rank map --------------------------------------------------------------
name <- "kodim23"; b <- 32; k <- 30
A <- cache[[name]]$A
f <- block_svd_compress(A, b, budget_for_rank(A, k), "adaptive",
                        bs = block_svds(A, b))
ranks <- block_ranks(f)
pos <- do.call(rbind, lapply(f$blocks, function(x) x$grid_pos))
R <- matrix(NA, max(pos[, 1]), max(pos[, 2])); R[pos] <- ranks
blues <- colorRampPalette(c("#f3f8fe", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"))(64)
fig_png("results/figures/block_rank_map.png", w = 7.16, h = 2.4)
layout(matrix(1:3, 1), widths = c(1, 1, 0.18))
show_image(A, sprintf("%s (budget = rank-%d SVD)", name, k))
par(mar = c(0, 0, 1.5, 0))
image(seq_len(ncol(R)), seq_len(nrow(R)), t(R[nrow(R):1, ]), col = blues,
      axes = FALSE, xlab = "", ylab = "", zlim = c(0, max(ranks)), asp = 1)
title(sprintf("Adaptive rank per %dx%d block", b, b), font.main = 1,
      cex.main = 1, line = 0.3)
par(mar = c(2, 0.5, 1.5, 2.5))
image(1, seq(0, max(ranks), length.out = 64), matrix(seq(0, max(ranks),
      length.out = 64), 1), col = blues, axes = FALSE, xlab = "", ylab = "")
axis(4, lwd = 0, lwd.ticks = 0.6, las = 1); title("rank", font.main = 1, cex.main = 0.9, line = 0.3)
dev.off()
cat(sprintf("rank map: %d blocks, ranks %d..%d, median %d, %d blocks at rank 0\n",
            length(ranks), min(ranks), max(ranks), median(ranks), sum(ranks == 0)))

# (d) zoomed crops at equal storage ---------------------------------------
k <- 30; b <- 64
A <- cache[["kodim23"]]$A
budget <- budget_for_rank(A, k)
bsb <- cache[["kodim23"]]$bss[[as.character(b)]]
recs <- list(
  Original = A,
  `Truncated SVD` = reconstruct(tsvd_compress(A, k, cache[["kodim23"]]$full)),
  `Block, uniform` = reconstruct(block_svd_compress(A, b, budget, "uniform", bs = bsb)),
  `Block, adaptive` = reconstruct(block_svd_compress(A, b, budget, "adaptive", bs = bsb)))
rows <- 60:315; cols <- 420:675                       # head of the right parrot
fig_png("results/figures/block_zoom.png", w = 7.16, h = 2.0)
par(mfrow = c(1, 4))
for (nm in names(recs)) {
  # PSNR of the whole image, not only of the crop
  ps <- if (nm == "Original") "" else sprintf(" (%.1f dB)", psnr(A, recs[[nm]]))
  show_image(recs[[nm]][rows, cols], paste0(nm, ps))
}
dev.off()

# (e) summaries printed for the report --------------------------------------
print(timing, digits = 3)
s <- res[res$k %in% c(10, 30, 75) & (is.na(res$b) | res$b == 64),
         c("image", "k", "method", "psnr_db", "storage", "metadata", "seam")]
print(s, digits = 4)
seams <- aggregate(seam ~ method + b, res[!is.na(res$b), ], median)
print(seams, digits = 3)
cat("\nDone.\n")
