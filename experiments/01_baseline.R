# Experiment 1: baseline truncated SVD (our from-scratch implementation).
#   Rscript experiments/01_baseline.R        (run from the Project folder)
#
# Outputs
#   results/tables/baseline_quality.csv   error / PSNR / storage for several k
#   results/tables/baseline_check.csv     our singular values vs base::svd
#   results/figures/baseline_<image>.png  reconstructions for several k
#   results/figures/baseline_error_vs_storage.png

source("R/load_all.R")
load_project(".")
source("experiments/plot_helpers.R")
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

images <- c(kodim23 = "data/kodak/kodim23.png",
            kodim03 = "data/kodak/kodim03.png",
            kodim13 = "data/kodak/kodim13.png")
ks <- c(5, 10, 20, 50, 100)

quality <- list()
check   <- list()
for (name in names(images)) {
  A <- load_gray(images[[name]])
  t <- time_it(function() my_svd(A), reps = 1)   # full decomposition, timed once
  s <- t$result
  cat(sprintf("%s (%d x %d): full SVD in %.2f s, %d QR sweeps\n",
              name, nrow(A), ncol(A), t$seconds, s$sweeps))

  # Validation against base::svd (allowed for checking only)
  d_ref <- svd(A, nu = 0, nv = 0)$d
  check[[name]] <- data.frame(
    image = name,
    max_rel_diff_sigma_1_100 = max(abs(s$d[1:100] - d_ref[1:100]) / d_ref[1:100])
  )

  for (k in ks) {
    fit <- tsvd_compress(A, k, full_svd = s)
    row <- evaluate_fit(A, fit, seconds = t$seconds, spectral = TRUE)
    row$sigma_ratio <- s$d[k + 1] / s$d[1]       # Eckart-Young: = spec_err
    quality[[length(quality) + 1]] <- cbind(image = name, k = k, row)
  }

  png(sprintf("results/figures/baseline_%s.png", name), width = 1500, height = 700)
  par(mfrow = c(2, 3))
  show_image(A, "Original")
  for (k in ks) show_image(reconstruct(tsvd_compress(A, k, s)),
                           sprintf("k = %d", k))
  dev.off()
}

quality <- do.call(rbind, quality)
check   <- do.call(rbind, check)
write.csv(quality, "results/tables/baseline_quality.csv", row.names = FALSE)
write.csv(check,   "results/tables/baseline_check.csv",   row.names = FALSE)

print(quality[, c("image", "k", "rel_err", "spec_err", "sigma_ratio",
                  "psnr_db", "storage_ratio")], digits = 4)
print(check)

# Error and PSNR against storage ratio, one line per image
cols <- unname(PAL[c("tsvd", "rsvd", "block_adaptive")])   # 3 categorical slots
fig_png("results/figures/baseline_error_vs_storage.png", w = 7.16, h = 2.4)
par(mfrow = c(1, 2))
for (what in c("rel_err", "psnr_db")) {
  frame_plot(range(quality$storage_ratio * 100), range(quality[[what]]),
             "Storage ratio (m+n)k/(mn), %",
             if (what == "rel_err") "Relative Frobenius error" else "PSNR (dB)",
             main = if (what == "rel_err") "Baseline: error vs storage"
                    else "Baseline: PSNR vs storage")
  for (i in seq_along(images)) {
    q <- quality[quality$image == names(images)[i], ]
    add_series(q$storage_ratio * 100, q[[what]], cols[i])
  }
  legend_box(if (what == "rel_err") "topright" else "bottomright",
             names(images), cols)
}
dev.off()
cat("\nDone. Tables in results/tables/, figures in results/figures/\n")
