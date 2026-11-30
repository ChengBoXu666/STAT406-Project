# Setup check: run from the Project folder, e.g.
#   Rscript experiments/00_check_setup.R
# It only uses the validation reference (base::svd), so it works before any
# of our own algorithms exist. It checks image loading, metrics, storage
# counting and plotting.

source("R/load_all.R")
load_project(".")

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# 1. Image loading -----------------------------------------------------------
A <- load_gray("data/kodak/kodim23.png")
cat("Kodak kodim23:", nrow(A), "x", ncol(A),
    " range [", round(min(A), 3), ",", round(max(A), 3), "]\n")

B <- load_gray("data/misc/5.3.01.tiff")
cat("SIPI 5.3.01  :", nrow(B), "x", ncol(B),
    " range [", round(min(B), 3), ",", round(max(B), 3), "]\n")

# 2. Metrics on the reference rank-k approximation ---------------------------
ks <- c(5, 20, 50, 100)
rows <- lapply(ks, function(k) {
  t <- time_it(function() reference_svd_compress(A, k), reps = 1)
  cbind(k = k, evaluate_fit(A, t$result, t$seconds))
})
print(do.call(rbind, rows), digits = 4)

# Sanity checks: error must fall and PSNR must rise as k grows.
tab <- do.call(rbind, rows)
stopifnot(all(diff(tab$rel_err) < 0), all(diff(tab$psnr_db) > 0))

# 3. Figure --------------------------------------------------------------------
png("results/figures/check_setup.png", width = 1600, height = 900)
par(mfrow = c(2, 3))
show_image(A, "Original")
for (k in ks) show_image(reconstruct(reference_svd_compress(A, k)),
                         paste("reference rank", k))
s <- svd(A, nu = 0, nv = 0)$d
par(mar = c(4, 4, 2, 1))
plot(s[s > 0], log = "y", type = "l", xlab = "index i", ylab = "singular value",
     main = "Singular value decay")
dev.off()

cat("\nAll checks passed. Figure: results/figures/check_setup.png\n")
