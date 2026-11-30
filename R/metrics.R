# Evaluation metrics shared by all experiments.

# ||A - A_hat||_F / ||A||_F
rel_fro_error <- function(A, A_hat) {
  sqrt(sum((A - A_hat)^2)) / sqrt(sum(A^2))
}

mse <- function(A, A_hat) mean((A - A_hat)^2)

# Spectral norm ||E||_2 = sqrt(largest eigenvalue of E^T E), estimated by
# the power method (Lecture 12). Only the value is needed, and the Rayleigh
# quotient converges fast enough for 3-4 significant digits.
spectral_norm <- function(E, tol = 1e-6, max_iter = 2000) {
  # Fixed, deterministic start (does not touch the global random seed,
  # which the randomized methods rely on).
  v <- 1 + (seq_len(ncol(E)) %% 7) / 7; v <- v / sqrt(sum(v^2))
  est <- 0
  for (i in seq_len(max_iter)) {
    w <- crossprod(E, E %*% v)               # E^T E v
    new_est <- sqrt(sum(v * w))              # sqrt of Rayleigh quotient
    nw <- sqrt(sum(w^2))
    if (nw == 0) return(0)
    v <- as.vector(w) / nw
    if (abs(new_est - est) <= tol * new_est) return(new_est)
    est <- new_est
  }
  est
}

# Relative error in the 2-norm, as used in Lecture 16:
# ||A - A_hat||_2 / ||A||_2, which equals sigma_{k+1} / sigma_1 for the
# exact truncated SVD (Eckart-Young).
spectral_rel_error <- function(A, A_hat) spectral_norm(A - A_hat) / spectral_norm(A)

# Peak signal-to-noise ratio in dB; images are scaled to [0, 1] so peak = 1.
psnr <- function(A, A_hat, peak = 1) {
  e <- mse(A, A_hat)
  if (e == 0) Inf else 10 * log10(peak^2 / e)
}

# Storage is counted in numbers, and every number is a double (8 bytes),
# so all methods are compared at the same numerical precision.
BYTES_PER_NUMBER <- 8

storage_report <- function(obj) {
  stored   <- storage_numbers(obj)
  original <- prod(obj$dims)
  data.frame(
    stored_numbers   = stored,
    stored_kB        = stored * BYTES_PER_NUMBER / 1024,
    original_numbers = original,
    storage_ratio    = stored / original,  # Lecture 16: (m + n) k / (m n)
    compression      = original / stored   # > 1 means we saved space
  )
}

# Time a zero-argument function. Reports the median of `reps` runs of
# elapsed (wall-clock) time; the whole call is timed, so every stage of the
# algorithm is included.
time_it <- function(f, reps = 3) {
  secs <- numeric(reps)
  out <- NULL
  for (i in seq_len(reps)) {
    t0 <- proc.time()[["elapsed"]]
    out <- f()
    secs[i] <- proc.time()[["elapsed"]] - t0
  }
  list(result = out, seconds = median(secs), all = secs)
}

# One row summarising a fitted method on image A.
# spectral = TRUE also computes the 2-norm relative error (slower, power method).
evaluate_fit <- function(A, obj, seconds = NA_real_, spectral = FALSE) {
  A_hat <- reconstruct(obj)
  out <- data.frame(
    method  = obj$method,
    rel_err = rel_fro_error(A, A_hat),
    psnr_db = psnr(A, A_hat),
    seconds = seconds
  )
  if (spectral) out$spec_err <- spectral_rel_error(A, A_hat)
  cbind(out, storage_report(obj))
}
