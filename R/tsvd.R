# Baseline: truncated SVD (Lecture 16), computed entirely by our own code.
#
#   A_k = U_k Sigma_k V_k^T = sum_{i=1}^k sigma_i u_i v_i^T
#
# Pipeline (see linalg.R):
#   1. S = A^T A (or A A^T, whichever is smaller)          Lectures 11-12
#   2. Householder reduction S -> tridiagonal T             Lecture 13, phase 1
#   3. Shifted QR iteration + deflation on T                Lecture 13, phase 2
#   4. sigma_i = sqrt(lambda_i), u_i = A v_i / sigma_i       Lectures 11-12
#   5. Keep the k largest triplets                          Lecture 16
#
# Cost: forming S is O(m n^2); phases 1-2 are O(n^3) (n = min(m, n)).
# The full SVD is computed and then truncated, so the cost barely depends
# on k -- this is what the randomized method (Option A) improves on.

# full_svd: optionally pass the result of my_svd(A) to reuse it for several
# values of k (used by the Shiny app). Timing experiments must NOT pass it,
# so that the decomposition is included in the measured time.
tsvd_compress <- function(A, k, full_svd = NULL) {
  r <- min(dim(A))
  if (k < 1 || k > r) stop("k must be between 1 and ", r)
  s <- if (is.null(full_svd)) my_svd(A) else full_svd
  idx <- seq_len(k)
  new_lowrank(s$U[, idx, drop = FALSE], s$d[idx], s$V[, idx, drop = FALSE],
              dims = dim(A), method = "tsvd")
}
