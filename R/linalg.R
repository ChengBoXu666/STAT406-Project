# From-scratch linear algebra used by the baseline (no base::svd / qr / eigen).
#
#   my_qr()             Householder QR                         (Lecture 10)
#   my_tridiagonalize() Householder reduction to tridiagonal   (Lecture 13, phase 1)
#   my_tridiag_eigen()  shifted QR iteration + deflation       (Lecture 13, phase 2)
#   my_sym_eigen()      phases 1 + 2: eigen-decomposition of a symmetric matrix
#   my_svd()            SVD from the eigen-decomposition of A^T A  (Lectures 11-12, 15)

sign_nonzero <- function(x) if (x >= 0) 1 else -1

# ----------------------------------------------------------- Householder QR ---
# Same algorithm as myQR() in Lecture 10, with one efficiency change: the
# reflector H = I - 2 u u^T is applied as  X - 2 u (u^T X)  on the trailing
# block only, instead of forming the n x n matrix u u^T. Cost O(m n^2)
# instead of O(m^2 n^2).
#
# Returns the thin factorisation A = Q R with Q m x n (orthonormal columns)
# and R n x n upper triangular, for m >= n.
my_qr <- function(A) {
  m <- nrow(A); n <- ncol(A)
  if (m < n) stop("my_qr() expects nrow(A) >= ncol(A)")
  R <- A
  U <- matrix(0, m, n)                      # Householder vectors, column j = u_j
  for (j in seq_len(min(n, m - 1))) {
    x <- R[j:m, j]
    g <- sqrt(sum(x^2))
    if (g == 0) next
    v <- x
    v[1] <- x[1] + sign_nonzero(x[1]) * g   # avoid cancellation (Lecture 10)
    u <- v / sqrt(sum(v^2))
    U[j:m, j] <- u
    R[j:m, j:n] <- R[j:m, j:n] - 2 * u %*% crossprod(u, R[j:m, j:n, drop = FALSE])
  }
  # Q = H_1 H_2 ... H_n applied to the first n columns of the identity.
  Q <- diag(1, m, n)
  for (j in rev(seq_len(min(n, m - 1)))) {
    u <- U[j:m, j]
    if (all(u == 0)) next
    Q[j:m, ] <- Q[j:m, , drop = FALSE] - 2 * u %*% crossprod(u, Q[j:m, , drop = FALSE])
  }
  R <- R[seq_len(n), , drop = FALSE]
  R[lower.tri(R)] <- 0
  list(Q = Q, R = R)
}

# ------------------------------------------------ Phase 1: tridiagonalise ---
# For symmetric S (n x n) find orthogonal Q with T = Q^T S Q tridiagonal.
# Step k uses a Householder reflector on rows/cols k+1..n to zero
# S[k+2:n, k] (and, by symmetry, S[k, k+2:n]).
my_tridiagonalize <- function(S) {
  n <- nrow(S)
  Q <- diag(n)
  if (n <= 2) return(list(T = S, Q = Q))
  for (k in 1:(n - 2)) {
    idx <- (k + 1):n
    x <- S[idx, k]
    g <- sqrt(sum(x^2))
    if (g == 0) next
    v <- x
    v[1] <- x[1] + sign_nonzero(x[1]) * g
    vn <- sqrt(sum(v^2))
    if (vn == 0) next
    u <- v / vn
    # Two-sided update of the trailing block S22 <- H S22 H, H = I - 2uu^T:
    #   H S22 H = S22 - 2 u w^T - 2 w u^T + 4 (u^T w) u u^T,   w = S22 u
    #           = S22 - u q^T - q u^T,   q = 2 w - 2 (u^T w) u
    # done as one rank-2 update [u q] [q u]^T.
    S22 <- S[idx, idx, drop = FALSE]
    w <- as.vector(S22 %*% u)
    q <- 2 * w - 2 * sum(u * w) * u
    S[idx, idx] <- S22 - tcrossprod(cbind(u, q), cbind(q, u))
    # Column k becomes (-sign(x1) * ||x||, 0, ..., 0)
    S[idx, k] <- 0; S[k, idx] <- 0
    S[k + 1, k] <- S[k, k + 1] <- -sign_nonzero(x[1]) * g
    # Accumulate Q <- Q H (only columns idx change)
    Q[, idx] <- Q[, idx, drop = FALSE] - tcrossprod(2 * (Q[, idx, drop = FALSE] %*% u), u)
  }
  list(T = S, Q = Q)
}

# ------------------------------------------ Phase 2: QR iteration on T -----
# Implicit symmetric QR iteration with Wilkinson shift and deflation.
# Works on the diagonal a and off-diagonal b of T. Every Givens rotation
# is also applied to the columns of Z, so on exit Z holds the eigenvectors
# (Z starts as the Q from phase 1).
#
# - Wilkinson shift: eigenvalue of the trailing 2x2 block closest to its
#   last entry -> fast (typically cubic) convergence of the last eigenvalue.
# - Deflation: once an off-diagonal entry is negligible, the problem splits
#   and that eigenvalue is final, so later sweeps work on a smaller window.
my_tridiag_eigen <- function(a, b, Z, tol = .Machine$double.eps, max_sweeps = NULL) {
  n <- length(a)
  if (is.null(max_sweeps)) max_sweeps <- 30 * n
  anorm <- max(abs(a)) + max(c(abs(b), 0))   # scale, for an absolute floor
  small <- function(i) {
    abs(b[i]) <= tol * (abs(a[i]) + abs(a[i + 1])) || abs(b[i]) <= tol * anorm
  }
  hi <- n
  sweeps <- 0
  while (hi > 1) {
    if (small(hi - 1)) { b[hi - 1] <- 0; hi <- hi - 1; next }   # deflate
    lo <- hi - 1                                                # active window
    while (lo > 1 && !small(lo - 1)) lo <- lo - 1
    sweeps <- sweeps + 1
    if (sweeps > max_sweeps) stop("my_tridiag_eigen(): no convergence")

    # Wilkinson shift from the trailing 2x2 block of the window
    d  <- (a[hi - 1] - a[hi]) / 2
    bb <- b[hi - 1]^2
    mu <- a[hi] - bb / (d + sign_nonzero(d) * sqrt(d^2 + bb))

    # One implicit QR step: the first rotation is the one an explicit QR
    # of (T - mu I) would use; it creates a "bulge" below the band, which
    # the following rotations chase down and off the matrix.
    x <- a[lo] - mu
    z <- b[lo]
    for (k in lo:(hi - 1)) {
      r <- sqrt(x^2 + z^2)
      if (r == 0) { cs <- 1; sn <- 0 } else { cs <- x / r; sn <- -z / r }
      # G = [cs sn; -sn cs] satisfies G^T (x, z)^T = (r, 0)^T
      if (k > lo) b[k - 1] <- r
      # rotate the 2x2 diagonal block [a_k b_k; b_k a_k+1]
      ak <- a[k]; ak1 <- a[k + 1]; bk <- b[k]
      a[k]     <- cs^2 * ak - 2 * cs * sn * bk + sn^2 * ak1
      a[k + 1] <- sn^2 * ak + 2 * cs * sn * bk + cs^2 * ak1
      b[k]     <- cs * sn * (ak - ak1) + (cs^2 - sn^2) * bk
      if (k < hi - 1) {                     # bulge moves to (k+2, k)
        x <- b[k]
        z <- -sn * b[k + 1]
        b[k + 1] <- cs * b[k + 1]
      }
      # accumulate eigenvectors: columns k, k+1 of Z times G
      j <- c(k, k + 1)
      Z[, j] <- Z[, j, drop = FALSE] %*% matrix(c(cs, -sn, sn, cs), 2)
    }
  }
  list(values = a, vectors = Z, sweeps = sweeps)
}

# Eigen-decomposition of a symmetric matrix, eigenvalues in decreasing order.
my_sym_eigen <- function(S) {
  S <- (S + t(S)) / 2                       # remove rounding asymmetry
  tri <- my_tridiagonalize(S)
  n <- nrow(S)
  a <- diag(tri$T)
  b <- if (n > 1) tri$T[cbind(2:n, 1:(n - 1))] else numeric(0)
  eig <- my_tridiag_eigen(a, b, tri$Q)
  o <- order(eig$values, decreasing = TRUE)
  list(values = eig$values[o], vectors = eig$vectors[, o, drop = FALSE],
       sweeps = eig$sweeps)
}

# ------------------------------------------------------------------- SVD -----
# SVD through the symmetric eigenproblem (Lectures 11-12):
#   A^T A = V Sigma^2 V^T,  sigma_i = sqrt(lambda_i),  u_i = A v_i / sigma_i
# We decompose the smaller of A^T A and A A^T. Caveat (Lecture 15): forming
# A^T A squares the condition number, so tiny singular values lose relative
# accuracy; the large ones that low-rank compression keeps are accurate.
my_svd <- function(A) {
  transposed <- nrow(A) < ncol(A)
  X <- if (transposed) t(A) else A          # X is m x n with m >= n
  eig <- my_sym_eigen(crossprod(X))         # n x n
  lambda <- pmax(eig$values, 0)
  d <- sqrt(lambda)
  V <- eig$vectors
  U <- X %*% V
  keep <- d > d[1] * 1e-12                  # columns with sigma ~ 0 are undefined
  U[, keep] <- sweep(U[, keep, drop = FALSE], 2, d[keep], "/")
  U[, !keep] <- 0
  if (transposed) list(d = d, U = V, V = U, sweeps = eig$sweeps)
  else            list(d = d, U = U, V = V, sweeps = eig$sweeps)
}
