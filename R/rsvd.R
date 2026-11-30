# Option A: randomized SVD (Erichson, Voronin, Brunton & Kutz, 2019,
# "Randomized Matrix Decompositions Using R", JSS 89(11); Halko et al. 2011).
#
# Idea: the k dominant singular vectors of A span (almost) the same space as
# A Omega for a random n x (k + p) matrix Omega. Find an orthonormal basis Q
# of that space, project A onto it, and do the expensive SVD on the small
# matrix B = Q^T A instead of on A.
#
#   1. Omega  <- n x l Gaussian test matrix, l = k + p          (ours)
#   2. Y      <- A Omega                                        (ours)
#   3. Q      <- orthonormal basis of Y          (QR: library allowed)
#   4. q power iterations: Q <- orth(A orth(A^T Q))              (ours)
#      (sharpens the decay sigma_i^(2q+1); re-orthonormalising between the
#       multiplications keeps it numerically stable)
#   5. B      <- Q^T A, an l x n matrix                         (ours)
#   6. B = U_B diag(d) V^T                       (SVD: library allowed)
#   7. U      <- Q U_B, keep the first k triplets               (ours)
#
# Cost: O(mnl) for the products (times 2q+2) + O(m l^2) for QR + O(n l^2)
# for the small SVD, i.e. linear in k, versus O(mn min(m,n)) for the full SVD.
#
# backend = "own"   : QR and small SVD by our from-scratch code (linalg.R).
#                     Same building blocks as the baseline -> fair timing.
# backend = "lapack": base::qr / base::svd (allowed for the improvement).

rsvd_compress <- function(A, k, p = 10, q = 2, seed = NULL,
                          backend = c("own", "lapack")) {
  backend <- match.arg(backend)
  m <- nrow(A); n <- ncol(A)
  if (k < 1 || k > min(m, n)) stop("k must be between 1 and ", min(m, n))
  l <- min(k + p, m, n)                       # sketch size

  orth <- if (backend == "own") function(X) my_qr(X)$Q
          else function(X) qr.Q(qr(X))
  small_svd <- if (backend == "own") my_svd
               else function(X) { s <- svd(X); list(d = s$d, U = s$u, V = s$v) }

  if (!is.null(seed)) set.seed(seed)
  Omega <- matrix(rnorm(n * l), n, l)          # 1. random test matrix
  Q <- orth(A %*% Omega)                       # 2-3. sample the range of A
  for (i in seq_len(q)) {                      # 4. power iterations
    Z <- orth(crossprod(A, Q))                 #    A^T Q   (n x l)
    Q <- orth(A %*% Z)                         #    A Z     (m x l)
  }
  B <- crossprod(Q, A)                         # 5. Q^T A   (l x n)
  s <- small_svd(B)                            # 6. SVD of the small matrix
  idx <- seq_len(k)                            # 7. lift back and truncate
  U <- Q %*% s$U[, idx, drop = FALSE]
  new_lowrank(U, s$d[idx], s$V[, idx, drop = FALSE], dims = dim(A),
              method = "rsvd", p = p, q = q, seed = seed, backend = backend)
}
