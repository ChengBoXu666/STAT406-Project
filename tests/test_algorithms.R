# Unit tests for our own algorithms, checked against base R (validation only).
#   Rscript tests/test_algorithms.R          (run from the Project folder)

source("R/load_all.R"); load_project(".")
set.seed(42)
n_fail <- 0
ok <- function(name, cond) {
  cat(sprintf("%-58s %s\n", name, if (cond) "PASS" else "FAIL <<<"))
  if (!cond) n_fail <<- n_fail + 1
}

# Householder QR
for (d in list(c(8, 5), c(50, 50), c(300, 40))) {
  A <- matrix(rnorm(prod(d)), d[1]); q <- my_qr(A)
  ok(sprintf("my_qr %dx%d: A = QR", d[1], d[2]), max(abs(q$Q %*% q$R - A)) < 1e-10)
  ok(sprintf("my_qr %dx%d: Q orthonormal", d[1], d[2]),
     max(abs(crossprod(q$Q) - diag(d[2]))) < 1e-10)
}

# Symmetric eigen-decomposition (tridiagonalisation + shifted QR)
for (n in c(2, 3, 10, 120)) {
  S <- crossprod(matrix(rnorm(n * n), n)); e <- my_sym_eigen(S)
  ref <- eigen(S, symmetric = TRUE)$values
  ok(sprintf("my_sym_eigen n=%d: eigenvalues", n), max(abs(e$values - ref)) < 1e-8 * max(ref))
  ok(sprintf("my_sym_eigen n=%d: S V = V L", n),
     max(abs(S %*% e$vectors - e$vectors %*% diag(e$values, n))) < 1e-8 * max(ref))
}
Q <- my_qr(matrix(rnorm(49), 7))$Q
e <- my_sym_eigen(Q %*% diag(c(3, 3, 3, 1, 1, 0, 0)) %*% t(Q))
ok("my_sym_eigen: repeated and zero eigenvalues", max(abs(e$values - c(3, 3, 3, 1, 1, 0, 0))) < 1e-10)

# SVD
for (d in list(c(60, 40), c(40, 60))) {
  A <- matrix(rnorm(prod(d)), d[1]); s <- my_svd(A)
  ok(sprintf("my_svd %dx%d: singular values", d[1], d[2]), max(abs(s$d - svd(A)$d)) < 1e-8)
  ok(sprintf("my_svd %dx%d: A = U D V^T", d[1], d[2]),
     max(abs(s$U %*% (s$d * t(s$V)) - A)) < 1e-8)
}
L <- matrix(rnorm(150), 50) %*% matrix(rnorm(90), 3)
ok("tsvd_compress: exact on a rank-3 matrix",
   rel_fro_error(L, reconstruct(tsvd_compress(L, 3))) < 1e-10)

# Randomized SVD
L <- matrix(rnorm(300 * 8), 300) %*% matrix(rnorm(8 * 200), 8)
for (b in c("own", "lapack")) {
  f <- rsvd_compress(L, 8, p = 5, q = 0, seed = 2, backend = b)
  ok(sprintf("rsvd_compress (%s): exact on a rank-8 matrix", b),
     rel_fro_error(L, reconstruct(f)) < 1e-10)
}
A <- matrix(rnorm(200 * 150), 200)
ok("rsvd_compress: same seed gives the same result",
   identical(reconstruct(rsvd_compress(A, 10, seed = 7)), reconstruct(rsvd_compress(A, 10, seed = 7))))
ok("rsvd_compress: error >= Eckart-Young optimum",
   rel_fro_error(A, reconstruct(rsvd_compress(A, 10, seed = 7))) >=
   rel_fro_error(A, reconstruct(tsvd_compress(A, 10))) - 1e-12)

# Block SVD
A <- matrix(runif(100 * 90), 100)
bs <- block_svds(A, 32)
f <- block_svd_compress(A, 32, 1e9, "adaptive", bs = bs)
ok("block_svd: unlimited budget reproduces A", rel_fro_error(A, reconstruct(f)) < 1e-10)
for (al in c("uniform", "adaptive")) {
  budget <- budget_for_rank(A, 10)
  f <- block_svd_compress(A, 32, budget, al, bs = bs)
  ok(sprintf("block_svd (%s): storage within budget", al), storage_numbers(f) <= budget)
}
ok("block_svd: own and LAPACK backends agree",
   isTRUE(all.equal(reconstruct(block_svd_compress(A, 32, 2000, backend = "lapack")),
                    reconstruct(block_svd_compress(A, 32, 2000)))))

cat(if (n_fail == 0) "\nAll tests passed.\n" else sprintf("\n%d test(s) FAILED.\n", n_fail))
