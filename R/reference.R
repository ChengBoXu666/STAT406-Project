# VALIDATION ONLY -- not one of our methods.
#
# Uses R's built-in svd() to produce the "true" rank-k approximation.
# The project rules allow existing implementations for checking our own
# code; they must not replace it. Uses:
#   * check that tsvd_compress() gives the same error as this function
#   * by Eckart-Young this is the best possible rank-k error, i.e. a lower
#     bound for the randomized method at the same k

reference_svd_compress <- function(A, k) {
  s <- svd(A, nu = k, nv = k)
  new_lowrank(s$u, s$d[seq_len(k)], s$v, dims = dim(A), method = "reference")
}
