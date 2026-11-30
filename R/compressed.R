# Common representation for every compression method.
#
# Every *_compress() function returns one of two object types, so that
# experiments and the Shiny app can treat all methods the same way:
#
#   "lowrank"   : A ~ U diag(d) V^T          (truncated SVD, randomized SVD)
#   "blockwise" : a grid of "lowrank" blocks (Option C)
#
# Generic functions:
#   reconstruct(obj)      -> the approximated matrix A_hat
#   storage_numbers(obj)  -> how many numbers must be stored

# ---------------------------------------------------------------- lowrank ----

new_lowrank <- function(U, d, V, dims, method, ...) {
  structure(
    list(U = U, d = d, V = V, dims = dims, method = method, ...),
    class = c("lowrank", "compressed")
  )
}

reconstruct <- function(obj, ...) UseMethod("reconstruct")
storage_numbers <- function(obj, ...) UseMethod("storage_numbers")

# U %*% diag(d) %*% t(V), without forming diag(d):
# d * t(V) multiplies row i of t(V) by d[i].
reconstruct.lowrank <- function(obj, ...) {
  if (length(obj$d) == 0) return(matrix(0, obj$dims[1], obj$dims[2]))
  obj$U %*% (obj$d * t(obj$V))
}

# Rank k, m x n image. Following Lecture 16, sigma_i is folded into v_i:
# we store k vectors u_i (length m) and k vectors sigma_i v_i (length n),
# i.e. (m + n) k numbers.
storage_numbers.lowrank <- function(obj, ...) {
  k <- length(obj$d)
  k * (obj$dims[1] + obj$dims[2])
}

# -------------------------------------------------------------- blockwise ----

# blocks: list of list(rows = integer vector, cols = integer vector, fit = lowrank)
new_blockwise <- function(blocks, dims, method, ...) {
  structure(
    list(blocks = blocks, dims = dims, method = method, ...),
    class = c("blockwise", "compressed")
  )
}

reconstruct.blockwise <- function(obj, ...) {
  A_hat <- matrix(0, obj$dims[1], obj$dims[2])
  for (b in obj$blocks) A_hat[b$rows, b$cols] <- reconstruct(b$fit)
  A_hat
}

# Sum of the blocks' factors, plus one number per block to record its rank
# (block positions follow from the block size, so they are not stored).
storage_numbers.blockwise <- function(obj, ...) {
  sum(vapply(obj$blocks, function(b) storage_numbers(b$fit), numeric(1))) +
    length(obj$blocks)
}

# Convenience: ranks used in each block (useful for heat-map plots).
block_ranks <- function(obj) {
  vapply(obj$blocks, function(b) length(b$fit$d), numeric(1))
}
