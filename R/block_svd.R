# Option C: blockwise SVD with adaptive rank allocation.
# (Erichson et al., 2019, JSS 89(11), for the low-rank building blocks.)
#
# Motivation: one global rank k treats every region of the image the same.
# Smooth regions (sky, walls) need almost no rank, textured regions
# (foliage, feathers) need much more. Splitting the image into blocks and
# giving each block its own rank spends a fixed storage budget where it
# reduces the error most. The result is not a global rank-k matrix, so it is
# not bound by the Eckart-Young error of the whole-image SVD.
#
#   1. Split A into non-overlapping b x b blocks (edge blocks may be smaller).
#   2. SVD of every block.
#   3. Allocate ranks r_j under a total budget of stored numbers:
#        storage = sum_j r_j (m_j + n_j)   +   one number per block (its rank)
#      "uniform" : the same r for every block (largest r within budget)
#      "adaptive": greedy. Adding the i-th component to block j costs
#                  (m_j + n_j) numbers and removes sigma_{j,i}^2 from the
#                  squared Frobenius error. Take components in decreasing
#                  order of sigma_{j,i}^2 / (m_j + n_j) until the budget is
#                  used up. Because sigma_{j,i} decreases in i, each block
#                  automatically receives a prefix 1..r_j of its components.
#   4. Keep the chosen components of every block.
#
# Cost: SVD of each block is O(b^3); there are mn / b^2 blocks, so O(mn b)
# in total -- cheaper than the whole-image SVD for b < min(m, n).

# Row/column index sets of the block grid.
block_grid <- function(dims, b) {
  rs <- split(seq_len(dims[1]), ceiling(seq_len(dims[1]) / b))
  cs <- split(seq_len(dims[2]), ceiling(seq_len(dims[2]) / b))
  grid <- expand.grid(i = seq_along(rs), j = seq_along(cs))
  lapply(seq_len(nrow(grid)), function(t)
    list(rows = rs[[grid$i[t]]], cols = cs[[grid$j[t]]],
         grid_pos = c(grid$i[t], grid$j[t])))
}

# Step 1-2: SVD of every block. Independent of the budget, so it can be
# computed once and reused for many budgets / allocation rules.
block_svds <- function(A, block_size = 64, backend = c("own", "lapack")) {
  backend <- match.arg(backend)
  dec <- if (backend == "own") my_svd
         else function(X) { s <- svd(X); list(d = s$d, U = s$u, V = s$v) }
  blocks <- block_grid(dim(A), block_size)
  for (t in seq_along(blocks)) {
    blocks[[t]]$svd <- dec(A[blocks[[t]]$rows, blocks[[t]]$cols, drop = FALSE])
  }
  list(blocks = blocks, dims = dim(A), block_size = block_size)
}

# Step 3: ranks per block for a given budget (total stored numbers).
allocate_ranks <- function(bs, budget, allocation = c("adaptive", "uniform")) {
  allocation <- match.arg(allocation)
  blocks <- bs$blocks
  cost  <- vapply(blocks, function(b) length(b$rows) + length(b$cols), numeric(1))
  r_max <- vapply(blocks, function(b) min(length(b$rows), length(b$cols)), numeric(1))
  avail <- budget - length(blocks)              # one number per block for its rank
  if (avail <= 0) return(integer(length(blocks)))

  if (allocation == "uniform") {
    r <- floor(avail / sum(cost))
    return(as.integer(pmin(r, r_max)))
  }

  # adaptive: rank all candidate components by error reduction per number
  cand <- do.call(rbind, lapply(seq_along(blocks), function(j) {
    d <- blocks[[j]]$svd$d[seq_len(r_max[j])]
    data.frame(block = j, gain = d^2, cost = cost[j])
  }))
  cand <- cand[order(cand$gain / cand$cost, decreasing = TRUE), ]
  take <- cumsum(cand$cost) <= avail
  as.integer(tabulate(cand$block[take], nbins = length(blocks)))
}

# Step 4: assemble the blockwise object for given ranks.
assemble_blocks <- function(bs, ranks, method) {
  blocks <- lapply(seq_along(bs$blocks), function(j) {
    b <- bs$blocks[[j]]; r <- seq_len(ranks[j])
    list(rows = b$rows, cols = b$cols, grid_pos = b$grid_pos,
         fit = new_lowrank(b$svd$U[, r, drop = FALSE], b$svd$d[r],
                           b$svd$V[, r, drop = FALSE],
                           dims = c(length(b$rows), length(b$cols)),
                           method = "block_part"))
  })
  new_blockwise(blocks, dims = bs$dims, method = method,
                block_size = bs$block_size)
}

# Full pipeline. Pass `bs` (from block_svds) to reuse the block SVDs.
block_svd_compress <- function(A, block_size = 64, budget,
                               allocation = c("adaptive", "uniform"),
                               backend = c("own", "lapack"), bs = NULL) {
  allocation <- match.arg(allocation)
  backend <- match.arg(backend)
  if (is.null(bs)) bs <- block_svds(A, block_size, backend)
  ranks <- allocate_ranks(bs, budget, allocation)
  assemble_blocks(bs, ranks, method = paste0("block_", allocation))
}

# Storage of a whole-image rank-k SVD; pass this as `budget` to compare
# block methods with truncated SVD at exactly the same storage.
budget_for_rank <- function(A, k) k * (nrow(A) + ncol(A))
