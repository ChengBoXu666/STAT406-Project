# Image input/output helpers.
# Library routines are allowed here (image loading, colour conversion);
# everything in this file is "plumbing", not part of the graded algorithms.

# Read a PNG or TIFF file. Returns values in [0, 1]:
#   - a matrix (height x width) for grayscale images
#   - an array (height x width x channels) for colour images
read_image <- function(path) {
  ext <- tolower(tools::file_ext(path))
  switch(ext,
    png  = png::readPNG(path),
    tif  = ,
    tiff = tiff::readTIFF(path),
    stop("Unsupported image format: ", ext)
  )
}

# Convert to a single grayscale matrix using ITU-R BT.601 luma weights.
to_gray <- function(img) {
  if (is.matrix(img)) return(img)
  ch <- dim(img)[3]
  if (ch <= 2) return(img[, , 1])            # gray (+ alpha)
  0.299 * img[, , 1] + 0.587 * img[, , 2] + 0.114 * img[, , 3]
}

# One-stop loader: file -> numeric grayscale matrix A (m x n), entries in [0, 1].
load_gray <- function(path) {
  A <- to_gray(read_image(path))
  A <- unname(A)
  storage.mode(A) <- "double"
  A
}

# Centre crop to m x n. Used to build images of different sizes for the
# scaling experiments (cropping keeps real image content; upsampling would
# duplicate rows/columns and artificially lower the rank).
crop_center <- function(A, m, n = m) {
  if (m > nrow(A) || n > ncol(A)) stop("Crop larger than image")
  r0 <- (nrow(A) - m) %/% 2
  c0 <- (ncol(A) - n) %/% 2
  A[r0 + seq_len(m), c0 + seq_len(n), drop = FALSE]
}

# Clip to [0, 1] -- reconstructions can slightly overshoot. Display only;
# error metrics are always computed on the unclipped reconstruction.
clip01 <- function(A) {
  A[A < 0] <- 0
  A[A > 1] <- 1
  A
}

# Draw a grayscale matrix (or colour array) with the correct orientation.
show_image <- function(A, main = "") {
  op <- par(mar = c(0, 0, if (nzchar(main)) 1.5 else 0, 0))
  on.exit(par(op))
  plot(as.raster(clip01(A)))
  if (nzchar(main)) title(main, line = 0.3, font.main = 1)
}

# Shrink an image by averaging f x f pixel boxes (f integer) so that its
# larger side is at most max_side. Used only for images uploaded in the
# Shiny app, so that the from-scratch SVD stays fast.
downscale <- function(A, max_side = 768) {
  f <- ceiling(max(dim(A)) / max_side)
  if (f <= 1) return(A)
  m <- nrow(A) %/% f; n <- ncol(A) %/% f
  A <- A[seq_len(m * f), seq_len(n * f)]
  rows <- rowsum(A, rep(seq_len(m), each = f)) / f            # average rows
  unname(t(rowsum(t(rows), rep(seq_len(n), each = f)) / f))  # then columns
}
