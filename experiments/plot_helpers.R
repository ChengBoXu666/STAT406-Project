# Shared plotting style for the experiment figures (presentation only).
# Colours: validated categorical palette, one fixed colour per method, so a
# method has the same colour in every figure and in the Shiny app.

PAL <- c(tsvd           = "#257de0",   # blue
         rsvd           = "#f47230",   # orange
         block_adaptive = "#00b894",   # aqua
         block_uniform  = "#f2a600",   # yellow
         reference      = "#666666")
METHOD_LABEL <- c(tsvd           = "Truncated SVD (baseline)",
                  rsvd           = "Randomized SVD (A)",
                  block_adaptive = "Block SVD, adaptive (C)",
                  block_uniform  = "Block SVD, uniform",
                  reference      = "base::svd (LAPACK)")
# Ordinal series (block sizes, q values): one hue, light -> dark.
BLUES4  <- c("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
ORANGE3 <- c("#f9b48c", "#f47230", "#b04a12")
INK  <- "#191919"
INK2 <- "#666666"
GRID <- "#e6e6e6"

# Open a PNG sized in inches (IEEE column = 3.5 in, full width = 7.16 in).
fig_png <- function(file, w = 3.5, h = 2.6, res = 300, pointsize = 8) {
  png(file, width = w * res, height = h * res, res = res, pointsize = pointsize)
  par(mar = c(3.2, 4.0, 1.6, 0.8), mgp = c(2.1, 0.55, 0), tcl = -0.25,
      col.axis = INK2, col.lab = INK, fg = INK2, las = 1, bty = "n")
}

# Plain tick labels (0.01, 0.1, 1, 10) instead of 1e-02 style.
fmt_tick <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",")

# Empty panel with a recessive grid.
frame_plot <- function(xlim, ylim, xlab, ylab, main = "", log = "", xat = NULL) {
  plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = "", log = log,
       axes = FALSE)
  xt <- if (is.null(xat)) axTicks(1) else xat; yt <- axTicks(2)
  abline(h = yt, v = xt, col = GRID, lwd = 0.8)
  axis(1, at = xt, lwd = 0, lwd.ticks = 0.6)
  axis(2, at = yt, labels = fmt_tick(yt), lwd = 0, lwd.ticks = 0.6)
  mtext(ylab, side = 2, line = 2.9, col = INK, las = 0)
  if (nzchar(main)) title(main, adj = 0, font.main = 1, cex.main = 1.05,
                          col.main = INK, line = 0.5)
}

add_series <- function(x, y, col, pch = 19, lty = 1, lwd = 2) {
  lines(x, y, col = col, lwd = lwd, lty = lty)
  points(x, y, col = "white", pch = 19, cex = 1.15)     # surface ring
  points(x, y, col = col, pch = pch, cex = 0.8)
}

legend_box <- function(pos, labels, cols, lty = 1, pch = 19, ...) {
  legend(pos, legend = labels, col = cols, lwd = 2, lty = lty, pch = pch,
         pt.cex = 0.9, pt.lwd = 1, bty = "n", text.col = INK, seg.len = 1.6, ...)
}
