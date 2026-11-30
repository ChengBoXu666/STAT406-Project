# Shiny dashboard: low-rank image compression.
# Presentation only -- every algorithm lives in ../R/.
# Run from the Project folder:  shiny::runApp("app")

library(shiny)
library(bslib)

ROOT <- normalizePath("..")
source(file.path(ROOT, "R", "load_all.R"))
load_project(ROOT)
source(file.path(ROOT, "experiments", "plot_helpers.R"))   # shared colours

IMAGES <- c(
  "Kodak 23 - parrots (768 x 512)"        = "kodak/kodim23.png",
  "Kodak 03 - hats (768 x 512)"           = "kodak/kodim03.png",
  "Kodak 08 - houses (768 x 512)"         = "kodak/kodim08.png",
  "Kodak 13 - mountain stream (768 x 512)" = "kodak/kodim13.png",
  "SIPI 4.2.03 - mandrill (512 x 512)"    = "misc/4.2.03.tiff",
  "SIPI 7.2.01 - airplane (1024 x 1024)"  = "misc/7.2.01.tiff",
  "SIPI 5.3.01 - man (1024 x 1024)"       = "misc/5.3.01.tiff"
)
METHODS <- c(
  "Truncated SVD (baseline)"           = "tsvd",
  "Randomized SVD (Option A)"          = "rsvd",
  "Block SVD, adaptive (Option C)"     = "block_adaptive",
  "Block SVD, uniform"                 = "block_uniform"
)
K_MAX <- 200
CURVE_K <- c(5, 10, 20, 30, 50, 75, 100, 150, 200)

# ------------------------------------------------------------------ caches ---
# Our full SVD costs seconds (768 x 512) to ~20 s (1024 x 1024), so it is
# computed once per image, kept in memory and saved to results/cache/
# (first K_MAX components). Block SVDs are cached per (image, block size).
CACHE_DIR <- file.path(ROOT, "results", "cache")
mem <- new.env()

cache_get <- function(key, file, compute, message) {
  if (!is.null(mem[[key]])) return(mem[[key]])
  f <- if (!is.null(file)) file.path(CACHE_DIR, file)
  if (!is.null(f) && file.exists(f)) {
    val <- readRDS(f)
  } else {
    val <- withProgress(message = message, value = 0.5, compute())
    if (!is.null(f)) {
      dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
      saveRDS(val, f)
    }
  }
  mem[[key]] <- val
  val
}

full_svd_for <- function(key, A, persist) {
  cache_get(paste0("svd:", key), if (persist) paste0("svd_", basename(key), ".rds"),
    function() {
      t <- time_it(function() my_svd(A), reps = 1)
      kk <- seq_len(min(K_MAX, length(t$result$d)))
      list(svd = list(d = t$result$d, U = t$result$U[, kk, drop = FALSE],
                      V = t$result$V[, kk, drop = FALSE]),
           seconds = t$seconds)
    }, "Computing our SVD from scratch (once per image)...")
}

block_svds_for <- function(key, A, b, persist) {
  cache_get(paste0("blk:", key, ":", b),
            if (persist) sprintf("blocks_%s_b%d.rds", basename(key), b),
    function() {
      t <- time_it(function() block_svds(A, b), reps = 1)
      list(bs = t$result, seconds = t$seconds)
    }, sprintf("Computing SVDs of all %dx%d blocks (once)...", b, b))
}

# Fit one method; returns list(fit, seconds). Cached parts report the time
# they took when they were computed, so the time shown is the full cost.
run_method <- function(method, A, key, k, b, p, q, seed, persist) {
  budget <- budget_for_rank(A, k)
  switch(method,
    tsvd = {
      s <- full_svd_for(key, A, persist)
      list(fit = tsvd_compress(A, k, s$svd), seconds = s$seconds)
    },
    rsvd = {
      t <- time_it(function() rsvd_compress(A, k, p = p, q = q, seed = seed), reps = 1)
      list(fit = t$result, seconds = t$seconds)
    },
    block_adaptive = , block_uniform = {
      bs <- block_svds_for(key, A, b, persist)
      al <- sub("block_", "", method)
      t <- time_it(function() block_svd_compress(A, b, budget, al, bs = bs$bs), reps = 1)
      list(fit = t$result, seconds = bs$seconds + t$seconds)
    })
}

# ------------------------------------------------------------- plotting ---
plot_error_map <- function(A, A_hat) {
  E <- abs(A - A_hat)
  cap <- 0.25
  E <- pmin(E, cap) / cap
  ramp <- colorRampPalette(c("#ffffff", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"))(100)
  op <- par(mar = c(0, 0, 0, 0)); on.exit(par(op))
  image(t(E[nrow(E):1, ]), col = ramp, axes = FALSE, asp = nrow(E) / ncol(E),
        zlim = c(0, 1), useRaster = TRUE)
}

plot_rank_map <- function(fit) {
  r <- block_ranks(fit)
  pos <- do.call(rbind, lapply(fit$blocks, function(x) x$grid_pos))
  R <- matrix(NA, max(pos[, 1]), max(pos[, 2])); R[pos] <- r
  top <- max(1, max(r))
  ramp <- colorRampPalette(c("#f3f8fe", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"))(64)
  layout(matrix(1:2, 1), widths = c(1, 0.13))
  par(mar = c(0.5, 0.5, 0.5, 0.5))
  image(t(R[nrow(R):1, , drop = FALSE]), col = ramp, axes = FALSE,
        asp = nrow(R) / ncol(R), zlim = c(0, top))
  par(mar = c(2, 0.3, 2, 2.8))
  z <- seq(0, top, length.out = 64)
  image(1, z, matrix(z, 1), col = ramp, axes = FALSE, xlab = "", ylab = "")
  axis(4, lwd = 0, lwd.ticks = 0.6, las = 1, col.axis = INK2)
}

plot_sv <- function(d, k) {
  d <- d[d > 0]
  par(mar = c(3.2, 4.2, 0.8, 0.8), mgp = c(2.1, 0.55, 0), las = 1, bty = "n",
      col.axis = INK2)
  plot(d, log = "y", type = "l", lwd = 2, col = PAL["tsvd"], axes = FALSE,
       xlab = "index i", ylab = "")
  axis(1, lwd = 0, lwd.ticks = 0.6)
  yt <- axTicks(2); axis(2, at = yt, labels = fmt_tick(yt), lwd = 0, lwd.ticks = 0.6)
  mtext(expression(sigma[i]), side = 2, line = 2.8, las = 0)
  abline(v = k, col = INK, lty = 2)
  text(k, max(d), paste0(" k = ", k), adj = c(0, 1), cex = 0.9, col = INK)
}

# ---------------------------------------------------------------------- UI ---
about_panel <- nav_panel(
  "About", icon = icon("circle-info"),
  layout_columns(
    col_widths = c(7, 5),
    card(
      card_header("What is this?"),
      p("An image is a matrix A of pixel intensities. Its singular value",
        "decomposition A = U Σ Vᵀ writes it as a sum of rank-one layers",
        "σᵢ uᵢ vᵢᵀ, ordered by importance. Keeping the k largest",
        "layers stores (m + n)k numbers instead of mn: that is low-rank compression."),
      p("This dashboard compares three ways to do it, all implemented from",
        "scratch in R for STAT 4060:"),
      tags$ul(
        tags$li(tags$b("Truncated SVD (baseline). "),
                "Full SVD by our own Householder tridiagonalisation + shifted QR",
                "iteration, then keep k components. Optimal for a given rank",
                "(Eckart–Young), but O(n³)."),
        tags$li(tags$b("Randomized SVD (Option A). "),
                "Sketch the range of A with a random matrix, then do the SVD on a",
                "small (k + p) × n matrix. Almost the same error, a fraction of the time."),
        tags$li(tags$b("Block SVD with adaptive ranks (Option C). "),
                "Split the image into blocks and spend the same storage budget where",
                "it reduces the error most: more rank for detailed blocks, less for",
                "smooth ones.")
      ),
      p("All methods are compared at the same storage budget: the budget of a",
        "whole-image rank-k SVD.")
    ),
    card(
      card_header("Data"),
      tags$ul(
        tags$li(tags$b("Kodak Lossless True Color Image Suite: "),
                "24 photographs (768 × 512), a standard benchmark in image",
                "compression. ", tags$a(href = "https://r0k.us/graphics/kodak/",
                                        "r0k.us/graphics/kodak", target = "_blank")),
        tags$li(tags$b("USC-SIPI Image Database, Miscellaneous volume: "),
                "classic test images, including 1024 × 1024 images used for",
                "the scaling study. ",
                tags$a(href = "https://sipi.usc.edu/database/",
                       "sipi.usc.edu/database", target = "_blank")),
        tags$li(tags$b("Your own image: "), "upload a PNG or TIFF on the",
                "Explore tab (shrunk to at most 768 px).")
      ),
      p("Images are converted to grayscale with intensities in [0, 1]."),
      h6("How to use"),
      tags$ol(
        tags$li(tags$b("Explore: "), "one method at a time, with its error map."),
        tags$li(tags$b("Compare: "), "all methods side by side at the same storage."),
        tags$li(tags$b("Benchmarks: "), "results of the offline experiments.")
      )
    )
  )
)

image_controls <- function(id_suffix = "") tagList(
  selectInput("image", "Image", c(IMAGES, "Upload your own..." = "upload")),
  conditionalPanel("input.image == 'upload'",
    fileInput("upload", NULL, accept = c(".png", ".tif", ".tiff"),
              placeholder = "PNG or TIFF")),
  sliderInput("k", "Storage budget: rank k of a whole-image SVD",
              min = 1, max = K_MAX, value = 30, step = 1)
)

explore_panel <- nav_panel(
  "Explore", icon = icon("magnifying-glass"),
  layout_sidebar(
    sidebar = sidebar(
      width = 300,
      image_controls(),
      radioButtons("method", "Method", METHODS),
      conditionalPanel(
        "input.method == 'rsvd'",
        numericInput("p", "Oversampling p", 10, min = 0, max = 50),
        sliderInput("q", "Power iterations q", min = 0, max = 4, value = 2, step = 1),
        numericInput("seed", "Random seed", 1)
      ),
      conditionalPanel(
        "input.method.startsWith('block')",
        selectInput("block", "Block size b", c(16, 32, 64, 128), selected = 64)
      )
    ),
    layout_columns(
      fill = FALSE,
      value_box("PSNR", textOutput("vb_psnr"), showcase = icon("signal"),
                theme = "primary"),
      value_box("Relative error", textOutput("vb_err"), showcase = icon("chart-line")),
      value_box("Storage", textOutput("vb_storage"), showcase = icon("database")),
      value_box("Time", textOutput("vb_time"), showcase = icon("stopwatch"))
    ),
    layout_columns(
      card(card_header("Original"), plotOutput("orig", height = 260)),
      card(card_header("Reconstruction"), plotOutput("recon", height = 260)),
      card(card_header("Absolute error |A − Â| (darker = larger, capped at 0.25)"),
           plotOutput("errmap", height = 260))
    ),
    layout_columns(
      col_widths = c(5, 7),
      card(card_header("Metrics"), tableOutput("metrics")),
      card(card_header(textOutput("side_title", inline = TRUE)),
           plotOutput("side_plot", height = 240))
    )
  )
)

compare_panel <- nav_panel(
  "Compare", icon = icon("table-columns"),
  layout_sidebar(
    sidebar = sidebar(
      width = 300,
      p("Same image and storage budget as the Explore tab. Randomized SVD uses",
        "p = 10, q = 2, seed 1; block methods use the block size below."),
      selectInput("cmp_block", "Block size b", c(16, 32, 64, 128), selected = 64),
      checkboxInput("cmp_zoom", "Zoom into the centre (1/2 of each side)", FALSE),
      actionButton("cmp_curve", "Compute PSNR curves for this image",
                   icon = icon("chart-line"), class = "btn-primary")
    ),
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      card(card_header(METHOD_LABEL["tsvd"]), plotOutput("cmp_tsvd", height = 200)),
      card(card_header(METHOD_LABEL["rsvd"]), plotOutput("cmp_rsvd", height = 200)),
      card(card_header(METHOD_LABEL["block_uniform"]), plotOutput("cmp_block_uniform", height = 200)),
      card(card_header(METHOD_LABEL["block_adaptive"]), plotOutput("cmp_block_adaptive", height = 200))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("At this budget"), tableOutput("cmp_table")),
      card(card_header("PSNR vs storage for this image"),
           plotOutput("cmp_curve_plot", height = 260))
    )
  )
)

bench_panel <- nav_panel(
  "Benchmarks", icon = icon("gauge-high"),
  p("Offline results produced by the scripts in experiments/ (not recomputed here)."),
  layout_columns(
    col_widths = c(6, 6),
    card(card_header("Runtime vs image size (k = 50)"),
         plotOutput("bench_scaling", height = 300)),
    card(card_header("All methods at about 10 % storage"),
         tableOutput("bench_summary"))
  ),
  layout_columns(
    col_widths = c(6, 6),
    card(card_header("Randomized SVD: extra error vs. baseline (kodim23, 10 seeds)"),
         plotOutput("bench_rsvd", height = 280)),
    card(card_header("Block SVD: PSNR gain over baseline vs block size (kodim23)"),
         plotOutput("bench_block", height = 280))
  )
)

ui <- page_navbar(
  title = "Low-rank Image Compression · STAT 4060",
  theme = bs_theme(bootswatch = "flatly", primary = "#257de0"),
  bg = "#2c3e50",
  fillable = FALSE,
  about_panel, explore_panel, compare_panel, bench_panel
)

# ------------------------------------------------------------------ server ---
server <- function(input, output, session) {

  # Current image and a cache key for it
  img <- reactive({
    if (input$image == "upload") {
      req(input$upload)
      A <- downscale(load_gray(input$upload$datapath), 768)
      list(A = A, key = paste0("upload_", input$upload$name, "_", input$upload$size),
           persist = FALSE)
    } else {
      list(A = load_gray(file.path(ROOT, "data", input$image)), key = input$image,
           persist = TRUE)
    }
  })

  # Keep k within the image's maximum rank
  observeEvent(img(), {
    r <- min(dim(img()$A), K_MAX)
    updateSliderInput(session, "k", max = r, value = min(input$k, r))
  })

  explore <- reactive({
    im <- img()
    tryCatch(run_method(input$method, im$A, im$key, input$k,
                        as.integer(input$block), input$p, input$q, input$seed,
                        im$persist),
             error = function(e) e)
  })
  check <- function() {
    r <- explore()
    validate(need(!inherits(r, "error"),
                  if (inherits(r, "error")) conditionMessage(r) else ""))
    r
  }
  metrics <- reactive({ r <- check(); evaluate_fit(img()$A, r$fit, r$seconds) })
  recon <- reactive(reconstruct(check()$fit))

  output$vb_psnr    <- renderText(sprintf("%.2f dB", metrics()$psnr_db))
  output$vb_err     <- renderText(sprintf("%.4f", metrics()$rel_err))
  output$vb_storage <- renderText(sprintf("%.1f %% (%.1fx)", 100 * metrics()$storage_ratio,
                                          metrics()$compression))
  output$vb_time    <- renderText(sprintf("%.2f s", metrics()$seconds))

  output$orig   <- renderPlot(show_image(img()$A))
  output$recon  <- renderPlot(show_image(recon()))
  output$errmap <- renderPlot(plot_error_map(img()$A, recon()))

  output$metrics <- renderTable({
    m <- metrics(); f <- check()$fit
    extra <- if (inherits(f, "blockwise")) {
      r <- block_ranks(f)
      c("Blocks / rank-0 blocks" = sprintf("%d / %d", length(r), sum(r == 0)),
        "Rank per block (min-median-max)" =
          sprintf("%d - %d - %d", min(r), as.integer(median(r)), max(r)))
    } else c("Rank" = length(f$d))
    data.frame(
      Metric = c("Relative Frobenius error", "PSNR (dB)", "Time incl. decomposition (s)",
                 "Stored numbers", "Storage ratio (m+n)k/(mn)", "Compression ratio",
                 names(extra)),
      Value = c(sprintf("%.4f", m$rel_err), sprintf("%.2f", m$psnr_db),
                sprintf("%.3f", m$seconds), format(m$stored_numbers, big.mark = ","),
                sprintf("%.1f %%", 100 * m$storage_ratio),
                sprintf("%.2f x", m$compression), unname(extra)))
  }, striped = TRUE, width = "100%")

  output$side_title <- renderText(
    if (startsWith(input$method, "block")) "Rank chosen for each block (colour scale = rank)"
    else "Singular values of the image (our SVD), log scale")
  output$side_plot <- renderPlot(res = 96, {
    if (startsWith(input$method, "block")) plot_rank_map(check()$fit)
    else {
      im <- img()
      plot_sv(full_svd_for(im$key, im$A, im$persist)$svd$d, input$k)
    }
  })

  # ---- Compare tab ----
  cmp <- reactive({
    im <- img(); b <- as.integer(input$cmp_block)
    lapply(setNames(nm = c("tsvd", "rsvd", "block_uniform", "block_adaptive")),
           function(m) tryCatch(run_method(m, im$A, im$key, input$k, b, 10, 2, 1,
                                           im$persist), error = function(e) e))
  })
  zoom <- function(X) {
    if (!isTRUE(input$cmp_zoom)) return(X)
    r <- nrow(X) %/% 4; c <- ncol(X) %/% 4
    X[(r + 1):(3 * r), (c + 1):(3 * c)]
  }
  for (m in c("tsvd", "rsvd", "block_uniform", "block_adaptive")) local({
    mm <- m
    output[[paste0("cmp_", mm)]] <- renderPlot({
      r <- cmp()[[mm]]
      validate(need(!inherits(r, "error"), "failed"))
      show_image(zoom(reconstruct(r$fit)),
                 sprintf("%.2f dB", psnr(img()$A, reconstruct(r$fit))))
    })
  })
  output$cmp_table <- renderTable({
    rows <- lapply(names(cmp()), function(m) {
      r <- cmp()[[m]]
      if (inherits(r, "error")) return(NULL)
      e <- evaluate_fit(img()$A, r$fit, r$seconds)
      data.frame(Method = METHOD_LABEL[m], `PSNR (dB)` = sprintf("%.2f", e$psnr_db),
                 `Rel. error` = sprintf("%.4f", e$rel_err),
                 `Time (s)` = sprintf("%.2f", e$seconds),
                 `Storage` = sprintf("%.1f %%", 100 * e$storage_ratio),
                 check.names = FALSE)
    })
    do.call(rbind, rows)
  }, striped = TRUE, width = "100%")

  curve <- eventReactive(input$cmp_curve, {
    im <- img(); A <- im$A; b <- as.integer(input$cmp_block)
    ks <- CURVE_K[CURVE_K <= min(dim(A), K_MAX)]
    withProgress(message = "Computing curves...", {
      do.call(rbind, lapply(ks, function(k) {
        incProgress(1 / length(ks))
        do.call(rbind, lapply(c("tsvd", "rsvd", "block_uniform", "block_adaptive"),
          function(m) {
            r <- run_method(m, A, im$key, k, b, 10, 2, 1, im$persist)
            data.frame(k = k, method = m, psnr = psnr(A, reconstruct(r$fit)),
                       storage = budget_for_rank(A, k) / prod(dim(A)))
          }))
      }))
    })
  })
  output$cmp_curve_plot <- renderPlot(res = 96, {
    validate(need(input$cmp_curve > 0, "Press \"Compute PSNR curves\" in the sidebar."))
    d <- curve()
    par(mar = c(3.2, 4.2, 0.8, 0.8), mgp = c(2.1, 0.55, 0), las = 1, bty = "n",
        col.axis = INK2)
    plot(NA, xlim = range(100 * d$storage), ylim = range(d$psnr), axes = FALSE,
         xlab = "Storage ratio (%)", ylab = "")
    abline(h = axTicks(2), v = axTicks(1), col = GRID)
    axis(1, lwd = 0); axis(2, lwd = 0)
    mtext("PSNR (dB)", side = 2, line = 2.8, las = 0)
    for (m in unique(d$method)) {
      s <- d[d$method == m, ]
      lines(100 * s$storage, s$psnr, col = PAL[m], lwd = 2)
      points(100 * s$storage, s$psnr, col = PAL[m], pch = 19)
    }
    abline(v = 100 * budget_for_rank(img()$A, input$k) / prod(dim(img()$A)),
           lty = 2, col = INK)
    legend("bottomright", METHOD_LABEL[unique(d$method)], col = PAL[unique(d$method)],
           lwd = 2, pch = 19, bty = "n", cex = 0.85)
  })

  # ---- Benchmarks tab (precomputed tables) ----
  tab <- function(f) {
    p <- file.path(ROOT, "results", "tables", f)
    validate(need(file.exists(p), paste("Run the experiment scripts to create", f)))
    read.csv(p)
  }
  bench_axes <- function() par(mar = c(3.2, 4.2, 0.8, 0.8), mgp = c(2.1, 0.55, 0),
                               las = 1, bty = "n", col.axis = INK2)
  output$bench_scaling <- renderPlot(res = 96, {
    d <- tab("scaling_time.csv"); bench_axes()
    cols <- c(tsvd = "tsvd", block_adaptive = "block_adaptive", rsvd = "rsvd")
    plot(NA, xlim = range(d$n), ylim = range(d[, -1]), log = "xy", axes = FALSE,
         xlab = "Image size n (n x n)", ylab = "")
    abline(v = d$n, col = GRID); axis(1, at = d$n, lwd = 0); axis(2, lwd = 0)
    mtext("Time (s)", side = 2, line = 2.8, las = 0)
    for (m in names(cols)) { lines(d$n, d[[m]], col = PAL[cols[m]], lwd = 2)
      points(d$n, d[[m]], col = PAL[cols[m]], pch = 19) }
    lines(d$n, d$svd_lapack, col = PAL["reference"], lwd = 2, lty = 2)
    legend("topleft", c(METHOD_LABEL[cols], "base::svd (LAPACK)"),
           col = c(PAL[cols], PAL["reference"]), lwd = 2, lty = c(1, 1, 1, 2),
           bty = "n", cex = 0.85)
  })
  output$bench_summary <- renderTable({
    d <- tab("summary.csv")
    w <- reshape(d[, c("image", "method", "psnr_db")], idvar = "image",
                 timevar = "method", direction = "wide")
    names(w) <- c("Image", "Truncated SVD", "Randomized SVD", "Block uniform", "Block adaptive")
    w
  }, digits = 2, striped = TRUE, width = "100%")
  output$bench_rsvd <- renderPlot(res = 96, {
    d <- tab("rsvd_accuracy_summary.csv"); d <- d[d$image == "kodim23", ]; bench_axes()
    plot(NA, xlim = range(d$k), ylim = c(0.01, 100), log = "y", axes = FALSE,
         xlab = "Rank k", ylab = "")
    abline(h = c(0.01, 0.1, 1, 10, 100), col = GRID); axis(1, lwd = 0)
    axis(2, at = c(0.01, 0.1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100"), lwd = 0)
    mtext("Extra error (%)", side = 2, line = 2.8, las = 0)
    for (q in 0:2) { s <- d[d$q == q, ]
      lines(s$k, pmax(s$excess_pct.mean, 0.01), col = ORANGE3[q + 1], lwd = 2)
      points(s$k, pmax(s$excess_pct.mean, 0.01), col = ORANGE3[q + 1], pch = 19) }
    legend("bottomright", paste("q =", 0:2), col = ORANGE3, lwd = 2, pch = 19, bty = "n")
  })
  output$bench_block <- renderPlot(res = 96, {
    d <- tab("block_quality.csv"); d <- d[d$image == "kodim23", ]; bench_axes()
    base <- d[d$method == "tsvd", ]
    bs <- c(16, 32, 64, 128)
    plot(NA, xlim = range(base$k), ylim = c(-8, 5), axes = FALSE,
         xlab = "Budget (rank k of a whole-image SVD)", ylab = "")
    abline(h = seq(-8, 4, 2), col = GRID); abline(h = 0, col = PAL["tsvd"], lty = 2, lwd = 1.5)
    axis(1, lwd = 0); axis(2, lwd = 0)
    mtext("PSNR gain (dB)", side = 2, line = 2.8, las = 0)
    for (i in seq_along(bs)) {
      a <- d[d$method == "block_adaptive" & d$b %in% bs[i], ]
      g <- pmax(a$psnr_db - base$psnr_db, -8)
      lines(a$k, g, col = BLUES4[i], lwd = 2); points(a$k, g, col = BLUES4[i], pch = 19)
    }
    legend("bottomright", paste("b =", bs), col = BLUES4, lwd = 2, pch = 19, bty = "n",
           ncol = 2)
  })
}

shinyApp(ui, server)
