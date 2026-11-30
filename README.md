# STAT 4060 Project — Low-rank Image Compression

Topic 2 (image compression and low-rank representation).
Group 5: Yu Ma, Chengbo Xu, Yihao Ma.
Baseline truncated SVD + Option A (randomized SVD) + Option C (blockwise SVD
with adaptive rank allocation). Everything is implemented in R; the algorithm
code and the Shiny dashboard code are kept separate.

## Layout

```
Project/
├── R/                      ALGORITHMS (what we implemented)
│   ├── linalg.R            from scratch: Householder QR, tridiagonalisation,
│   │                       shifted QR iteration with deflation, SVD
│   ├── tsvd.R              baseline: truncated SVD
│   ├── rsvd.R              Option A: randomized SVD
│   ├── block_svd.R         Option C: blockwise SVD, uniform / adaptive ranks
│   ├── compressed.R        common result objects, reconstruct(), storage_numbers()
│   ├── metrics.R           relative Frobenius / spectral error, PSNR, storage, timing
│   ├── image_io.R          read PNG/TIFF, grayscale, crop, downscale, display
│   ├── reference.R         base::svd reference — VALIDATION ONLY
│   └── load_all.R          loads every file above
├── tests/test_algorithms.R unit tests against base R
├── experiments/            scripts that produce every figure and table
│   ├── 00_check_setup.R    plumbing check
│   ├── 01_baseline.R       baseline quality + validation against LAPACK
│   ├── 02_rsvd.R           Option A: accuracy (10 seeds), p and q, time vs k
│   ├── 03_block.R          Option C: quality at equal storage, block size,
│   │                       rank map, block artifacts, timing
│   ├── 04_scaling.R        runtime and memory vs image size, fitted slopes
│   ├── 05_summary.R        all methods on six images at 10 % storage
│   └── plot_helpers.R      shared figure style (presentation only)
├── app/app.R               SHINY DASHBOARD (presentation only)
├── results/figures, tables outputs of experiments/ (used by the report and app)
├── report/                 IEEE report: main.tex, refs.bib, main.pdf
├── slides/                 presentation (.pptx, with speaker notes)
└── data/                   the 7 images used: Kodak 03, 08, 13, 23 (PNG), USC-SIPI (3 TIFF)
```

## How to run (from the Project folder)

```r
# packages: png, tiff, shiny, bslib
source("tests/test_algorithms.R")        # unit tests, ~10 s
source("experiments/00_check_setup.R")
source("experiments/01_baseline.R")      # ~15 s
source("experiments/02_rsvd.R")          # ~2.5 min
source("experiments/03_block.R")         # ~1.5 min
source("experiments/04_scaling.R")       # ~1.5 min
source("experiments/05_summary.R")       # ~1 min
shiny::runApp("app")
```

or from a terminal: `Rscript experiments/02_rsvd.R`, etc.

The app computes our SVD of an image once (a few seconds; ~20 s for
1024 × 1024) and caches it in `results/cache/` (not part of the submission).
Start the app once before a demo so the cache is warm.

The report compiles with `pdflatex`/`bibtex` (or upload `report/` together with
`results/figures/` to Overleaf; figures are read from `../results/figures/`).

## What is implemented by us

| Step | Ours | Library allowed and used |
|---|---|---|
| Baseline SVD | all of it: `my_qr`, `my_tridiagonalize`, `my_tridiag_eigen`, `my_svd` | none (`svd`, `qr`, `eigen` never called) |
| Randomized SVD | Gaussian sketch, power iterations, projection, lifting | QR and the small SVD: our own by default, LAPACK via `backend = "lapack"` |
| Block SVD | partition, greedy / uniform rank allocation, assembly | block SVDs: our own by default, LAPACK via `backend = "lapack"` |

Storage follows Lecture 16: `(m + n) k` numbers for rank k; block methods also
pay one number per block for its rank. Every number counts as a double.

## Main results (from `results/tables/`)

- Baseline agrees with LAPACK to 2e-13 in σ₁..σ₁₀₀; ≈ 1.2 QR sweeps per eigenvalue.
- Randomized SVD (p = 10, q = 2): ≤ 1.7 % extra error for k ≤ 100; at 10 % storage
  ≤ 0.07 dB PSNR loss and 18–39× faster; 40× faster at 1024 × 1024.
- Adaptive block SVD (b = 64): +0.45 to +2.7 dB over the baseline at 10 % storage on
  six images, up to +4.9 dB at larger budgets; needs ≈ 6 % storage before it wins.

## Data sources

- Kodak Lossless True Color Image Suite — https://r0k.us/graphics/kodak/
  (kodim03, kodim08, kodim13, kodim23; the other 20 images can be downloaded there)
- USC-SIPI Image Database, Miscellaneous volume —
  https://sipi.usc.edu/database/database.php?volume=misc
  (4.2.03 Mandrill, 5.3.01 Man, 7.2.01 Airplane)

## Environment used for the reported numbers

R 4.3.3, reference BLAS/LAPACK, Intel Xeon 2.1 GHz (2 cores), Linux.
Timings on another machine differ in absolute value, not in their ordering.
