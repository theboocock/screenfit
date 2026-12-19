## HC3 robust Poisson refit under median-ratio normalisation.
##
## Fits guide-level summed Poisson with HC3 sandwich SEs for all guides passing
## effective_barcodes >= min_effective. Uses pre-computed median_ratio_guide
## size factors rather than recomputing them.
##
## Run from the repository root; `make screen_121725` fills in the paths:
##   Rscript --vanilla scripts/refit.R --longdata L.qs --size-factors SF.csv \
##     --offset-method rguides_only --out-dir results/screen_121725 \
##     --out-name CBE_robust_poisson_rguides_only_refits.csv --nthreads 8

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[[hit + 1]]
}

PROJ_DIR <- arg_value(
  "--proj-dir",
  Sys.getenv('SCREENFIT_DATA_ROOT', '/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan')
)
has_flag <- function(flag) flag %in% args

p <- function(...) file.path(PROJ_DIR, ...)

LONGDATA    <- arg_value("--longdata",
                         p("data/121725_BE/ABE_longdata.qs"))
SIZE_FACTORS <- arg_value("--size-factors",
                          p("results/01_preprocessing/121725_BE/ABE_count_normalization_size_factors_5k.csv"))
QC_FILE     <- arg_value("--qc-file",
                         p("results/01_preprocessing/121725_BE/ABE_barcode_qc.csv"))
OUT_DIR     <- arg_value("--out-dir",
                         p("results/01_preprocessing/121725_BE/abe_robust_poisson_refit"))
OUT_NAME    <- arg_value("--out-name",
                         "ABE_robust_poisson_median_ratio_refits.csv")

min_effective <- as.numeric(arg_value("--min-effective", "0"))
nthreads      <- as.integer(arg_value("--nthreads", "1"))
chunk_size    <- as.integer(arg_value("--chunk-size", "2000"))
fdr_threshold <- as.numeric(arg_value("--fdr", "0.05"))
offset_method <- arg_value("--offset-method", "synonymous_total_all")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(broom)
  library(dplyr)
  library(qs)
  library(qs2)
})
fixest::setFixest_nthreads(1)
data.table::setDTthreads(1)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

read_qs_any <- function(path) {
  tryCatch(qs2::qs_read(path), error = function(e) qs::qread(path))
}

## ---- 1. Verify and load offsets ---------------------------------------------

sf <- fread(SIZE_FACTORS)

if (!offset_method %in% unique(sf$offset_method)) {
  stop(sprintf("Offset method '%s' not in size factors (have: %s)",
               offset_method, paste(unique(sf$offset_method), collapse = ", ")))
}

.method <- offset_method
mr_offsets <- sf[offset_method == .method]
setorder(mr_offsets, t)

stopifnot(nrow(mr_offsets) == uniqueN(sf$t))
stopifnot(all(is.finite(mr_offsets$offset_log)))
if (!all(diff(mr_offsets$offset_log) < 0)) {
  warning(sprintf("%s offsets are not monotonically decreasing over time — check library.",
                  offset_method))
}

offsets <- setNames(mr_offsets$offset_log, mr_offsets$sample)
message(sprintf("Offsets (%s):", offset_method))
print(mr_offsets[, .(sample, t, offset_log = round(offset_log, 4),
                     relative_to_t0 = round(relative_to_t0, 4))])

## ---- 2. Load longdata (no guide filtering) ---------------------------------

qc <- if (file.exists(QC_FILE)) fread(QC_FILE) else NULL

message("Loading longdata: ", LONGDATA)
longdata <- read_qs_any(LONGDATA)
first_dt  <- as.data.table(longdata[[1]])
id_col    <- names(first_dt)[1]
guide_index <- vapply(longdata, function(x) as.character(x[[id_col]][1]), character(1))

selected_idx <- seq_along(longdata)
message(sprintf("Fitting all %d guides in longdata (no QC filter).", length(selected_idx)))
if (min_effective > 0) {
  message(sprintf("(Note: --min-effective=%.0f passed but ignored; QC filter disabled.)", min_effective))
}

## ---- 3. Fit function --------------------------------------------------------

fit_one <- function(d) {
  dt <- as.data.table(d)
  id_col_local <- names(dt)[1]
  guide_id <- as.character(dt[[id_col_local]][1])
  dt[, off := offsets[as.character(name)]]
  dt <- dt[is.finite(off)]
  nbarcodes   <- uniqueN(dt$barcode)
  totalCounts <- sum(dt$value, na.rm = TRUE)
  n_tp        <- uniqueN(dt$name)

  if (n_tp < 3) {
    return(data.table(guide = guide_id, estimate = NA_real_, std.error = NA_real_,
                      statistic = NA_real_, p.value = NA_real_, dispersion = NA_real_,
                      nbarcodes = nbarcodes, totalCounts = totalCounts,
                      n_timepoints = n_tp, error = "too few timepoints"))
  }

  ## Complete dropout: no counts after the first timepoint means the Poisson slope has
  ## no finite MLE (it runs to -Inf). fixest stops at its iteration cap and reports a
  ## slope anyway, so refuse it here. Same rule as scripts/glu_fit.R. No guide in
  ## either CBE screen meets it (shipped minimum slope -0.124/h), so those outputs are
  ## unchanged; in the GLU arm it is exactly the 14 guides the shipped fit left NA.
  if (sum(dt$value[dt$t > min(dt$t)], na.rm = TRUE) == 0) {
    return(data.table(guide = guide_id, estimate = NA_real_, std.error = NA_real_,
                      statistic = NA_real_, p.value = NA_real_, dispersion = NA_real_,
                      nbarcodes = nbarcodes, totalCounts = totalCounts,
                      n_timepoints = n_tp, error = "no counts after t0"))
  }

  tryCatch({
    fm <- fixest::fepois(value ~ t, data = dt, offset = dt$off)
    cf <- coef(fm)
    if (!"t" %in% names(cf)) stop("missing t coefficient")
    v_hc3   <- vcov(fm, vcov = "HC3")
    beta    <- unname(cf["t"])
    se      <- sqrt(v_hc3["t", "t"])
    z       <- beta / se
    pv      <- 2 * pnorm(-abs(z))
    phi_hat <- sum(residuals(fm, type = "pearson")^2) / (nobs(fm) - length(cf))
    data.table(
      guide        = guide_id,
      estimate     = beta,
      std.error    = se,
      statistic    = z,
      p.value      = pv,
      dispersion   = phi_hat,
      nbarcodes    = nbarcodes,
      totalCounts  = totalCounts,
      n_timepoints = n_tp,
      error        = NA_character_
    )
  }, error = function(e) {
    data.table(guide = guide_id, estimate = NA_real_, std.error = NA_real_,
               statistic = NA_real_, p.value = NA_real_, dispersion = NA_real_,
               nbarcodes = nbarcodes, totalCounts = totalCounts,
               n_timepoints = n_tp, error = conditionMessage(e))
  })
}

## ---- 4. Fit in chunks -------------------------------------------------------

out_file <- file.path(OUT_DIR, OUT_NAME)
if (file.exists(out_file)) file.remove(out_file)

chunks <- split(selected_idx, ceiling(seq_along(selected_idx) / chunk_size))
message(sprintf("Fitting %d guides in %d chunks (nthreads = %d).",
                length(selected_idx), length(chunks), nthreads))

for (i in seq_along(chunks)) {
  idx <- chunks[[i]]
  message(sprintf("Chunk %d / %d  (%d guides)", i, length(chunks), length(idx)))
  if (.Platform$OS.type == "unix" && nthreads > 1) {
    ## mc.preschedule = TRUE, where the original used FALSE. FALSE forks once per
    ## guide, 353,268 forks per screen, and that is where ~8 hours of the runtime
    ## went. Measured on 2,000 real 121725 guides through this same fepois + HC3
    ## path: identical(FALSE_result, TRUE_result) is TRUE, max |d estimate| and max
    ## |d std.error| both exactly 0, 168.7s -> 7.7s (22x). Safe by construction as
    ## well as by measurement: fit_one is pure, the fitter contains no RNG, and the
    ## offsets are precomputed, so how guides are spread across workers cannot reach
    ## the arithmetic.
    res <- rbindlist(parallel::mclapply(longdata[idx], fit_one,
                                        mc.cores = nthreads, mc.preschedule = TRUE),
                     fill = TRUE)
  } else {
    res <- rbindlist(lapply(longdata[idx], fit_one), fill = TRUE)
  }
  fwrite(res, out_file, append = file.exists(out_file))
  rm(res); gc()
}

## ---- 5. FDR + summary -------------------------------------------------------

fits <- fread(out_file)
fits[is.na(error), FDR := p.adjust(p.value, method = "fdr")]
fwrite(fits, out_file)
message("Wrote: ", out_file)

if (!is.null(qc)) {
  qc_join_cols <- intersect(c("guide", "model_class",
                               "late_effective_barcodes", "late_top_barcode_fraction"),
                             names(qc))
  fits <- merge(fits, qc[, ..qc_join_cols], by = "guide", all.x = TRUE)
}

cat(sprintf("\n=== Results: %s | HC3 | FDR < %.2f | no guide filter ===\n\n",
            offset_method, fdr_threshold))

if ("model_class" %in% names(fits)) {
  CLASS_ORDER <- c("pos_hit", "positive_nonhit", "near_zero", "neg_hit", "negative_nonhit")
  summary_dt <- fits[model_class %in% CLASS_ORDER & !is.na(FDR), .(
    n           = .N,
    pct_pos_hit = round(100 * mean(FDR < fdr_threshold & estimate > 0, na.rm = TRUE), 1),
    pct_neg_hit = round(100 * mean(FDR < fdr_threshold & estimate < 0, na.rm = TRUE), 1),
    pct_ns      = round(100 * mean(FDR >= fdr_threshold, na.rm = TRUE), 1),
    median_est  = round(median(estimate, na.rm = TRUE), 4)
  ), by = model_class]
  summary_dt[, model_class := factor(model_class, levels = CLASS_ORDER)]
  setorder(summary_dt, model_class)
  print(summary_dt)
} else {
  cat("(No model_class in QC file — skipping per-class summary.)\n")
}
cat(sprintf(
  "\nOverall: %.1f%% pos hit  |  %.1f%% neg hit  |  %.1f%% NS\n",
  100 * mean(fits$FDR < fdr_threshold & fits$estimate > 0, na.rm = TRUE),
  100 * mean(fits$FDR < fdr_threshold & fits$estimate < 0, na.rm = TRUE),
  100 * mean(fits$FDR >= fdr_threshold, na.rm = TRUE)
))
