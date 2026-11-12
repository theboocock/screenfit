#!/usr/bin/env Rscript
## The GLUafterGAL arm: per-guide robust Poisson with HC3, from the shipped long table.
##
## WHY THIS IS NOT scripts/refit.R. That script expects longdata as a LIST of
## per-guide data.tables and computes offsets from a size-factor CSV. The GLU arm
## ships differently: data/081626_BE/CBE_GLUafterGAL_long.qs is one flat
## data.table, 26,983,136 rows by 6 columns (gRNA, barcode, name, value, t, off),
## and it already carries its offsets in `off`.
##
## THE OFFSETS ARE ALREADY RGUIDE-ANCHORED. exp(off) equals the sum of the 980
## non-targeting controls within this arm's own four samples, to the integer:
##
##     Amp39_S1   t=0    off 12.01802   exp(off) 165714 = rguide sum 165714
##     Amp45_S6   t=48   off 11.99172            161413 = 161413
##     Amp47_S7   t=72   off 11.99127            161340 = 161340
##     Amp50_S10  t=96   off 12.97445            431254 = 431254
##
## So the arm uses the same normalisation as the two CBE screens, computed on its
## own samples. There is no size-factor step to re-run, and re-deriving one would
## only risk disagreeing with what is baked in.
##
## THE t0 IS A GALACTOSE SAMPLE. Amp39_S1 at t=0 is CBE_48gal, the same physical
## sample that sits at t=48 in the GALonly arm. The baseline therefore already
## contains 48 h of editing and 48 h of depletion. That is a property of the
## experiment, not of this script, and it is preserved exactly by using the
## shipped table.
##
## NO FILTERING. 351,932 guides in the long table, 351,932 rows in the shipped fit
## data/081626_BE/CBE_GLU_afterGAL_min30min3fRP.qs. Nothing is dropped between the
## two despite the min30min3 in that filename.
##
## WHAT IS NOT REPRODUCED. The shipped fit carries Geff and top.share, barcode
## diversity metrics whose defining code is not present anywhere in the repo. They
## are two of the columns ms_final5/freeze/09_glucose_arm.R lists as never read, so
## they are omitted rather than guessed at. Everything the manuscript consumes
## (estimate, std.error, p.value, converged) is produced here.
##
## Usage:
##   Rscript --vanilla scripts/glu_fit.R --out results/glu_afterGAL/CBE_GLUafterGAL_refit.csv
##   Rscript --vanilla scripts/glu_fit.R --max-guides 2000 --out /tmp/test.csv

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
fixest::setFixest_nthreads(1)
data.table::setDTthreads(1)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[[hit + 1]]
}

ROOT  <- Sys.getenv("SCREENFIT_DATA_ROOT",
                    "/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan")
LONG  <- arg_value("--long", file.path(ROOT, "data/081626_BE/CBE_GLUafterGAL_long.qs"))
OUT   <- arg_value("--out", "results/glu_afterGAL/CBE_GLUafterGAL_refit.csv")
NTHR  <- as.integer(arg_value("--nthreads", "16"))
MAXG  <- arg_value("--max-guides", "")
SEED  <- as.integer(arg_value("--seed", "1"))

read_qs_any <- function(p) tryCatch(qs2::qs_read(p), error = function(e) qs::qread(p))

message("Loading ", LONG)
d <- as.data.table(read_qs_any(LONG))
stopifnot(all(c("gRNA", "barcode", "name", "value", "t", "off") %in% names(d)))
message(sprintf("  %s rows, %s guides, %d samples",
                format(nrow(d), big.mark = ","),
                format(uniqueN(d$gRNA), big.mark = ","), uniqueN(d$name)))

if (nzchar(MAXG)) {
  set.seed(SEED)
  pick <- sample(unique(d$gRNA), min(as.integer(MAXG), uniqueN(d$gRNA)))
  d <- d[gRNA %chin% pick]
  message(sprintf("  subset to %s guides for testing", format(uniqueN(d$gRNA), big.mark = ",")))
}

## ---- the fit, identical in form to shared/02_summed_refit.R:fit_one ---------

fit_one <- function(dt) {
  guide_id    <- dt$gRNA[1]
  nbarcodes   <- uniqueN(dt$barcode)
  totalCounts <- sum(dt$value, na.rm = TRUE)
  n_tp        <- uniqueN(dt$name)

  if (n_tp < 3) {
    return(list(gRNA = guide_id, estimate = NA_real_, std.error = NA_real_,
                statistic = NA_real_, p.value = NA_real_, dispersion = NA_real_,
                nbarcodes = nbarcodes, totalCounts = totalCounts, converged = FALSE))
  }
  ## Complete dropout: no counts after the first timepoint means the Poisson slope has
  ## no finite MLE. fixest 0.13 stops at its iteration cap, warns that it "fixed" the
  ## VCOV, and returns ~ -0.45/h with p = 0 -- an artefact. The shipped fit (Sep 2026,
  ## from code not in any repo) left these NA / not converged; this rule reproduces
  ## that set exactly: 14 guides. Same rule as scripts/refit.R.
  if (sum(dt$value[dt$t > min(dt$t)], na.rm = TRUE) == 0) {
    return(list(gRNA = guide_id, estimate = NA_real_, std.error = NA_real_,
                statistic = NA_real_, p.value = NA_real_, dispersion = NA_real_,
                nbarcodes = nbarcodes, totalCounts = totalCounts, converged = FALSE))
  }
  tryCatch({
    fm <- fixest::fepois(value ~ t, data = dt, offset = dt$off)
    cf <- coef(fm)
    if (!"t" %in% names(cf)) stop("missing t coefficient")
    beta <- unname(cf["t"])
    se   <- sqrt(vcov(fm, vcov = "HC3")["t", "t"])
    z    <- beta / se
    phi  <- sum(residuals(fm, type = "pearson")^2) / (nobs(fm) - length(cf))
    list(gRNA = guide_id, estimate = beta, std.error = se, statistic = z,
         p.value = 2 * pnorm(-abs(z)), dispersion = phi,
         nbarcodes = nbarcodes, totalCounts = totalCounts, converged = TRUE)
  }, error = function(e)
    list(gRNA = guide_id, estimate = NA_real_, std.error = NA_real_,
         statistic = NA_real_, p.value = NA_real_, dispersion = NA_real_,
         nbarcodes = nbarcodes, totalCounts = totalCounts, converged = FALSE))
}

setkey(d, gRNA)
guides <- unique(d$gRNA)
chunks <- split(guides, ceiling(seq_along(guides) / 2000))
message(sprintf("Fitting %s guides in %d chunks (nthreads = %d).",
                format(length(guides), big.mark = ","), length(chunks), NTHR))

run_chunk <- function(g) {
  sub <- d[.(g)]
  rbindlist(lapply(split(sub, by = "gRNA"), fit_one))
}

res <- vector("list", length(chunks))
for (i in seq_along(chunks)) {
  res[[i]] <- if (.Platform$OS.type == "unix" && NTHR > 1) {
    parts <- split(chunks[[i]], seq_along(chunks[[i]]) %% NTHR)
    rbindlist(parallel::mclapply(parts, run_chunk, mc.cores = NTHR))
  } else run_chunk(chunks[[i]])
  if (i %% 10 == 0 || i == length(chunks))
    message(sprintf("  chunk %d / %d", i, length(chunks)))
}

out <- rbindlist(res)
out[, FDR := p.adjust(p.value, method = "BH")]
setorder(out, gRNA)

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
fwrite(out, OUT)
message(sprintf("\n%s guides fitted, %s converged",
                format(nrow(out), big.mark = ","),
                format(sum(out$converged), big.mark = ",")))
message("wrote ", OUT)
