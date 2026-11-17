#!/usr/bin/env Rscript
## The Cas9 guide-depletion screen (121725, experiment guide_depletion): per-guide
## robust Poisson slope, written as guide_depletion_guide_statistic.csv.
##
## WHAT IT FEEDS. good_guide = statistic < -3 is the training label of the guide-
## efficiency model (yeastedit) and a column of the callset join; the full table is
## frozen by ms_final5 as guide_depletion.qs and read by 03_yeast_grna_model.
##
## A PORT, NOT A REWRITE. Until 2026-11-16 this step existed only in Josh Bloom's
## ampliconParser projects/121725_BE/121825_modeling.R (commit 2c1098f, lines 350-368):
##
##     longdata = makeLongData(tallies$UMIs, count.barcode.filter=2^30,
##                             min.sum.id1=30, min.sum.id2=3)        # t = 0, 72, 96
##     gdep_res = doModels(longdata, idcol='gRNA', model.type='RP')
##     gdep_res$onArray = gdep_res$gRNA %in% guides
##     readr::write_csv(gdep_res, 'guide_depletion_guide_statistic.csv')
##
## The longdata step is scripts/longdata.R (make longdata_depletion; identical() to the
## shipped guide_depletion_longdata.qs). This script is doModels + fitRPModel, kept
## exactly, including where they differ from scripts/refit.R and glu_fit.R:
##   - NO dropout rule. A guide with no counts after t0 gets fixest's large negative
##     artefact, so statistic << -3 and good_guide = TRUE -- the right call in a
##     depletion screen, where vanishing is what an efficient guide does.
##   - no minimum number of timepoints;
##   - a guide whose fit errors is dropped (fitRPModel returned NULL), not kept as NA;
##   - the output is broom::tidy(fit, vcov = "HC3")[2, ] plus dispersion, nbarcodes,
##     totalCounts, gRNA, then FDR (BH over all rows) and onArray.
##
## onArray: CBE c.edits + nc.edits guides of the array, plus the random guides --
## Josh's `guides`, from the same two files.
##
## Usage:
##   Rscript --vanilla scripts/depletion_fit.R --longdata L.qs --array BE_array_101624.qs \
##     --rguides base_editor_random_feb9.RDS --out guide_depletion_guide_statistic.csv \
##     [--nthreads 16] [--max-guides N]

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[hit + 1]
}
LONG <- arg_value("--longdata")
ARR  <- arg_value("--array")
RG   <- arg_value("--rguides")
OUT  <- arg_value("--out")
NTHR <- as.integer(arg_value("--nthreads", "16"))
MAXG <- arg_value("--max-guides", "")
if (any(vapply(list(LONG, ARR, RG, OUT), is.null, NA)))
  stop("--longdata, --array, --rguides and --out are required", call. = FALSE)

## fitRPModel, as in 121825_modeling.R:80. The print(id) is dropped (output only).
fitRPModel <- function(dlong) {
  nbarcodes   <- length(unique(dlong$barcode))
  totalCounts <- sum(dlong$value)
  id <- unique(dlong[[1]])
  tryCatch({
    fm2 <- fixest::fepois(value ~ t, data = dlong, offset = dlong$off)
    phi_hat <- with(fm2, sum(residuals(fm2, type = "pearson")^2) /
                      (nobs(fm2) - length(coef(fm2))))
    tidy_out <- data.frame(broom::tidy(fm2, vcov = "HC3") |>
                             dplyr::mutate(dispersion = phi_hat))
    res <- cbind(tidy_out[2, ], nbarcodes, totalCounts, id)
    list(res = res)
  }, error = function(e) NULL)
}

message("Loading ", LONG)
longdata <- tryCatch(qs2::qs_read(LONG), error = function(e) qs::qread(LONG))
if (nzchar(MAXG)) longdata <- longdata[seq_len(min(as.integer(MAXG), length(longdata)))]
message(sprintf("Fitting %s guides (nthreads = %d)", format(length(longdata), big.mark = ","), NTHR))

## doModels(model.type = 'RP'): a PSOCK cluster over the list, in list order.
cl <- parallel::makeCluster(NTHR)
## One thread per worker. fixest otherwise threads each fit itself, so 12 workers ran
## ~48 cores and loaded a 64-core machine to 450 (2026-11-16). Parallelism is across
## guides; threading within one small fit buys nothing.
parallel::clusterEvalQ(cl, { fixest::setFixest_nthreads(1); data.table::setDTthreads(1) })
mm_res <- parallel::parLapply(cl, longdata, fitRPModel)
parallel::stopCluster(cl)

mm_res <- rbindlist(lapply(mm_res, function(x) x$res))
names(mm_res)[which(names(mm_res) == "id")] <- "gRNA"
mm_res$FDR <- p.adjust(mm_res$p.value, method = "fdr")

arr <- qs2::qs_read(ARR)
rg  <- readRDS(RG)
guides <- unlist(c(as.vector(arr$CBE$c.edits$guide), as.vector(arr$CBE$nc.edits$guide),
                   as.vector(rg$rguides)))
names(guides) <- NULL
mm_res$onArray <- mm_res$gRNA %in% guides

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(mm_res, OUT)
message(sprintf("%s guides written (%s dropped on error), %s onArray -> %s",
                format(nrow(mm_res), big.mark = ","),
                format(length(longdata) - nrow(mm_res), big.mark = ","),
                format(sum(mm_res$onArray), big.mark = ","), OUT))
