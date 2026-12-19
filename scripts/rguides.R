#!/usr/bin/env Rscript
## Derive the non-targeting-control whitelist that anchors the size factors.
##
## Why this exists. The whitelist the paper's callset was built on,
## results/01_preprocessing/rguides_only.csv, is produced by
## robust_poisson_refit/shared/01_export_neutral_guides.R, which opens with
## source("analysis/00_setup/load_data.R") -- the entire session build. So the
## screen arm had a hidden dependency on the design arm for an input it needs
## before it can fit anything, which is a loop in a pipeline that is supposed to
## have two independent arms.
##
## It dissolves, because the whitelist is not a curated list. Measured 2026-10-21,
## it is exactly the candidate rguides that got an estimate:
##
##   candidate rguides on the array                        993
##   with an estimate in CBE_min30min3RP.qs                980  == shipped whitelist
##   with an estimate in the rguides_only refit            980  == shipped whitelist
##   with an estimate in BOTH screens                      980  == shipped whitelist
##
## Not circular, despite appearances. "Has an estimate" here is read from the
## modelling-family fit (CBE_min30min3RP.qs), which normalises to filtered total
## counts and needs no whitelist at all. The refit that does need one comes after.
## Reading it from the refit instead would be circular, and gives the same answer
## only because the two agree.
##
## The one thing that must still cross from the design arm is which guides are
## controls, which is a design fact and not a session artifact: 993 names, 20 KB,
## shipped as yeastedit/inst/extdata/rguide_names.txt.
##
## Usage:
##   Rscript --vanilla scripts/rguides.R \
##     --candidates ../yeastedit/inst/extdata/rguide_names.txt \
##     --fit "$DATA_ROOT/data/121725_BE/CBE_min30min3RP.qs" \
##     --out results/rguides_only.csv

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[[hit + 1]]
}
ROOT <- Sys.getenv("SCREENFIT_DATA_ROOT",
                   "/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan")
CAND <- arg_value("--candidates", "../yeastedit/inst/extdata/rguide_names.txt")
FIT  <- arg_value("--fit", file.path(ROOT, "data/121725_BE/CBE_min30min3RP.qs"))
OUT  <- arg_value("--out", "results/rguides_only.csv")
EXPECT <- arg_value("--expect", "")   # optional: a shipped whitelist to assert against

read_qs_any <- function(p) tryCatch(qs2::qs_read(p), error = function(e) qs::qread(p))

if (!file.exists(CAND)) stop("candidate rguide names not found: ", CAND, call. = FALSE)
if (!file.exists(FIT))  stop("fit not found: ", FIT, call. = FALSE)

cand <- readLines(CAND)
cand <- unique(cand[nzchar(cand)])

f <- read_qs_any(FIT)
if (is.list(f) && !is.data.frame(f)) f <- f[[1]]
f <- as.data.table(f)
gcol <- intersect(c("guide", "gRNA"), names(f))[1]
if (is.na(gcol)) stop("fit has no guide/gRNA column", call. = FALSE)
if (!"estimate" %in% names(f)) stop("fit has no estimate column", call. = FALSE)

scored <- unique(as.character(f[[gcol]][!is.na(f$estimate)]))
keep   <- sort(intersect(cand, scored))

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
fwrite(data.table(guide = keep), OUT)

message(sprintf("candidate rguides   : %d", length(cand)))
message(sprintf("with an estimate    : %d", length(keep)))
message(sprintf("dropped (no fit)    : %d", length(setdiff(cand, keep))))
message("wrote ", OUT)

if (nzchar(EXPECT) && file.exists(EXPECT)) {
  ref <- fread(EXPECT)$guide
  ok  <- setequal(keep, ref)
  message(sprintf("\nvs shipped whitelist (%d): %s", length(ref),
                  if (ok) "IDENTICAL SET" else "DIFFERS"))
  if (!ok) {
    message("  only in derived: ", length(setdiff(keep, ref)))
    message("  only in shipped: ", length(setdiff(ref, keep)))
    quit(status = 1)
  }
}
