## Tally -> longdata: the input every refit reads.
##
## Takes screenprep's merged `<experiment>.tally.qs` (wide: gRNA, barcode, one UMI
## column per sample) and writes `<experiment>_longdata.qs`: a list with one long
## table per guide -- gRNA, barcode, name (sample), value (UMIs), t, off.
##
## This is the "min30min3" in the shipped fit's name, and it lives here rather than
## in screenprep because it decides WHICH guides are fit:
##   - a guide needs >= 30 UMIs summed over all its barcodes and samples   (--min-guide)
##   - a barcode needs >= 3 UMIs summed over samples                         (--min-barcode)
##   - a guide needs >= 2 barcodes surviving that
##
## Lifted from 2025_jan/analysis/01_preprocessing/{121725_BE/121825,042326_BE/042326}
## _modeling.R (makeLongData + formatAndFilterforMixedModel_fast2). The logic is kept
## exactly, including two things that look odd:
##
##   * --max-barcode-umis 2^30 drops barcodes at or above it; at 2^30 that is nothing,
##     but it is what was run, so the filter stays and is parameterised.
##
##   * The two screens ran DIFFERENT versions of the filter function. 121725's script
##     defined it once; 042326's defined it twice and the second won. They differ in
##     one place: whether the `off` column (log total UMIs per sample) is computed
##     before or after the >= 2-barcode filter. --off-before-barcode-filter reproduces
##     121725. Nothing downstream fits with this `off` -- scripts/refit.R replaces it
##     with the rguide offsets from size_factors.R -- but the file is what is verified,
##     so both behaviours are kept.
##
## THE GLUCOSE ARM (081626, GLUafterGAL) goes through the same filters with three
## differences, all reproduced by flags and verified identical to the shipped
## CBE_GLUafterGAL_long.qs (26,983,136 rows, offsets to the last digit):
##   --count-table   it starts from CBE.filtered.umiCountTable.qs, the batch's table
##                   after a barcode-promiscuity filter (min.share 0.51, recorded in
##                   that file's attributes; the code that applied it is not in any
##                   repo). It is a plain table, not a tally list with $UMIs.
##   --samples       4 of the batch's 14 samples, in order, Amp39_S1 (CBE_48gal) as t0
##   --offset-guides `off` = log of the summed counts of these guides only (the 980
##                   rguides), not of all guides
##   --flat          written as one data.table, not split per guide; glu_fit.R reads that
##
## Usage:
##   Rscript --vanilla scripts/longdata.R --tally T.tally.qs --out X_longdata.qs \
##     [--times 0,24,48,72,96] [--min-guide 30] [--min-barcode 3] \
##     [--max-barcode-umis 1073741824] [--off-before-barcode-filter]
##   Rscript --vanilla scripts/longdata.R --count-table T.qs --out X_long.qs \
##     --samples A,B,C,D --times 0,48,72,96 --offset-guides rguides_only.csv --flat

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[[hit + 1]]
}
has_flag <- function(flag) flag %in% args

TALLY <- arg_value("--tally")
CTAB  <- arg_value("--count-table")
OUT   <- arg_value("--out")
if (is.null(OUT) || (is.null(TALLY) == is.null(CTAB)))
  stop("--out and exactly one of --tally / --count-table are required")
samples_arg  <- arg_value("--samples")
offset_guides <- arg_value("--offset-guides")
flat         <- has_flag("--flat")
times        <- as.numeric(strsplit(arg_value("--times", "0,24,48,72,96"), ",")[[1]])
min_guide    <- as.numeric(arg_value("--min-guide", "30"))
min_barcode  <- as.numeric(arg_value("--min-barcode", "3"))
max_bc_umis  <- as.numeric(arg_value("--max-barcode-umis", as.character(2^30)))
off_early    <- has_flag("--off-before-barcode-filter")
nthreads     <- as.integer(arg_value("--nthreads", "8"))

suppressPackageStartupMessages(library(data.table))

read_qs_any <- function(p) tryCatch(qs2::qs_read(p, nthreads = nthreads),
                                    error = function(e) qs::qread(p, nthreads = nthreads))
if (!is.null(TALLY)) {
  message("Reading tally: ", TALLY)
  umi <- read_qs_any(TALLY)$UMIs
  invisible(gc())   # the rest of the tally list (reads, barcodes) is garbage now
} else {
  message("Reading count table: ", CTAB)
  umi <- read_qs_any(CTAB)
}

## Sample columns are everything after gRNA and barcode, in tally order, and take
## the times in that order -- as the original did with colnames(...)[-c(1,2)] --
## unless --samples picks a subset, in which case that order.
sample_cols <- if (is.null(samples_arg)) colnames(umi)[-c(1, 2)] else
  strsplit(samples_arg, ",")[[1]]
missing_s <- setdiff(sample_cols, colnames(umi))
if (length(missing_s)) stop("samples not in the table: ", paste(missing_s, collapse = ", "))
if (length(sample_cols) != length(times))
  stop(sprintf("%d sample columns (%s) but %d --times",
               length(sample_cols), paste(sample_cols, collapse = ", "), length(times)))
t <- setNames(times, sample_cols)
message("Samples -> t: ", paste(sprintf("%s=%g", names(t), t), collapse = ", "))

## Keep only the id columns and the samples in use, before anything is copied. Nothing
## below reads another column, so the output is unchanged; but the GLU arm uses 4 of
## the 081626 table's 14 samples, and copying all 14 twice (as.data.frame, then the
## row subset) took that step past 100 GB.
## In place: setDT and := NULL copy nothing.
setDT(umi)
drop_cols <- setdiff(colnames(umi), c(colnames(umi)[1:2], sample_cols))
if (length(drop_cols)) umi[, (drop_cols) := NULL]
gc()

## makeLongData: drop barcodes at or above max_bc_umis total UMIs.
tot <- umi[, rowSums(.SD, na.rm = TRUE), .SDcols = names(t)]
message("# barcodes >= ", max_bc_umis, ": ", sum(tot > max_bc_umis))
## Rows that are zero in every sample in use are dropped here too: their pair total is
## 0, so the min_barcode filter below would drop them anyway, and they add nothing to
## any guide total. Done before the melt, which would otherwise make len(samples)
## copies of them. Output unchanged; only valid while min_barcode > 0.
keep <- tot < max_bc_umis
if (min_barcode > 0) keep <- keep & tot > 0
DT <- umi[which(keep)]
rm(umi, tot, keep); gc()

## formatAndFilterforMixedModel_fast2
id1 <- names(DT)[1]
id2 <- names(DT)[2]
long <- melt(DT[, c(id1, id2, sample_cols), with = FALSE],
             id.vars = c(id1, id2), variable.name = "name", value.name = "value")

keep_id1 <- long[, .(tot = sum(value, na.rm = TRUE)), by = id1][tot >= min_guide, get(id1)]
long <- long[get(id1) %in% keep_id1]

keep_pairs <- long[, .(tot = sum(value, na.rm = TRUE)), by = c(id1, id2)][tot >= min_barcode]
setkeyv(long, c(id1, id2))
setkeyv(keep_pairs, c(id1, id2))
long <- long[keep_pairs, nomatch = 0L]

off_ids <- if (is.null(offset_guides)) NULL else fread(offset_guides)$guide
if (!is.null(off_ids)) message("Offsets from ", length(off_ids), " guides in ", offset_guides)
compute_off <- function(long) {
  if (!is.null(off_ids)) long <- long[get(id1) %in% off_ids]
  off_dt <- long[, .(lib = sum(value, na.rm = TRUE)), by = name]
  off <- setNames(off_dt$lib, off_dt$name)[sample_cols]
  off <- log(off)
  off[!is.finite(off)] <- NA_real_
  off
}
multi_barcode <- function(long) {
  keep <- long[, uniqueN(get(id2)), by = id1][V1 > 1, get(id1)]
  long[get(id1) %in% keep]
}

if (off_early) {                       # 121725's version
  off <- compute_off(long)
  long[, t := t[match(name, names(t))]]
  long[, off := off[match(name, names(off))]]
  long <- multi_barcode(long)
} else {                               # 042326's version
  long <- multi_barcode(long)
  off <- compute_off(long)
  long[, t := t[match(name, names(t))]]
  long[, off := off[match(name, names(off))]]
}

## --flat reproduces the shipped GLU table's layout: sample-major row order (as
## melt() leaves it), no key, and without the `tot` column the keep_pairs join adds.
## Row order matters beyond tidiness: glu_fit.R fits each guide's rows in the order
## given, so a different order can move the last bits of a sum. The shipped file also
## carries attributes (t, off, keep, kept_id1, sig) recording these same parameters;
## they are not reproduced -- glu_fit.R reads none of them.
if (flat) {
  long[, tot := NULL]
  setorderv(long, c("name", id1, id2))
  setkey(long, NULL)
}
longdata <- if (flat) long else split(long, long[[id1]])
message(sprintf("%d guides, %d rows", uniqueN(long[[id1]]), nrow(long)))
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
qs::qsave(longdata, OUT)
message("Wrote ", OUT)
