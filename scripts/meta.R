#!/usr/bin/env Rscript
## Inverse-variance meta-analysis across CBE screens.
##
## Vendored from R/load_experimental_data.R in the pipeline repo:
##   standardize_screen_stats_dataset()      lines 100-145
##   compute_inverse_variance_screen_meta()  lines 147-204
##   load_inverse_meta_screen_stats()        lines 218-275
##
## The arithmetic is unchanged. What is dropped is the parts of the loader that
## need the package session: the guide_depletion join (good_guide) and the rguide
## flag, both of which are annotation rather than model. What is kept is every
## line that touches an estimate or a standard error.
##
## Fixed-effect inverse-variance, weights 1/se^2:
##   estimate  = sum(w * b) / sum(w)
##   std.error = sqrt(1 / sum(w))
##   statistic = estimate / std.error
##   p.value   = 2 * pnorm(-|statistic|)
## with Cochran's Q, I^2 and a heterogeneity p on top, and a singleton rule: a
## guide seen in only one screen keeps that screen's own statistic and p rather
## than the meta's, because a one-study meta z is just the study z and the
## rounding differs.
##
## Usage:
##   Rscript --vanilla scripts/meta.R \
##     --manifest config/screens_meta.tsv \
##     --guide-universe data/frozen/guide_universe.txt \
##     --out results/meta/CBE_screen_meta.csv

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[[hit + 1]]
}

MANIFEST <- arg_value("--manifest", "config/screens_meta.tsv")
UNIVERSE <- arg_value("--guide-universe", "data/frozen/guide_universe.txt")
OUT      <- arg_value("--out", "results/meta/CBE_screen_meta.csv")

sanitize_id <- function(x) {
  out <- gsub("[^A-Za-z0-9_]+", "_", x)
  out <- gsub("^_+|_+$", "", out)
  ifelse(grepl("^[0-9]", out), paste0("d", out), out)
}

## ---- 1. manifest -----------------------------------------------------------

man <- fread(MANIFEST)
stopifnot(all(c("dataset_id", "path") %in% names(man)))
if ("include" %in% names(man)) man <- man[is.na(include) | include %in% TRUE]
man[, dataset_id := sanitize_id(dataset_id)]
if (anyDuplicated(man$dataset_id)) stop("dataset ids are not unique after sanitization")

for (p in man$path) if (!file.exists(p)) stop("screen stats file does not exist: ", p)

## ---- 2. the designed library ----------------------------------------------
## Guides are filtered to the Twist order, exactly as standardize_screen_stats_dataset()
## does with twist_order$name. Anything not on the array is not a screen result.

universe <- fread(UNIVERSE, header = FALSE)$V1
message(sprintf("guide universe: %s designed guides", format(length(universe), big.mark = ",")))

## ---- 3. read and suffix each screen ---------------------------------------

BASE <- c("estimate", "std.error", "statistic", "p.value", "FDR",
          "nbarcodes", "totalCounts", "dispersion")

tabs <- lapply(seq_len(nrow(man)), function(i) {
  id <- man$dataset_id[[i]]
  d  <- as.data.table(readr::read_csv(man$path[[i]], show_col_types = FALSE))
  if (!"guide" %in% names(d) && "gRNA" %in% names(d)) setnames(d, "gRNA", "guide")
  missing <- setdiff(c("estimate", "std.error", "statistic", "p.value"), names(d))
  if (length(missing)) stop("dataset '", id, "' missing: ", paste(missing, collapse = ", "))
  d <- d[guide %in% universe]
  keep <- intersect(c("guide", BASE), names(d))
  d <- d[, ..keep]
  setnames(d, setdiff(names(d), "guide"), paste0(setdiff(names(d), "guide"), "_", id))
  message(sprintf("  %-16s %s guides", id, format(nrow(d), big.mark = ",")))
  d
})

df <- Reduce(function(x, y) merge(x, y, by = "guide", all = TRUE), tabs)

## ---- 4. the meta ------------------------------------------------------------

ids <- man$dataset_id
est_m  <- as.matrix(df[, paste0("estimate_",  ids), with = FALSE])
se_m   <- as.matrix(df[, paste0("std.error_", ids), with = FALSE])
stat_m <- as.matrix(df[, paste0("statistic_", ids), with = FALSE])
p_m    <- as.matrix(df[, paste0("p.value_",   ids), with = FALSE])

w <- 1 / (se_m ^ 2)
w[!is.finite(w) | se_m <= 0 | !is.finite(est_m)] <- 0

wsum <- rowSums(w, na.rm = TRUE)
estimate <- rowSums(w * est_m, na.rm = TRUE) / wsum
estimate[!is.finite(estimate) | wsum <= 0] <- NA_real_

std_error <- sqrt(1 / wsum)
std_error[!is.finite(std_error) | wsum <= 0] <- NA_real_

statistic <- estimate / std_error
statistic[!is.finite(statistic)] <- NA_real_

p_value <- 2 * pnorm(abs(statistic), lower.tail = FALSE)
p_value[!is.finite(p_value)] <- NA_real_

n_obs <- rowSums(w > 0, na.rm = TRUE)

## singleton rule: one screen contributing means the meta z IS that screen's z
for (j in seq_along(ids)) {
  only <- n_obs == 1 & w[, j] > 0
  statistic[only] <- stat_m[only, j]
  p_value[only]   <- p_m[only, j]
}

q  <- rowSums(w * sweep(est_m, 1, estimate, "-") ^ 2, na.rm = TRUE)
q[n_obs <= 1] <- NA_real_
p_het <- pchisq(q, df = pmax(n_obs - 1, 1), lower.tail = FALSE)
p_het[n_obs <= 1] <- NA_real_
i2 <- pmax(0, (q - (n_obs - 1)) / q)
i2[!is.finite(i2) | n_obs <= 1] <- NA_real_

df[, `:=`(
  estimate = estimate, std.error = std_error, statistic = statistic,
  p.value = p_value,
  FDR = p.adjust(p_value, method = "BH"),
  bonferroni = p.adjust(p_value, method = "bonferroni"),
  meta_weight_sum = wsum, n_datasets_observed = n_obs,
  meta_Q = q, meta_p_het = p_het, meta_i2 = i2,
  screen_meta_datasets = paste(ids, collapse = ";")
)]

df[, label_deleterious := !is.na(FDR) & FDR < 0.05 & !is.na(estimate) & estimate < 0]
df[, label_enriched    := !is.na(FDR) & FDR < 0.05 & !is.na(estimate) & estimate > 0]

## WRITE BOTH, AND NOT FOR CONVENIENCE. data.table::fwrite emits 15 significant
## digits and has no `digits` argument (1.18.4), so a double does not survive the
## round trip: 1/3 is written 0.333333333333333 and reads back 3.3e-16 away. That
## is large enough to be mistaken for a disagreement with the pipeline, and it was
## -- the entire 4.02e-16 gap first measured against cbe_df was this file format,
## not the arithmetic. The computation is bit-exact against
## compute_inverse_variance_screen_meta(). options(digits=17) does not help, since
## fwrite does not consult it, and write.csv does not round-trip either. qs2 does.
##
## So the .qs is the artifact to verify or compute against; the .csv is for reading.
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
fwrite(df, OUT)
qs2::qs_save(df, sub("\\.csv$", ".qs", OUT))

message(sprintf("\nmeta over %d screens: %s guides", length(ids),
                format(nrow(df), big.mark = ",")))
message(sprintf("  in both screens : %s", format(sum(n_obs == 2), big.mark = ",")))
message(sprintf("  FDR < 0.05 down : %s", format(sum(df$label_deleterious), big.mark = ",")))
message(sprintf("  FDR < 0.05 up   : %s", format(sum(df$label_enriched), big.mark = ",")))
message("wrote ", OUT)
