## ABE count-normalization sensitivity diagnostics.
##
## Uses the modeled ABE longdata table, not raw FASTQ/tallies, to compare the
## current filtered total-count offsets against robust alternative size factors.
##
## Example:
##   Rscript --vanilla analysis/01_preprocessing/abe_count_normalization_diagnostics.R \
##     --max-guides 5000 --nthreads 4

PROJ_DIR <- Sys.getenv('SCREENFIT_DATA_ROOT', '/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan')

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
    hit <- match(flag, args)
    if (is.na(hit) || hit == length(args)) return(default)
    args[[hit + 1]]
}
has_flag <- function(flag) flag %in% args

if (has_flag('--help') || has_flag('-h')) {
    cat(
        'Usage:\n',
        '  Rscript --vanilla analysis/01_preprocessing/abe_count_normalization_diagnostics.R [options]\n\n',
        'Options:\n',
        '  --longdata P       ABE longdata qs path [default: data/121725_BE/ABE_longdata.qs]\n',
        '  --fit P            Existing fit qs path; only for the offset-comparison diagnostic, skipped without it\n',
        '  --result-dir P     Output directory [default: results/01_preprocessing/121725_BE]\n',
        '  --max-guides N     Sampled guides to refit; use Inf for all [default: 5000]\n',
        '  --nthreads N       Forked parallel workers for refits [default: 1]\n',
        '  --chunk-size N     Guides per refit chunk written to disk [default: 500]\n',
        '  --force-cache      Rebuild compact guide/sample count cache\n',
        '  --tag TAG          Optional output suffix\n',
        '  --seed N           Random seed [default: 1]\n',
        '  --self-test        Run a small synthetic-data test and exit\n',
        '  --help             Show this message\n',
        sep = ''
    )
    quit(save = 'no', status = 0)
}

suppressPackageStartupMessages({
    library(data.table)
    library(qs)
    library(qs2)
    library(pbapply)
    library(fixest)
    library(broom)
    library(dplyr)
})
fixest::setFixest_nthreads(1)
data.table::setDTthreads(1)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

normalize_project_path <- function(path) {
    if (grepl('^/', path)) path else file.path(PROJ_DIR, path)
}

read_qs_any <- function(path) {
    tryCatch(
        qs2::qs_read(path),
        error = function(e) qs::qread(path)
    )
}

longdata_path <- normalize_project_path(arg_value('--longdata', 'data/121725_BE/ABE_longdata.qs'))
## --fit only selects guides for the offset-comparison diagnostic below (refits.csv,
## summary.csv), which the screen's refit does not read. Without it the script stops
## after the size-factor table, which is what the build runs (2026-11-17).
fit_arg <- arg_value('--fit', '')
fit_path <- if (nzchar(fit_arg)) normalize_project_path(fit_arg) else ''
result_dir <- normalize_project_path(arg_value('--result-dir', 'results/01_preprocessing/121725_BE'))
max_guides_arg <- arg_value('--max-guides', '5000')
max_guides <- if (tolower(max_guides_arg) == 'inf') Inf else as.integer(max_guides_arg)
nthreads <- as.integer(arg_value('--nthreads', '1'))
chunk_size <- as.integer(arg_value('--chunk-size', '500'))
force_cache <- has_flag('--force-cache')
tag <- arg_value('--tag', '')
tag_suffix <- if (nzchar(tag)) paste0('_', gsub('[^A-Za-z0-9_.-]+', '_', tag)) else ''
prefix <- arg_value('--prefix', 'ABE')
neutral_path        <- arg_value('--neutral', '')
rguides_path        <- arg_value('--rguides', '')
randomers_path      <- arg_value('--randomers', '')
synonymous_path     <- arg_value('--synonymous', '')
synonymous_ne_path  <- arg_value('--synonymous-nonessential', '')
set.seed(as.integer(arg_value('--seed', '1')))
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

geom_mean_pos <- function(x) {
    if (any(!is.finite(x)) || any(x <= 0)) return(NA_real_)
    exp(mean(log(x)))
}

fit_one_offset <- function(dlong, offset_name, offsets) {
    dt <- as.data.table(dlong)
    id_col <- names(dt)[1]
    guide_id <- as.character(dt[[id_col]][1])
    dt[, off_alt := offsets[as.character(name)]]
    dt <- dt[is.finite(off_alt)]
    nbarcodes <- uniqueN(dt$barcode)
    totalCounts <- sum(dt$value, na.rm = TRUE)
    df_resid <- nrow(dt) - 2L

    tryCatch({
        fm <- fixest::fepois(value ~ t, data = dt, offset = dt$off_alt)
        cf <- coef(fm)
        if (!'t' %in% names(cf)) stop('missing t coefficient')
        v_hc3   <- vcov(fm, vcov = 'HC3')
        beta    <- unname(cf['t'])
        se      <- sqrt(v_hc3['t', 't'])
        z       <- beta / se
        pv      <- 2 * pnorm(-abs(z))
        phi_hat <- sum(residuals(fm, type = 'pearson')^2) / (nobs(fm) - length(cf))
        data.table(
            guide = guide_id,
            offset_method = offset_name,
            estimate = beta,
            std.error = se,
            statistic = z,
            p.value = pv,
            dispersion = phi_hat,
            nbarcodes = nbarcodes,
            totalCounts = totalCounts,
            df_resid = df_resid
        )
    }, error = function(e) {
        data.table(
            guide = guide_id,
            offset_method = offset_name,
            estimate = NA_real_,
            std.error = NA_real_,
            statistic = NA_real_,
            p.value = NA_real_,
            dispersion = NA_real_,
            nbarcodes = nbarcodes,
            totalCounts = totalCounts,
            df_resid = NA_integer_,
            error = conditionMessage(e)
        )
    })
}

fit_all_offsets <- function(dlong, offset_table) {
    rbindlist(lapply(unique(offset_table$offset_method), function(method) {
        offsets <- offset_table[offset_method == method]
        offsets <- setNames(offsets$offset_log, offsets$sample)
        fit_one_offset(dlong, method, offsets)
    }), fill = TRUE)
}

if (has_flag('--self-test')) {
    samples <- paste0('s', 1:4)
    times <- c(0, 48, 96, 120)
    make_guide <- function(g) {
        out <- CJ(gRNA = g, barcode = paste0('bc', 1:8), name = samples)
        out[, t := times[match(name, samples)]]
        out[, off := log(c(1e6, 2e5, 2e5, 2e5)[match(name, samples)])]
        out[, value := rpois(.N, exp(log(50) - 0.003 * t + off - log(1e6)))]
        out
    }
    toy <- lapply(paste0('g', 1:10), make_guide)
    current <- unique(toy[[1]][, .(sample = name, t, offset_log = off)])
    current[, offset_method := 'current_filtered_total']
    print(fit_all_offsets(toy[[1]], current))
    quit(save = 'no', status = 0)
}

message('Loading longdata: ', longdata_path)
longdata <- read_qs_any(longdata_path)
if (!length(longdata)) stop('No longdata rows loaded: ', longdata_path)

first_dt <- as.data.table(longdata[[1]])
id_col <- names(first_dt)[1]
sample_info <- unique(first_dt[, .(sample = as.character(name), t, current_offset = off)])
setorder(sample_info, t)
sample_names <- sample_info$sample
n_samples <- length(sample_names)

cache_path <- file.path(result_dir, paste0(prefix, '_count_normalization_count_cache.qs'))
legacy_cache_path <- file.path(result_dir, paste0(prefix, '_count_normalization_count_cache', tag_suffix, '.qs'))
if (!file.exists(cache_path) && file.exists(legacy_cache_path)) {
    file.copy(legacy_cache_path, cache_path)
}
if (!force_cache && file.exists(cache_path)) {
    message('Loading count cache: ', cache_path)
    cache <- read_qs_any(cache_path)
} else {
    message('Binding longdata once for vectorized cache construction.')
    long_dt <- rbindlist(longdata, fill = FALSE, use.names = TRUE)
    setnames(long_dt, id_col, 'guide')
    long_dt[, `:=`(
        guide = as.character(guide),
        barcode = as.character(barcode),
        sample = as.character(name)
    )]

    message('Computing guide/sample totals.')
    guide_counts <- long_dt[, .(count = sum(value, na.rm = TRUE)), by = .(guide, sample)]

    rm(long_dt)
    gc()

    cache <- list(
        guide_counts = guide_counts,
        sample_info = sample_info
    )
    qs2::qs_save(cache, cache_path)
}

guide_counts <- as.data.table(cache$guide_counts)
sample_info <- as.data.table(cache$sample_info)

current_offsets <- sample_info[, .(
    sample,
    t,
    offset_method = 'current_filtered_total',
    offset_log = current_offset,
    offset_count = exp(current_offset)
)]

build_neutral_total <- function(path, method_name) {
    if (!nzchar(path)) return(NULL)
    if (!file.exists(path)) stop('Neutral guide list not found: ', path)
    keep <- fread(path)$guide
    sub <- guide_counts[guide %in% keep, .(offset_count = sum(count, na.rm = TRUE)), by = sample]
    out <- sub[sample_info[, .(sample, t)], on = 'sample']
    out[, `:=`(offset_method = method_name, offset_log = log(offset_count))]
    out[, names(current_offsets), with = FALSE]
}

neutral_offsets       <- build_neutral_total(neutral_path,       'neutral_total')
rguides_offsets       <- build_neutral_total(rguides_path,       'rguides_only')
randomers_offsets     <- build_neutral_total(randomers_path,     'randomers_only')
synonymous_offsets    <- build_neutral_total(synonymous_path,    'synonymous_total')
synonymous_ne_offsets <- build_neutral_total(synonymous_ne_path, 'synonymous_total_nonessential')

offset_table <- rbindlist(c(list(current_offsets),
    if (!is.null(neutral_offsets))       list(neutral_offsets),
    if (!is.null(rguides_offsets))       list(rguides_offsets),
    if (!is.null(randomers_offsets))     list(randomers_offsets),
    if (!is.null(synonymous_offsets))    list(synonymous_offsets),
    if (!is.null(synonymous_ne_offsets)) list(synonymous_ne_offsets)),
    use.names = TRUE)
offset_table[, relative_to_t0 := offset_count / offset_count[t == min(t)], by = offset_method]
offset_table[, relative_to_min := offset_count / min(offset_count, na.rm = TRUE), by = offset_method]
setorder(offset_table, offset_method, t)

offset_csv <- file.path(result_dir, paste0(prefix, '_count_normalization_size_factors', tag_suffix, '.csv'))
fwrite(offset_table, offset_csv)
message('Wrote ', offset_csv)
print(offset_table)

if (!nzchar(fit_path)) {
    message('No --fit: offset-comparison diagnostic skipped.')
    quit(save = 'no', status = 0)
}

fit_existing <- as.data.table(read_qs_any(fit_path)[[1]])
names(fit_existing)[names(fit_existing) %in% c('gRNA', 'guide')] <- 'guide'
fit_guides <- fit_existing$guide
if (is.finite(max_guides) && length(fit_guides) > max_guides) {
    fit_guides <- sample(fit_guides, max_guides)
}

guide_index <- vapply(longdata, function(x) as.character(x[[id_col]][1]), character(1))
selected_longdata <- longdata[match(fit_guides, guide_index)]
selected_longdata <- selected_longdata[!vapply(selected_longdata, is.null, logical(1))]
message('Refitting ', length(selected_longdata), ' guides across ', uniqueN(offset_table$offset_method),
        ' offset methods in chunks of ', chunk_size, '.')

refit_csv <- file.path(result_dir, paste0(prefix, '_count_normalization_refits', tag_suffix, '.csv'))
if (file.exists(refit_csv)) file.remove(refit_csv)

chunks <- split(seq_along(selected_longdata), ceiling(seq_along(selected_longdata) / chunk_size))
for (chunk_id in seq_along(chunks)) {
    idx <- chunks[[chunk_id]]
    message('Refit chunk ', chunk_id, '/', length(chunks), ': ', length(idx), ' guides')
    chunk_longdata <- selected_longdata[idx]
    if (.Platform$OS.type == 'unix' && nthreads > 1) {
        chunk_refits <- rbindlist(
            parallel::mclapply(
                chunk_longdata,
                fit_all_offsets,
                offset_table = offset_table,
                mc.cores = nthreads,
                mc.preschedule = FALSE
            ),
            fill = TRUE
        )
    } else {
        chunk_refits <- rbindlist(lapply(chunk_longdata, fit_all_offsets, offset_table = offset_table),
                                  fill = TRUE)
    }
    fwrite(chunk_refits, refit_csv, append = file.exists(refit_csv))
    rm(chunk_refits, chunk_longdata)
    gc()
}

refits <- fread(refit_csv)
refits[, FDR := p.adjust(p.value, method = 'fdr'), by = offset_method]

fwrite(refits, refit_csv)
message('Wrote ', refit_csv)

current_ref <- refits[offset_method == 'current_filtered_total',
                      .(guide, estimate_current = estimate, se_current = std.error, p_current = p.value)]
comparison <- merge(refits, current_ref, by = 'guide', all.x = TRUE)
summary_dt <- comparison[, .(
    n_guides = .N,
    n_fit = sum(!is.na(estimate)),
    FDR05 = sum(FDR < 0.05, na.rm = TRUE),
    neg_FDR05 = sum(FDR < 0.05 & estimate < 0, na.rm = TRUE),
    pos_FDR05 = sum(FDR < 0.05 & estimate > 0, na.rm = TRUE),
    median_estimate = median(estimate, na.rm = TRUE),
    median_se = median(std.error, na.rm = TRUE),
    median_dispersion = median(dispersion, na.rm = TRUE),
    cor_estimate_vs_current = cor(estimate, estimate_current, use = 'pairwise.complete.obs'),
    median_delta_estimate_vs_current = median(estimate - estimate_current, na.rm = TRUE),
    median_abs_delta_estimate_vs_current = median(abs(estimate - estimate_current), na.rm = TRUE),
    sign_agree_vs_current = mean(sign(estimate) == sign(estimate_current), na.rm = TRUE)
), by = offset_method][order(offset_method)]

summary_csv <- file.path(result_dir, paste0(prefix, '_count_normalization_summary', tag_suffix, '.csv'))
fwrite(summary_dt, summary_csv)
message('Wrote ', summary_csv)
print(summary_dt)
