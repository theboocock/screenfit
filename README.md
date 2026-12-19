# screenfit

The CBE count model: robust Poisson with HC3 sandwich standard errors, anchored
to the non-targeting control guides. Every `estimate` and `std.error` the paper
reports comes out of this.

Four runs, and a check:

```sh
make screen_121725     # first CBE screen
make screen_042326     # second CBE screen
make glu               # the GLUafterGAL condition arm
make meta              # inverse-variance meta of the two CBE screens
make all               # all four, in order
make verify            # byte-compare the two CBE refits against the shipped files
```

The Makefile carries more targets than these — the tally-to-longdata step, the
rguide whitelist, the RP fit, the guide-depletion screen — and its header lists
them all.

Override `DATA_ROOT` to point at the pipeline repo somewhere else, and `NTHREADS`
(default 16). Nothing is written outside `results/`.

**Runtime.** Each CBE screen takes about 8 hours (353,268 guides, 177 chunks).
The fitter calls `mclapply(..., mc.preschedule = FALSE)`, so it forks once per
guide. `make glu` does not inherit that and finishes in well under an hour. The
settings are kept exactly as the shipped numbers were produced; a measured
`preschedule = TRUE` run returned `identical()` results 22x faster, if anyone
later wants the option.

## The model

One fit per guide, over that guide's barcodes and timepoints:

```r
fm <- fixest::fepois(value ~ t, data = dt, offset = dt$off)
se <- sqrt(vcov(fm, vcov = "HC3")["t", "t"])
z  <- coef(fm)["t"] / se
p  <- 2 * pnorm(-abs(z))
```

- `value` is the barcode-level count, so a guide with 30 barcodes across 4
  timepoints is 120 rows and one slope.
- `t` is time, continuous. The coefficient on `t` is the per-unit log-fold change,
  and is what becomes `%/gen` downstream.
- `off` is the log size factor for the sample that row came from. This is the
  part worth understanding, below.
- `HC3` is the heteroskedasticity-consistent sandwich with the `(1 - h_j)^2`
  leverage correction. It is doing the work that a dispersion parameter would do
  in a quasi-Poisson fit, and it is also what absorbs the fact that barcodes of
  the same guide are not independent draws. Note it is plain HC3, **not** clustered
  by barcode.
- `dispersion` is reported as Pearson chi-square over residual df, but nothing
  downstream uses it for inference.

## How the rguide normalisation works

This is the `offset_method = rguides_only` that the paper's callset is named after.

A saturation screen is a hostile place to normalise on total counts. A large
fraction of the library is genuinely dropping out, so the total shrinks over time
for a real biological reason, and dividing by it partly cancels the very signal
you are measuring. Normalising to total counts makes every guide look less
depleted than it is, and makes the bias worse in the later timepoints.

So the size factor is built from the non-targeting controls instead. In
`scripts/size_factors.R`:

```r
build_neutral_total <- function(path, method_name) {
    keep <- fread(path)$guide
    sub  <- guide_counts[guide %in% keep,
                         .(offset_count = sum(count, na.rm = TRUE)), by = sample]
    out[, offset_log := log(offset_count)]
}
```

That is the whole idea: **sum the counts of the 980 rguides within each sample,
take the log, use it as the Poisson offset.** The rguides target nothing, so their
summed abundance tracks library size and sequencing depth and nothing else. Any
change in a targeting guide is then measured relative to a set of guides that
should not be moving.

The whitelist comes from `rguide_df` in the pipeline session, written out by
`shared/01_export_neutral_guides.R` to `results/01_preprocessing/rguides_only.csv`
(980 guides). Note that `rguide_df` and `randomer_guide_df` are **different control
sets** and the script writes them separately; `randomers_only` is a distinct offset
method and is not what the paper uses.

Six offset methods are computed into the same table so they can be compared:
`current_filtered_total`, `neutral_total` (rguides + randomers), `rguides_only`,
`randomers_only`, `synonymous_total`, `synonymous_total_nonessential`. The refit
then picks one with `--offset-method`.

## The provenance gap this fixes

The paper's callset is `CBE_robust_poisson_rguides_only_refits.csv`. The committed
driver that was supposed to produce it,
`analysis/01_preprocessing/robust_poisson_refit/cbe/01_run_refit.sh`, runs four
offset methods and **`rguides_only` is not one of them**. It also never passes
`--rguides` to the size-factor script, so the `rguides_only` rows would not exist
in the table even if the refit asked for them. On top of that it invokes
`abe_count_normalization_diagnostics.R`, which was renamed in commit `f5b9608` and
no longer exists, so the driver dies on its first step as shipped.

The shipped size-factor tables do contain `rguides_only` and `randomers_only` rows,
so the real command was typed by hand and never committed. This Makefile is that
command, written down.

## The GLU arm

`GLUafterGAL` is the only `081626_BE` condition the paper uses. The August
experiment has five arms (gal, galFlu, glu, gluFlu, gluRec); `make glu` builds
only the glucose one, which is self-contained.

**It is already rguide-normalised, on its own samples.** The long table ships with
an `off` column, and `exp(off)` equals the sum of the same 980 non-targeting
controls computed within this arm's own four samples, to the integer:

| sample | t | exp(off) | rguide sum |
|---|---|---|---|
| Amp39_S1 | 0 | 165714 | 165714 |
| Amp45_S6 | 48 | 161413 | 161413 |
| Amp47_S7 | 72 | 161340 | 161340 |
| Amp50_S10 | 96 | 431254 | 431254 |

So there is no size-factor step for this arm, and re-deriving one would only risk
disagreeing with what is baked in. It also means the arm uses the same
normalisation as the two CBE screens it gets compared against.

**It takes a different code path** for a mechanical reason:
`CBE_GLUafterGAL_long.qs` is one flat data.table of 26,983,136 rows by 6 columns,
not a list of per-guide tables, so `scripts/refit.R` cannot read it.
`scripts/glu_fit.R` handles it.

**The t0 is a galactose sample.** `Amp39_S1` at t=0 is `CBE_48gal`, the same
physical sample that sits at t=48 in the GALonly arm, so the baseline already
contains 48 h of editing and 48 h of depletion. That is a property of the
experiment and is preserved exactly by using the shipped table. The restricted-
window comparison puts the cost at 2.11x median SE inflation, 3,805 hits down
to 121.

**How closely it reproduces the shipped fit.** Estimates to 1e-10. Standard errors
differ systematically by about 1e-4 relative (median 7e-7). `vcov(fm, "HC3")`,
`broom::tidy(vcov = "HC3")` and `ssc(adj = FALSE)` all give the same value here, so
it is not the call path; the most likely cause is a `fixest` version difference in
GLM leverage (0.13.2 installed). Immaterial to any reported number, but not
bit-identical, which is why `make verify` compares this arm numerically.

**Out of scope, confirmed 2026-10-21.** Two things here are not reproducible and
do not need to be, because nothing in this paper reads them:

- `Geff` and `top.share`, barcode-diversity columns whose defining code exists
  nowhere in the repo. Both are among the columns
  `ms_final5/freeze/09_glucose_arm.R` independently lists as never read.
- The other four `081626_BE` condition arms (gal, galFlu, gluFlu, gluRec). No
  modelling script for that run exists: 20 scripts read its five condition fits
  and zero write them. Only GLUafterGAL reaches the manuscript, and it is
  reproduced above.

Recording this so it is not re-opened as a gap. It is a scope boundary, not a
defect. Anyone wanting those arms for a different paper starts by finding or
rewriting the `081626_BE` modelling script.

## The meta

`scripts/meta.R` is a fixed-effect inverse-variance combination of the two CBE
screens, vendored from `R/load_experimental_data.R` with the arithmetic unchanged:

```
w         = 1 / se^2
estimate  = sum(w * b) / sum(w)
std.error = sqrt(1 / sum(w))
statistic = estimate / std.error
p.value   = 2 * pnorm(-|statistic|)
FDR       = BH(p.value)
```

plus Cochran's Q, I-squared and a heterogeneity p. Guides are filtered to the
357,350 names on the Twist order before combining.

One rule is easy to miss: a guide observed in only one screen keeps **that screen's**
`statistic` and `p.value` rather than the meta's. A one-study inverse-variance meta
is algebraically the same z, but the recomputed version differs in the last digits,
and the original loader chose to pass the study value through.

What is dropped relative to the pipeline loader: the `good_guide` join from
`guide_depletion` and the `is_rguide` flag. Both are annotation, not model, and
both need the package session.

## Layout

    Makefile              the commands
    config/screens.tsv    the three runs and their inputs
    config/screens_meta.tsv  which screens enter the meta
    scripts/longdata.R       tally -> longdata, where the min30min3 filters live
    scripts/rguides.R        the 980-control whitelist the offsets are built on
    scripts/rp_fit.R         Josh's RP fit: depletion screen and CBE_min30min3RP
    scripts/size_factors.R   offsets, six methods (copied, root parameterised)
    scripts/refit.R          fepois + HC3 per guide (copied, root parameterised)
    scripts/glu_fit.R        the GLU arm, which takes a different path (above)
    scripts/verify_glu.R     that arm compared numerically to the shipped fit
    scripts/meta.R           inverse-variance meta (vendored, standalone)
    data/frozen/             guide universe extracted from the Twist order
    results/<run>/           size factors and refits, one directory per run

`scripts/size_factors.R` and `scripts/refit.R` are copies of the pipeline scripts
with one change each: the hardcoded `PROJ_DIR` now reads `SCREENFIT_DATA_ROOT` from
the environment. No statistical code was touched, which is what `make verify` is
there to prove.
