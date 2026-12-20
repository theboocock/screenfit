# screenfit

The CBE count model: robust Poisson with HC3 sandwich standard errors, anchored to
the non-targeting control guides. Every `estimate` and `std.error` the paper reports
comes out of this, and the Makefile is the command that produced the shipped
callset.

## Run

```sh
make screen_121725     # first CBE screen
make screen_042326     # second CBE screen
make glu               # the GLUafterGAL condition arm
make meta              # inverse-variance meta of the two CBE screens
make all               # all four, in order
make verify            # byte-compare the two CBE refits against the shipped files
```

Other targets — tally-to-longdata, the rguide whitelist, the RP fit, the
guide-depletion screen — are listed in the Makefile header.

Set `DATA_ROOT` to point at the pipeline repo elsewhere, and `NTHREADS` (default
16). Nothing is written outside `results/`.

A CBE screen is 353,268 guides in 177 chunks and takes well under an hour at the
default thread count.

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
  and becomes `%/gen` downstream.
- `off` is the log size factor for the sample that row came from — see below.
- `HC3` is the heteroskedasticity-consistent sandwich with the `(1 - h_j)^2`
  leverage correction. It does the work a dispersion parameter would do in a
  quasi-Poisson fit, and absorbs the non-independence of barcodes within a guide.
  It is plain HC3, **not** clustered by barcode.
- `dispersion` is reported as Pearson chi-square over residual df, but nothing
  downstream uses it for inference.

## The offset

The paper's callset is named after `offset_method = rguides_only`.

Normalising on total counts fails in a saturation screen: a large fraction of the
library is genuinely dropping out, so the total shrinks for a real biological
reason and dividing by it cancels part of the signal, worsening with each
timepoint. The size factor is built from the non-targeting controls instead —
**sum the counts of the 980 rguides within each sample, take the log, use it as the
Poisson offset.** The rguides target nothing, so their summed abundance tracks
library size and sequencing depth and nothing else.

`RGUIDES` defaults to the pipeline repository's copy of the whitelist,
`$(DATA_ROOT)/results/01_preprocessing/rguides_only.csv`. To build it here instead:

```sh
make rguides FROM_RESULTS=1      # writes results/rguides_only.csv, and uses it
```

`scripts/rguides.R` takes the candidate names from
`../yeastedit/inst/extdata/rguide_names.txt` and the RP fit, so building it needs
the `yeastedit` checkout beside this one. `make verify` prints the control count it
resolved before anything else runs.

The rguides and the randomers are **different control sets**; `randomers_only` is a
distinct offset method and is not what the paper uses.

`scripts/size_factors.R` always builds `current_filtered_total`, and builds one
further method per whitelist it is given. The Makefile passes `--rguides` only, so
the shipped size-factor tables carry exactly two methods, `current_filtered_total`
and `rguides_only`, and `refit.R` is invoked with `--offset-method rguides_only`.
Pass that flag explicitly: its built-in default names a method nothing produces, so
an invocation without it stops at the membership check.

## The GLU arm

`GLUafterGAL` is the only `081626_BE` condition the paper uses. The August
experiment has five arms (gal, galFlu, glu, gluFlu, gluRec); `make glu` builds only
the glucose one.

**It is already rguide-normalised, on its own samples.** The long table ships with
an `off` column, and `exp(off)` equals the sum of the same 980 controls computed
within this arm's four samples, to the integer — so there is no size-factor step
here, and the arm uses the same normalisation as the screens it is compared against.

**It takes a different code path.** `CBE_GLUafterGAL_long.qs` is one flat
data.table of 26,983,136 rows by 6 columns rather than a list of per-guide tables,
so `scripts/refit.R` cannot read it; `scripts/glu_fit.R` handles it.

**Its t0 is a galactose sample.** `Amp39_S1` at t=0 is `CBE_48gal`, the same
physical sample that sits at t=48 in the GALonly arm, so the baseline already
contains 48 h of editing and depletion. That is a property of the experiment,
preserved by using the shipped table. The restricted-window comparison puts the
cost at 2.11x median SE inflation, 3,805 hits down to 121.

It reproduces the shipped fit to 1e-10 on estimates; standard errors differ by
about 1e-4 relative (median 7e-7), most likely a `fixest` GLM-leverage version
difference. Immaterial to any reported number but not bit-identical, which is why
`make verify` compares this arm numerically rather than by bytes.

Not reproduced here, and not needed by the paper: the `Geff` and `top.share`
barcode-diversity columns, whose defining code is in no repository, and the other
four `081626_BE` arms, for which no modelling script exists.

## The meta

`scripts/meta.R` is a fixed-effect inverse-variance combination of the two CBE
screens, vendored from the pipeline repository's `R/load_experimental_data.R` with
the arithmetic unchanged:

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

A guide observed in only one screen keeps **that screen's** `statistic` and
`p.value`, not the meta's. A one-study inverse-variance meta is algebraically the
same z, but the recomputed value differs in the last digits and the original loader
passed the study value through.

Dropped relative to the pipeline loader: the `good_guide` join from
`guide_depletion`, and the `is_rguide` flag. Both are annotation rather than model.

## Layout

    Makefile                 the commands
    config/screens.tsv       the three runs and their inputs
    config/screens_meta.tsv  which screens enter the meta
    scripts/longdata.R       tally -> longdata, where the min30min3 filters live
    scripts/rguides.R        the 980-control whitelist the offsets are built on
    scripts/rp_fit.R         RP fit: depletion screen and CBE_min30min3RP
    scripts/size_factors.R   offsets (copied, root parameterised)
    scripts/refit.R          fepois + HC3 per guide (copied, root parameterised)
    scripts/glu_fit.R        the GLU arm
    scripts/verify_glu.R     that arm compared numerically to the shipped fit
    scripts/meta.R           inverse-variance meta (vendored, standalone)
    data/frozen/             guide universe extracted from the Twist order
    results/<run>/           size factors and refits, one directory per run

`size_factors.R` and `refit.R` are copies of the pipeline scripts with the
hardcoded `PROJ_DIR` replaced by `SCREENFIT_DATA_ROOT`, plus `mc.preschedule = TRUE`
in `refit.R` where the original forked once per guide. No statistical code was
changed, which is what `make verify` proves.
