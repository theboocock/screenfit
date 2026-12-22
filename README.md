# screenfit

`screenfit` estimates how the abundance of each guide changes over time relative
to 980 non-targeting controls. It fits a Poisson regression to barcode counts
and reports the slope (`estimate`) and its HC3 robust standard error
(`std.error`) for each guide.

The Makefile reproduces the two cytosine base editor (CBE) screens, their
fixed-effect meta-analysis and the glucose arm of the August experiment.
Only the two CBE screens enter the meta-analysis.

## Reproduce the results

Start here if you have the pipeline data tree. The default build reads the
long-format count tables listed in [config/screens.tsv](config/screens.tsv),
the control list under `results/01_preprocessing/` and the original Twist
order. Set `DATA_ROOT` to the directory containing both `data/` and `results/`.

If you want the combined estimates or manuscript figures, the processed
tables are available on [Zenodo](https://doi.org/10.5281/zenodo.24613840).
The [manuscript README](https://github.com/theboocock/base_editor_ms_final5)
explains how to use them.

Run these commands from the screenfit checkout.

```sh
export DATA_ROOT=/path/to/pipeline
export NTHREADS=16  # default
make all
make verify
```

The fitted tables go under `results/`. Each CBE screen comprises 353,268 guides
processed in 177 chunks. A screen typically takes less than an hour with
16 threads.

To run individual steps, use the targets below in the order shown.

| Target | Output |
| --- | --- |
| `make screen_121725` | Guide estimates for the first CBE screen |
| `make screen_042326` | Guide estimates for the second CBE screen |
| `make glu` | Guide estimates for glucose after galactose (`GLUafterGAL`) |
| `make meta` | Combined estimates for the two CBE screens |

The Makefile header lists additional targets for converting tallies to long
format, selecting non-targeting controls, fitting the RP model and analysing
the guide-depletion screen.

### Verify the fits

`make check-inputs` checks for the control list and Twist order and prints
the control count (980 in the reference analysis). After the fits exist,
`make verify` reports their agreement with the pipeline reference files.
Read the comparison for each screen. A missing CBE fit is reported and skipped.

| Fit | Comparison |
| --- | --- |
| Both CBE screens | Byte-for-byte comparison of each refit with its reference file |
| `GLUafterGAL` | Numerical comparison of estimates and standard errors |

In the glucose refit, estimates agreed to within `1e-10`. Relative differences
in standard errors were approximately `1e-4` or smaller for most guides, with
a median of `7e-7`. Differences in how versions of `fixest` calculate leverage
for generalised linear models may explain this discrepancy.

## Guide-level model

Each row represents one barcode at one time point. For example, a guide with
30 barcodes measured at four time points contributes 120 observations to a
single regression. All barcodes for that guide share one intercept and one
slope.

```r
fm <- fixest::fepois(value ~ t, data = dt, offset = dt$off)
se <- sqrt(vcov(fm, vcov = "HC3")["t", "t"])
z  <- coef(fm)["t"] / se
p  <- 2 * pnorm(-abs(z))
```

`value` is the barcode count, `t` is continuous time and `off` is the log of
the sample size factor. The coefficient on `t` estimates the log fold change
in guide abundance per unit of time relative to the controls. Downstream
analyses convert this slope to a percentage change per generation.

The two-sided Wald test uses an HC3 sandwich standard error. HC3 adjusts for
heteroskedasticity by dividing each observation’s squared residual contribution
by `(1 - h_j)^2`, where `h_j` is its leverage. The calculation is unclustered
and does not account for correlation among repeated measurements of a barcode
or among barcodes within a guide.

The output also includes `dispersion`, calculated as the Pearson chi-squared
statistic divided by the residual degrees of freedom. It is a diagnostic and
does not enter the standard errors or hypothesis tests.

## Normalization

When many guides decline in abundance, the composition of the library changes
over time. Normalising to total counts can then make depletion appear weaker.
The analysis uses the 980 non-targeting guides (`rguides`) as a common
reference, assuming that their collective abundance provides a stable baseline.

For each sample, `scripts/size_factors.R` sums the counts of all 980 controls.
The natural log of this sum is the offset for every observation from that
sample. The paper uses `rguides_only`. The `randomers_only` method uses a
different set of controls.

### Control list

By default, `RGUIDES` points to
`$(DATA_ROOT)/results/01_preprocessing/rguides_only.csv`. To rebuild the list
locally, place the `yeastedit` checkout alongside `screenfit` and run

```sh
make rguides
```

`scripts/rguides.R` combines candidate names from
`../yeastedit/inst/extdata/rguide_names.txt` with the RP fit and writes
`results/rguides_only.csv`. This command uses the reference RP fit by default. To build from tallies and
use local inputs throughout, follow the ordered `screen` target in the
[build manifest](https://github.com/theboocock/base_editor_manifest/blob/master/Makefile).

### Running the scripts directly

`scripts/size_factors.R` always calculates `current_filtered_total` and adds
one method for each control list supplied. The Makefile passes only
`--rguides`, so the resulting tables contain `current_filtered_total` and
`rguides_only`.

**Pass `--offset-method rguides_only` when calling `scripts/refit.R` directly.**
Its default method is absent from these tables, so the script stops when it
checks the available methods.

## Glucose after galactose

The paper uses only the glucose arm (`glu`, labelled `GLUafterGAL`) of
`081626_BE`. The other four arms are `gal`, `galFlu`, `gluFlu` and `gluRec`.

### Baseline and interpretation

**Time zero in glucose follows 48 hours of editing in galactose.** The
baseline sample, `Amp39_S1` (`CBE_48gal`), is the same physical sample used
at 48 hours in `GALonly`. Guides depleted during those 48 hours therefore
start the glucose time course at reduced abundance.

In the restricted-window comparison, the median standard error increased
2.11-fold and the number of significant guides fell from 3,805 to 121.

### Input and fitting

`CBE_GLUafterGAL_long.qs` contains a single `data.table` with 26,983,136 rows
and six columns. Because `scripts/refit.R` expects a list of per-guide tables,
`make glu` uses `scripts/glu_fit.R` to fit the same model to this flat table.

The table already contains the offset. In each of the four samples,
`exp(off)` recovers the summed count of the same 980 non-targeting guides
to the nearest integer. No separate size-factor calculation is needed.

The refit omits the barcode-diversity columns `Geff` and `top.share` and the
other four August arms. The code for those columns and fits was unavailable.
The paper uses none of these outputs.

## Combining the two CBE screens

`scripts/meta.R` restricts the analysis to the 357,350 guide names on the
Twist order. For each guide measured in both screens, it combines the two
slopes (`b`) using inverse-variance weights calculated from their standard
errors (`se`).

```r
w         <- 1 / se^2
estimate  <- sum(w * b) / sum(w)
std.error <- sqrt(1 / sum(w))
statistic <- estimate / std.error
p.value   <- 2 * pnorm(-abs(statistic))
```

For guides measured in only one screen, the script retains that screen’s
test statistic and P value. Recalculating them from the inverse-variance
formula can change the last digits through floating-point rounding.

The script applies the Benjamini–Hochberg correction across guide P values
and reports the adjusted values as `FDR`. It also reports Cochran’s Q, I²
and the P value for heterogeneity between screens.

## Repository layout

| Path | Purpose |
| --- | --- |
| `Makefile` | Analysis and verification commands |
| `config/screens.tsv` | Inputs for the three runs |
| `config/screens_meta.tsv` | Screens included in the meta-analysis |
| `scripts/longdata.R` | Convert tallies to long format and apply the `min30min3` filters |
| `scripts/rp_fit.R` | Fit the depletion screen and `CBE_min30min3RP` |
| `scripts/rguides.R` | Build the non-targeting control list |
| `scripts/size_factors.R` | Calculate sample offsets |
| `scripts/refit.R` | Fit the guide-level Poisson models and calculate HC3 standard errors |
| `scripts/glu_fit.R` | Fit the glucose arm from the flat input table |
| `scripts/verify_glu.R` | Compare the glucose refit with the reference fit |
| `scripts/meta.R` | Combine the two CBE screens |
| `data/frozen/` | Guide names extracted from the Twist order |
| `results/<run>/` | Size factors and refitted results for each run, as applicable |

### Differences from the original pipeline

`size_factors.R` and `refit.R` read `SCREENFIT_DATA_ROOT` in place of the
hardcoded `PROJ_DIR`. In `refit.R`, `mc.preschedule = TRUE` distributes guides
across a fixed set of workers instead of starting a process for every guide.

`meta.R` uses the calculations from the pipeline’s
`R/load_experimental_data.R`. It omits two annotations, the `good_guide` join
from `guide_depletion` and the `is_rguide` flag. Neither enters the model.
