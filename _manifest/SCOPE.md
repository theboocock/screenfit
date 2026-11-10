# screenfit — scope

> **CORRECTION, 2026-11-10, read before the rest.** This document describes a tree
> that was planned and only partly built. It says `screenfit` "is a real package
> other trees link against" and inventories `R/`, `inst/scripts/` and `analysis/`.
> **None of that exists.** `R/` is an empty directory, there is no `DESCRIPTION` and
> no `NAMESPACE`, and nothing links against this tree — `ms_final5` reads its
> *outputs*, not its functions. What exists is `Makefile`, `config/` and six scripts
> under `scripts/`.
>
> What the document gets right is the substance: the estimator really is
> `fixest::fepois(value ~ t, offset = off)` with an HC3 sandwich, and every
> `estimate` and `std.error` in the paper really does come from here. **`make verify`
> passed on 2026-11-10**: both CBE refits byte-identical to the shipped callset, and
> the glucose arm agreeing to `max |d estimate| = 1.45e-09` over 351,932 guides.
>
> So: the model is doing its job and is verified. The packaging described below is
> aspirational. Treat §2's file inventory as a plan, not a map.


Derived, not authored. Regenerate rather than hand-edit. Every count, byte size and path
below was read off the source repo at `/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan`
on 2026-10-21 (branch `manuscript-raw`, HEAD `de58385`).

---

## 1. What this tree is

`screenfit` is the count model: it turns per-(guide, barcode, timepoint) UMI counts into one
`estimate` and one `std.error` per guide, and pools those across screens. The estimator is
`fixest::fepois(value ~ t, offset = off)` fit on barcode-level rows with an HC3 sandwich
covariance, followed by inverse-variance meta-analysis across the two discovery screens.
Every `estimate`, `std.error`, `statistic`, `p.value` and `FDR` the manuscript reports comes
out of this tree and nothing else. It does no annotation (what a variant *is*) and no
interpretation (what the effect *means*); it only measures. Unlike `ms_final5` it is
upstream, it is a real package other trees link against, and its inputs are 136 GB of raw
counts rather than frozen summaries — so its freeze problem is inverted: it must ship a
reproducible fit without shipping the counts.

**Contract:** *nothing under `R/`, `inst/scripts/` or `analysis/` may read a path outside this
tree; the raw counts are reached only through a configured root, and the only artifacts that
cross the tree boundary are the per-guide fit tables and the size-factor tables.*

---

## 2. Inventory

### 2a. The fitting core — moves in whole

`analysis/01_preprocessing/robust_poisson_refit/shared/` (5 files, 36,473 B, 882 lines):

| file | bytes | lines | role |
|---|---:|---:|---|
| `02_summed_refit.R` | 8,210 | 212 | **the fitter.** `fepois` + `vcov(fm, vcov = "HC3")` at line 126. Nine CLI flags. Imports nothing from the package |
| `03_per_barcode_slopes.R` | 7,568 | 195 | per-(guide, barcode) Poisson slopes; input to the jackpot filter |
| `04_filter_and_refit.R` | 12,637 | 303 | Stage-2: drop barcodes with within-guide slope z > threshold, refit with HC3 |
| `01_export_neutral_guides.R` | 5,030 | 99 | the six normalisation whitelists. **The one file here that needs the package** (§6.1) |
| `00_barcode_distribution_all.sh` | 3,028 | 73 | driver for the two QC scripts below |

Size factors and barcode QC, currently loose at the top of `analysis/01_preprocessing/`:

| file | bytes | lines | role |
|---|---:|---:|---|
| `count_normalization_diagnostics.R` | 12,923 | 316 | **computes every offset method.** Writes `*_count_normalization_size_factors.csv`. Was `abe_count_normalization_diagnostics.R` until `f5b9608` (§6.2) |
| `barcode_distribution_by_time.R` | 6,106 | 148 | per-guide/per-timepoint barcode summaries |
| `abe_barcode_qc_from_distribution.R` | 6,820 | 162 | guide-level jackpot QC (`effective_barcodes`, `late_top_barcode_fraction`) |
| `be_modeling_offsets.R` | 8,078 | 199 | shared long-data construction + `median_ratio` offsets |
| `convert_cbe_longdata_tables.R` | 4,605 | 123 | longdata list → keyed data.table + wide fst |

### 2b. The production fits (the files `data/*_BE/*min30min3RP.qs` came from)

| file | bytes | lines | note |
|---|---:|---:|---|
| `121725_BE/121825_modeling.R` | 27,925 | 686 | defines `fitRPModel`, `formatAndFilterforMixedModel_fast2`, `makeLongData`, `doModels`. Produces `CBE/ABE/guide_depletion_min30min3RP.qs` |
| `042326_BE/042326_modeling.R` | 31,844 | 779 | the same code for the replicate screen; 518 diff lines against the above after digit-stripping |
| `121725_BE/121825_preprocess.R` | 15,440 | 375 | FASTQ → tallies, via `ampliconParser` |
| `042326_BE/042326_preprocess.R` | 15,319 | 375 | ditto |
| `preprocess_reads.R` | 11,538 | 297 | generic version of the two above |
| `121725_BE/helperFx.R` | 24,257 | 665 | **byte-identical to `042326_BE/helperFx.R`** (md5 `bfa85f02…`). Vendor once |
| `042326_BE/helperFx.R` | 24,257 | 665 | duplicate — do not carry twice |
| `121725_BE/QC_summary_121825.Rmd` | 6,090 | 165 | QC knit (its `.html` is gitignored) |
| `042326_BE/QC_summary_042326.Rmd` | 4,377 | 147 | ditto |
| `042326_BE/compare_cbe_min30_to_121725.R` | 10,701 | 251 | cross-screen agreement check |

### 2c. Model-form diagnostics — belong here, they justify the estimator

| file | bytes | lines |
|---|---:|---:|
| `compare_cbe_error_models.R` | 16,587 | 439 |
| `cbe_model_diagnostics.R` | 14,790 | 347 |
| `cbe_read_depth_downsampling.R` | 10,904 | 266 |
| `unique_barcodes_across_runs.R` | 3,526 | 91 |
| `abe_barcode_lineage_subset_models.R` | 9,551 | 282 |
| `abe_barcode_qc_from_distribution.R` | *(listed above)* | |
| `robust_poisson_refit/cbe/05_normalization_comparison.R` | 10,301 | 216 |
| `robust_poisson_refit/cbe/05_partial_pooling_glmmtmb.R` | 10,260 | 210 |
| `robust_poisson_refit/cbe/08_rguide_median_ratio_check.R` | 4,440 | 94 |
| `robust_poisson_refit/cbe/04_artifact_diagnostics.R` | 7,646 | 168 |
| `robust_poisson_refit/{cbe,abe}/0*_slope_distributions*.R` | 28,457 | 627 |

### 2d. The alternative-window refits — model code, currently misfiled under a biology directory

| file | bytes | lines | note |
|---|---:|---:|---|
| `analysis/06_fluconazole_081626/07_gluaftergal_48_96_refit.R` | 11,507 | 218 | reimplements the fit chain + HC3 with a memory-bounded worker pool |
| `analysis/06_fluconazole_081626/20_galonly_48_96_refit.R` | 10,210 | 196 | same, galactose arm |
| `analysis/06_fluconazole_081626/22_discovery_meta_48_96_refit.R` | 13,262 | 238 | same + `compute_inverse_variance_screen_meta()`; **carries the only committed proof the fitter reproduces** (§8) |
| `ms_final4/analysis/13_replication/02e_glucose_halves.R` | 6,586 | 118 | half-window refit; dropped from `ms_final5` |

### 2e. From `R/` — vendor only what is called

| file | bytes | what screenfit needs |
|---|---:|---|
| `R/load_experimental_data.R` | 10,295 | `compute_inverse_variance_screen_meta`, `standardize_screen_stats_dataset`, `read_screen_stats_table`, `sanitize_screen_dataset_id`, `load_inverse_meta_screen_stats`. **All of the meta layer** |
| `R/load_guide_depletion.R` | 2,466 | `load_guide_depletion()` — the `good_guide = statistic < -3` rule |
| `R/load_abe_screen_stats.R` | 5,054 | reads the ABE refit CSV and labels hits |
| `R/utils.R` | 7,336 | `stack_fill()` only, used by both modeling scripts |
| `R/stats_gene_scores.R` | 13,639 | `score_varcomp_by_level_big()` only, used by both modeling scripts. Gene-level — argue for `beexplore` instead |
| `config/cbe_screen_stats_manifest.tsv` | 269 | the two-screen meta manifest |

### 2f. Does NOT move in

`robust_poisson_refit/abe/` scripts `06`–`19` (21 files, ~111 KB, ~2,400 lines) are ABE
*biology* downstream of the fit — strand asymmetry, TadA motif scan, bystander coverage, GO
enrichment, cross-editor concordance. Five of them (`12`, `13_artifact`, `14`, `15`, `16`)
call six package functions (`load_abe_design_reference`, `build_gene_range_table`,
`load_array_manifest`, `load_inverse_meta_screen_stats`, `load_cbe_full_export`,
`load_gal_gene_expr`). They are `beexplore`. Only the ABE *fitter invocations*
(`abe/02`–`05`, 7 shell files, 11 KB) stay here.

**Totals.** `analysis/01_preprocessing/` holds 71 git-tracked files, 541,385 B, 11,082 lines
(plus two gitignored QC `.html`, 4.28 MB). Of those, ~50 files / ~430 KB come to `screenfit`
and 21 go to `beexplore`.

---

## 3. Public API

Today the model is a command-line script with nine flags, a second copy inside
`121825_modeling.R`, a third inside `07_gluaftergal_48_96_refit.R`, and a closed-form fourth
inside `03c_count_power_simulation.R`. Four implementations of one estimator. The package
should expose one.

```r
## ── the estimator ──────────────────────────────────────────────────────────
be_fit_guide(value, t, off)
#  one guide. fepois(value ~ t, offset = off) + vcov(., "HC3").
#  -> c(estimate, std.error, statistic, p.value, dispersion, converged)
#  This is the 20 lines that four files currently each carry a copy of.

be_fit_guides(longdata, offsets = NULL, nthreads = 1L, chunk_size = 2000L,
              fdr_method = "BH", out_file = NULL)
#  longdata: list of per-guide tables, or one keyed data.table with
#            (guide, barcode, name, value, t, off)
#  offsets : named numeric (sample -> offset_log). NULL keeps longdata's own `off`.
#  out_file: append per chunk, as 02_summed_refit.R does; NULL returns in memory.
#  -> data.table(guide, estimate, std.error, statistic, p.value, dispersion,
#                nbarcodes, totalCounts, n_timepoints, error, FDR)
#  This column set is FIXED CONTRACT — it is the header of every shipped refit CSV.

be_hc3_closed_form(nb, S, Q, t, off)
#  the vectorised kernel from 03c: needs only (n_barcodes, sum y, sum y^2) per
#  timepoint because mu depends on (guide, timepoint) only. 353k fits in 2x2 algebra.
#  Ships with the 200-guide fixture that asserts it against be_fit_guide().

## ── the inputs to the estimator ────────────────────────────────────────────
be_filter_longdata(count_table, min_sum_guide = 30L, min_sum_pair = 3L,
                   recompute_offsets = TRUE, min_barcodes = 2L)
#  the "min30min3" chain, named for what it does. See §8.5 for the ordering trap.

be_size_factors(longdata, method = c("current_filtered_total", "median_ratio_guide",
                "neutral_total", "synonymous_total", "synonymous_total_nonessential",
                "rguides_only", "randomers_only"), anchor_guides = NULL)
#  -> data.table(sample, t, offset_method, offset_log, offset_count,
#                relative_to_t0, relative_to_min)
#  anchor_guides is REQUIRED for the four control-anchored methods. Today it arrives
#  as a CSV path on an undocumented flag (§6.4).

be_barcode_qc(longdata, variant_stat = NULL)
#  effective_barcodes = 1/sum(p^2), late_top_barcode_fraction, jackpot_flag, model_class.

## ── the jackpot stage (ABE only in practice; see §8.4) ─────────────────────
be_per_barcode_slopes(longdata, offsets, min_nonzero = 3L, nthreads = 1L)
be_jackpot_keepset(slopes, z_threshold = 3, min_keep_barcodes = 3L)

## ── pooling ────────────────────────────────────────────────────────────────
be_meta(fits, dataset_ids)
#  = compute_inverse_variance_screen_meta(). Fixed-effect inverse-variance over
#  1/se^2, p from 2*pnorm(-|z|), BH FDR + Bonferroni, Cochran Q / I^2, and the
#  singleton rule that copies the one observed screen's own statistic and p.
#  -> adds estimate, std.error, statistic, p.value, FDR, bonferroni,
#     meta_weight_sum, n_datasets_observed, meta_Q, meta_p_het, meta_i2

be_screen_meta(manifest_path, twist_order, guide_depletion = NULL, rguides = NULL)
#  = load_inverse_meta_screen_stats(). The manifest-driven wrapper. This is the
#  function that produces the paper's callset.
```

**Stays a CLI entry point** (`inst/scripts/`, each a thin `commandArgs` wrapper over the
function above, keeping the current flag names so existing drivers keep working):
`summed_refit.R`, `per_barcode_slopes.R`, `filter_and_refit.R`, `size_factors.R`,
`barcode_distribution.R`, `barcode_qc.R`. These are cluster jobs on 240–320 MB inputs with
10 min to 10 h runtimes; they must stay invocable without an R session, and `submit.sh`
(SGE, `-l highp`, `-pe shared 8`, 64 G) stays beside them.

**What other trees call.** Nothing, at runtime. `ms_final5` consumes frozen tables, never the
API. `beexplore` will call `be_meta()` (4 current call sites) and `be_fit_guides()` for
window refits. `yeastannot` calls nothing here. The *input* dependency runs the other way:
screenfit needs annotation to build three of its seven offset methods (§4.1).

---

## 4. Inbound dependencies

| dependency | what it is | disposition |
|---|---|---|
| **4.1** `load_data.R` + `load_abe_design_reference()` in `01_export_neutral_guides.R` | the synonymous/non-essential whitelists need `CONSEQUENCE` and `essential` per guide — annotation, which screenfit must not own | **cut.** Move the generator to `yeastannot`; **vendor** its six outputs as data. They are small: `rguides_only.csv` 20,586 B, `neutral_guides.csv` 22,161 B, `randomers_only_CBE.csv` 1,581 B, `randomers_only_ABE.csv` 1,833 B, `synonymous_guides.csv` 1,934,400 B, `synonymous_guides_nonessential.csv` 1,547,076 B (+ 3 `ABE_*` equivalents, 2,272,202 B). 5.80 MB total, git-trackable |
| **4.2** `compute_inverse_variance_screen_meta()` and 4 siblings in `R/load_experimental_data.R` | the meta layer | **vendor** into `R/meta.R`. It is screenfit's own code sitting in the wrong package |
| **4.3** `stack_fill()` (`R/utils.R`), `score_varcomp_by_level_big()` (`R/stats_gene_scores.R`) | used by `121825_modeling.R` lines 344/345/383 and `042326_modeling.R` 414/415/453 | **vendor** `stack_fill` (table assembly). `score_varcomp_by_level_big` is a *gene-level* score and the modeling scripts call it once each as a trailing summary — **cut** it, and let that line move to `beexplore` |
| **4.4** `ampliconParser` 0.1 | non-CRAN. `github.com/joshsbloom/ampliconParser`, SHA `a6eb3d325a051d2a9e91ea0d0344beb5716446f5`, installed 2026-01-12, 272 KB, author Joshua Bloom. `SystemRequirements: flash2 (v2.2.0), starcode (v1.4), seqtk (v1.3-r106)`. Used by 7 files, all in the FASTQ→tally preprocess step | **register** as a `Remotes:` entry pinned to that SHA. Do not vendor: it shells out to three external binaries. Note the modeling scripts *override* three of its functions in place (`barcodeUMIcounter`, `fitNB_MModel`, `formatAndFilterforMixedModel_fast2`), with comments saying "FIXME in package" — those overrides are screenfit's, and should be its own functions, not monkeypatches |
| **4.5** `fixest`, `sandwich`, `broom`, `data.table`, `qs`, `qs2`, `fst`, `pbapply`, `parallel` | the estimator stack | **register** in `Imports:`. `fixest` is currently only in the *parent* package's `Suggests:` — it is a hard dependency here |
| **4.6** `glmmTMB`, `NBZIMM`, `lme4`, `MASS`, `lmtest` | alternative error models, used only by the diagnostics in §2c | **register** in `Suggests:` |
| **4.7** `ggplot2`, `ggbeeswarm`, `patchwork`, `scales`, `cowplot`, `gridExtra` | the `*_figures.R` siblings | **register** in `Suggests:`; the figure scripts move to `beexplore` under the `analysis computes / figures draws` convention |
| **4.8** `clusterProfiler`, `org.Sc.sgd.db`, `AnnotationDbi`, `GenomicFeatures`, `Biostrings`, `TxDb.Scerevisiae.UCSC.sacCer3.sgdGene` | only reached from the ABE biology scripts of §2f | **cut** — they leave with those scripts |
| **4.9** raw counts: `data/121725_BE`, `data/042326_BE`, `data/081626_BE` | 136 GB | **register.** Extend `R/data_registry.R`'s `screen` tier with the raw artifacts (it currently registers only the downstream `cache/*.qs`, not one file screenfit reads) and resolve through `BASEEDITOR_SCREEN_ROOT` / `options(baseeditor.screen_root=)`. Never copied, never in git |
| **4.10** `data/arrays/BE_array_101624.qs`, `data/twist_order_oct18.tsv` | the guide array; `121825_modeling.R` and `load_otable()` read them | **register** as `reference` tier, owned by `yeastannot` |
| **4.11** `data/121725_BE/CBE_nc_nearest.RDS` (183,736 B), `ABE_nc_nearest.RDS` (186,897 B) | nearest-gene assignment for noncoding guides — annotation sitting in the screen data directory | **cut** to `yeastannot`; screenfit's modeling scripts read them only to label output |

---

## 5. Outbound consumers

### 5a. The handoff artifacts

| artifact | bytes | rows | who reads it |
|---|---:|---:|---|
| `results/01_preprocessing/121725_BE/robust_poisson_refit/CBE_robust_poisson_rguides_only_refits.csv` | 50,439,037 | 353,268 | **the paper's callset.** `config/cbe_screen_stats_manifest.tsv` → `load_inverse_meta_screen_stats()` → `cbe_df` → `ms_final5/data/frozen/cbe_df.qs` |
| `results/01_preprocessing/042326_BE/robust_poisson_refit/CBE_robust_poisson_rguides_only_refits.csv` | 50,932,459 | 354,159 | same, second screen |
| `results/01_preprocessing/121725_BE/robust_poisson_refit/ABE_robust_poisson_rguides_only_refits.csv` | 51,203,149 | 355,720 | `R/load_abe_screen_stats.R` → `abe_screen_stats` in the session |
| `data/121725_BE/guide_depletion_guide_statistic.csv` | 55,788,220 | 357,601 | `load_guide_depletion()` → `good_guide` → `ms_final5/data/frozen/guide_depletion.qs` |
| `data/121725_BE/CBE_min30min3RP.qs` | 17,038,773 | 353,268 | `load_screen_stats()` rguide rows; the control reference in `22_…refit.R` |
| `data/{121725,042326}_BE/CBE_longdata.qs` | 240,750,870 / 260,597,786 | 353,268 / 354,159 guides | `ms_final5/freeze/03_count_design.R`; `22_…refit.R` |
| `data/121725_BE/CBE_variant_statistic.csv` | 185,468,292 | — | `ms_final5/freeze/06_small_inputs.R` (reads 3 columns, keeps 75 randomer names) |
| `results/01_preprocessing/{121725,042326}_BE/CBE_count_normalization_size_factors.csv` | 2,721 / 2,577 | 35 / 30 | the refit scripts; `03c`'s design |
| `results/06_fluconazole_081626/07_gluaftergal_48_96_refit/CBE_GLUafterGAL_t48to96_RP.qs` | 15,167,896 | 351,277 | `ms_final4` `13_replication/00_import_arms.R`, `02d`. **Not in `ms_final5`** |

### 5b. Fixed contract points — what `ms_final5/freeze/` already freezes from here

Three freeze scripts reach into this tree. Their reads are the interface and must not move:

1. **`freeze/03_count_design.R`** reads `data/121725_BE/CBE_longdata.qs` and writes
   `data/frozen/count_design.qs` (155,162 B): `t = c(0,24,48,72,96)`, the five log size
   factors, `n_guides = 353268`, and 200 whole per-guide count tables drawn under
   `RNGkind("L'Ecuyer-CMRG"); set.seed(11); sample(353268, 200)`. **`n_guides` is now a
   contract number** — any refilter that changes the guide count silently changes which 200
   guides `03c` validates its kernel against. Freezing it is also the ready-made unit-test
   fixture for `screenfit` (§7).
2. **`freeze/06_small_inputs.R`** reads `data/121725_BE/CBE_variant_statistic.csv` for the
   randomer guide names.
3. **`freeze/01_session_tables.R`** reads `data/cache/cbe_df.qs`, which carries this tree's
   output. The frozen `cbe_df` is 338,670 × 142 and keeps exactly these model columns:
   `estimate_screen_121725`, `std.error_screen_121725`, `statistic_screen_121725`,
   `nbarcodes_screen_121725`, `totalCounts_screen_121725`, `dispersion_screen_121725`,
   `estimate_screen_042326`, `std.error_screen_042326`, `statistic_screen_042326`,
   `nbarcodes_screen_042326`, `estimate`, `std.error`, `statistic`, `p.value`, `FDR`,
   `bonferroni`, `good_guide`. Note the asymmetry: `totalCounts` and `dispersion` were kept
   for 121725 and dropped for 042326, and `meta_Q` / `meta_p_het` / `meta_i2` /
   `n_datasets_observed` were dropped entirely. If a screenfit change needs to be audited from
   the manuscript side, those columns are not there to audit it with.

### 5c. Live escapes still pointing here

`ms_final5/check_selfcontained.R` reports 16 escapes in 12 files. Exactly one is screenfit's:

```
analysis/13_replication/02b_carbon_source_comparison.R
    line 75: data/081626_BE/CBE_GLU_afterGAL_min30min3fRP.qs
```

That is the condition arm. screenfit must emit a frozen per-guide table for it, or `ms_final5`
cannot close. **`ms_final5` dropped `02d` and `02e`**, so the 48–96 h refits of §2d reach the
manuscript through nothing and are `beexplore`/`screenfit`-internal only.

---

## 6. Cut edges

**6.1 The fitting tree is not package-free — one file breaks it.**
`shared/01_export_neutral_guides.R:22` runs `source("analysis/00_setup/load_data.R")` and
calls `load_abe_design_reference()`. That pulls in `devtools::load_all()` over 88 files, the
whole annotation pipeline and a 0.7 GB session cache, to produce six CSVs totalling 5.80 MB.
*Fix:* move the script to `yeastannot`, vendor the six CSVs into `screenfit/data/whitelists/`,
and have `be_size_factors(anchor_guides = )` take a character vector. Everything else in
`shared/`, `cbe/01`–`08` and `abe/02`–`05` imports nothing from the package — verified by
`getParseData()` scan across all 71 files.

**6.2 Two CBE drivers call a script that no longer exists.**
`cbe/01_run_refit.sh` (line 29) and `cbe/06_run_neutral_total_042326.sh` (line 16) invoke
`analysis/01_preprocessing/abe_count_normalization_diagnostics.R`. Commit `f5b9608` renamed
it (`R100`) to `count_normalization_diagnostics.R`. Both drivers die on their first step as
shipped. *Fix:* rename in the two drivers; one line each.

**6.3 Every driver writes to a directory the outputs are not in.**
All seven refit drivers pass `--out-dir "$RES_DIR/abe_robust_poisson_refit"`. That path does
not exist under either `121725_BE/` or `042326_BE/`; the shipped outputs live in
`robust_poisson_refit/`. Twenty-plus read paths inside `abe/09`–`19` point at the dead
directory too. `R/load_abe_screen_stats.R` carried the same stale default until 2026-07-23,
when it killed `load_data.R`. *Fix:* one constant for the output directory, set once; do it
before anything is re-run, because a re-run as shipped writes a second copy beside the live
one.

**6.4 The canonical callset's size factors cannot be regenerated from any committed command.**
The paper's callset uses `--offset-method rguides_only`. Those rows are added to
`*_count_normalization_size_factors.csv` by `count_normalization_diagnostics.R --rguides <csv>`
and `--randomers <csv>`. **No `.sh` or `.R` in the repo passes either flag** — `cbe/01_run_refit.sh`
passes only `--neutral`, `--synonymous`, `--synonymous-nonessential`, and
`cbe/07_run_rguides_only.sh` opens with "Prereq: … has rguides_only rows" and leaves it at
that. The seven offset methods present in the shipped CSV are `current_filtered_total`,
`neutral_total`, `randomers_only`, `rguides_only`, `synonymous_total`,
`synonymous_total_nonessential` (and the header). Two of those six were produced by a
hand-typed command. *Fix:* one driver that emits all six in one pass, asserted against the
shipped CSV to the last digit before anything downstream is re-run.

**6.5 The meta layer lives in the wrong package.**
`compute_inverse_variance_screen_meta()` is the function that produces the paper's
`estimate`/`FDR`, and it sits in `R/load_experimental_data.R` lines 148–204 of the annotation
package. Four scripts reach it with `devtools::load_all(".")`: `06_fluconazole_081626/{01,02,04,22}`.
*Fix:* §4.2 vendor; the four call sites become `screenfit::be_meta()`.

**6.6 Hardcoded absolute paths, in four shapes.**
`--proj-dir` defaults to `/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan`
in `shared/02`, `shared/03`, `shared/04`. `PROJ=${PROJ:-…same…}` in seven shell drivers.
`PROJ_DIR <- '…same…'` at the top of `121825_modeling.R`, `042326_modeling.R`,
`count_normalization_diagnostics.R`, `abe/09`. `SIF=/u/project/kruglyak/PUBLIC_SHARED/containers/be-refit.sif`
and `PROJ=/u/scratch/s/smilefre/baseeditor` in the `submit.sh` pair. *Fix:* one resolver,
`BASEEDITOR_SCREEN_ROOT` → `options(baseeditor.screen_root=)` → repo `data/`, exactly as
`R/data_access.R` already implements. Adoption of that layer is currently two files, both of
them `data_registry.R` and `data_access.R` themselves.

**6.7 `config/cbe_screen_stats_manifest.tsv` holds repo-relative paths.**
Two rows, `screen_121725` and `screen_042326`, each `results/01_preprocessing/…`. Moving the
tree changes them. *Fix:* the manifest keeps *dataset ids and file names*; the directory comes
from the screen root.

**6.8 `data/042326_BE` is a symlink out of the repo.**
→ `/media/theboocock/Data/no_backup_storage/VariantEngineering/042326_BE/042326_BE`, 29 GB.
`du` on the repo misses it entirely. Any port that copies rather than re-links loses it.

**6.9 Nothing in the repo produces the 081626 condition fits.**
Twenty scripts read `data/081626_BE/CBE_{GALonly,GLU_afterGAL,GALFLU,GLUFLU,GLUREC}_min30min3fRP.qs`
(20.4–22.7 MB each, plus `*fRPVEC` and `*fREVEC` variants). Zero write them. There is no
`analysis/…/081626` modeling script anywhere in the tree. They were produced off-repo, almost
certainly by an un-versioned copy of `121825_modeling.R`. *Fix:* either recover that script
or declare these files external inputs with a recorded provenance note. Until one of the two
happens, the condition arm of the paper is not reproducible from source.

**6.10 `CBE_nofilterRP.qs` is not what its name says.**
`md5sum data/121725_BE/CBE_{min30min3,nofilter}RP.qs` → both `bbdc727767c051f1fcea632c580a0256`.
Byte-identical, 17,038,773 B each. Any analysis reading `nofilter` as an unfiltered comparator
is comparing a file to itself. Nothing currently does, but the file should go or be renamed.

---

## 7. Data

### Reads

| what | size | location | git |
|---|---:|---|---|
| `data/121725_BE/` | 58 GB, 62 files | in-repo directory | no |
| `data/042326_BE/` | 29 GB, 21 files | **symlink** to `no_backup_storage/VariantEngineering/` | no |
| `data/081626_BE/` | 49 GB, 60 files | in-repo directory | no |
| — of which the model actually opens: | | | |
|   `CBE_longdata.qs` ×2 | 240,750,870 + 260,597,786 B | | no |
|   `ABE_longdata.qs`, `guide_depletion_longdata.qs` | 319,969,553 + 152,145,809 B | | no |
|   `CBE_GLU*_long.qs`, `CBE_GAL*_long.qs` (5) | 1.63 GB | | no |
|   `*.tally.qs` (preprocess step only) | 13.1 GB across the three dirs | | no |
|   size-factor CSVs (3) | 7,471 B | `results/01_preprocessing/*/` | **yes** |
|   barcode QC CSVs (3) | 345,170,364 B | `results/01_preprocessing/*/` | no |
|   normalisation whitelists (9) | 5,799,998 B | `results/01_preprocessing/` | **yes** |

Total raw dependency **136 GB**. Compare `ms_final5`, which got from ~27 GB to 162 MB; screenfit
cannot do that, because it is the thing that reads the counts.

### Writes

| what | size | git |
|---|---:|---|
| per-guide refit CSVs (16, across both screens and both editors) | 638 MB | no — but each is a 43–53 MB handoff artifact worth a release asset |
| per-barcode slope CSVs + keepset (7) | 10.1 GB | no. **Nothing outside this tree reads them**; they exist only to feed `04_filter_and_refit.R` and two slope-distribution scripts |
| `*_barcode_distribution_by_time.csv` (3) | 392 MB | no |
| `*_barcode_qc.csv` (3) | 345 MB | no |
| size-factor CSVs (3) | 7,471 B | **yes** |
| `results/06_fluconazole_081626/{07,20,22}_*_refit/` | 169 MB | no |
| `results/01_preprocessing/` total | 14 GB | no |

### Git-trackable and committed

| what | size |
|---|---:|
| the scripts (§2a–2e) | ~430 KB |
| the nine whitelists | 5.80 MB |
| the three size-factor CSVs | 7.5 KB |
| `count_design.qs` as a test fixture (200 guides, from `ms_final5/freeze/03`) | 155,162 B |
| **total in git** | **~6.4 MB** |

**The inverted freeze.** `ms_final5` freezes *inputs* so the tree can run offline. screenfit must
freeze *outputs* so downstream trees can run without the counts. Concretely:

- `inst/extdata/count_design.qs` — the 200-guide fixture, already built by
  `ms_final5/freeze/03`. Every unit test and every kernel validation runs against it. 155 KB,
  in git, no counts needed.
- `handoff/` — the mirror image of `ms_final5/freeze/`. It is the only code allowed to touch
  the screen root, and it writes the 638 MB of refit tables that the other trees read. Same
  rule, opposite direction.
- `check_selfcontained.R` — copy `ms_final5`'s, with `FORBIDDEN` becoming the inverse list
  (`data/cache`, `ms_final*`, `tools/`, the other trees) and `handoff/` the exempt directory
  in place of `freeze/`. Keep its two hard-won behaviours verbatim: it scans `R/`, and it
  resolves `file.path()` of adjacent literals, including across continuation lines.

---

## 8. Reproducibility ledger

**8.1 The `mclapply` worker-count dependence — found, and it is not in the fitter.**

`ms_final3/analysis/05_variant_classes/03b_power_simulation.R` lines 123 and 168:
`mclapply(..., mc.cores = NCORES)` under `RNGkind("L'Ecuyer-CMRG")` with `mc.set.seed = TRUE`
and `mc.preschedule = TRUE`. Preschedule splits the replicate loop across `min(cores, reps)`
children, each handed its own L'Ecuyer substream, so **the draws are a function of the worker
count**. Measured: same seed/8 cores twice → identical; 8 vs 16 → different; 8 vs 4 →
different. `NCORE <- Sys.getenv("POWER_CORES", "8")`, `ms_final4` ships no runner for `03b`,
and its `numbers.csv` records `replicates_B` but not the core count. The environment that
produced the shipped numbers is unrecoverable. Re-running at the default 8 reproduced every
deterministic output and moved six stochastic ones by ≤0.05 % (`moment_matched_sim_hits`
29359 → 29343).

`03c_count_power_simulation.R` has the same structure but defaults `POWER_CORES=16` *and*
`run_03c.sh` sets it explicitly, so it is reproducible as shipped. `03b` was dropped from
`ms_final5` on 2026-10-20, so no manuscript number is affected.

**For screenfit this is good news and worth stating plainly:** `shared/02_summed_refit.R`
contains no RNG at all. `fit_one` is a pure function of one guide's rows, `mclapply` only
distributes it, and results are `rbindlist`-ed in chunk order. `--nthreads` and
`--chunk-size` do not change a single digit of the output. The same holds for `shared/03`,
`shared/04` and the three 48–96 h refits. The only seeded code in the tree is
`count_normalization_diagnostics.R:81` (`set.seed(--seed, default 1)`), and it governs the
sampled *diagnostic* refit (`--max-guides`), not the size factors themselves, which are
computed from full-library count totals. *Recommendation anyway:* pin the worker count in the
script rather than reading `POWER_CORES` from the environment, for every script in the family
that does carry RNG. That is a behavioural change — ask first.

**8.2 The count-based power simulation's SE is an HC3 sandwich — confirmed.**

`ms_final5/analysis/05_variant_classes/03c_count_power_simulation.R` lines 70–80 derive the
closed form explicitly:

```
bread = ( n_b sum_j mu_j x_j x_j' )^-1
h_j   = mu_j x_j' bread x_j
meat  = sum_j x_j x_j' ( Q_j - 2 mu_j S_j + n_b mu_j^2 ) / (1 - h_j)^2
vcov  = bread %*% meat %*% bread
```

That is HC3 — the `(1-h)^2` leverage denominator is the HC3 signature. `hc3_fit()` at line 196
implements it and `v22` is the slope variance. It is validated against
`fixest::fepois` + `vcov(., "HC3")` on 200 real guides before every run, and the script
`stop()`s if beta differs by more than 1e-3 **SE units** (the units matter: most guides are
null, so an absolute difference of 3e-11 on a beta of -1.7e-05 reads as 1.8e-06 relative and
trips a tight relative guard for nothing). The script also records that the `dispersion`
column — a Pearson phi, median 6.73 — is **not** the SE source and must not be used to draw
with; it implies 1.41× more slope noise than the sandwich actually shows.

**8.3 ABE canonical callset: the documented decision and the shipped code disagree.**

The 2026-05-04 decision names `ABE_robust_poisson_filtered_z3_median_ratio_guide_refits.csv`
(53,141,804 B) — post-jackpot Stage-2 `z > 3` filter, `median_ratio_guide` size factor — as
canonical, and names `abe/09_synonymous_baseline_correction.R` as the one *not* to use: it
subtracts a per-gene median synonymous slope, which drives the pos-neg cross-OR from 3.3 to
12.7, i.e. it manufactures cross-editor agreement out of a per-gene recentring. Twelve ABE
analysis scripts read the z3 file, consistent with that decision.

**But `R/load_abe_screen_stats.R:33` defaults to
`ABE_robust_poisson_rguides_only_refits.csv`** (51,203,149 B, 355,720 rows) and its own
roxygen says "the raw (pre-jackpot-filter) rguides_only refit". That is the file
`analysis/00_setup/load_data.R` step 1b loads into `abe_screen_stats`. The rguides_only refit
is dated 2026-05-05, one day after the decision, so the loader is the later authority and the
memo is stale — but two canonical ABE callsets are live in the same repo, read by different
consumers. `abe_screen_stats` reaches no `ms_final5` script, so the manuscript is unaffected;
`beexplore` will have to pick one. **Flag for the user.**

Script `09` is also the only ABE script that writes outside the dataset directory
(`results/01_preprocessing/abe_robust_poisson_refit/09_synonymous_baseline_correction/`), and
it hardcodes `PROJ` at line 29.

**8.4 The CBE jackpot refit was deliberately skipped — evidence found.**

`results/01_preprocessing/robust_poisson_refit/cbe/03_slope_distributions/poshit_top_z_quantiles.csv`:

```
dataset,jackpot_flag,1%,5%,25%,50%,75%,95%,99%
042326_BE,FALSE,-Inf,-0.764,-0.105,0.215,0.612,2.021,2.893
042326_BE,TRUE,-6.996 … -6.996          <- a single guide
121725_BE,FALSE,-2.137,-0.691,-0.15,0.242,0.637,1.548,2.592
121725_BE,TRUE,-0.153 … -0.153          <- a single guide
```

against the ABE equivalent at
`…/abe_robust_poisson_refit/05_per_barcode_slope_distributions/poshit_top_z_quantiles.csv`,
median `top_z_vs_rest` 4.981 (`current_filtered_total`) / 5.418 (`median_ratio_guide`), p95
10.679 / 11.768. Every quantile of the CBE jackpot row is a single guide's value because
there is exactly one flagged CBE pos_hit per dataset. There is no within-guide
one-lineage-runaway signal in CBE to filter on. Consistent with this, `cbe/` has no
`run_filter_and_refit.sh` and no `CBE_per_barcode_keepset_z3.csv` exists. **Do not revive it.**
The structural consequence for the port: `shared/04_filter_and_refit.R` is ABE-only in
practice, and its 1.39 GB per-barcode slope inputs are an ABE-only cost.

**8.5 `min30min3` — the real semantics, measured.**

`makeLongData(umiCountTable, count.barcode.filter = 2^30, min.sum.id1 = 30, min.sum.id2 = 3)`
→ `formatAndFilterforMixedModel_fast2`, defined at `121825_modeling.R:152` and again in
`042326_modeling.R` and `compare_cbe_error_models.R`. The chain:

1. keep guides with total ≥ 30 across **all** barcodes and timepoints (`min.sum.id1`)
2. then keep (guide, barcode) **pairs** totalling ≥ 3 (`min.sum.id2`)
3. recompute the offset as `log(library size per sample)` on what survives
4. require more than one distinct barcode per guide

`min3` is a per-pair count, not a barcode count; the `nbarcodes >= 2` in every fit comes from
step 4. `count.barcode.filter = 2^30` ≈ 1.07e9 disables the barcode-UMI cap entirely.

**30 is not a floor.** Step 1 runs before step 2, and step 2 then deletes counts from guides
that already passed, with no re-check. Measured on the shipped fits:

| fit | rows | min `totalCounts` | n below 30 | min `nbarcodes` |
|---|---:|---:|---:|---:|
| `data/121725_BE/CBE_min30min3RP.qs` | 353,268 | **6** | 228 | 2 |
| `data/042326_BE/CBE_min30min3RP.qs` | 354,159 | **6** | 211 | 2 |
| `data/121725_BE/ABE_min30min3RP.qs` | 355,720 | **6** | 771 | 2 |
| `data/121725_BE/guide_depletion_min30min3RP.qs` | 357,601 | **6** | 890 | 2 |

Harmless over a full 0–96 h window. On a short window it produces impossible fits: the first
version of `07_gluaftergal_48_96_refit.R` inherited the 0–96 filter and applied nothing to the
subwindow, giving 611 guides under 30 counts and 95 fits down to −243 %/gen, all flagged
converged — half of its 186-hit callset. Reapplying the chain fixed 94 of 95; the survivor at
−246 %/gen on 21 counts is purely the step-1-before-step-2 ordering. **Fixing the ordering
properly would move every published fit.** `be_filter_longdata()` should therefore take the
chain as-is by default and expose `iterate = TRUE` as an opt-in, never as a silent change.

**8.6 GLUafterGAL has a galactose t0, and the manuscript uses the shipped fit.**

`data/081626_BE/CBE_GLU_afterGAL_min30min3fRP.qs` (20,501,175 B) fits t = 0/48/72/96, and its
t = 0 is `Amp39_S1 = CBE_48gal`, a **galactose** sample taken at the moment of the switch. So
the glucose slope measures growth against the gal-adapted population with the gal→glu
transition inside its first and longest interval. `Amp39_S1` is simultaneously GALonly's
t = 48, so the two arms share a sample and `var(delta) = var_GAL + var_GLU` does not hold on
the shipped fits. `analysis/06_fluconazole_081626/07_gluaftergal_48_96_refit.R` is the honest
glucose window; its own `comparison_vs_full_window.csv` records the cost: median SE
0.004259 → 0.009003 (2.114× inflation), hits 3,805 → 121, Pearson r 0.758, sign concordance
among full-fit hits 98.5 %.

**The user's decision stands: `ms_final4` uses the SHIPPED fit, and the 48–96 h refit is off
the table there.** `ms_final5` goes further and drops `02d`/`02e` entirely, so no refit number
reaches the manuscript. **Consequence for the port:** screenfit must carry the shipped
`CBE_GLU_afterGAL_min30min3fRP.qs` as a *first-class handoff artifact*, not as something it
regenerates — because (§6.9) nothing in the repo can regenerate it. `ms_final5`'s one
remaining escape (`02b` line 75) is exactly this file. Keep `07`/`20`/`22` in the tree as
sensitivity analyses, clearly marked as not feeding the paper.

---

## 9. Open questions

1. **Is ABE in scope?** *Recommendation: the fitter invocations yes, the biology no.* The ABE
   refits come out of the same `shared/02_summed_refit.R` with a different `--longdata`, so
   excluding them would mean excluding a call, not code. `abe/02`–`05` (7 shell files, 11 KB)
   stay; `abe/06`–`19` (21 files, 111 KB) go to `beexplore` with their six package
   dependencies and their Bioconductor stack. Costs: `shared/04_filter_and_refit.R` and the
   10.1 GB of per-barcode slopes become ABE-only machinery inside a CBE-centred package.

2. **Which ABE callset is canonical?** §8.3. The 2026-05-04 memo says z3+median_ratio; the
   production loader says raw rguides_only. *Recommendation: the loader, because it is later
   and it is what the session actually builds* — but this is the user's call and it should be
   written into the package rather than left in two places.

3. **Does `score_varcomp_by_level_big()` come over?** It is called once at the end of each
   modeling script to produce a gene-level variance-component score.
   *Recommendation: no.* Gene-level scoring is interpretation. Cut the two call sites, let
   `beexplore` own the function.

4. **Do the `121825_modeling.R` / `042326_modeling.R` pair get merged?** They are 518 diff
   lines apart after digit-stripping and share a byte-identical `helperFx.R`.
   *Recommendation: merge into one parameterised driver + one config per screen, but only
   after §6.4 is closed and the merged version is shown to reproduce both shipped
   `min30min3RP.qs` files byte for byte.* Doing it the other way round means a port with no
   reference to compare against.

5. **What is the handoff format?** *Recommendation: keep the CSVs.* They are the current
   contract (`guide, estimate, std.error, statistic, p.value, dispersion, nbarcodes,
   totalCounts, n_timepoints, error, FDR`), `load_inverse_meta_screen_stats()` already reads
   both CSV and `.qs` via `read_screen_stats_table()`, and 50 MB is small enough to attach to
   a release. A `.qs` re-encode would halve it and break every existing reader for nothing.

6. **Should the four implementations of the estimator be collapsed now or later?**
   *Recommendation: now, and verify against `22`'s control.* §8 gives a ready-made acceptance
   test (max |diff| 7.33e-15 and 0 over 500 guides). Collapsing after the port means the
   collapse has no reference fit to be checked against.

7. **Who owns `preprocess_reads.R` and the two `*_preprocess.R` scripts?** They are
   FASTQ → tally, upstream of the count model, and they are the only reason `ampliconParser`
   and its three external binaries are a dependency. *Recommendation: keep them here, in a
   separate `inst/scripts/preprocess/` with its own `Suggests`, so a user who only wants to
   refit does not need flash2/starcode/seqtk.*

8. **The 081626 condition fits have no producer (§6.9).** *Recommendation: ask the user
   whether the generating script exists outside the repo before anything is rebuilt.* If it
   does not, declare the five `*min30min3fRP.qs` files frozen external inputs with a dated
   provenance note, and say so in the Methods.

---

## 10. Effort

Ordered so that each step is verifiable before the next, and so that the acceptance test
exists before the thing it tests is moved.

| # | step | size | verify |
|---|---|---|---|
| 1 | Package skeleton: `DESCRIPTION` (`Imports: data.table, fixest, qs, qs2, fst, broom, sandwich, parallel, pbapply`; `Remotes: joshsbloom/ampliconParser@a6eb3d3`), `NAMESPACE`, `R/`, `inst/scripts/`, `handoff/`, `_manifest/`, `check_selfcontained.R` adapted from `ms_final5` | 0.5 d | `R CMD check` on an empty package passes |
| 2 | Vendor the 200-guide fixture (`inst/extdata/count_design.qs`, 155 KB) from `ms_final5/freeze/03`, and write the acceptance test: `be_fit_guide()` on those 200 guides must match the shipped per-guide estimates to <1e-6 absolute, mirroring `22`'s control | 0.5 d | the test runs with no access to the 136 GB |
| 3 | Extract `be_fit_guide()` / `be_fit_guides()` from `shared/02_summed_refit.R`; keep the script as `inst/scripts/summed_refit.R` with identical flags | 1 d | step 2's test green; re-run on 121725 CBE and byte-compare the 50,439,037 B CSV |
| 4 | Fix §6.2 (two renamed-script references), §6.3 (output directory), §6.6 (path resolver through `BASEEDITOR_SCREEN_ROOT`), §6.7 (manifest) | 0.5 d | every driver's first step runs; `check_selfcontained.R` clean |
| 5 | §6.4: write the single size-factor driver that emits all six offset methods including `rguides_only`; assert against the shipped `*_count_normalization_size_factors.csv` (2,721 / 2,577 / 2,173 B) digit for digit | 1 d | three CSVs byte-identical to shipped |
| 6 | §6.1: move `01_export_neutral_guides.R` to `yeastannot`, vendor the nine whitelists (5.80 MB) into `data/whitelists/`, switch `be_size_factors()` to a vector argument | 0.5 d | step 5 still byte-identical with the vendored lists |
| 7 | Vendor the meta layer (§4.2) as `R/meta.R`; repoint `06_fluconazole_081626/{01,02,04,22}` | 0.5 d | `be_meta()` on the two shipped refit CSVs reproduces `cbe_df`'s `estimate`/`std.error`/`FDR` with max abs diff 0 |
| 8 | Move `shared/03`, `shared/04`, the barcode QC pair and the ABE fitter drivers (`abe/02`–`05`) | 1 d | the z3 keepset and `ABE_robust_poisson_filtered_z3_*_refits.csv` reproduce |
| 9 | Move the production modeling scripts (§2b) with one shared `helperFx.R`; do **not** merge the two yet | 1 d | `CBE_min30min3RP.qs` reproduces; `min(totalCounts) == 6`, `n < 30 == 228` (121725) / `211` (042326) as a regression assertion on §8.5 |
| 10 | Move the diagnostics (§2c) and the window refits (§2d); split their `*_figures.R` siblings out to `beexplore` | 1 d | `07`'s `comparison_vs_full_window.csv` reproduces (SE inflation 2.114, hits 121) |
| 11 | Write `handoff/`: the 638 MB of refit CSVs, the three size-factor CSVs, and the shipped 081626 fits, with a `MANIFEST` of sizes and md5s. Close `ms_final5`'s one remaining escape (`02b` line 75) | 1 d | `ms_final5/check_selfcontained.R` drops from 16 escapes to 15 |
| 12 | Register the raw screen artifacts in the `screen` tier (§4.9); delete the last hardcoded absolute path | 0.5 d | `grep -rn '/media/theboocock' screenfit/R screenfit/inst` returns nothing |
| 13 | Decide and act on §9.1–9.4 and §9.8 | — | user |

**Total ≈ 9 working days**, of which roughly half is verification rather than moving. The ratio
is deliberate: `ms_final5`'s two near-misses — a dropped `ot_loose` covariate and a
kernel-validation gate that checked 1 guide of 200 — both ran green, exited 0, and wrote
ordinary-looking output. A green run is not evidence. Byte-compare, and byte-compare against a
source tree that has first been shown to reproduce its own shipped output under the same
command.
