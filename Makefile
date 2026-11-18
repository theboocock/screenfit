# screenfit: the CBE count model, reproducible in single commands.
#
#   make rpfit_121725      Josh's RP fit of 121725, which the rguide whitelist is read from
#   make rguides           the rguide whitelist
#   make screen_121725     size factors + refit for the first CBE screen
#   make screen_042326     the second
#   make glu               the GLUafterGAL condition arm (shipped, promiscuity-filtered)
#   make glu_unfiltered    the same arm from the raw count table -- what ms_final5 uses
#   make meta              inverse-variance meta of the two CBE screens
#   make longdata          tally -> longdata for both CBE screens and the GLU arm (results/)
#   make verify-longdata   identical() against the shipped longdata
#   make all               the two screens, glu and meta, in order (not longdata)
#   make verify            byte-compare the two CBE refits against the shipped files
#   make clean             remove results/ (does not touch the pipeline repo)
#
# Everything reads the pipeline repo read-only through DATA_ROOT and writes only
# under results/ here.

DATA_ROOT ?= /media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan
NTHREADS  ?= 16
R         := Rscript --vanilla
export SCREENFIT_DATA_ROOT = $(DATA_ROOT)

# LONGDATA_FROM=results builds the whole screen arm from screenprep's tallies inside
# this repo (what base_editor_manifest's `make screen` runs): longdata, the CBE RP fit,
# the rguide whitelist, the refits and the GLU arm. The default reads the shipped
# intermediates from DATA_ROOT instead.
LONGDATA_FROM ?= shipped
FROM_RESULTS = $(filter results,$(LONGDATA_FROM))

# The rguide whitelist defines the size factors. 980 non-targeting controls.
RGUIDES = $(if $(FROM_RESULTS),$(CURDIR)/results/rguides_only.csv,$(DATA_ROOT)/results/01_preprocessing/rguides_only.csv)
# Josh's doModels RP fit of the 121725 CBE screen: the whitelist is the candidate
# controls that got an estimate in it (scripts/rguides.R).
RP_FIT_121725 = $(if $(FROM_RESULTS),$(CURDIR)/results/screen_121725/CBE_min30min3RP.qs,$(DATA_ROOT)/data/121725_BE/CBE_min30min3RP.qs)
UNIVERSE  := data/frozen/guide_universe.txt
TWIST     := $(DATA_ROOT)/data/twist_order_oct18.tsv

SHIPPED_121725 := $(DATA_ROOT)/results/01_preprocessing/121725_BE/robust_poisson_refit/CBE_robust_poisson_rguides_only_refits.csv
SHIPPED_042326 := $(DATA_ROOT)/results/01_preprocessing/042326_BE/robust_poisson_refit/CBE_robust_poisson_rguides_only_refits.csv

.PHONY: all rpfit_121725 rguides longdata_depletion depletion longdata longdata_121725 longdata_042326 longdata_glu longdata_glu_unfiltered glu_unfiltered verify-longdata screen_121725 screen_042326 glu meta verify clean check-inputs

all: screen_121725 screen_042326 glu meta

# ---- input guard ------------------------------------------------------------
# Fail in two seconds rather than twenty minutes in.
check-inputs:
	@test -f "$(RGUIDES)" || { echo "MISSING rguide whitelist: $(RGUIDES)"; echo "  rebuild with analysis/01_preprocessing/robust_poisson_refit/shared/01_export_neutral_guides.R in the pipeline repo"; exit 1; }
	@test -f "$(TWIST)"   || { echo "MISSING twist order: $(TWIST)"; exit 1; }
	@echo "inputs present; rguides: $$(( $$(wc -l < "$(RGUIDES)") - 1 )) controls"

# ---- the rguide whitelist ----------------------------------------------------
# The candidate controls (a design fact, shipped in yeastedit) that got an estimate.
# Same 980 guides as $(RGUIDES); see the header of scripts/rguides.R. build/02_callset.R
# in base_editor_manifest reads this file.
rguides:
	@mkdir -p results
	$(R) scripts/rguides.R \
	    --candidates ../yeastedit/inst/extdata/rguide_names.txt \
	    --fit        "$(RP_FIT_121725)" \
	    --out        results/rguides_only.csv
# The fit it reads, rebuilt: scripts/rp_fit.R (the depletion fit's code) on the 121725
# CBE longdata. LONGDATA_FROM=results to fit the longdata built here.
rpfit_121725:
	$(R) scripts/rp_fit.R --longdata "$(call ld,121725)" --nthreads $(NTHREADS) \
	    --out results/screen_121725/CBE_min30min3RP.qs

# ---- the designed library, for the meta's guide filter ----------------------
$(UNIVERSE): $(TWIST)
	@mkdir -p $(dir $@)
	tail -n +2 "$(TWIST)" | cut -f1 > $@
	@echo "guide universe: $$(wc -l < $@) designed guides"

# ---- one screen = size factors, then refit ----------------------------------
# $(1) run id  $(2) data subdir (unused)  $(3) longdata path  $(4) output prefix
#
# size_factors.R is run without --fit, so it writes the size-factor table and stops.
# Until 2026-11-17 it was given the shipped RP fit to pick 100 guides (unseeded) for an
# offset-comparison diagnostic whose two files nothing read.
define RUN_SCREEN
	@mkdir -p results/$(1)
	$(R) scripts/size_factors.R \
	    --longdata   "$(3)" \
	    --result-dir "$(CURDIR)/results/$(1)" \
	    --prefix     "$(4)" \
	    --nthreads   $(NTHREADS) \
	    --rguides    "$(RGUIDES)"
	$(R) scripts/refit.R \
	    --longdata      "$(3)" \
	    --size-factors  "$(CURDIR)/results/$(1)/$(4)_count_normalization_size_factors.csv" \
	    --out-dir       "$(CURDIR)/results/$(1)" \
	    --out-name      "$(4)_robust_poisson_rguides_only_refits.csv" \
	    --offset-method rguides_only \
	    --min-effective 0 \
	    --nthreads      $(NTHREADS) \
	    --chunk-size    2000 \
	    --fdr           0.05
endef

# ---- tally -> longdata ------------------------------------------------------
# The step above the refit: screenprep's merged tally reshaped to one table per guide,
# with the min30min3 filters (scripts/longdata.R). Written under results/. The refits
# read the SHIPPED longdata unless LONGDATA_FROM=results, which runs the chain
# tally -> longdata -> refit inside this repo. 121725 ran the older version of the
# filter function -- see the header of scripts/longdata.R.
ld = $(if $(filter results,$(LONGDATA_FROM)),$(CURDIR)/results/screen_$(1)/CBE_longdata.qs,$(DATA_ROOT)/data/$(1)_BE/CBE_longdata.qs)
GLU_LONG = $(if $(filter results,$(LONGDATA_FROM)),$(CURDIR)/results/glu_afterGAL/CBE_GLUafterGAL_long.qs,$(DATA_ROOT)/data/081626_BE/CBE_GLUafterGAL_long.qs)

longdata_121725:
	$(R) scripts/longdata.R --tally "$(DATA_ROOT)/data/121725_BE/CBE.tally.qs" \
	    --out results/screen_121725/CBE_longdata.qs --off-before-barcode-filter
longdata_042326:
	$(R) scripts/longdata.R --tally "$(DATA_ROOT)/data/042326_BE/CBE.tally.qs" \
	    --out results/screen_042326/CBE_longdata.qs
# The GLU arm: same filters, from the batch's promiscuity-filtered count table, four
# of its samples with the 48 h galactose sample as t0, offsets from the rguides only,
# written flat because glu_fit.R reads it that way. See scripts/longdata.R.
GLU_SAMPLES := Amp39_S1,Amp45_S6,Amp47_S7,Amp50_S10
longdata_glu:
	$(R) scripts/longdata.R --count-table "$(DATA_ROOT)/data/081626_BE/CBE.filtered.umiCountTable.qs" \
	    --out results/glu_afterGAL/CBE_GLUafterGAL_long.qs \
	    --samples $(GLU_SAMPLES) --times 0,48,72,96 --offset-guides "$(RGUIDES)" --flat
longdata: longdata_121725 longdata_042326 longdata_glu
# The same arm from the RAW count table: no library whitelist, no promiscuity filter,
# i.e. processed like the two CBE screens. This is the fit ms_final5 uses (since
# 2026-11-11; see baseeditor/reports/glucose_promiscuity_2026-11-10/).
# CBE.umiCountTable.qs is the UMIs element of the batch's tally (081626_modeling.R), so
# LONGDATA_FROM=results reads the tally screenprep verified instead: identical() output
# (2026-11-17), but loading the whole 14-sample tally peaks at 84 GB, vs 47.5 GB.
GLU_RAW = $(if $(FROM_RESULTS),--tally "$(DATA_ROOT)/data/081626_BE/CBE.tally.qs",--count-table "$(DATA_ROOT)/data/081626_BE/CBE.umiCountTable.qs")
longdata_glu_unfiltered:
	$(R) scripts/longdata.R $(GLU_RAW) \
	    --out results/glu_afterGAL_unfiltered/CBE_GLUafterGAL_long.qs \
	    --samples $(GLU_SAMPLES) --times 0,48,72,96 --offset-guides "$(RGUIDES)" --flat

# The Cas9 guide-depletion screen (121725's third experiment): t = 0, 72, 96, the
# 121725 version of the filter, offsets over all guides. identical() to the shipped
# guide_depletion_longdata.qs. Then Josh's doModels(model.type='RP'), ported
# unchanged -- see the header of scripts/rp_fit.R for why it is not refit.R.
longdata_depletion:
	$(R) scripts/longdata.R --tally "$(DATA_ROOT)/data/121725_BE/guide_depletion.tally.qs" \
	    --out results/depletion/guide_depletion_longdata.qs --times 0,72,96 --off-before-barcode-filter
depletion: longdata_depletion
	$(R) scripts/rp_fit.R \
	    --longdata "$(CURDIR)/results/depletion/guide_depletion_longdata.qs" \
	    --array    "$(DATA_ROOT)/data/arrays/BE_array_101624.qs" \
	    --rguides  "$(DATA_ROOT)/data/arrays/base_editor_random_feb9.RDS" \
	    --nthreads $(NTHREADS) \
	    --out      results/depletion/guide_depletion_guide_statistic.csv

# identical() against the shipped longdata the shipped refits were fit on
verify-longdata:
	@for s in 121725 042326; do \
	  mine="results/screen_$$s/CBE_longdata.qs"; theirs="$(DATA_ROOT)/data/$${s}_BE/CBE_longdata.qs"; \
	  if [ ! -f "$$mine" ]; then echo "longdata_$$s: not built yet"; continue; fi; \
	  $(R) -e 'a<-qs::qread("'"$$mine"'");b<-qs::qread("'"$$theirs"'");cat("longdata_'"$$s"': ",if(identical(a,b))"IDENTICAL to shipped" else "DIFFERS from shipped","\n",sep="")'; \
	done
	@mine=results/glu_afterGAL/CBE_GLUafterGAL_long.qs; theirs="$(DATA_ROOT)/data/081626_BE/CBE_GLUafterGAL_long.qs"; \
	if [ ! -f "$$mine" ]; then echo "longdata_glu: not built yet"; else \
	  $(R) -e 'rq<-function(p) tryCatch(qs2::qs_read(p),error=function(e) qs::qread(p));a<-rq("'"$$mine"'");b<-rq("'"$$theirs"'");cat("longdata_glu: ",if(isTRUE(all.equal(a,b,check.attributes=FALSE)))"IDENTICAL to shipped (content; the shipped attributes are not rebuilt)" else "DIFFERS from shipped","\n",sep="")'; fi

screen_121725: check-inputs
	$(call RUN_SCREEN,screen_121725,data/121725_BE,$(call ld,121725),CBE)

screen_042326: check-inputs
	$(call RUN_SCREEN,screen_042326,data/042326_BE,$(call ld,042326),CBE)

# The GLU arm takes a different path, and not for a stylistic reason: its long table
# is one flat data.table carrying its own `off` column, not a list of per-guide
# tables, so scripts/refit.R cannot read it. Those offsets are already the sum of
# the 980 rguides over this arm's own four samples, to the integer, so there is no
# size-factor step to run either. See scripts/glu_fit.R for the evidence.
glu:
	@mkdir -p results/glu_afterGAL
	$(R) scripts/glu_fit.R \
	    --long     "$(GLU_LONG)" \
	    --nthreads $(NTHREADS) \
	    --out      results/glu_afterGAL/CBE_GLUafterGAL_refit.csv

# The unfiltered GLU arm. Copy the CSV to $(DATA_ROOT)/data/081626_BE/
# CBE_GLUafterGAL_unfiltered_RP.csv for ms_final5's freeze/09_glucose_arm.R.
glu_unfiltered: longdata_glu_unfiltered
	@mkdir -p results/glu_afterGAL_unfiltered
	$(R) scripts/glu_fit.R \
	    --long     "$(CURDIR)/results/glu_afterGAL_unfiltered/CBE_GLUafterGAL_long.qs" \
	    --nthreads $(NTHREADS) \
	    --out      results/glu_afterGAL_unfiltered/CBE_GLUafterGAL_refit.csv

meta: $(UNIVERSE)
	$(R) scripts/meta.R \
	    --manifest       config/screens_meta.tsv \
	    --guide-universe $(UNIVERSE) \
	    --out            results/meta/CBE_screen_meta.csv

# ---- the acceptance test ----------------------------------------------------
# A green run proves nothing. These two files are the paper's callset; if a refit
# does not reproduce them byte for byte, something moved.
verify:
	@for s in 121725 042326; do \
	  mine="results/screen_$$s/CBE_robust_poisson_rguides_only_refits.csv"; \
	  case $$s in 121725) theirs="$(SHIPPED_121725)";; 042326) theirs="$(SHIPPED_042326)";; esac; \
	  if [ ! -f "$$mine" ]; then echo "screen_$$s: not built yet"; continue; fi; \
	  if cmp -s "$$mine" "$$theirs"; then echo "screen_$$s: IDENTICAL to shipped"; \
	  else echo "screen_$$s: DIFFERS from shipped"; \
	       Rscript --vanilla -e 'a<-data.table::fread("'"$$mine"'");b<-data.table::fread("'"$$theirs"'");m<-merge(a,b,by="guide");cat(sprintf("  %d shared guides, max |d estimate| = %.3g, max |d se| = %.3g\n",nrow(m),max(abs(m$$estimate.x-m$$estimate.y),na.rm=TRUE),max(abs(m$$std.error.x-m$$std.error.y),na.rm=TRUE)))'; \
	  fi; \
	done
	@$(R) scripts/verify_glu.R

clean:
	rm -rf results
