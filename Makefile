# screenfit: the CBE count model, reproducible in single commands.
#
#   make screen_121725     size factors + refit for the first CBE screen
#   make screen_042326     the second
#   make glu               the GLUafterGAL condition arm
#   make meta              inverse-variance meta of the two CBE screens
#   make all               all of the above, in order
#   make verify            byte-compare the two CBE refits against the shipped files
#   make clean             remove results/ (does not touch the pipeline repo)
#
# Everything reads the pipeline repo read-only through DATA_ROOT and writes only
# under results/ here.

DATA_ROOT ?= /media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan
NTHREADS  ?= 16
R         := Rscript --vanilla
export SCREENFIT_DATA_ROOT = $(DATA_ROOT)

# The rguide whitelist defines the size factors. 980 non-targeting controls.
RGUIDES   := $(DATA_ROOT)/results/01_preprocessing/rguides_only.csv
UNIVERSE  := data/frozen/guide_universe.txt
TWIST     := $(DATA_ROOT)/data/twist_order_oct18.tsv

SHIPPED_121725 := $(DATA_ROOT)/results/01_preprocessing/121725_BE/robust_poisson_refit/CBE_robust_poisson_rguides_only_refits.csv
SHIPPED_042326 := $(DATA_ROOT)/results/01_preprocessing/042326_BE/robust_poisson_refit/CBE_robust_poisson_rguides_only_refits.csv

.PHONY: all screen_121725 screen_042326 glu meta verify clean check-inputs

all: screen_121725 screen_042326 glu meta

# ---- input guard ------------------------------------------------------------
# Fail in two seconds rather than twenty minutes in.
check-inputs:
	@test -f "$(RGUIDES)" || { echo "MISSING rguide whitelist: $(RGUIDES)"; echo "  rebuild with analysis/01_preprocessing/robust_poisson_refit/shared/01_export_neutral_guides.R in the pipeline repo"; exit 1; }
	@test -f "$(TWIST)"   || { echo "MISSING twist order: $(TWIST)"; exit 1; }
	@echo "inputs present; rguides: $$(( $$(wc -l < "$(RGUIDES)") - 1 )) controls"

# ---- the designed library, for the meta's guide filter ----------------------
$(UNIVERSE): $(TWIST)
	@mkdir -p $(dir $@)
	tail -n +2 "$(TWIST)" | cut -f1 > $@
	@echo "guide universe: $$(wc -l < $@) designed guides"

# ---- one screen = size factors, then refit ----------------------------------
# $(1) run id  $(2) data subdir  $(3) longdata file  $(4) output prefix  $(5) existing fit
#
# $(5) is only the guide list for the 100-guide offset-comparison diagnostic that
# size_factors.R runs after writing the table. It does not enter the refit. It is
# still required, because the script reads it unconditionally at line 248.
define RUN_SCREEN
	@mkdir -p results/$(1)
	$(R) scripts/size_factors.R \
	    --longdata   "$(DATA_ROOT)/$(2)/$(3)" \
	    --fit        "$(DATA_ROOT)/$(2)/$(5)" \
	    --result-dir "$(CURDIR)/results/$(1)" \
	    --prefix     "$(4)" \
	    --max-guides 100 \
	    --nthreads   $(NTHREADS) \
	    --rguides    "$(RGUIDES)"
	$(R) scripts/refit.R \
	    --longdata      "$(DATA_ROOT)/$(2)/$(3)" \
	    --size-factors  "$(CURDIR)/results/$(1)/$(4)_count_normalization_size_factors.csv" \
	    --out-dir       "$(CURDIR)/results/$(1)" \
	    --out-name      "$(4)_robust_poisson_rguides_only_refits.csv" \
	    --offset-method rguides_only \
	    --min-effective 0 \
	    --nthreads      $(NTHREADS) \
	    --chunk-size    2000 \
	    --fdr           0.05
endef

screen_121725: check-inputs
	$(call RUN_SCREEN,screen_121725,data/121725_BE,CBE_longdata.qs,CBE,CBE_min30min3RP.qs)

screen_042326: check-inputs
	$(call RUN_SCREEN,screen_042326,data/042326_BE,CBE_longdata.qs,CBE,CBE_min30min3RP.qs)

# The GLU arm takes a different path, and not for a stylistic reason: its long table
# is one flat data.table carrying its own `off` column, not a list of per-guide
# tables, so scripts/refit.R cannot read it. Those offsets are already the sum of
# the 980 rguides over this arm's own four samples, to the integer, so there is no
# size-factor step to run either. See scripts/glu_fit.R for the evidence.
glu:
	@mkdir -p results/glu_afterGAL
	$(R) scripts/glu_fit.R \
	    --nthreads $(NTHREADS) \
	    --out      results/glu_afterGAL/CBE_GLUafterGAL_refit.csv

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
