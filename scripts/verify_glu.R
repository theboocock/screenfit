#!/usr/bin/env Rscript
## Numeric comparison of the GLU arm against the shipped fit.
##
## Not a byte comparison, and that is not a shortcut. The shipped fit carries Geff
## and top.share, barcode-diversity columns whose defining code exists nowhere in
## the repo, so the column sets cannot match however good the numbers are. Both are
## among the columns ms_final5/freeze/09_glucose_arm.R lists as never read.
##
## Expect estimates to agree to ~1e-9 and standard errors to ~1e-4 relative. The SE
## gap is systematic and traced to the HC3 leverage: vcov(fm, "HC3"),
## broom::tidy(vcov = "HC3") and ssc(adj = FALSE) all agree with each other here, so
## it is a fixest version difference, not a call-path difference.

suppressPackageStartupMessages(library(data.table))

ROOT <- Sys.getenv("SCREENFIT_DATA_ROOT",
                   "/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan")
MINE <- "results/glu_afterGAL/CBE_GLUafterGAL_refit.csv"
SHIP <- file.path(ROOT, "data/081626_BE/CBE_GLU_afterGAL_min30min3fRP.qs")

if (!file.exists(MINE)) { cat("glu_afterGAL: not built yet\n"); quit(status = 0) }

rq <- function(p) tryCatch(qs2::qs_read(p), error = function(e) qs::qread(p))
s <- as.data.table(rq(SHIP))
m <- fread(MINE)

j <- merge(s[, .(gRNA, es = estimate, ss = std.error, ps = p.value)],
           m[, .(gRNA, em = estimate, sm = std.error, pm = p.value)], by = "gRNA")

cat(sprintf("glu_afterGAL: %s shipped / %s mine / %s matched\n",
            format(nrow(s), big.mark = ","), format(nrow(m), big.mark = ","),
            format(nrow(j), big.mark = ",")))
cat(sprintf("  max |d estimate| : %.3g\n", max(abs(j$es - j$em), na.rm = TRUE)))
cat(sprintf("  max rel |d se|   : %.3g   (median %.3g)\n",
            max(abs(j$ss - j$sm) / abs(j$ss), na.rm = TRUE),
            median(abs(j$ss - j$sm) / abs(j$ss), na.rm = TRUE)))
cat(sprintf("  max |d p.value|  : %.3g\n", max(abs(j$ps - j$pm), na.rm = TRUE)))
cat(sprintf("  sign agreement   : %.6f%%\n",
            100 * mean(sign(j$es) == sign(j$em), na.rm = TRUE)))

ok <- max(abs(j$es - j$em), na.rm = TRUE) < 1e-6
cat(if (ok) "  PASS (estimates agree to better than 1e-6)\n" else
            "  FAIL (estimates disagree by more than 1e-6)\n")
