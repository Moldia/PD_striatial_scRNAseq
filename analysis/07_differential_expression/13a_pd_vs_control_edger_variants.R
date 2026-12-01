#!/usr/bin/env Rscript
# Why does covariate-aware pseudobulk find ~no PD-vs-Control DEGs? Fit variants per cell type x region:
#   V1 full model (as 05d)                       ~ PD + age + sex + PMI + bank
#   V2 no covariates                             ~ PD
#   V3 PD "Other" units vs controls              ~ PD + covariates (programme units removed from PD)
#   V4 PD UPR units vs controls
#   V5 PD Reactive units vs controls
#   V6 PD vs controls, controls restricted to "Other" (programme-carrying controls removed)
# Also returns edgeR common BCV (biological coefficient of variation) per fit.
# Usage: Rscript 13a_pd_vs_control_edger_variants.R <input_dir> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
a <- commandArgs(trailingOnly = TRUE); indir <- a[1]; outdir <- a[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
scl <- function(v) as.numeric(scale(v))
pb0 <- fread(cmd = paste("zcat", shQuote(file.path(indir, "pseudobulk_counts.csv.gz"))))
gn <- pb0[[1]]; pb0 <- as.matrix(pb0[, -1, with = FALSE]); rownames(pb0) <- gn
U <- fread(file.path(indir, "units.csv"))[n_cells >= 10]
U[, `:=`(age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), origin = factor(origin))]
U[, PD := factor(Condition, levels = c("Control", "PD"))]
variants <- list(
  V1_full = list(sel = rep(TRUE, nrow(U)), cov = TRUE),
  V2_nocov = list(sel = rep(TRUE, nrow(U)), cov = FALSE),
  V3_PDother_vs_ctrl = list(sel = U$Condition == "Control" | U$final_group == "Other", cov = TRUE),
  V4_PDupr_vs_ctrl = list(sel = U$Condition == "Control" | U$final_group == "UPR", cov = TRUE),
  V5_PDreactive_vs_ctrl = list(sel = U$Condition == "Control" | U$final_group == "Reactive", cov = TRUE),
  V6_PD_vs_ctrlOther = list(sel = U$Condition == "PD" | U$final_group == "Other", cov = TRUE))
summ <- list()
for (v in names(variants)) {
  d <- U[variants[[v]]$sel]
  npd <- sum(d$PD == "PD"); nct <- sum(d$PD == "Control")
  if (npd < 3 || nct < 3) next
  f <- "~ PD"
  if (variants[[v]]$cov) { f <- "~ PD + age_s + sex + pmi_s"; if (nlevels(droplevels(d$origin)) > 1) f <- paste(f, "+ origin") }
  des <- model.matrix(as.formula(f), data = droplevels(d))
  y <- DGEList(pb0[, d$unit]); keep <- filterByExpr(y, des); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, des); fit <- glmQLFit(y, des, robust = TRUE); q <- glmQLFTest(fit, coef = "PDPD")
  tt <- as.data.table(topTags(q, n = Inf)$table, keep.rownames = "gene")
  tt[, `:=`(variant = v, dataset = basename(indir))]
  fwrite(tt, file.path(outdir, paste0(basename(indir), "__", v, ".csv")))
  summ[[v]] <- data.table(dataset = basename(indir), variant = v, n_PD = npd, n_ctrl = nct, n_tested = nrow(tt),
                          n_FDR05 = sum(tt$FDR < 0.05), n_FDR10 = sum(tt$FDR < 0.10), BCV = sqrt(y$common.dispersion),
                          pi0 = min(1, mean(tt$PValue > 0.5) * 2))
  message(v, ": PD ", npd, " ctrl ", nct, " FDR<0.05 = ", sum(tt$FDR < 0.05), " BCV=", round(sqrt(y$common.dispersion), 3))
}
fwrite(rbindlist(summ), file.path(outdir, paste0(basename(indir), "__summary.csv")))
