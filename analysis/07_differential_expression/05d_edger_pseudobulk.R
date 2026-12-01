#!/usr/bin/env Rscript
# edgeR pseudobulk DE only (same model as the edgeR block of 05b_mast_edger.R), run as a separate fast job so the
# donor-level result does not depend on the long MAST mixed-model fits finishing.
#   ~ group + age + sex + pmi + origin on per-unit (donor x region) summed counts; units with >= 10 cells; QL F-test.
# Usage: Rscript 05d_edger_pseudobulk.R <input_dir> <comparison> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
args <- commandArgs(trailingOnly = TRUE)
indir <- args[1]; comp <- args[2]; outdir <- args[3]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tag <- paste0(basename(indir), "__", comp)
scl <- function(v) as.numeric(scale(v))

pb <- fread(cmd = paste("zcat", shQuote(file.path(indir, "pseudobulk_counts.csv.gz"))))  # R.utils not in env
gn <- pb[[1]]; pb <- as.matrix(pb[, -1, with = FALSE]); rownames(pb) <- gn
units <- fread(file.path(indir, "units.csv"))
units <- units[n_cells >= 10]
if (comp == "PD_vs_Control") {
  units[, group := factor(Condition, levels = c("Control", "PD"))]
} else {
  target <- sub("_vs_Other", "", comp)
  units <- units[final_group %in% c(target, "Other")]
  units[, group := factor(final_group, levels = c("Other", target))]
}
n_per <- units[, .N, by = group]
message(tag, " units: ", paste(n_per$group, n_per$N, collapse = "; "))
if (min(n_per$N) < 3) { message("too few units, skipping"); quit(save = "no") }
pb <- pb[, units$unit]
units[, `:=`(age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), origin = factor(origin))]
f_pb <- "~ group + age_s + sex + pmi_s"
if (nlevels(droplevels(units$origin)) > 1) f_pb <- paste(f_pb, "+ origin")
design <- model.matrix(as.formula(f_pb), data = units)
coef_name <- paste0("group", levels(units$group)[2])
y <- DGEList(pb); keep <- filterByExpr(y, design); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- estimateDisp(y, design); fit <- glmQLFit(y, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = coef_name)
tt <- as.data.table(topTags(qlf, n = Inf)$table, keep.rownames = "primerid")
setnames(tt, c("PValue", "FDR"), c("p", "padj"))
tt[, `:=`(method = "edgeR_pseudobulk", comparison = comp, dataset = basename(indir))]
fwrite(tt, file.path(outdir, paste0(tag, "__edgeR_pseudobulk.csv")))
message("edgeR: ", sum(tt$padj < 0.05), " genes FDR<0.05 of ", nrow(tt), " tested")
