#!/usr/bin/env Rscript
# Covariate-aware DE for R1.9 / R3 P22.
#   MAST hurdle model (primary):  ~ group + cdr + age + sex + pmi + origin           (fixed, bayesglm + ebayes)
#   MAST mixed model (primary-RE): ~ group + cdr + age + sex + pmi + origin + (1|unit)  (glmer; donor x region RE)
#   edgeR pseudobulk (check):      ~ group + age + sex + pmi + origin on per-unit summed counts (QL F-test)
# Usage: Rscript 05b_mast_edger.R <input_dir> <comparison> <out_dir> <ncores>
#   comparison: PD_vs_Control | UPR_vs_Other | Reactive_vs_Other
suppressPackageStartupMessages({
  library(MAST); library(Matrix); library(data.table); library(edgeR); library(SingleCellExperiment)
})
args <- commandArgs(trailingOnly = TRUE)
indir <- args[1]; comp <- args[2]; outdir <- args[3]; ncores <- as.integer(args[4])
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
options(mc.cores = ncores)
set.seed(0)
tag <- paste0(basename(indir), "__", comp)
message("== ", tag)

X <- as(readMM(file.path(indir, "counts.mtx")), "CsparseMatrix")
genes <- fread(file.path(indir, "genes.txt"), header = FALSE)$V1
cells <- fread(file.path(indir, "cells.csv"))
setnames(cells, 1, "cell"); cells[, cell := as.character(cell)]
rownames(X) <- genes; colnames(X) <- cells$cell

if (comp == "PD_vs_Control") {
  cells[, group := factor(Condition, levels = c("Control", "PD"))]
} else {
  target <- sub("_vs_Other", "", comp)
  cells <- cells[final_group %in% c(target, "Other")]
  cells[, group := factor(final_group, levels = c("Other", target))]
}
X <- X[, cells$cell]
units_per_group <- cells[, .(n = uniqueN(unit)), by = group]
message("units per group: ", paste(units_per_group$group, units_per_group$n, collapse = "; "))
if (min(units_per_group$n) < 3) { message("too few units, skipping"); quit(save = "no") }

scl <- function(v) as.numeric(scale(v))
cells[, `:=`(cdr_s = scl(cdr), age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), origin = factor(origin))]
form_fixed <- "~ group + cdr_s + age_s + sex + pmi_s"
if (nlevels(droplevels(cells$origin)) > 1) form_fixed <- paste(form_fixed, "+ origin")

# ---------------------------------------------------------------- MAST
lib <- colSums(X)
logcpm <- log2(t(t(X) / lib) * 1e6 + 1)
cdat <- as.data.frame(cells); rownames(cdat) <- cdat$cell
sca <- FromMatrix(as.matrix(logcpm), cData = cdat, fData = data.frame(primerid = genes, row.names = genes),
                  check_sanity = FALSE)
coef_name <- paste0("group", levels(cells$group)[2])

run_mast <- function(sca, formula, method, label) {
  t0 <- Sys.time()
  fit <- if (method == "glmer") {
    zlm(as.formula(formula), sca, method = "glmer", ebayes = FALSE, strictConvergence = FALSE)
  } else {
    zlm(as.formula(formula), sca, method = "bayesglm", ebayes = TRUE)
  }
  s <- summary(fit, doLRT = coef_name, logFC = TRUE)$datatable
  h <- s[contrast == coef_name & component == "H", .(primerid, p_hurdle = `Pr(>Chisq)`)]
  lfc <- s[contrast == coef_name & component == "logFC", .(primerid, logFC = coef, ci.hi, ci.lo)]
  res <- merge(h, lfc, by = "primerid")
  res[, padj := p.adjust(p_hurdle, "BH")]
  res[, `:=`(method = label, comparison = comp, dataset = basename(indir))]
  message(label, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; ",
          sum(res$padj < 0.05 & abs(res$logFC) > 0.25, na.rm = TRUE), " DEGs (padj<0.05,|log2FC|>0.25)")
  res[order(p_hurdle)]
}

res_fixed <- run_mast(sca, form_fixed, "bayesglm", "MAST_fixed")
fwrite(res_fixed, file.path(outdir, paste0(tag, "__MAST_fixed.csv")))

# mixed model on genes detected in >= 10% of cells (runtime); unit random effect
freq <- rowMeans(assay(sca) > 0)
sca_re <- sca[freq >= 0.10, ]
res_re <- run_mast(sca_re, paste(form_fixed, "+ (1|unit)"), "glmer", "MAST_RE")
fwrite(res_re, file.path(outdir, paste0(tag, "__MAST_RE.csv")))

# ---------------------------------------------------------------- edgeR pseudobulk
pb <- fread(file.path(indir, "pseudobulk_counts.csv.gz"))
gn <- pb[[1]]; pb <- as.matrix(pb[, -1, with = FALSE]); rownames(pb) <- gn
units <- fread(file.path(indir, "units.csv"))
units <- units[n_cells >= 10]
if (comp == "PD_vs_Control") {
  units[, group := factor(Condition, levels = c("Control", "PD"))]
} else {
  units <- units[final_group %in% c(target, "Other")]
  units[, group := factor(final_group, levels = c("Other", target))]
}
pb <- pb[, units$unit]
units[, `:=`(age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), origin = factor(origin))]
f_pb <- "~ group + age_s + sex + pmi_s"
if (nlevels(droplevels(units$origin)) > 1) f_pb <- paste(f_pb, "+ origin")
design <- model.matrix(as.formula(f_pb), data = units)
y <- DGEList(pb); keep <- filterByExpr(y, design); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- estimateDisp(y, design); fit <- glmQLFit(y, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = coef_name)
tt <- as.data.table(topTags(qlf, n = Inf)$table, keep.rownames = "primerid")
setnames(tt, c("logFC", "PValue", "FDR"), c("logFC", "p", "padj"))
tt[, `:=`(method = "edgeR_pseudobulk", comparison = comp, dataset = basename(indir))]
fwrite(tt, file.path(outdir, paste0(tag, "__edgeR_pseudobulk.csv")))
message("edgeR: ", sum(tt$padj < 0.05), " DEGs (FDR<0.05); units ", nrow(units))
message("DONE ", tag)
