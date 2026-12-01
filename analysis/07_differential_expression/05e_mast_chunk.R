#!/usr/bin/env Rscript
# Chunked version of the MAST models of 05b_mast_edger.R, for the datasets whose full fit exceeds the 24 h SLURM limit
# (PD vs Control with all donors). Same inputs, covariates and models as 05b:
#   MAST_fixed: ~ group + cdr + age + sex + pmi + origin                 (bayesglm + ebayes; run whole, mode "fixed")
#   MAST_RE:    ~ group + cdr + age + sex + pmi + origin + (1|unit)      (glmer; genes detected in >= 10% of cells)
# For MAST_RE the gene set is split into <nchunks> contiguous chunks fitted in separate jobs (mode "re"); p values are
# combined and BH-adjusted over all genes by 05f_mast_merge_chunks.py, which writes the standard <tag>__MAST_RE.csv.
# Usage: Rscript 05e_mast_chunk.R <input_dir> <comparison> <out_dir> <ncores> <mode: re|fixed> [<chunk> <nchunks>]
suppressPackageStartupMessages({ library(MAST); library(Matrix); library(data.table); library(SingleCellExperiment) })
args <- commandArgs(trailingOnly = TRUE)
indir <- args[1]; comp <- args[2]; outdir <- args[3]; ncores <- as.integer(args[4]); mode <- args[5]
chunk <- if (length(args) >= 6) as.integer(args[6]) else 0L; nchunks <- if (length(args) >= 7) as.integer(args[7]) else 1L
options(mc.cores = ncores); set.seed(0)
tag <- paste0(basename(indir), "__", comp)
chunk_dir <- file.path(outdir, "chunks"); dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
message("== ", tag, " mode ", mode, " chunk ", chunk, "/", nchunks)

X <- as(readMM(file.path(indir, "counts.mtx")), "CsparseMatrix")
genes <- fread(file.path(indir, "genes.txt"), header = FALSE)$V1
cells <- fread(file.path(indir, "cells.csv")); setnames(cells, 1, "cell"); cells[, cell := as.character(cell)]
rownames(X) <- genes; colnames(X) <- cells$cell
if (comp == "PD_vs_Control") {
  cells[, group := factor(Condition, levels = c("Control", "PD"))]
} else {
  target <- sub("_vs_Other", "", comp)
  cells <- cells[final_group %in% c(target, "Other")]
  cells[, group := factor(final_group, levels = c("Other", target))]
}
X <- X[, cells$cell]
scl <- function(v) as.numeric(scale(v))
cells[, `:=`(cdr_s = scl(cdr), age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), origin = factor(origin))]
form_fixed <- "~ group + cdr_s + age_s + sex + pmi_s"
if (nlevels(droplevels(cells$origin)) > 1) form_fixed <- paste(form_fixed, "+ origin")
lib <- colSums(X)
coef_name <- paste0("group", levels(cells$group)[2])
cdat <- as.data.frame(cells); rownames(cdat) <- cdat$cell

if (mode == "re") {
  freq <- rowMeans(X > 0)
  g_re <- genes[freq >= 0.10]
  idx <- split(seq_along(g_re), cut(seq_along(g_re), nchunks, labels = FALSE))[[chunk + 1]]
  g <- g_re[idx]
  formula <- paste(form_fixed, "+ (1|unit)"); method <- "glmer"; label <- "MAST_RE"
} else {
  g <- genes; formula <- form_fixed; method <- "bayesglm"; label <- "MAST_fixed"
}
logcpm <- log2(t(t(X[g, , drop = FALSE]) / lib) * 1e6 + 1)
sca <- FromMatrix(as.matrix(logcpm), cData = cdat, fData = data.frame(primerid = g, row.names = g), check_sanity = FALSE)
t0 <- Sys.time()
fit <- if (method == "glmer") zlm(as.formula(formula), sca, method = "glmer", ebayes = FALSE, strictConvergence = FALSE) else
  zlm(as.formula(formula), sca, method = "bayesglm", ebayes = TRUE)
s <- summary(fit, doLRT = coef_name, logFC = TRUE)$datatable
h <- s[contrast == coef_name & component == "H", .(primerid, p_hurdle = `Pr(>Chisq)`)]
lfc <- s[contrast == coef_name & component == "logFC", .(primerid, logFC = coef, ci.hi, ci.lo)]
res <- merge(h, lfc, by = "primerid")
res[, `:=`(method = label, comparison = comp, dataset = basename(indir))]
message(label, " chunk done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; ", nrow(res), " genes")
if (mode == "re") {
  fwrite(res, file.path(chunk_dir, sprintf("%s__MAST_RE__chunk%02d_of_%02d.csv", tag, chunk, nchunks)))
} else {
  res[, padj := p.adjust(p_hurdle, "BH")]
  fwrite(res[order(p_hurdle)], file.path(outdir, paste0(tag, "__MAST_fixed.csv")))
}
