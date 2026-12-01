#!/usr/bin/env Rscript
# Genome-wide DE between amyloid-positive (Thal >= 1) and amyloid-free (Thal 0) donors, per cell type, with both
# regions pooled to gain power (step 20b fitted each region separately and found no gene at FDR < 0.05).
# limma-voom on donor x region pseudobulks (inputs of step 05; samples with >= 10 nuclei), donor as a blocking factor
# (duplicateCorrelation), TMM normalisation, filterByExpr.
#   PD   : PD donors with a recorded Thal phase     ~ amyloid + region + age + sex + pmi
#   ALL  : all donors with a recorded Thal phase    ~ amyloid + condition + region + age + sex + pmi
# Brain bank is not modelled (Thal is recorded almost only for Harvard donors).
# Usage: Rscript 22_amyloid_de_limma.R <celltype> <donor_amyloid.csv> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(limma) })
a <- commandArgs(trailingOnly = TRUE); ct <- a[1]; dfile <- a[2]; outdir <- a[3]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
base <- "results/05_de/inputs"
rd <- function(reg) {
  d <- file.path(base, paste0(ct, "_", reg))
  pb <- fread(cmd = paste("zcat", shQuote(file.path(d, "pseudobulk_counts.csv.gz"))))
  g <- pb[[1]]; m <- as.matrix(pb[, -1, with = FALSE]); rownames(m) <- g
  list(m = m, u = fread(file.path(d, "units.csv")))
}
P <- rd("Putamen"); C <- rd("Caudate")
genes <- intersect(rownames(P$m), rownames(C$m))
M <- cbind(P$m[genes, ], C$m[genes, ])
U <- rbind(P$u, C$u, fill = TRUE)[n_cells >= 10]
D <- fread(dfile); setnames(D, 1, "Subject"); D[, Subject := as.character(Subject)]
U[, Subject := as.character(Subject)]
U <- merge(U, D[, .(Subject, thal)], by = "Subject")[!is.na(thal)]
scl <- function(v) as.numeric(scale(v))
fit_one <- function(U, label) {
  U <- copy(U)
  U[, `:=`(age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), Region = factor(Region),
           amyloid = factor(ifelse(thal >= 1, "pos", "neg"), levels = c("neg", "pos")),
           Condition = factor(Condition, levels = c("Control", "PD")))]
  f <- if (label == "PD") ~ amyloid + Region + age_s + sex + pmi_s else ~ amyloid + Condition + Region + age_s + sex + pmi_s
  X <- model.matrix(f, data = U)
  y <- DGEList(M[, U$unit, drop = FALSE])
  keep <- filterByExpr(y, X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  v <- voom(y, X)
  cor <- duplicateCorrelation(v, X, block = U$Subject)$consensus.correlation
  v <- voom(y, X, block = U$Subject, correlation = cor)
  cor <- duplicateCorrelation(v, X, block = U$Subject)$consensus.correlation
  fit <- eBayes(lmFit(v, X, block = U$Subject, correlation = cor), robust = TRUE)
  tt <- topTable(fit, coef = "amyloidpos", number = Inf, sort.by = "P")
  dt <- data.table(gene = rownames(tt), tt)
  dt[, `:=`(celltype = ct, model = label, n_samples = nrow(U), n_donors = uniqueN(U$Subject),
            n_donors_pos = uniqueN(U[thal >= 1]$Subject), n_donors_neg = uniqueN(U[thal == 0]$Subject),
            donor_correlation = cor)]
  dt
}
out <- rbind(fit_one(U[Condition == "PD"], "PD"), fit_one(U, "ALL"))
fwrite(out, file.path(outdir, paste0(ct, "__amyloid_limma.csv")))
print(out[, .(n_FDR05 = sum(adj.P.Val < 0.05), n_FDR10 = sum(adj.P.Val < 0.1), n_p001 = sum(P.Value < 0.001),
              n_samples = n_samples[1], donors = n_donors[1], pos = n_donors_pos[1], neg = n_donors_neg[1],
              rho = round(donor_correlation[1], 2)), by = .(celltype, model)])
print(out[model == "ALL"][order(P.Value)][1:20, .(gene, logFC, AveExpr, t, P.Value, adj.P.Val)])
