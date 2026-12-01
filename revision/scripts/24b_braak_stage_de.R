#!/usr/bin/env Rscript
# Reviewer 1, comment 4: expression differences between PD donors at LB Braak 4-5 and at LB Braak 3, per cell type.
# limma-voom on donor x region pseudobulks (inputs of step 05; samples with >= 10 nuclei), both regions pooled, donor as
# a blocking factor (duplicateCorrelation), covariates region, age, sex, PMI and brain bank.
# Usage: Rscript 24b_braak_stage_de.R <celltype> <donor_stage.csv> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(limma) })
a <- commandArgs(trailingOnly = TRUE); ct <- a[1]; dfile <- a[2]; outdir <- a[3]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
rd <- function(reg) {
  d <- file.path("results/05_de/inputs", paste0(ct, "_", reg))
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
U <- merge(U, D[, .(Subject, stage_group)], by = "Subject")[stage_group %in% c("PD Braak 3", "PD Braak 4–5")]
scl <- function(v) as.numeric(scale(v))
U[, `:=`(age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), Region = factor(Region), origin = factor(origin),
         late = factor(ifelse(stage_group == "PD Braak 3", "B3", "B45"), levels = c("B3", "B45")))]
X <- model.matrix(~ late + Region + age_s + sex + pmi_s + origin, data = U)
y <- DGEList(M[, U$unit, drop = FALSE])
keep <- filterByExpr(y, X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
v <- voom(y, X)
cor <- duplicateCorrelation(v, X, block = U$Subject)$consensus.correlation
v <- voom(y, X, block = U$Subject, correlation = cor)
cor <- duplicateCorrelation(v, X, block = U$Subject)$consensus.correlation
fit <- eBayes(lmFit(v, X, block = U$Subject, correlation = cor), robust = TRUE)
tt <- topTable(fit, coef = "lateB45", number = Inf, sort.by = "P")
dt <- data.table(gene = rownames(tt), tt)
dt[, `:=`(celltype = ct, n_samples = nrow(U), n_donors_B3 = uniqueN(U[late == "B3"]$Subject),
          n_donors_B45 = uniqueN(U[late == "B45"]$Subject), donor_correlation = cor)]
fwrite(dt, file.path(outdir, paste0(ct, "__braak45_vs_3_limma.csv")))
print(dt[, .(n_FDR05 = sum(adj.P.Val < 0.05), n_FDR10 = sum(adj.P.Val < 0.1), n_p001 = sum(P.Value < 0.001),
             samples = n_samples[1], B3 = n_donors_B3[1], B45 = n_donors_B45[1], rho = round(donor_correlation[1], 2))])
print(dt[1:15, .(gene, logFC, t, P.Value, adj.P.Val)])
# program modules (camera accounts for inter-gene correlation); astrocyte and microglia modules tested in every cell type
md <- "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/modules_sc"
mods <- list(astro_UPR_m1 = "astrocytes/module1.csv", astro_Reactive_m22 = "astrocytes/module22.csv",
             micro_UPR_m9 = "microglia/module9.csv", micro_Reactive_m5 = "microglia/module5.csv")
idx <- lapply(mods, function(f) which(rownames(v) %in% fread(file.path(md, f))$Gene))
cam <- camera(v, idx, X, contrast = which(colnames(X) == "lateB45"))
cam <- data.table(set = rownames(cam), cam, celltype = ct)
fwrite(cam, file.path(outdir, paste0(ct, "__braak45_vs_3_camera.csv")))
print(cam)
