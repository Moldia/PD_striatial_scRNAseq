#!/usr/bin/env Rscript
# Striatal TH loss vs glial transcriptional profiles (Reviewer 1, comment 10; requested by Sergio 2026-10-20).
# limma-voom on the donor x region pseudobulks of step 05 (samples with >= 10 nuclei) of the sequenced donors with TH
# IHC (35a/35b), both regions pooled, donor as a blocking factor (duplicateCorrelation). Predictor: TH depletion =
# -log10(TH+ area %) of the same region (positive logFC = higher where TH is lost). Models:
#   all_unadj  ~ depletion + region                 (all samples; includes the PD vs control difference)
#   all_adj    ~ depletion + condition + region     (all samples; TH beyond disease status)
#   pd_only    ~ depletion + region                 (PD samples)
# each with and without A7 caudate (A7_Caudate: small hand-drawn ROI, 21% TH+ vs 0.13% in its putamen).
# Usage: Rscript 35d_th_de.R <celltype> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(limma) })
raw <- local({  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)
  k <- read.delim(Sys.getenv("PD_DONOR_CODES", "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/config/donor_codes.tsv"), colClasses = "character")
  function(code) k$raw_id[match(code, k$code)]
})
a <- commandArgs(trailingOnly = TRUE); ct <- a[1]; outdir <- a[2]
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
U0 <- rbind(P$u, C$u, fill = TRUE)[n_cells >= 10]
TH <- fread("results/35_th/th_units_table.csv")[, .(unit, th_pos_pct, condition)]
U0 <- merge(U0, TH, by = "unit")
U0[, `:=`(Subject = as.character(Subject), Region = factor(Region), depletion = -log10(th_pos_pct),
          cond = factor(condition, levels = c("Control", "PD")))]
models <- list(all_unadj = ~ depletion + Region, all_adj = ~ depletion + cond + Region, pd_only = ~ depletion + Region)
res <- list(); cams <- list()
md <- "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/modules_sc"
mods <- list(astro_UPR_m1 = "astrocytes/module1.csv", astro_Reactive_m22 = "astrocytes/module22.csv",
             micro_UPR_m9 = "microglia/module9.csv", micro_Reactive_m5 = "microglia/module5.csv")
for (mn in names(models)) for (sens in c(FALSE, TRUE)) {
  U <- copy(U0)
  if (mn == "pd_only") U <- U[cond == "PD"]
  if (sens) U <- U[unit != paste0(raw("A7"), "_Caudate")]
  X <- model.matrix(models[[mn]], data = U)
  y <- DGEList(M[, U$unit, drop = FALSE])
  keep <- filterByExpr(y, X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  v <- voom(y, X)
  cor <- duplicateCorrelation(v, X, block = U$Subject)$consensus.correlation
  v <- voom(y, X, block = U$Subject, correlation = cor)
  cor <- duplicateCorrelation(v, X, block = U$Subject)$consensus.correlation
  fit <- eBayes(lmFit(v, X, block = U$Subject, correlation = cor), robust = TRUE)
  tt <- topTable(fit, coef = "depletion", number = Inf, sort.by = "P")
  dt <- data.table(gene = rownames(tt), tt)
  dt[, `:=`(celltype = ct, model = mn, without_A7C = sens, n_samples = nrow(U), n_donors = uniqueN(U$Subject),
            n_pd = sum(U$cond == "PD"), donor_correlation = cor)]
  res[[length(res) + 1]] <- dt
  idx <- lapply(mods, function(f) which(rownames(v) %in% fread(file.path(md, f))$Gene))
  # modules are co-expression modules: estimate the inter-gene correlation instead of camera's default 0.01
  cam <- camera(v, idx, X, contrast = which(colnames(X) == "depletion"), inter.gene.cor = NA)
  cams[[length(cams) + 1]] <- data.table(set = rownames(cam), cam, celltype = ct, model = mn, without_A7C = sens)
  cat(sprintf("%s %s sens=%s n=%d donors=%d rho=%.2f FDR05=%d FDR10=%d p001=%d\n", ct, mn, sens, nrow(U),
              uniqueN(U$Subject), cor, sum(dt$adj.P.Val < 0.05), sum(dt$adj.P.Val < 0.1), sum(dt$P.Value < 0.001)))
}
fwrite(rbindlist(res), file.path(outdir, paste0(ct, "__th_depletion_limma.csv.gz")))
fwrite(rbindlist(cams), file.path(outdir, paste0(ct, "__th_depletion_camera.csv")))
