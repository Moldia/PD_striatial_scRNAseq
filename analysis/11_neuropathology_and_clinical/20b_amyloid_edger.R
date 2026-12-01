#!/usr/bin/env Rscript
# Expression differences between amyloid-negative (Thal 0) and amyloid-positive (Thal >= 1) PD donors.
# edgeR quasi-likelihood on donor x region pseudobulks (inputs of step 05), PD units with a recorded Thal phase.
#   A  binary:  ~ amyloid + age + sex + pmi        (amyloid = Thal >= 1)
#   B  ordinal: ~ thal + age + sex + pmi           (Thal 0-5 as a linear term)
#   C  binary adjusted for donor group: ~ amyloid + UPR + Reactive + age + sex + pmi
#      (does amyloid relate to expression beyond the donor-group composition?)
# Gene-set tests: edgeR camera (accounts for inter-gene correlation) for the program modules, heat-shock and DAM genes.
# Brain bank is not modelled: Thal is recorded almost only for Harvard donors (bank and Thal availability coincide).
# Each model is fitted with and without E8 (the one UPR-high donor with amyloid).
# Usage: Rscript 20b_amyloid_edger.R <input_dir> <donor_amyloid.csv> <out_dir>
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
raw <- local({  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)
  k <- read.delim(Sys.getenv("PD_DONOR_CODES", "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/config/donor_codes.tsv"), colClasses = "character")
  function(code) k$raw_id[match(code, k$code)]
})
a <- commandArgs(trailingOnly = TRUE); indir <- a[1]; dfile <- a[2]; outdir <- a[3]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tag <- basename(indir)
pb <- fread(cmd = paste("zcat", shQuote(file.path(indir, "pseudobulk_counts.csv.gz"))))
gn <- pb[[1]]; pb <- as.matrix(pb[, -1, with = FALSE]); rownames(pb) <- gn
U <- fread(file.path(indir, "units.csv"))[n_cells >= 10 & Condition == "PD"]
D <- fread(dfile); setnames(D, 1, "Subject"); D[, Subject := as.character(Subject)]
U[, Subject := as.character(Subject)]
U <- merge(U, D[, .(Subject, thal)], by = "Subject")[!is.na(thal)]
MOD <- "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/modules_sc"
rd <- function(sub, n) fread(file.path(MOD, sub, paste0("module", n, ".csv")))$Gene
HEAT <- c("HSPA1A", "HSPA1B", "DNAJB1", "HSPH1", "BAG3", "HSPB1", "CRYAB", "HSP90AA1", "HSPD1", "HSPE1")
DAM <- c("APOE", "TREM2", "CD9", "GPNMB", "LPL", "SPP1", "CTSD", "CST7", "ITGAX", "CD68", "FTL", "FTH1")
SETS <- list(astro_UPR_m1 = rd("astrocytes", 1), astro_Reactive_m22 = rd("astrocytes", 22),
             micro_UPR_m9 = rd("microglia", 9), micro_Reactive_m5 = rd("microglia", 5), heat_shock = HEAT, DAM = DAM)
cam <- list()
scl <- function(v) as.numeric(scale(v))
fit_one <- function(U, model, label) {
  U <- copy(U)
  U[, `:=`(age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), amyloid = factor(thal >= 1, levels = c(FALSE, TRUE)))]
  if (nlevels(droplevels(U$amyloid)) < 2) return(NULL)
  U[, `:=`(isUPR = as.integer(final_group == "UPR"), isReac = as.integer(final_group == "Reactive"))]
  f <- switch(model, binary = ~ amyloid + age_s + sex + pmi_s, ordinal = ~ thal + age_s + sex + pmi_s,
              binary_groupadj = ~ amyloid + isUPR + isReac + age_s + sex + pmi_s)
  X <- model.matrix(f, data = U)
  y <- DGEList(pb[, U$unit, drop = FALSE])
  keep <- filterByExpr(y, X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, X); fit <- glmQLFit(y, X, robust = TRUE)
  coef <- if (model == "ordinal") "thal" else "amyloidTRUE"
  tt <- topTags(glmQLFTest(fit, coef = coef), n = Inf)$table
  idx <- lapply(SETS, function(g) which(rownames(y) %in% g)); idx <- idx[sapply(idx, length) >= 5]
  cm <- camera(y, idx, X, contrast = which(colnames(X) == coef))
  cam[[paste(model, label)]] <<- data.table(gene_set = rownames(cm), cm, dataset = tag, model = model, subset = label)
  dt <- data.table(gene = rownames(tt), tt)
  dt[, `:=`(dataset = tag, model = model, subset = label, n_units = nrow(U),
            n_amyloid_pos = sum(U$thal >= 1), n_amyloid_neg = sum(U$thal == 0))]
  dt
}
res <- list()
for (m in c("binary", "ordinal", "binary_groupadj")) {
  res[[paste(m, "all")]] <- fit_one(U, m, "PD donors")
  res[[paste(m, "noexc")]] <- fit_one(U[Subject != raw("E8")], m, "PD donors without E8")
}
out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(outdir, paste0(tag, "__amyloid_edger.csv")))
fwrite(rbindlist(cam, fill = TRUE), file.path(outdir, paste0(tag, "__amyloid_camera.csv")))
print(out[, .(n_FDR05 = sum(FDR < 0.05), n_units = n_units[1], pos = n_amyloid_pos[1], neg = n_amyloid_neg[1]),
          by = .(dataset, model, subset)])
