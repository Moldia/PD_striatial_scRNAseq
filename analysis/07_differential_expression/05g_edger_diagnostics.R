#!/usr/bin/env Rscript
# Why do some edgeR pseudobulk fits find no DEGs? Refits the 05d model (~ group + age + sex + pmi + origin, units with
# >= 10 cells, QL F-test) for UPR_vs_Other and Reactive_vs_Other in every cell type x region and records group sizes,
# cells per unit, genes tested, common BCV (between-unit variability), QL prior df, p-value enrichment and DEG counts.
# Output: results/05_de/summary/edger_diagnostics.csv
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
base <- "results/05_de/inputs"; scl <- function(v) as.numeric(scale(v)); rows <- list()
for (ds in c(outer(c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"), c("Caudate", "Putamen"), paste, sep = "_"))) {
  pb0 <- fread(cmd = paste("zcat", shQuote(file.path(base, ds, "pseudobulk_counts.csv.gz"))))
  gn <- pb0[[1]]; pb0 <- as.matrix(pb0[, -1, with = FALSE]); rownames(pb0) <- gn
  u0 <- fread(file.path(base, ds, "units.csv"))[n_cells >= 10]
  for (target in c("UPR", "Reactive")) {
    units <- u0[final_group %in% c(target, "Other")]
    units[, group := factor(final_group, levels = c("Other", target))]
    units[, `:=`(age_s = scl(age), pmi_s = scl(pmi_h), sex = factor(sex), origin = factor(origin))]
    f <- "~ group + age_s + sex + pmi_s"; if (nlevels(droplevels(units$origin)) > 1) f <- paste(f, "+ origin")
    design <- model.matrix(as.formula(f), data = units)
    y <- DGEList(pb0[, units$unit]); keep <- filterByExpr(y, design); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
    y <- estimateDisp(y, design); fit <- glmQLFit(y, design, robust = TRUE)
    q <- glmQLFTest(fit, coef = paste0("group", target)); p <- q$table$PValue; padj <- p.adjust(p, "BH")
    rows[[length(rows) + 1]] <- data.table(dataset = ds, comparison = paste0(target, "_vs_Other"),
      n_target = sum(units$group == target), n_other = sum(units$group == "Other"),
      median_cells_target = median(units[group == target]$n_cells), median_cells_other = median(units[group == "Other"]$n_cells),
      median_libsize_M = median(y$samples$lib.size) / 1e6, genes_tested = nrow(y), common_BCV = sqrt(y$common.dispersion),
      QL_df_prior = median(fit$df.prior), frac_p_lt_0.01 = mean(p < 0.01), min_padj = min(padj), n_FDR05 = sum(padj < 0.05))
    message(ds, " ", target, " done")
  }
}
out <- rbindlist(rows); fwrite(out, "results/05_de/summary/edger_diagnostics.csv"); print(out)
