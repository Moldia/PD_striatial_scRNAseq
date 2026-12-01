# Regulon analysis (SCENIC) — results and draft text (2026-11-19)

Figure: `figures/61_regulons/F70_regulons.pdf` (183 × 92 mm; Extended Data regulon panel, "[regulon panel, not in the current figures]").
Tables: `results/61_regulons/` — `tests_all.csv` (every comparison × regulon), `response_shared.csv`, `subpop_specific.csv`, `text_claims.csv`, `mean_auc_by_subpop.csv`.
Code: `scripts/61a–61d`, `slurm/61a–61c`. Large files: `/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/scenic_revision/`.

## Why it was re-run
No SCENIC output of the original submission survives, and Juanma's notebook (astrocytes only) subset the expression matrix to TF genes before GRN inference, so only other TFs could have been targets. Re-run from scratch for astrocytes (40,883 nuclei), microglia (24,575) and oligodendroglia (185,369; oligodendrocytes + OPCs).

## Consensus regulons
GRNBoost2 on ≤ 1,500 nuclei per subpopulation (sample-balanced), 3 seeds; regulons kept if recovered in ≥ 2 seeds (targets in ≥ 2 seeds, ≥ 10 targets): astrocytes 138, microglia 170, oligodendroglia 103.

## Check of the regulons named in the Results
| Claim | Result |
|---|---|
| M1: NF-κB | **NFKB1** up and M1-specific (d = 0.81 vs MH, 97% of samples); **RELB** and **REL** up; NFKB2 weak (d = 0.17, not up); RELA not recovered as a regulon |
| M1: IRF8 | **up**, M1-specific (d = 0.71, 81% of samples) |
| M1: STAT2 | **up**, M1-specific (d = 0.51, 81% of samples) |
| M1: TFEC | **not supported** — lower in M1 than MH (d = −0.26) |
| AR2: STAT1 | **up**, strongest AR2 regulon (d = 1.70 vs A0, 100% of samples) |
| AR2: SREBF1 | partial — up vs all other astrocytes (d = 0.36), not vs A0 at sample level (FDR 0.28) |
| AR2: ARID5A | **not recovered** as an astrocyte regulon (found only in OPCs-C) |
| AR2: EPAS1 | **not recovered** as an astrocyte regulon (found only in OPCs-C) |

## Main findings
- **Reactive (AR2 vs A0, M1 vs MH):** 20 regulons up in both — AP-1 (FOSL2, JUNB, JUN, JUND, FOS, ATF3), C/EBP (CEBPB, CEBPD), IRF1, RELB, EGR1, KLF6, BCL6, ETV6, IKZF2, BHLHE40, ELK1, ETS2, CHD1, YY1. This contradicts "despite distinct regulatory programs": AR2 and M1 share an inflammatory regulatory core, on top of cell-type-specific regulons (M1: NFKB1, IRF8, STAT2; AR2: STAT1, SMAD3, TEAD4).
- **UPR:** no regulon up in all four UPR subpopulations; ATF4, CEBPG, BHLHE41 and CEBPB up in AR1, PDAOPCs and PDAOs; JUN/JUND in AR1, MH-HSP and PDAOPCs. **DDIT3 (CHOP)** and ATF4 are AR1-specific among astrocytes — consistent with the PERK–ATF4–CHOP signature already described (Extended Data Fig. 6A).
- **Control-like:** PBX1 shared by A0, MH, OPCs and MOLs.
- Caveat: several shared regulons (FOS, JUN, EGR1, ATF3) are immediate-early genes that can also respond to post-mortem or nuclei-isolation stress.

## Draft Results sentence (replaces "…despite distinct regulatory programs, with innate immune … (Extended Data Fig. [regulon panel])")
> In contrast, the Reactive group was defined by a high abundance of AR2 astrocytes and M1 microglia, which covaried across samples (Fig. 4D). Regulon analysis (SCENIC; Methods) showed that both shared an inflammatory regulatory core relative to their homeostatic counterparts, including AP-1 (FOSL2, JUNB, ATF3), C/EBP (CEBPB, CEBPD), IRF1 and RELB, on top of cell-type-specific regulons: NF-κB (NFKB1), IRF8 and STAT2 in M1 microglia, and STAT1, SMAD3 and TEAD4 in AR2 astrocytes (Extended Data Fig. X). UPR-associated subpopulations instead shared ATF4 and CEBPG activity, with DDIT3 (CHOP) specific to AR1 astrocytes.

## Draft Methods additions (Transcription Factors Analysis)
> SCENIC (pySCENIC 0.12.1) was run separately on astrocytes, microglia and the oligodendrocyte lineage. Gene regulatory networks were inferred with GRNBoost2 on raw counts of up to 1,500 nuclei per subpopulation, sampled with weights inversely proportional to the number of nuclei of that subpopulation in each donor × region sample, using genes detected in at least 1% of nuclei and the 1,892 human TFs of the cisTarget TF list (1,438, 1,294 and 1,367 detected in astrocytes, microglia and the oligodendrocyte lineage). Co-expression modules were pruned with cisTarget (hg38 RefSeq r80 v10 clustered motif rankings, 500 bp upstream/100 bp downstream and 10 kb up/downstream of the TSS). Inference was repeated with three random seeds, and regulons recovered in at least two runs were kept, with the targets found in at least two runs (minimum 10 targets). Regulon activity was scored in all nuclei with AUCell. Each comparison was tested on nuclei (Wilcoxon rank-sum test, Benjamini–Hochberg correction, Cohen's d) and on donor × region samples with at least 10 nuclei in each group (Wilcoxon signed-rank test on the difference of mean AUC, Benjamini–Hochberg correction); regulons were considered up-regulated at FDR < 0.05 in both tests and d ≥ 0.3. Response subpopulations were compared with the homeostatic subpopulations of the same cell type (AR1 and AR2 vs A0; MH-HSP and M1 vs MH; PDAOPCs vs OPCs-A/C/D; PDAO-1–3 vs MOL-A/B/F/G), and each subpopulation was also compared with all other nuclei of its cell type to identify subpopulation-specific regulons (up-regulated in that subpopulation only).

## Draft legend
> **Extended Data Fig. X. Regulon activity of glial subpopulations.** (A) Subpopulation-specific regulons of astrocytes (left) and microglia (right): mean AUCell score per subpopulation, z-scored across subpopulations; top five regulons per subpopulation by effect size, followed (below the dashed line, bold) by the regulons discussed in the text. (B) Regulons shared by the subpopulations of each response: Cohen's d of each response subpopulation against the homeostatic subpopulations of its cell type (UPR: AR1, MH-HSP, PDAOPCs, PDAOs; Reactive: AR2, M1; Control-like: the reverse comparisons); dots, up-regulated (nuclei FDR < 0.05 and d ≥ 0.3; donor × region samples FDR < 0.05); grey, regulon not recovered in that cell type.
