### 18.8 Clarification of 2026-12-17, written after Stage 1b and before any Stage 2 value was computed

**Stage 1b result that triggers it (`results/amendment_2026-12-17/stage1b_coverage.json`).** 978 landmark genes, 965 of them in the 11,923-gene decoder space. None of the six named genes (AR, KLK3, KLK2, TMPRSS2, NKX3-1, FKBP5) is a landmark gene: AR, TMPRSS2, NKX3-1 and FKBP5 are "best inferred" and KLK3 and KLK2 are "inferred". HALLMARK_ANDROGEN_RESPONSE (release 2026.2.Hs) has 101 genes, 99 match the LINCS gene table (H1-0 and SRP19 do not), and 19 of them are landmark genes.

**Gap in 18.2 and how it is closed.** Gate G1b requires both at least 15 landmark Hallmark AR genes and at least 3 of the 6 named genes to be landmark genes before an enrichment statistic is run. The text covered 5 to 14 landmark AR genes and fewer than 5, but not the case actually found (19 and 0). The rule is read in the direction of its stated purpose: the enrichment statistic is not allowed, and the gene-level fallback of 18.4 applies. This decision was taken before any Stage 2 value existed. It is not a relaxation: it removes analyses.

**Consequences for Stage 2 (replaces the corresponding parts of 18.4).**
1. P0 (reference check), H2A and 2B are not run as tests. The random-gene-set nulls are not computed. The statement "the enrichment test was underpowered, not run" is made in the report.
2. Run instead, descriptively and without p-values: for each of the 19 landmark Hallmark AR genes, b_g (PC3 minus VCaP control baseline, measured), d_g (median over the 154 compounds of the dose-integrated predicted PC3 minus VCaP log-fold change, model output), the sign of each, the number of genes whose signs agree, the number of genes with b_g below 0 (higher in VCaP), and the Spearman correlation of b_g with d_g over the 19 genes reported as a number only.
3. Separately, and labelled **inferred** for b_g (not measured, not used for any decision), the same two columns for the six named genes. This is shown because they are the canonical AR targets; it cannot support a measured claim.
4. The 19 landmark genes are mostly not the core AR transcriptional program (they include cell-cycle, cholesterol-synthesis and signalling genes), which is stated in the report; an axis carried by them is not an AR-targets axis.
5. The Stage 2 output is read no further than 18.4 allows: model output is not a measurement of cells.

Stage 3 and Stage 4 are not started by this clarification.
