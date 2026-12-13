# EPICv2 DNA methylation pathway enrichment analysis
# Native EPICv2 annotation only.

library(methylGSA)
library(openxlsx)
set.seed(1)
project_dir <- "PATH_TO_PROJECT_DIRECTORY"
input_file <- file.path(project_dir, "results",
  "EPICv2_results",
  "DMP_MASTER_Annotated_UniLIFE_CellPC_SVA_FamilyAdjusted.csv")
revision_dir <- file.path(project_dir, "results",
                          "EPICv2_pathway_enrichment")
# Preserve prior results if this script is run again.
if (dir.exists(revision_dir)) {
  revision_dir <- file.path(revision_dir, format(Sys.time(), "rerun_%Y%m%d_%H%M%S"))
}
dir.create(revision_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(input_file)) stop("Input file not found: ", input_file)
writeLines(c(
  paste("Input:", input_file),
  "Uses the native EPICv2 methylGSA annotation and settings.",
  "Requires the same EPIC_V2-capable methylGSA installation as the original script.",
  "The original P > 0 and P <= 1 input filter is retained, with exclusions saved.",
  "All tested valid CpGs are supplied, not only significant CpGs.",
  "Original methylGSA algorithms and defaults are retained; this is not a package-algorithm validation.",
  "GLM/RRA use the first listed gene per probe, as in native methylGSA annotation.",
  "No new replicate selection: full probe IDs are retained; unique CpG IDs are checked.",
  "Nominal pathway P < 0.05 and P < 0.01 exports are exploratory; FDR exports are also retained.",
  "P-value-based GSEA NES does not indicate hypermethylation or hypomethylation.",
  "A missing COMPLETE.txt file means that a run did not finish successfully."
), file.path(revision_dir, "Analysis_notes.txt"))
capture.output(sessionInfo(), file = file.path(revision_dir, "sessionInfo_start.txt"))

# Native EPICv2 annotation
run_dir <- file.path(revision_dir, "01_original_annotation")
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

# STEP 1: Load data and prepare CpG p-value vector

library(methylGSA)

dmp <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c("Probe_ID", "CpG_ID", "P.Value", "UCSC_RefGene_Name")
if (!all(required_columns %in% names(dmp))) stop("Missing columns: ",
  paste(setdiff(required_columns, names(dmp)), collapse = ", "))
if (!is.numeric(dmp$P.Value)) stop("P.Value must be numeric.")
if (anyDuplicated(dmp$Probe_ID)) stop("Duplicated Probe_IDs; check the DMP input.")
if (anyDuplicated(sub("_.*$", "", dmp$Probe_ID))) {
  stop("Repeated CpG IDs remain. Use the DMP file after upstream replicate handling.")
}

dim(dmp)

colnames(dmp)

head(
  dmp[, c(
    "Probe_ID",
    "CpG_ID",
    "P.Value"
  )],
  20
)

# For EPIC v2, use Probe_ID, NOT CpG_ID.

cpg.pval <- dmp$P.Value

names(cpg.pval) <- dmp$Probe_ID

length(cpg.pval)

head(cpg.pval, 20)

summary(cpg.pval)

cat(
  "Missing Probe_IDs:",
  sum(is.na(names(cpg.pval)) | names(cpg.pval) == ""),
  "\n"
)

cat(
  "Missing p-values:",
  sum(is.na(cpg.pval)),
  "\n"
)

cat(
  "Non-finite p-values:",
  sum(!is.finite(cpg.pval)),
  "\n"
)

cat(
  "P-values equal to 0:",
  sum(cpg.pval == 0, na.rm = TRUE),
  "\n"
)

cat(
  "P-values < 0:",
  sum(cpg.pval < 0, na.rm = TRUE),
  "\n"
)

cat(
  "P-values > 1:",
  sum(cpg.pval > 1, na.rm = TRUE),
  "\n"
)

cat(
  "Duplicated Probe_IDs:",
  sum(duplicated(names(cpg.pval))),
  "\n"
)

keep <- !is.na(names(cpg.pval)) &
  names(cpg.pval) != "" &
  !is.na(cpg.pval) &
  is.finite(cpg.pval) &
  cpg.pval > 0 &
  cpg.pval <= 1

write.csv(dmp[!keep, ], file.path(run_dir, "Excluded_invalid_or_zero_P_values.csv"), row.names = FALSE)
cpg.pval <- cpg.pval[keep]
if (!length(cpg.pval)) stop("No valid CpG P-values remain.")

cat(
  "Final number of probes:",
  length(cpg.pval),
  "\n"
)

cat(
  "Missing values:",
  sum(is.na(cpg.pval)),
  "\n"
)

cat(
  "Zero p-values:",
  sum(cpg.pval == 0),
  "\n"
)

cat(
  "Duplicated Probe_IDs:",
  sum(duplicated(names(cpg.pval))),
  "\n"
)

head(cpg.pval, 20)

summary(cpg.pval)

# STEP 2: Check EPICv2 annotation

FullAnnot_test <- methylGSA:::getAnnot(
  "EPIC_V2",
  "all"
)
if (!any(grepl("_", rownames(FullAnnot_test))) ||
    !any(names(cpg.pval) %in% rownames(FullAnnot_test))) {
  stop("Native EPIC_V2 annotation did not match full IDs. Use your EPICv2-capable methylGSA installation.")
}

dim(FullAnnot_test)

colnames(FullAnnot_test)

head(FullAnnot_test)

cpg.intersect <- intersect(
  names(cpg.pval),
  rownames(FullAnnot_test)
)

cat(
  "Our total probes:",
  length(cpg.pval),
  "\n"
)

cat(
  "Gene-annotated EPIC v2 probes in methylGSA:",
  nrow(FullAnnot_test),
  "\n"
)

cat(
  "Overlapping probes:",
  length(cpg.intersect),
  "\n"
)

cat(
  "Percent of methylGSA gene-annotated probes present in our data:",
  round(
    100 * length(cpg.intersect) / nrow(FullAnnot_test),
    2
  ),
  "%\n"
)

cpg.not.annotated <- setdiff(
  names(cpg.pval),
  rownames(FullAnnot_test)
)

cat(
  "Our probes not in methylGSA gene annotation:",
  length(cpg.not.annotated),
  "\n"
)

head(cpg.not.annotated, 20)

head(cpg.intersect, 20)

FullAnnot_test[
  head(cpg.intersect, 10),
  ,
  drop = FALSE
]

# STEP 3: methylGLM

res1 <- methylglm(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  GS.type = "GO",
  minsize = 10,
  maxsize = 500
)

head(res1, 15)

res2 <- methylglm(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  GS.type = "KEGG",
  minsize = 10,
  maxsize = 500
)

head(res2, 15)

res3 <- methylglm(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  GS.type = "Reactome",
  minsize = 10,
  maxsize = 500
)

head(res3, 15)

cat(
  "\nGO pathways tested:",
  nrow(res1),
  "\n"
)

cat(
  "GO nominal P < 0.05:",
  sum(res1$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "GO FDR < 0.05:",
  sum(res1$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "KEGG pathways tested:",
  nrow(res2),
  "\n"
)

cat(
  "KEGG nominal P < 0.05:",
  sum(res2$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "KEGG FDR < 0.05:",
  sum(res2$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "Reactome pathways tested:",
  nrow(res3),
  "\n"
)

cat(
  "Reactome nominal P < 0.05:",
  sum(res3$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Reactome FDR < 0.05:",
  sum(res3$padj < 0.05, na.rm = TRUE),
  "\n"
)

# STEP 4: Add pathway genes and export methylGLM results

library(org.Hs.eg.db)

output_dir <- file.path(run_dir, "methylGSA_methylGLM")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Reconstruct the gene universe used by methylGLM

FullAnnot <- methylGSA:::getAnnot(
  "EPIC_V2",
  "all"
)

cpg.intersect <- intersect(
  names(cpg.pval),
  rownames(FullAnnot)
)

FullAnnot.sub <- FullAnnot[
  cpg.intersect,
  ,
  drop = FALSE
]

gene_universe <- unique(
  FullAnnot.sub$UCSC_RefGene_Name
)

gene_universe <- gene_universe[
  !is.na(gene_universe) &
    gene_universe != ""
]

length(gene_universe)

head(gene_universe)

GO_sets <- methylGSA:::getGS(
  gene_universe,
  GS.type = "GO"
)

KEGG_sets <- methylGSA:::getGS(
  gene_universe,
  GS.type = "KEGG"
)

Reactome_sets <- methylGSA:::getGS(
  gene_universe,
  GS.type = "Reactome"
)

add_pathway_genes <- function(res, gene_sets) {
  
  res$Genes <- vapply(
    as.character(res$ID),
    function(id) {
      
      genes <- gene_sets[[id]]
      
      if (is.null(genes)) {
        return(NA_character_)
      }
      
      genes <- unique(genes)
      
      genes <- genes[
        !is.na(genes) &
          genes != ""
      ]
      
      paste(
        sort(genes),
        collapse = "; "
      )
    },
    FUN.VALUE = character(1)
  )
  
  return(res)
}

res1_export <- add_pathway_genes(
  res1,
  GO_sets
)

res2_export <- add_pathway_genes(
  res2,
  KEGG_sets
)

res3_export <- add_pathway_genes(
  res3,
  Reactome_sets
)

head(res1_export, 10)

head(res2_export, 10)

head(res3_export, 10)

write.csv(
  res1_export,
  file = file.path(
    output_dir,
    "methylGLM_GO_all_results_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res2_export,
  file = file.path(
    output_dir,
    "methylGLM_KEGG_all_results_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res3_export,
  file = file.path(
    output_dir,
    "methylGLM_Reactome_all_results_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res1_export[
    res1_export$pvalue < 0.05,
  ],
  file = file.path(
    output_dir,
    "methylGLM_GO_P0.05_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res2_export[
    res2_export$pvalue < 0.05,
  ],
  file = file.path(
    output_dir,
    "methylGLM_KEGG_P0.05_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res3_export[
    res3_export$pvalue < 0.05,
  ],
  file = file.path(
    output_dir,
    "methylGLM_Reactome_P0.05_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res1_export[
    res1_export$padj < 0.05,
  ],
  file = file.path(
    output_dir,
    "methylGLM_GO_FDR0.05_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res2_export[
    res2_export$padj < 0.05,
  ],
  file = file.path(
    output_dir,
    "methylGLM_KEGG_FDR0.05_with_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  res3_export[
    res3_export$padj < 0.05,
  ],
  file = file.path(
    output_dir,
    "methylGLM_Reactome_FDR0.05_with_genes.csv"
  ),
  row.names = FALSE
)

cat(
  "\nResults saved to:\n",
  output_dir,
  "\n"
)

# STEP 5: methylRRA - ORA

rra_GO_ORA <- methylRRA(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  method = "ORA",
  GS.type = "GO",
  minsize = 10,
  maxsize = 500
)

head(rra_GO_ORA, 15)

rra_KEGG_ORA <- methylRRA(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  method = "ORA",
  GS.type = "KEGG",
  minsize = 10,
  maxsize = 500
)

head(rra_KEGG_ORA, 15)

rra_Reactome_ORA <- methylRRA(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  method = "ORA",
  GS.type = "Reactome",
  minsize = 10,
  maxsize = 500
)

head(rra_Reactome_ORA, 15)

cat(
  "\nGO pathways tested:",
  nrow(rra_GO_ORA),
  "\n"
)

cat(
  "GO nominal P < 0.05:",
  sum(rra_GO_ORA$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "GO FDR < 0.05:",
  sum(rra_GO_ORA$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "KEGG pathways tested:",
  nrow(rra_KEGG_ORA),
  "\n"
)

cat(
  "KEGG nominal P < 0.05:",
  sum(rra_KEGG_ORA$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "KEGG FDR < 0.05:",
  sum(rra_KEGG_ORA$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "Reactome pathways tested:",
  nrow(rra_Reactome_ORA),
  "\n"
)

cat(
  "Reactome nominal P < 0.05:",
  sum(rra_Reactome_ORA$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Reactome FDR < 0.05:",
  sum(rra_Reactome_ORA$padj < 0.05, na.rm = TRUE),
  "\n"
)

# STEP 6: methylRRA - GSEA

rra_GO_GSEA <- methylRRA(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  method = "GSEA",
  GS.type = "GO",
  minsize = 10,
  maxsize = 500
)

head(rra_GO_GSEA, 15)

rra_KEGG_GSEA <- methylRRA(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  method = "GSEA",
  GS.type = "KEGG",
  minsize = 10,
  maxsize = 500
)

head(rra_KEGG_GSEA, 15)

rra_Reactome_GSEA <- methylRRA(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  method = "GSEA",
  GS.type = "Reactome",
  minsize = 10,
  maxsize = 500
)

head(rra_Reactome_GSEA, 15)

cat(
  "\nGO GSEA pathways tested:",
  nrow(rra_GO_GSEA),
  "\n"
)

cat(
  "GO nominal P < 0.05:",
  sum(rra_GO_GSEA$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "GO FDR < 0.05:",
  sum(rra_GO_GSEA$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "KEGG GSEA pathways tested:",
  nrow(rra_KEGG_GSEA),
  "\n"
)

cat(
  "KEGG nominal P < 0.05:",
  sum(rra_KEGG_GSEA$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "KEGG FDR < 0.05:",
  sum(rra_KEGG_GSEA$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "Reactome GSEA pathways tested:",
  nrow(rra_Reactome_GSEA),
  "\n"
)

cat(
  "Reactome nominal P < 0.05:",
  sum(rra_Reactome_GSEA$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Reactome FDR < 0.05:",
  sum(rra_Reactome_GSEA$padj < 0.05, na.rm = TRUE),
  "\n"
)

# STEP 7: Export methylRRA results

output_dir_RRA <- file.path(run_dir, "methylGSA_methylRRA")

dir.create(
  output_dir_RRA,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  rra_GO_ORA,
  file.path(
    output_dir_RRA,
    "methylRRA_ORA_GO_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_KEGG_ORA,
  file.path(
    output_dir_RRA,
    "methylRRA_ORA_KEGG_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_Reactome_ORA,
  file.path(
    output_dir_RRA,
    "methylRRA_ORA_Reactome_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_GO_GSEA,
  file.path(
    output_dir_RRA,
    "methylRRA_GSEA_GO_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_KEGG_GSEA,
  file.path(
    output_dir_RRA,
    "methylRRA_GSEA_KEGG_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_Reactome_GSEA,
  file.path(
    output_dir_RRA,
    "methylRRA_GSEA_Reactome_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_GO_ORA[
    rra_GO_ORA$padj < 0.05,
  ],
  file.path(
    output_dir_RRA,
    "methylRRA_ORA_GO_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_KEGG_ORA[
    rra_KEGG_ORA$padj < 0.05,
  ],
  file.path(
    output_dir_RRA,
    "methylRRA_ORA_KEGG_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_Reactome_ORA[
    rra_Reactome_ORA$padj < 0.05,
  ],
  file.path(
    output_dir_RRA,
    "methylRRA_ORA_Reactome_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_GO_GSEA[
    rra_GO_GSEA$padj < 0.05,
  ],
  file.path(
    output_dir_RRA,
    "methylRRA_GSEA_GO_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_KEGG_GSEA[
    rra_KEGG_GSEA$padj < 0.05,
  ],
  file.path(
    output_dir_RRA,
    "methylRRA_GSEA_KEGG_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  rra_Reactome_GSEA[
    rra_Reactome_GSEA$padj < 0.05,
  ],
  file.path(
    output_dir_RRA,
    "methylRRA_GSEA_Reactome_FDR0.05.csv"
  ),
  row.names = FALSE
)

rra_GO_GSEA_sig <- rra_GO_GSEA[
  rra_GO_GSEA$padj < 0.05,
]

rra_GO_GSEA_sig

cat(
  "\nMethylRRA ORA:\n",
  "GO FDR < 0.05:",
  sum(rra_GO_ORA$padj < 0.05, na.rm = TRUE),
  "\nKEGG FDR < 0.05:",
  sum(rra_KEGG_ORA$padj < 0.05, na.rm = TRUE),
  "\nReactome FDR < 0.05:",
  sum(rra_Reactome_ORA$padj < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "\nMethylRRA GSEA:\n",
  "GO FDR < 0.05:",
  sum(rra_GO_GSEA$padj < 0.05, na.rm = TRUE),
  "\nKEGG FDR < 0.05:",
  sum(rra_KEGG_GSEA$padj < 0.05, na.rm = TRUE),
  "\nReactome FDR < 0.05:",
  sum(rra_Reactome_GSEA$padj < 0.05, na.rm = TRUE),
  "\n"
)

# STEP 8: methylgometh

methylgometh_GO <- methylgometh(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  sig.cut = 0.001,
  GS.type = "GO",
  minsize = 10,
  maxsize = 500
)

head(methylgometh_GO, 15)

methylgometh_KEGG <- methylgometh(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  sig.cut = 0.001,
  GS.type = "KEGG",
  minsize = 10,
  maxsize = 500
)

head(methylgometh_KEGG, 15)

methylgometh_Reactome <- methylgometh(
  cpg.pval = cpg.pval,
  array.type = "EPIC_V2",
  sig.cut = 0.001,
  GS.type = "Reactome",
  minsize = 10,
  maxsize = 500
)

head(methylgometh_Reactome, 15)

cat(
  "\nGO pathways tested:",
  nrow(methylgometh_GO),
  "\n"
)

cat(
  "GO nominal P < 0.05:",
  sum(methylgometh_GO$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "GO FDR < 0.05:",
  sum(methylgometh_GO$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "KEGG pathways tested:",
  nrow(methylgometh_KEGG),
  "\n"
)

cat(
  "KEGG nominal P < 0.05:",
  sum(methylgometh_KEGG$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "KEGG FDR < 0.05:",
  sum(methylgometh_KEGG$padj < 0.05, na.rm = TRUE),
  "\n\n"
)

cat(
  "Reactome pathways tested:",
  nrow(methylgometh_Reactome),
  "\n"
)

cat(
  "Reactome nominal P < 0.05:",
  sum(methylgometh_Reactome$pvalue < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Reactome FDR < 0.05:",
  sum(methylgometh_Reactome$padj < 0.05, na.rm = TRUE),
  "\n"
)

# STEP 9: Export methylgometh results

output_dir_gometh <- file.path(run_dir, "methylGSA_methylgometh")

dir.create(
  output_dir_gometh,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  methylgometh_GO,
  file.path(
    output_dir_gometh,
    "methylgometh_GO_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_KEGG,
  file.path(
    output_dir_gometh,
    "methylgometh_KEGG_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_Reactome,
  file.path(
    output_dir_gometh,
    "methylgometh_Reactome_all_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_GO[
    methylgometh_GO$padj < 0.05,
  ],
  file.path(
    output_dir_gometh,
    "methylgometh_GO_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_KEGG[
    methylgometh_KEGG$padj < 0.05,
  ],
  file.path(
    output_dir_gometh,
    "methylgometh_KEGG_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_Reactome[
    methylgometh_Reactome$padj < 0.05,
  ],
  file.path(
    output_dir_gometh,
    "methylgometh_Reactome_FDR0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_GO[
    methylgometh_GO$pvalue < 0.05,
  ],
  file.path(
    output_dir_gometh,
    "methylgometh_GO_P0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_KEGG[
    methylgometh_KEGG$pvalue < 0.05,
  ],
  file.path(
    output_dir_gometh,
    "methylgometh_KEGG_P0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylgometh_Reactome[
    methylgometh_Reactome$pvalue < 0.05,
  ],
  file.path(
    output_dir_gometh,
    "methylgometh_Reactome_P0.05.csv"
  ),
  row.names = FALSE
)

cat(
  "\nGO FDR < 0.05:",
  sum(methylgometh_GO$padj < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "KEGG FDR < 0.05:",
  sum(methylgometh_KEGG$padj < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Reactome FDR < 0.05:",
  sum(methylgometh_Reactome$padj < 0.05, na.rm = TRUE),
  "\n"
)

methylgometh_GO[
  methylgometh_GO$padj < 0.05,
]

methylgometh_KEGG[
  methylgometh_KEGG$padj < 0.05,
]

methylgometh_Reactome[
  methylgometh_Reactome$padj < 0.05,
]

# STEP 10: COMPARISON OF PATHWAY ENRICHMENT METHODS

comparison_dir <- file.path(run_dir, "methylGSA_Method_Comparison")

dir.create(
  comparison_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

standardize_results <- function(
    x,
    method,
    database
) {
  
  out <- data.frame(
    Method = method,
    Database = database,
    ID = as.character(x$ID),
    Description = as.character(x$Description),
    stringsAsFactors = FALSE
  )

  if ("Size" %in% colnames(x)) {
    
    out$Size <- x$Size
    
  } else {
    
    out$Size <- NA
  }

  if ("Count" %in% colnames(x)) {
    
    out$Count <- x$Count
    
  } else {
    
    out$Count <- NA
  }

  if ("enrichmentScore" %in% colnames(x)) {
    
    out$EnrichmentScore <- x$enrichmentScore
    
  } else {
    
    out$EnrichmentScore <- NA
  }

  if ("NES" %in% colnames(x)) {
    
    out$NES <- x$NES
    
  } else {
    
    out$NES <- NA
  }

  out$P_value <- x$pvalue
  
  out$FDR <- x$padj

  if ("overlap" %in% colnames(x)) {
    
    out$Overlap_Genes <- as.character(x$overlap)
    
  } else {
    
    out$Overlap_Genes <- NA
  }

  if ("core_enrichment" %in% colnames(x)) {
    
    out$Core_Enrichment_Genes <-
      as.character(x$core_enrichment)
    
  } else {
    
    out$Core_Enrichment_Genes <- NA
  }

  out$Nominal_P_lt_0.05 <-
    out$P_value < 0.05
  
  out$FDR_lt_0.05 <-
    out$FDR < 0.05

  return(out)
}

glm_GO <- standardize_results(
  res1,
  method = "methylGLM",
  database = "GO"
)

glm_KEGG <- standardize_results(
  res2,
  method = "methylGLM",
  database = "KEGG"
)

glm_Reactome <- standardize_results(
  res3,
  method = "methylGLM",
  database = "Reactome"
)

rraORA_GO <- standardize_results(
  rra_GO_ORA,
  method = "methylRRA_ORA",
  database = "GO"
)

rraORA_KEGG <- standardize_results(
  rra_KEGG_ORA,
  method = "methylRRA_ORA",
  database = "KEGG"
)

rraORA_Reactome <- standardize_results(
  rra_Reactome_ORA,
  method = "methylRRA_ORA",
  database = "Reactome"
)

rraGSEA_GO <- standardize_results(
  rra_GO_GSEA,
  method = "methylRRA_GSEA",
  database = "GO"
)

rraGSEA_KEGG <- standardize_results(
  rra_KEGG_GSEA,
  method = "methylRRA_GSEA",
  database = "KEGG"
)

rraGSEA_Reactome <- standardize_results(
  rra_Reactome_GSEA,
  method = "methylRRA_GSEA",
  database = "Reactome"
)

gometh_GO_std <- standardize_results(
  methylgometh_GO,
  method = "methylgometh",
  database = "GO"
)

gometh_KEGG_std <- standardize_results(
  methylgometh_KEGG,
  method = "methylgometh",
  database = "KEGG"
)

gometh_Reactome_std <- standardize_results(
  methylgometh_Reactome,
  method = "methylgometh",
  database = "Reactome"
)

all_pathway_results <- rbind(
  glm_GO,
  glm_KEGG,
  glm_Reactome,
  
  rraORA_GO,
  rraORA_KEGG,
  rraORA_Reactome,
  
  rraGSEA_GO,
  rraGSEA_KEGG,
  rraGSEA_Reactome,
  
  gometh_GO_std,
  gometh_KEGG_std,
  gometh_Reactome_std
)

all_pathway_results <- all_pathway_results[
  order(
    all_pathway_results$Database,
    all_pathway_results$Method,
    all_pathway_results$P_value
  ),
]

write.csv(
  all_pathway_results,
  file.path(
    comparison_dir,
    "All_Pathway_Methods_Combined.csv"
  ),
  row.names = FALSE
)

# STEP 11: Summary table for all methods

summary_table <- do.call(
  rbind,
  lapply(
    split(
      all_pathway_results,
      list(
        all_pathway_results$Method,
        all_pathway_results$Database
      ),
      drop = TRUE
    ),
    function(x) {
      
      data.frame(
        
        Method = unique(x$Method),
        
        Database = unique(x$Database),
        
        Pathways_Tested = nrow(x),
        
        Nominal_P_lt_0.05 = sum(
          x$P_value < 0.05,
          na.rm = TRUE
        ),
        
        FDR_lt_0.05 = sum(
          x$FDR < 0.05,
          na.rm = TRUE
        ),
        
        Minimum_P = min(
          x$P_value,
          na.rm = TRUE
        ),
        
        Minimum_FDR = min(
          x$FDR,
          na.rm = TRUE
        ),
        
        stringsAsFactors = FALSE
      )
    }
  )
)

rownames(summary_table) <- NULL

print(summary_table)

write.csv(
  summary_table,
  file.path(
    comparison_dir,
    "Pathway_Method_Summary.csv"
  ),
  row.names = FALSE
)

# STEP 12: Direct comparison of GO terms across all methods

GO_glm_comp <- data.frame(
  ID = res1$ID,
  Description = res1$Description,
  methylGLM_P = res1$pvalue,
  methylGLM_FDR = res1$padj,
  stringsAsFactors = FALSE
)

GO_ORA_comp <- data.frame(
  ID = rra_GO_ORA$ID,
  RRA_ORA_P = rra_GO_ORA$pvalue,
  RRA_ORA_FDR = rra_GO_ORA$padj,
  RRA_ORA_Count = rra_GO_ORA$Count,
  stringsAsFactors = FALSE
)

if ("overlap" %in% colnames(rra_GO_ORA)) {
  
  GO_ORA_comp$RRA_ORA_Overlap_Genes <-
    rra_GO_ORA$overlap
}

GO_GSEA_comp <- data.frame(
  ID = rra_GO_GSEA$ID,
  RRA_GSEA_P = rra_GO_GSEA$pvalue,
  RRA_GSEA_FDR = rra_GO_GSEA$padj,
  RRA_GSEA_NES = rra_GO_GSEA$NES,
  RRA_GSEA_Core_Genes =
    rra_GO_GSEA$core_enrichment,
  stringsAsFactors = FALSE
)

GO_gometh_comp <- data.frame(
  ID = methylgometh_GO$ID,
  GOmeth_P = methylgometh_GO$pvalue,
  GOmeth_FDR = methylgometh_GO$padj,
  GOmeth_Count = methylgometh_GO$Count,
  stringsAsFactors = FALSE
)

GO_comparison <- merge(
  GO_glm_comp,
  GO_ORA_comp,
  by = "ID",
  all = TRUE
)

GO_comparison <- merge(
  GO_comparison,
  GO_GSEA_comp,
  by = "ID",
  all = TRUE
)

GO_comparison <- merge(
  GO_comparison,
  GO_gometh_comp,
  by = "ID",
  all = TRUE
)

GO_comparison$GLM_FDR_sig <-
  GO_comparison$methylGLM_FDR < 0.05

GO_comparison$RRA_ORA_FDR_sig <-
  GO_comparison$RRA_ORA_FDR < 0.05

GO_comparison$RRA_GSEA_FDR_sig <-
  GO_comparison$RRA_GSEA_FDR < 0.05

GO_comparison$GOmeth_FDR_sig <-
  GO_comparison$GOmeth_FDR < 0.05

write.csv(
  GO_comparison,
  file.path(
    comparison_dir,
    "GO_Direct_Comparison_All_Methods.csv"
  ),
  row.names = FALSE
)

# STEP 13: Check significant methylRRA-GSEA GO terms
# against methylGLM, methylRRA-ORA and GOmeth

GSEA_GO_sig <- rra_GO_GSEA[
  rra_GO_GSEA$padj < 0.05,
]

GSEA_GO_sig_comparison <- GO_comparison[
  GO_comparison$ID %in%
    GSEA_GO_sig$ID,
]

GSEA_GO_sig_comparison <-
  GSEA_GO_sig_comparison[
    order(
      GSEA_GO_sig_comparison$RRA_GSEA_FDR
    ),
  ]

GSEA_GO_sig_comparison$GOmeth_Nominal_P_lt_0.05 <-
  GSEA_GO_sig_comparison$GOmeth_P < 0.05

GSEA_GO_sig_comparison$RRA_ORA_Nominal_P_lt_0.05 <-
  GSEA_GO_sig_comparison$RRA_ORA_P < 0.05

GSEA_GO_sig_comparison$methylGLM_Nominal_P_lt_0.05 <-
  GSEA_GO_sig_comparison$methylGLM_P < 0.05

print(
  GSEA_GO_sig_comparison[
    ,
    c(
      "ID",
      "Description",
      
      "methylGLM_P",
      "methylGLM_FDR",
      
      "RRA_ORA_P",
      "RRA_ORA_FDR",
      
      "RRA_GSEA_P",
      "RRA_GSEA_FDR",
      "RRA_GSEA_NES",
      
      "GOmeth_P",
      "GOmeth_FDR",
      
      "methylGLM_Nominal_P_lt_0.05",
      "RRA_ORA_Nominal_P_lt_0.05",
      "GOmeth_Nominal_P_lt_0.05"
    )
  ]
)

write.csv(
  GSEA_GO_sig_comparison,
  file.path(
    comparison_dir,
    "Significant_RRA_GSEA_GO_Terms_Cross_Method_Comparison.csv"
  ),
  row.names = FALSE
)

# STEP 14: Count support for methylRRA-GSEA significant GO terms

cat(
  "\nNumber of methylRRA-GSEA GO terms with FDR < 0.05:",
  nrow(GSEA_GO_sig_comparison),
  "\n"
)

cat(
  "\nOf these, nominal P < 0.05 in methylGLM:",
  sum(
    GSEA_GO_sig_comparison$methylGLM_P < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Of these, nominal P < 0.05 in methylRRA ORA:",
  sum(
    GSEA_GO_sig_comparison$RRA_ORA_P < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Of these, nominal P < 0.05 in GOmeth:",
  sum(
    GSEA_GO_sig_comparison$GOmeth_P < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "\nOf these, FDR < 0.05 in methylGLM:",
  sum(
    GSEA_GO_sig_comparison$methylGLM_FDR < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Of these, FDR < 0.05 in methylRRA ORA:",
  sum(
    GSEA_GO_sig_comparison$RRA_ORA_FDR < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Of these, FDR < 0.05 in GOmeth:",
  sum(
    GSEA_GO_sig_comparison$GOmeth_FDR < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

# STEP 15: Identify methylRRA-GSEA significant GO terms
# with nominal GOmeth support

GSEA_GOmeth_overlap <- GSEA_GO_sig_comparison[
  !is.na(GSEA_GO_sig_comparison$GOmeth_P) &
    GSEA_GO_sig_comparison$GOmeth_P < 0.05,
]

cat(
  "\nGSEA FDR-significant GO terms also having GOmeth nominal P < 0.05:",
  nrow(GSEA_GOmeth_overlap),
  "\n"
)

print(
  GSEA_GOmeth_overlap[
    ,
    c(
      "ID",
      "Description",
      "RRA_GSEA_P",
      "RRA_GSEA_FDR",
      "RRA_GSEA_NES",
      "GOmeth_P",
      "GOmeth_FDR"
    )
  ]
)

write.csv(
  GSEA_GOmeth_overlap,
  file.path(
    comparison_dir,
    "RRA_GSEA_FDRsig_GOmeth_Nominal_Overlap.csv"
  ),
  row.names = FALSE
)

# STEP 16: Final output location

cat(
  "\nAll comparison files saved to:\n",
  comparison_dir,
  "\n"
)

# Create separate Excel files for GO, KEGG and Reactome
# Only pathways with p-value < 0.01 are included.
# NO merging between methods is performed.

library(openxlsx)

excel_output_dir <- file.path(run_dir, "methylGSA_Pvalue0.01_Separate_Methods")

dir.create(
  excel_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

get_pathway_genes <- function(pathway_ids, gene_sets) {
  
  vapply(
    as.character(pathway_ids),
    function(id) {
      
      genes <- gene_sets[[id]]
      
      if (is.null(genes)) {
        return(NA_character_)
      }
      
      genes <- unique(genes)
      
      genes <- genes[
        !is.na(genes) &
          genes != ""
      ]
      
      paste(
        sort(genes),
        collapse = "; "
      )
    },
    FUN.VALUE = character(1)
  )
}

GO_GLM <- res1[
  res1$pvalue < 0.01,
  ,
  drop = FALSE
]

GO_GLM$Genes <- get_pathway_genes(
  GO_GLM$ID,
  GO_sets
)

GO_GLM <- GO_GLM[
  order(GO_GLM$pvalue),
]

GO_RRA_ORA <- rra_GO_ORA[
  rra_GO_ORA$pvalue < 0.01,
  ,
  drop = FALSE
]

GO_RRA_ORA$RRA_Method <- "ORA"

GO_RRA_ORA$Genes <- get_pathway_genes(
  GO_RRA_ORA$ID,
  GO_sets
)

GO_RRA_GSEA <- rra_GO_GSEA[
  rra_GO_GSEA$pvalue < 0.01,
  ,
  drop = FALSE
]

GO_RRA_GSEA$RRA_Method <- "GSEA"

GO_RRA_GSEA$Genes <- get_pathway_genes(
  GO_RRA_GSEA$ID,
  GO_sets
)

# Combine ORA and GSEA only within the RRA sheet
# These are NOT merged by pathway.
# Rows are simply placed one below the other.

all_GO_RRA_cols <- union(
  colnames(GO_RRA_ORA),
  colnames(GO_RRA_GSEA)
)

for (x in setdiff(
  all_GO_RRA_cols,
  colnames(GO_RRA_ORA)
)) {
  GO_RRA_ORA[[x]] <- NA
}

for (x in setdiff(
  all_GO_RRA_cols,
  colnames(GO_RRA_GSEA)
)) {
  GO_RRA_GSEA[[x]] <- NA
}

GO_RRA_ORA <- GO_RRA_ORA[
  ,
  all_GO_RRA_cols,
  drop = FALSE
]

GO_RRA_GSEA <- GO_RRA_GSEA[
  ,
  all_GO_RRA_cols,
  drop = FALSE
]

GO_RRA <- rbind(
  GO_RRA_ORA,
  GO_RRA_GSEA
)

GO_RRA <- GO_RRA[
  order(GO_RRA$pvalue),
]

GO_GOMETH <- methylgometh_GO[
  methylgometh_GO$pvalue < 0.01,
  ,
  drop = FALSE
]

GO_GOMETH$Genes <- get_pathway_genes(
  GO_GOMETH$ID,
  GO_sets
)

GO_GOMETH <- GO_GOMETH[
  order(GO_GOMETH$pvalue),
]

wb_GO <- createWorkbook()

addWorksheet(
  wb_GO,
  "methylGLM"
)

addWorksheet(
  wb_GO,
  "methylRRA"
)

addWorksheet(
  wb_GO,
  "methylgometh"
)

writeData(
  wb_GO,
  sheet = "methylGLM",
  x = GO_GLM
)

writeData(
  wb_GO,
  sheet = "methylRRA",
  x = GO_RRA
)

writeData(
  wb_GO,
  sheet = "methylgometh",
  x = GO_GOMETH
)

freezePane(
  wb_GO,
  "methylGLM",
  firstRow = TRUE
)

freezePane(
  wb_GO,
  "methylRRA",
  firstRow = TRUE
)

freezePane(
  wb_GO,
  "methylgometh",
  firstRow = TRUE
)

setColWidths(
  wb_GO,
  "methylGLM",
  cols = 1:ncol(GO_GLM),
  widths = "auto"
)

setColWidths(
  wb_GO,
  "methylRRA",
  cols = 1:ncol(GO_RRA),
  widths = "auto"
)

setColWidths(
  wb_GO,
  "methylgometh",
  cols = 1:ncol(GO_GOMETH),
  widths = "auto"
)

saveWorkbook(
  wb_GO,
  file.path(
    excel_output_dir,
    "GO_Pvalue_less_0.01.xlsx"
  ),
  overwrite = TRUE
)

KEGG_GLM <- res2[
  res2$pvalue < 0.01,
  ,
  drop = FALSE
]

KEGG_GLM$Genes <- get_pathway_genes(
  KEGG_GLM$ID,
  KEGG_sets
)

KEGG_GLM <- KEGG_GLM[
  order(KEGG_GLM$pvalue),
]

KEGG_RRA_ORA <- rra_KEGG_ORA[
  rra_KEGG_ORA$pvalue < 0.01,
  ,
  drop = FALSE
]

KEGG_RRA_ORA$RRA_Method <- "ORA"

KEGG_RRA_ORA$Genes <- get_pathway_genes(
  KEGG_RRA_ORA$ID,
  KEGG_sets
)

KEGG_RRA_GSEA <- rra_KEGG_GSEA[
  rra_KEGG_GSEA$pvalue < 0.01,
  ,
  drop = FALSE
]

KEGG_RRA_GSEA$RRA_Method <- "GSEA"

KEGG_RRA_GSEA$Genes <- get_pathway_genes(
  KEGG_RRA_GSEA$ID,
  KEGG_sets
)

all_KEGG_RRA_cols <- union(
  colnames(KEGG_RRA_ORA),
  colnames(KEGG_RRA_GSEA)
)

for (x in setdiff(
  all_KEGG_RRA_cols,
  colnames(KEGG_RRA_ORA)
)) {
  KEGG_RRA_ORA[[x]] <- NA
}

for (x in setdiff(
  all_KEGG_RRA_cols,
  colnames(KEGG_RRA_GSEA)
)) {
  KEGG_RRA_GSEA[[x]] <- NA
}

KEGG_RRA_ORA <- KEGG_RRA_ORA[
  ,
  all_KEGG_RRA_cols,
  drop = FALSE
]

KEGG_RRA_GSEA <- KEGG_RRA_GSEA[
  ,
  all_KEGG_RRA_cols,
  drop = FALSE
]

KEGG_RRA <- rbind(
  KEGG_RRA_ORA,
  KEGG_RRA_GSEA
)

KEGG_RRA <- KEGG_RRA[
  order(KEGG_RRA$pvalue),
]

KEGG_GOMETH <- methylgometh_KEGG[
  methylgometh_KEGG$pvalue < 0.01,
  ,
  drop = FALSE
]

KEGG_GOMETH$Genes <- get_pathway_genes(
  KEGG_GOMETH$ID,
  KEGG_sets
)

KEGG_GOMETH <- KEGG_GOMETH[
  order(KEGG_GOMETH$pvalue),
]

wb_KEGG <- createWorkbook()

addWorksheet(
  wb_KEGG,
  "methylGLM"
)

addWorksheet(
  wb_KEGG,
  "methylRRA"
)

addWorksheet(
  wb_KEGG,
  "methylgometh"
)

writeData(
  wb_KEGG,
  "methylGLM",
  KEGG_GLM
)

writeData(
  wb_KEGG,
  "methylRRA",
  KEGG_RRA
)

writeData(
  wb_KEGG,
  "methylgometh",
  KEGG_GOMETH
)

freezePane(
  wb_KEGG,
  "methylGLM",
  firstRow = TRUE
)

freezePane(
  wb_KEGG,
  "methylRRA",
  firstRow = TRUE
)

freezePane(
  wb_KEGG,
  "methylgometh",
  firstRow = TRUE
)

setColWidths(
  wb_KEGG,
  "methylGLM",
  cols = 1:ncol(KEGG_GLM),
  widths = "auto"
)

setColWidths(
  wb_KEGG,
  "methylRRA",
  cols = 1:ncol(KEGG_RRA),
  widths = "auto"
)

setColWidths(
  wb_KEGG,
  "methylgometh",
  cols = 1:ncol(KEGG_GOMETH),
  widths = "auto"
)

saveWorkbook(
  wb_KEGG,
  file.path(
    excel_output_dir,
    "KEGG_Pvalue_less_0.01.xlsx"
  ),
  overwrite = TRUE
)

Reactome_GLM <- res3[
  res3$pvalue < 0.01,
  ,
  drop = FALSE
]

Reactome_GLM$Genes <- get_pathway_genes(
  Reactome_GLM$ID,
  Reactome_sets
)

Reactome_GLM <- Reactome_GLM[
  order(Reactome_GLM$pvalue),
]

Reactome_RRA_ORA <- rra_Reactome_ORA[
  rra_Reactome_ORA$pvalue < 0.01,
  ,
  drop = FALSE
]

Reactome_RRA_ORA$RRA_Method <- "ORA"

Reactome_RRA_ORA$Genes <- get_pathway_genes(
  Reactome_RRA_ORA$ID,
  Reactome_sets
)

Reactome_RRA_GSEA <- rra_Reactome_GSEA[
  rra_Reactome_GSEA$pvalue < 0.01,
  ,
  drop = FALSE
]

Reactome_RRA_GSEA$RRA_Method <- "GSEA"

Reactome_RRA_GSEA$Genes <- get_pathway_genes(
  Reactome_RRA_GSEA$ID,
  Reactome_sets
)

all_Reactome_RRA_cols <- union(
  colnames(Reactome_RRA_ORA),
  colnames(Reactome_RRA_GSEA)
)

for (x in setdiff(
  all_Reactome_RRA_cols,
  colnames(Reactome_RRA_ORA)
)) {
  Reactome_RRA_ORA[[x]] <- NA
}

for (x in setdiff(
  all_Reactome_RRA_cols,
  colnames(Reactome_RRA_GSEA)
)) {
  Reactome_RRA_GSEA[[x]] <- NA
}

Reactome_RRA_ORA <- Reactome_RRA_ORA[
  ,
  all_Reactome_RRA_cols,
  drop = FALSE
]

Reactome_RRA_GSEA <- Reactome_RRA_GSEA[
  ,
  all_Reactome_RRA_cols,
  drop = FALSE
]

Reactome_RRA <- rbind(
  Reactome_RRA_ORA,
  Reactome_RRA_GSEA
)

Reactome_RRA <- Reactome_RRA[
  order(Reactome_RRA$pvalue),
]

Reactome_GOMETH <- methylgometh_Reactome[
  methylgometh_Reactome$pvalue < 0.01,
  ,
  drop = FALSE
]

Reactome_GOMETH$Genes <- get_pathway_genes(
  Reactome_GOMETH$ID,
  Reactome_sets
)

Reactome_GOMETH <- Reactome_GOMETH[
  order(Reactome_GOMETH$pvalue),
]

wb_Reactome <- createWorkbook()

addWorksheet(
  wb_Reactome,
  "methylGLM"
)

addWorksheet(
  wb_Reactome,
  "methylRRA"
)

addWorksheet(
  wb_Reactome,
  "methylgometh"
)

writeData(
  wb_Reactome,
  "methylGLM",
  Reactome_GLM
)

writeData(
  wb_Reactome,
  "methylRRA",
  Reactome_RRA
)

writeData(
  wb_Reactome,
  "methylgometh",
  Reactome_GOMETH
)

freezePane(
  wb_Reactome,
  "methylGLM",
  firstRow = TRUE
)

freezePane(
  wb_Reactome,
  "methylRRA",
  firstRow = TRUE
)

freezePane(
  wb_Reactome,
  "methylgometh",
  firstRow = TRUE
)

setColWidths(
  wb_Reactome,
  "methylGLM",
  cols = 1:ncol(Reactome_GLM),
  widths = "auto"
)

setColWidths(
  wb_Reactome,
  "methylRRA",
  cols = 1:ncol(Reactome_RRA),
  widths = "auto"
)

setColWidths(
  wb_Reactome,
  "methylgometh",
  cols = 1:ncol(Reactome_GOMETH),
  widths = "auto"
)

saveWorkbook(
  wb_Reactome,
  file.path(
    excel_output_dir,
    "Reactome_Pvalue_less_0.01.xlsx"
  ),
  overwrite = TRUE
)

cat(
  "\nFiles saved in:\n",
  excel_output_dir,
  "\n\n"
)

cat(
  "GO:\n",
  "methylGLM P < 0.01 =", nrow(GO_GLM), "\n",
  "methylRRA ORA P < 0.01 =", nrow(GO_RRA_ORA), "\n",
  "methylRRA GSEA P < 0.01 =", nrow(GO_RRA_GSEA), "\n",
  "methylgometh P < 0.01 =", nrow(GO_GOMETH),
  "\n\n"
)
# EXPORT INDIVIDUAL PATHWAY RESULTS WITH P < 0.05
# Our_DMP_Genes_P_lt_0.05:
# genes in that pathway having at least one CpG
# in OUR DMP file with raw CpG P.Value < 0.05

library(openxlsx)

excel_output_dir <- file.path(run_dir, "methylGSA_Pvalue0.05_Separate_Methods_with_DMP_Genes")

dir.create(
  excel_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# STEP 1: GET GENES FROM OUR DMP DATASET WITH CpG P < 0.05

# One CpG can map to multiple genes separated by ;

get_DMP_genes <- function(
    dmp_table,
    p_cutoff
) {
  
  gene_strings <- dmp_table$UCSC_RefGene_Name[
    !is.na(dmp_table$P.Value) &
      dmp_table$P.Value < p_cutoff &
      !is.na(dmp_table$UCSC_RefGene_Name) &
      dmp_table$UCSC_RefGene_Name != ""
  ]

  genes <- unlist(
    strsplit(
      gene_strings,
      ";",
      fixed = TRUE
    )
  )

  genes <- trimws(
    genes
  )

  genes <- genes[
    !is.na(genes) &
      genes != ""
  ]

  genes <- unique(
    genes
  )

  return(
    genes
  )
}

DMP_genes_P005 <- get_DMP_genes(
  dmp_table = dmp,
  p_cutoff = 0.05
)

cat(
  "\nUnique genes in our DMP dataset with at least one CpG P < 0.05:",
  length(DMP_genes_P005),
  "\n"
)

# STEP 2: FUNCTION TO GET ALL GENES BELONGING TO A PATHWAY

get_pathway_genes <- function(
    pathway_ids,
    gene_sets
) {
  
  vapply(
    as.character(pathway_ids),
    
    function(id) {
      
      genes <- gene_sets[[id]]

      if (is.null(genes)) {
        
        return(
          NA_character_
        )
      }

      genes <- unique(
        genes
      )

      genes <- genes[
        !is.na(genes) &
          genes != ""
      ]

      paste(
        sort(genes),
        collapse = "; "
      )
    },
    
    FUN.VALUE = character(1)
  )
}

# STEP 3: FUNCTION TO IDENTIFY OUR DMP GENES WITHIN EACH PATHWAY

get_our_DMP_pathway_genes <- function(
    pathway_gene_string,
    DMP_gene_list
) {
  
  if (
    is.na(pathway_gene_string) ||
    pathway_gene_string == ""
  ) {
    
    return(
      NA_character_
    )
  }

  pathway_genes <- unlist(
    strsplit(
      pathway_gene_string,
      ";",
      fixed = TRUE
    )
  )

  pathway_genes <- trimws(
    pathway_genes
  )

  pathway_genes <- unique(
    pathway_genes[
      pathway_genes != ""
    ]
  )

  our_genes <- intersect(
    pathway_genes,
    DMP_gene_list
  )

  if (length(our_genes) == 0) {
    
    return(
      NA_character_
    )
  }

  paste(
    sort(our_genes),
    collapse = "; "
  )
}

# STEP 4: FUNCTION TO COUNT GENES

count_gene_string <- function(x) {
  
  if (
    is.na(x) ||
    x == ""
  ) {
    
    return(
      0L
    )
  }

  genes <- unlist(
    strsplit(
      x,
      ";",
      fixed = TRUE
    )
  )

  genes <- trimws(
    genes
  )

  genes <- unique(
    genes[
      genes != ""
    ]
  )

  return(
    length(genes)
  )
}

# STEP 5: FUNCTION TO ADD PATHWAY GENES + OUR DMP GENES

add_gene_information <- function(
    result_table,
    gene_sets,
    DMP_gene_list
) {

  result_table$Pathway_Genes <- get_pathway_genes(
    result_table$ID,
    gene_sets
  )

  result_table$N_Pathway_Genes <- vapply(
    result_table$Pathway_Genes,
    count_gene_string,
    FUN.VALUE = integer(1)
  )

  result_table$Our_DMP_Genes_P_lt_0.05 <- vapply(
    result_table$Pathway_Genes,
    get_our_DMP_pathway_genes,
    DMP_gene_list = DMP_gene_list,
    FUN.VALUE = character(1)
  )

  result_table$N_Our_DMP_Genes_P_lt_0.05 <- vapply(
    result_table$Our_DMP_Genes_P_lt_0.05,
    count_gene_string,
    FUN.VALUE = integer(1)
  )

  return(
    result_table
  )
}

GO_GLM <- res1[
  !is.na(res1$pvalue) &
    res1$pvalue < 0.05,
  ,
  drop = FALSE
]

GO_GLM <- add_gene_information(
  result_table = GO_GLM,
  gene_sets = GO_sets,
  DMP_gene_list = DMP_genes_P005
)

GO_GLM <- GO_GLM[
  order(GO_GLM$pvalue),
]

GO_RRA_ORA <- rra_GO_ORA[
  !is.na(rra_GO_ORA$pvalue) &
    rra_GO_ORA$pvalue < 0.05,
  ,
  drop = FALSE
]

GO_RRA_ORA$RRA_Method <- "ORA"

GO_RRA_ORA <- add_gene_information(
  result_table = GO_RRA_ORA,
  gene_sets = GO_sets,
  DMP_gene_list = DMP_genes_P005
)

GO_RRA_GSEA <- rra_GO_GSEA[
  !is.na(rra_GO_GSEA$pvalue) &
    rra_GO_GSEA$pvalue < 0.05,
  ,
  drop = FALSE
]

GO_RRA_GSEA$RRA_Method <- "GSEA"

GO_RRA_GSEA <- add_gene_information(
  result_table = GO_RRA_GSEA,
  gene_sets = GO_sets,
  DMP_gene_list = DMP_genes_P005
)

all_GO_RRA_cols <- union(
  colnames(GO_RRA_ORA),
  colnames(GO_RRA_GSEA)
)

for (
  x in setdiff(
    all_GO_RRA_cols,
    colnames(GO_RRA_ORA)
  )
) {
  
  GO_RRA_ORA[[x]] <- NA
}

for (
  x in setdiff(
    all_GO_RRA_cols,
    colnames(GO_RRA_GSEA)
  )
) {
  
  GO_RRA_GSEA[[x]] <- NA
}

GO_RRA_ORA <- GO_RRA_ORA[
  ,
  all_GO_RRA_cols,
  drop = FALSE
]

GO_RRA_GSEA <- GO_RRA_GSEA[
  ,
  all_GO_RRA_cols,
  drop = FALSE
]

# This is NOT merging pathways.
# ORA and GSEA rows are simply placed one below the other.

GO_RRA <- rbind(
  GO_RRA_ORA,
  GO_RRA_GSEA
)

GO_RRA <- GO_RRA[
  order(GO_RRA$pvalue),
]

GO_GOMETH <- methylgometh_GO[
  !is.na(methylgometh_GO$pvalue) &
    methylgometh_GO$pvalue < 0.05,
  ,
  drop = FALSE
]

GO_GOMETH <- add_gene_information(
  result_table = GO_GOMETH,
  gene_sets = GO_sets,
  DMP_gene_list = DMP_genes_P005
)

GO_GOMETH <- GO_GOMETH[
  order(GO_GOMETH$pvalue),
]

wb_GO <- createWorkbook()

addWorksheet(
  wb_GO,
  "methylGLM"
)

addWorksheet(
  wb_GO,
  "methylRRA"
)

addWorksheet(
  wb_GO,
  "methylgometh"
)

writeData(
  wb_GO,
  "methylGLM",
  "GO pathways with methylGLM pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_GO,
  "methylGLM",
  paste0(
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_GO,
  "methylRRA",
  "GO pathways with methylRRA pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_GO,
  "methylRRA",
  paste0(
    "RRA_Method identifies ORA or GSEA. ",
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_GO,
  "methylgometh",
  "GO pathways with methylgometh pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_GO,
  "methylgometh",
  paste0(
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_GO,
  "methylGLM",
  GO_GLM,
  startRow = 4
)

writeData(
  wb_GO,
  "methylRRA",
  GO_RRA,
  startRow = 4
)

writeData(
  wb_GO,
  "methylgometh",
  GO_GOMETH,
  startRow = 4
)

freezePane(
  wb_GO,
  "methylGLM",
  firstActiveRow = 5
)

freezePane(
  wb_GO,
  "methylRRA",
  firstActiveRow = 5
)

freezePane(
  wb_GO,
  "methylgometh",
  firstActiveRow = 5
)

saveWorkbook(
  wb_GO,
  file.path(
    excel_output_dir,
    "GO_Pvalue_less_0.05_with_DMP_Genes.xlsx"
  ),
  overwrite = TRUE
)

KEGG_GLM <- res2[
  !is.na(res2$pvalue) &
    res2$pvalue < 0.05,
  ,
  drop = FALSE
]

KEGG_GLM <- add_gene_information(
  result_table = KEGG_GLM,
  gene_sets = KEGG_sets,
  DMP_gene_list = DMP_genes_P005
)

KEGG_GLM <- KEGG_GLM[
  order(KEGG_GLM$pvalue),
]

KEGG_RRA_ORA <- rra_KEGG_ORA[
  !is.na(rra_KEGG_ORA$pvalue) &
    rra_KEGG_ORA$pvalue < 0.05,
  ,
  drop = FALSE
]

KEGG_RRA_ORA$RRA_Method <- "ORA"

KEGG_RRA_ORA <- add_gene_information(
  result_table = KEGG_RRA_ORA,
  gene_sets = KEGG_sets,
  DMP_gene_list = DMP_genes_P005
)

KEGG_RRA_GSEA <- rra_KEGG_GSEA[
  !is.na(rra_KEGG_GSEA$pvalue) &
    rra_KEGG_GSEA$pvalue < 0.05,
  ,
  drop = FALSE
]

KEGG_RRA_GSEA$RRA_Method <- "GSEA"

KEGG_RRA_GSEA <- add_gene_information(
  result_table = KEGG_RRA_GSEA,
  gene_sets = KEGG_sets,
  DMP_gene_list = DMP_genes_P005
)

all_KEGG_RRA_cols <- union(
  colnames(KEGG_RRA_ORA),
  colnames(KEGG_RRA_GSEA)
)

for (
  x in setdiff(
    all_KEGG_RRA_cols,
    colnames(KEGG_RRA_ORA)
  )
) {
  
  KEGG_RRA_ORA[[x]] <- NA
}

for (
  x in setdiff(
    all_KEGG_RRA_cols,
    colnames(KEGG_RRA_GSEA)
  )
) {
  
  KEGG_RRA_GSEA[[x]] <- NA
}

KEGG_RRA_ORA <- KEGG_RRA_ORA[
  ,
  all_KEGG_RRA_cols,
  drop = FALSE
]

KEGG_RRA_GSEA <- KEGG_RRA_GSEA[
  ,
  all_KEGG_RRA_cols,
  drop = FALSE
]

KEGG_RRA <- rbind(
  KEGG_RRA_ORA,
  KEGG_RRA_GSEA
)

KEGG_RRA <- KEGG_RRA[
  order(KEGG_RRA$pvalue),
]

KEGG_GOMETH <- methylgometh_KEGG[
  !is.na(methylgometh_KEGG$pvalue) &
    methylgometh_KEGG$pvalue < 0.05,
  ,
  drop = FALSE
]

KEGG_GOMETH <- add_gene_information(
  result_table = KEGG_GOMETH,
  gene_sets = KEGG_sets,
  DMP_gene_list = DMP_genes_P005
)

KEGG_GOMETH <- KEGG_GOMETH[
  order(KEGG_GOMETH$pvalue),
]

wb_KEGG <- createWorkbook()

addWorksheet(
  wb_KEGG,
  "methylGLM"
)

addWorksheet(
  wb_KEGG,
  "methylRRA"
)

addWorksheet(
  wb_KEGG,
  "methylgometh"
)

writeData(
  wb_KEGG,
  "methylGLM",
  "KEGG pathways with methylGLM pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_KEGG,
  "methylGLM",
  paste0(
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_KEGG,
  "methylRRA",
  "KEGG pathways with methylRRA pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_KEGG,
  "methylRRA",
  paste0(
    "RRA_Method identifies ORA or GSEA. ",
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_KEGG,
  "methylgometh",
  "KEGG pathways with methylgometh pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_KEGG,
  "methylgometh",
  paste0(
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_KEGG,
  "methylGLM",
  KEGG_GLM,
  startRow = 4
)

writeData(
  wb_KEGG,
  "methylRRA",
  KEGG_RRA,
  startRow = 4
)

writeData(
  wb_KEGG,
  "methylgometh",
  KEGG_GOMETH,
  startRow = 4
)

freezePane(
  wb_KEGG,
  "methylGLM",
  firstActiveRow = 5
)

freezePane(
  wb_KEGG,
  "methylRRA",
  firstActiveRow = 5
)

freezePane(
  wb_KEGG,
  "methylgometh",
  firstActiveRow = 5
)

saveWorkbook(
  wb_KEGG,
  file.path(
    excel_output_dir,
    "KEGG_Pvalue_less_0.05_with_DMP_Genes.xlsx"
  ),
  overwrite = TRUE
)

Reactome_GLM <- res3[
  !is.na(res3$pvalue) &
    res3$pvalue < 0.05,
  ,
  drop = FALSE
]

Reactome_GLM <- add_gene_information(
  result_table = Reactome_GLM,
  gene_sets = Reactome_sets,
  DMP_gene_list = DMP_genes_P005
)

Reactome_GLM <- Reactome_GLM[
  order(Reactome_GLM$pvalue),
]

Reactome_RRA_ORA <- rra_Reactome_ORA[
  !is.na(rra_Reactome_ORA$pvalue) &
    rra_Reactome_ORA$pvalue < 0.05,
  ,
  drop = FALSE
]

Reactome_RRA_ORA$RRA_Method <- "ORA"

Reactome_RRA_ORA <- add_gene_information(
  result_table = Reactome_RRA_ORA,
  gene_sets = Reactome_sets,
  DMP_gene_list = DMP_genes_P005
)

Reactome_RRA_GSEA <- rra_Reactome_GSEA[
  !is.na(rra_Reactome_GSEA$pvalue) &
    rra_Reactome_GSEA$pvalue < 0.05,
  ,
  drop = FALSE
]

Reactome_RRA_GSEA$RRA_Method <- "GSEA"

Reactome_RRA_GSEA <- add_gene_information(
  result_table = Reactome_RRA_GSEA,
  gene_sets = Reactome_sets,
  DMP_gene_list = DMP_genes_P005
)

all_Reactome_RRA_cols <- union(
  colnames(Reactome_RRA_ORA),
  colnames(Reactome_RRA_GSEA)
)

for (
  x in setdiff(
    all_Reactome_RRA_cols,
    colnames(Reactome_RRA_ORA)
  )
) {
  
  Reactome_RRA_ORA[[x]] <- NA
}

for (
  x in setdiff(
    all_Reactome_RRA_cols,
    colnames(Reactome_RRA_GSEA)
  )
) {
  
  Reactome_RRA_GSEA[[x]] <- NA
}

Reactome_RRA_ORA <- Reactome_RRA_ORA[
  ,
  all_Reactome_RRA_cols,
  drop = FALSE
]

Reactome_RRA_GSEA <- Reactome_RRA_GSEA[
  ,
  all_Reactome_RRA_cols,
  drop = FALSE
]

Reactome_RRA <- rbind(
  Reactome_RRA_ORA,
  Reactome_RRA_GSEA
)

Reactome_RRA <- Reactome_RRA[
  order(Reactome_RRA$pvalue),
]

Reactome_GOMETH <- methylgometh_Reactome[
  !is.na(methylgometh_Reactome$pvalue) &
    methylgometh_Reactome$pvalue < 0.05,
  ,
  drop = FALSE
]

Reactome_GOMETH <- add_gene_information(
  result_table = Reactome_GOMETH,
  gene_sets = Reactome_sets,
  DMP_gene_list = DMP_genes_P005
)

Reactome_GOMETH <- Reactome_GOMETH[
  order(Reactome_GOMETH$pvalue),
]

wb_Reactome <- createWorkbook()

addWorksheet(
  wb_Reactome,
  "methylGLM"
)

addWorksheet(
  wb_Reactome,
  "methylRRA"
)

addWorksheet(
  wb_Reactome,
  "methylgometh"
)

writeData(
  wb_Reactome,
  "methylGLM",
  "Reactome pathways with methylGLM pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_Reactome,
  "methylGLM",
  paste0(
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_Reactome,
  "methylRRA",
  "Reactome pathways with methylRRA pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_Reactome,
  "methylRRA",
  paste0(
    "RRA_Method identifies ORA or GSEA. ",
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_Reactome,
  "methylgometh",
  "Reactome pathways with methylgometh pathway P < 0.05",
  startRow = 1
)

writeData(
  wb_Reactome,
  "methylgometh",
  paste0(
    "Our_DMP_Genes_P_lt_0.05 = genes in this pathway having ",
    "at least one CpG in our DMP dataset with raw CpG P.Value < 0.05"
  ),
  startRow = 2
)

writeData(
  wb_Reactome,
  "methylGLM",
  Reactome_GLM,
  startRow = 4
)

writeData(
  wb_Reactome,
  "methylRRA",
  Reactome_RRA,
  startRow = 4
)

writeData(
  wb_Reactome,
  "methylgometh",
  Reactome_GOMETH,
  startRow = 4
)

freezePane(
  wb_Reactome,
  "methylGLM",
  firstActiveRow = 5
)

freezePane(
  wb_Reactome,
  "methylRRA",
  firstActiveRow = 5
)

freezePane(
  wb_Reactome,
  "methylgometh",
  firstActiveRow = 5
)

saveWorkbook(
  wb_Reactome,
  file.path(
    excel_output_dir,
    "Reactome_Pvalue_less_0.05_with_DMP_Genes.xlsx"
  ),
  overwrite = TRUE
)

cat(
  "\n====================================================\n"
)

cat(
  "PATHWAY P < 0.05 EXPORT COMPLETED\n"
)

cat(
  "====================================================\n\n"
)

cat(
  "GO\n",
  "methylGLM:", nrow(GO_GLM), "\n",
  "methylRRA ORA:", nrow(GO_RRA_ORA), "\n",
  "methylRRA GSEA:", nrow(GO_RRA_GSEA), "\n",
  "methylgometh:", nrow(GO_GOMETH), "\n\n"
)

cat(
  "KEGG\n",
  "methylGLM:", nrow(KEGG_GLM), "\n",
  "methylRRA ORA:", nrow(KEGG_RRA_ORA), "\n",
  "methylRRA GSEA:", nrow(KEGG_RRA_GSEA), "\n",
  "methylgometh:", nrow(KEGG_GOMETH), "\n\n"
)

cat(
  "Reactome\n",
  "methylGLM:", nrow(Reactome_GLM), "\n",
  "methylRRA ORA:", nrow(Reactome_RRA_ORA), "\n",
  "methylRRA GSEA:", nrow(Reactome_RRA_GSEA), "\n",
  "methylgometh:", nrow(Reactome_GOMETH), "\n\n"
)

cat(
  "Files saved to:\n",
  excel_output_dir,
  "\n"
)
cat(
  "KEGG:\n",
  "methylGLM P < 0.05 =", nrow(KEGG_GLM), "\n",
  "methylRRA ORA P < 0.05 =", nrow(KEGG_RRA_ORA), "\n",
  "methylRRA GSEA P < 0.05 =", nrow(KEGG_RRA_GSEA), "\n",
  "methylgometh P < 0.05 =", nrow(KEGG_GOMETH),
  "\n\n"
)

cat(
  "Reactome:\n",
  "methylGLM P < 0.05 =", nrow(Reactome_GLM), "\n",
  "methylRRA ORA P < 0.05 =", nrow(Reactome_RRA_ORA), "\n",
  "methylRRA GSEA P < 0.05 =", nrow(Reactome_RRA_GSEA), "\n",
  "methylgometh P < 0.05 =", nrow(Reactome_GOMETH),
  "\n"
)
saveRDS(list(methylGLM_GO = res1, methylGLM_KEGG = res2, methylGLM_Reactome = res3,
  RRA_GO_ORA = rra_GO_ORA, RRA_KEGG_ORA = rra_KEGG_ORA, RRA_Reactome_ORA = rra_Reactome_ORA,
  RRA_GO_GSEA = rra_GO_GSEA, RRA_KEGG_GSEA = rra_KEGG_GSEA, RRA_Reactome_GSEA = rra_Reactome_GSEA,
  GOmeth_GO = methylgometh_GO, GOmeth_KEGG = methylgometh_KEGG,
  GOmeth_Reactome = methylgometh_Reactome), file.path(run_dir, "All_raw_pathway_results.rds"))
write.csv(data.frame(Probe_ID = names(cpg.pval), P.Value = unname(cpg.pval)),
          file.path(run_dir, "Tested_CpG_P_values.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(run_dir, "sessionInfo.txt"))
writeLines("All analysis and export sections completed.", file.path(run_dir, "COMPLETE.txt"))
