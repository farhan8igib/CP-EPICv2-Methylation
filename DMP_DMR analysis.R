# CP EPICv2 DNA methylation analysis

options(stringsAsFactors = FALSE)
set.seed(1)
suppressPackageStartupMessages({
  library(RnBeads)
  library(RnBeads.hg38)
  library(EpiDISH)
  library(limma)
  library(DMRcate)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(dplyr)
  library(tidyr)
})

# 1. Data import and preprocessing

setwd("PATH_TO_PROJECT_DIRECTORY")

dataDir <- file.path(getwd(), "data")
resultDir <- file.path(getwd(), "results")
datasetDir <- file.path(dataDir, "CP")
idatDir <- file.path(datasetDir, "dataset", "idat")
SampleSheet <- file.path(datasetDir, "dataset", "Sample_Sheet.csv")
reportDir <- file.path(resultDir, "EPICv2_results")
dir.create(reportDir, recursive = TRUE, showWarnings = FALSE)
rnb.options(identifiers.column = "Sample_Name")
rnb.getOption("identifiers.column")
theme_set(theme_bw())
data.source <- c(idatDir, SampleSheet)

result <- rnb.run.import(
  data.source,
  data.type = "infinium.idat.dir",
  dir.reports = reportDir
)

rnbs <- result$rnb.set
library(ff)
dir.create("~/fftemp", showWarnings = FALSE)
options(fftempdir = "~/fftemp")

packageVersion("RnBeads")
packageVersion("ff")
packageVersion("RnBeads.hg38")
R.version.string
sessionInfo()

getOption("fftempdir")
system("df -h")

rnb.options("filtering.greedycut")
rnb.options(
  filtering.snp = "3",
  filtering.cross.reactive = FALSE,
  filtering.sex.chromosomes.removal = TRUE,
  normalization.method = "wm.dasen",
  normalization.background.method = "none",
  imputation.method = "none"
)

cat("\nImputation method during preprocessing:\n")
print(rnb.getOption("imputation.method"))
rnbs <- result$rnb.set
result <- rnb.run.preprocessing(rnbs, reportDir)
rnbs <- result$rnb.set

# 2. EPICv2 cross-hybridisation filtering
if (!requireNamespace("AnnotationHub", quietly = TRUE)) {
  stop('Install AnnotationHub first: BiocManager::install("AnnotationHub")')
}
manifest_file <- file.path(reportDir, "EPICv2manifest_AH116484.rds")
if (file.exists(manifest_file)) {
  epic_manifest <- readRDS(manifest_file)
} else {
  ah <- AnnotationHub::AnnotationHub()
  epic_manifest <- as.data.frame(ah[["AH116484"]])
  saveRDS(epic_manifest, manifest_file)
  capture.output(ah["AH116484"], file = file.path(reportDir, "EPICv2manifest_source.txt"))
}
epic_manifest <- as.data.frame(epic_manifest)
stopifnot(all(c("CH_BLAT", "CH_WGBS_evidence") %in% colnames(epic_manifest)))
manifest_ids <- rownames(epic_manifest)
if ("IlmnID" %in% colnames(epic_manifest)) {
  manifest_ids <- as.character(epic_manifest$IlmnID)
}
stopifnot(!anyDuplicated(manifest_ids))
ch_ids <- rownames(meth(rnbs, row.names = TRUE))
ch_match <- match(ch_ids, manifest_ids)
if (anyNA(ch_match)) {
  writeLines(ch_ids[is.na(ch_match)], file.path(reportDir, "unmatched_EPICv2_probe_IDs.txt"))
  stop("Some probe IDs do not match the EPICv2 manifest; inspect unmatched_EPICv2_probe_IDs.txt.")
}
ch_anno <- epic_manifest[ch_match, c("CH_BLAT", "CH_WGBS_evidence"), drop = FALSE]
ch_flag <- toupper(trimws(as.character(ch_anno$CH_BLAT))) %in% "Y" |
  toupper(trimws(as.character(ch_anno$CH_WGBS_evidence))) %in% "Y"
ch_audit <- data.frame(Probe_ID = ch_ids, ch_anno, Removed = ch_flag, row.names = NULL)
write.csv(ch_audit, file.path(reportDir, "cross_hybridisation_probe_audit.csv"), row.names = FALSE)
write.csv(ch_audit[ch_flag, ], file.path(reportDir, "cross_hybridising_probes_removed.csv"), row.names = FALSE)
write.csv(data.frame(Probes_before = length(ch_ids), Removed = sum(ch_flag),
                     Probes_after = sum(!ch_flag)),
          file.path(reportDir, "cross_hybridisation_counts.csv"), row.names = FALSE)
if (any(ch_flag)) rnbs <- remove.sites(rnbs, ch_ids[ch_flag])
cat("\nEPICv2 cross-hybridising probes removed:", sum(ch_flag), "\n")
writeLines(c(
  "Source: Peters et al. (2024), https://doi.org/10.1186/s12864-024-10027-5; AnnotationHub AH116484.",
  "Excluded CH_BLAT=Y OR CH_WGBS_evidence=Y using RNBeads remove.sites().",
  "CH_BLAT flags predicted cross-hybridisation; this conservative rule includes predictions without WGBS confirmation.",
  "Applied after standard preprocessing and before replicate selection and imputation.",
  "The RNBeads preprocessing HTML precedes this extra step; use cross_hybridisation_counts.csv for these exclusions."
), file.path(reportDir, "cross_hybridisation_method.txt"))

# 3. Replicate probe selection: fewest missing values, then alphabetical probe ID
rep_beta <- meth(rnbs, row.names = TRUE)
rep_anno <- annotation(rnbs)
stopifnot(nrow(rep_anno) == nrow(rep_beta))
stopifnot(all(c("Chromosome", "Start") %in% colnames(rep_anno)))
if (anyNA(rep_anno[, "Chromosome"]) || anyNA(rep_anno[, "Start"])) {
  stop("Missing genomic positions: review annotation before resolving replicates.")
}
rep_key <- paste(rep_anno[, "Chromosome"], rep_anno[, "Start"], sep = ":")
rep_ids <- rownames(rep_beta)
rep_order <- order(rep_key, rowMeans(is.na(rep_beta)), rep_ids)
rep_keep <- rep_order[!duplicated(rep_key[rep_order])]
rep_drop <- setdiff(seq_len(nrow(rep_beta)), rep_keep)
rep_map <- data.frame(
  Probe_ID = rep_ids,
  Position = rep_key,
  Representative_ID = rep_ids[rep_keep][match(rep_key, rep_key[rep_keep])],
  Retained = seq_along(rep_ids) %in% rep_keep
)
write.csv(rep_map, file.path(reportDir, "replicate_probe_handling.csv"), row.names = FALSE)
write.csv(data.frame(
  Probes_before = nrow(rep_beta),
  Redundant_probes_removed = length(rep_drop),
  Unique_positions_retained = length(rep_keep)
), file.path(reportDir, "replicate_probe_counts.csv"), row.names = FALSE)
if (length(rep_drop)) rnbs <- remove.sites(rnbs, rep_ids[rep_drop])
if (anyDuplicated(sub("_.*", "", rownames(meth(rnbs, row.names = TRUE))))) {
  stop("Repeated CpG names remain at different positions; review annotation before UniLIFE matching.")
}
rm(rep_beta, rep_anno)

beta <- meth(rnbs, row.names = TRUE)

cat("Total beta values:", length(beta), "\n")
cat("Missing beta values:", sum(is.na(beta)), "\n")
cat("Percent missing:",
    100 * sum(is.na(beta)) / length(beta), "%\n")

cat("CpGs containing at least one NA:",
    sum(rowSums(is.na(beta)) > 0), "\n")

cat("Samples containing at least one NA:",
    sum(colSums(is.na(beta)) > 0), "\n")

summary(rowSums(is.na(beta)))
summary(colSums(is.na(beta)))
rnbsSaveDir <- file.path(reportDir, "CP_import")
save.rnb.set(rnbs, rnbsSaveDir, archive = TRUE)
args(rnb.execute.imputation)
rnb.getOption("imputation.method")

# 4. KNN imputation after preprocessing

beta_before <- meth(rnbs, row.names = TRUE)

cat("Missing values before imputation:",
    sum(is.na(beta_before)), "\n")

cat("CpGs with at least one NA:",
    sum(rowSums(is.na(beta_before)) > 0), "\n")

rnb.options(
  imputation.method = "knn"
)

rnb.getOption("imputation.method")

rnbs_imputed <- rnb.execute.imputation(
  rnbs,
  method = rnb.getOption("imputation.method"),
  update.ff = TRUE
)

beta_after <- meth(rnbs_imputed, row.names = TRUE)

cat("Missing values before:",
    sum(is.na(beta_before)), "\n")

cat("Missing values after:",
    sum(is.na(beta_after)), "\n")

cat("CpGs with NA after:",
    sum(rowSums(is.na(beta_after)) > 0), "\n")

cat("Samples with NA after:",
    sum(colSums(is.na(beta_after)) > 0), "\n")

isImputed(rnbs_imputed)

imputedSaveDir <- file.path(
  reportDir,
  "CP_import_KNN_imputed"
)

save.rnb.set(
  rnbs_imputed,
  imputedSaveDir,
  archive = TRUE
)

cat("Saved imputed RnBSet to:\n",
    imputedSaveDir, "\n")

# 5. Downstream analysis

set.seed(1)

library(RnBeads)
library(RnBeads.hg38)
library(EpiDISH)
library(sva)
library(limma)
library(DMRcate)

rnbs <- rnbs_imputed

beta <- meth(
  rnbs,
  row.names = TRUE
)

cat("Samples:", ncol(beta), "\n")
cat("CpGs:", nrow(beta), "\n")
cat("Missing beta values:", sum(is.na(beta)), "\n")

stopifnot(sum(is.na(beta)) == 0)

# 6. UniLIFE cell-type estimation

data(
  centUniLIFE.m,
  package = "EpiDISH"
)

cat("\nUniLIFE reference dimensions:\n")
print(dim(centUniLIFE.m))

cat("\nUniLIFE cell types:\n")
print(colnames(centUniLIFE.m))

beta_unilife <- beta

rownames(beta_unilife) <-
  sub("_.*", "", rownames(beta_unilife))

common_cpgs <- intersect(
  rownames(beta_unilife),
  rownames(centUniLIFE.m)
)

cat(
  "\nMatched UniLIFE CpGs:",
  length(common_cpgs),
  "of",
  nrow(centUniLIFE.m),
  "\n"
)

beta_unilife <- beta_unilife[
  common_cpgs,
  ,
  drop = FALSE
]

ref_unilife <- centUniLIFE.m[
  common_cpgs,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(beta_unilife),
    rownames(ref_unilife)
  )
)

cat(
  "Missing values at UniLIFE CpGs:",
  sum(is.na(beta_unilife)),
  "\n"
)

stopifnot(
  sum(is.na(beta_unilife)) == 0
)

unilife_result <- epidish(
  beta.m = beta_unilife,
  ref.m = ref_unilife,
  method = "RPC"
)

propUniLIFE <- as.data.frame(
  unilife_result$estF
)

cat("\nUniLIFE fractions:\n")
print(head(propUniLIFE))

cat("\nCell types:\n")
print(colnames(propUniLIFE))

write.csv(
  propUniLIFE,
  file.path(
    reportDir,
    "UniLIFE_cell_fractions.csv"
  ),
  row.names = TRUE
)

# 7. PCA of cell fractions

cell_pca <- prcomp(
  propUniLIFE,
  center = TRUE,
  scale. = TRUE
)

cell_pc_variance <-
  100 *
  cell_pca$sdev^2 /
  sum(cell_pca$sdev^2)

cell_pc_table <- data.frame(
  PC = paste0(
    "Cell_PC",
    seq_along(cell_pc_variance)
  ),
  Variance_Percent =
    cell_pc_variance,
  Cumulative_Percent =
    cumsum(cell_pc_variance)
)

print(cell_pc_table)

write.csv(
  cell_pc_table,
  file.path(
    reportDir,
    "UniLIFE_cell_PC_variance.csv"
  ),
  row.names = FALSE
)

n_cell_pcs <- 5

cell_PCs <- as.data.frame(
  cell_pca$x[
    ,
    1:n_cell_pcs,
    drop = FALSE
  ]
)

colnames(cell_PCs) <-
  paste0(
    "Cell_PC",
    1:n_cell_pcs
  )

head(cell_PCs)

for (pc in colnames(cell_PCs)) {

  rnbs <- addPheno(
    rnbs,
    cell_PCs[[pc]],
    pc
  )
}

cat("\nAdded cell PCs:\n")
print(
  colnames(cell_PCs)
)

# 8. Surrogate variable analysis

library(sva)

cat("\nPhenotype columns before SVA:\n")
print(colnames(pheno(rnbs)))

# Use methylation-predicted sex for analysis; preserve recorded gender.
sex_pheno <- pheno(rnbs)
if (!("Predicted Sex" %in% colnames(sex_pheno))) {
  stop("Predicted Sex column is missing from the RnBeads phenotype table.")
}
sex_for_analysis <- tolower(trimws(as.character(sex_pheno[["Predicted Sex"]])))
if (anyNA(sex_for_analysis) || any(!sex_for_analysis %in% c("male", "female"))) {
  stop("Predicted Sex contains missing or unrecognised values; review these samples before continuing.")
}
sex_for_analysis <- factor(sex_for_analysis, levels = c("female", "male"))
rnbs <- addPheno(rnbs, sex_for_analysis, "Sex_for_analysis")
sex_audit <- data.frame(
  Sample_Name = as.character(sex_pheno[["Sample_Name"]]),
  Recorded_Gender = as.character(sex_pheno[["Gender"]]),
  Predicted_Sex = as.character(sex_pheno[["Predicted Sex"]]),
  Sex_for_analysis = as.character(sex_for_analysis)
)
sex_audit$Discordant <- tolower(trimws(sex_audit$Recorded_Gender)) !=
  sex_audit$Sex_for_analysis
write.csv(sex_audit, file.path(reportDir, "recorded_and_predicted_sex.csv"), row.names = FALSE)

required_covariates <- c(
  "Sample_Group",
  "Age",
  "Sex_for_analysis",
  "Batch",
  "Cell_PC1",
  "Cell_PC2",
  "Cell_PC3",
  "Cell_PC4",
  "Cell_PC5"
)

missing_covariates <- setdiff(
  required_covariates,
  colnames(pheno(rnbs))
)

if (length(missing_covariates) > 0) {
  stop(
    "Missing phenotype columns: ",
    paste(missing_covariates, collapse = ", ")
  )
}

rnb.options(
  inference.targets.sva = "Sample_Group",
  inference.sva.num.method = "be",

  covariate.adjustment.columns = c(
    "Age",
    "Sex_for_analysis",
    "Batch",
    "Cell_PC1",
    "Cell_PC2",
    "Cell_PC3",
    "Cell_PC4",
    "Cell_PC5"
  )
)

cat("\nSVA target:\n")
print(
  rnb.getOption(
    "inference.targets.sva"
  )
)

cat("\nKnown covariates used for SVA:\n")
print(
  rnb.getOption(
    "covariate.adjustment.columns"
  )
)

cat("\nSVA number-selection method:\n")
print(
  rnb.getOption(
    "inference.sva.num.method"
  )
)

svaReportDir <- file.path(
  reportDir,
  "SVA_UniLIFE_CellPC"
)

dir.create(
  svaReportDir,
  recursive = TRUE,
  showWarnings = FALSE
)

set.seed(1)

result_sva <- rnb.run.inference(
  rnbs,
  svaReportDir
)

rnbs <- result_sva$rnb.set

sva_values <- get.covariates.sva(
  rnbs,
  "Sample_Group"
)

if (
  is.null(sva_values) ||
  length(sva_values) == 0
) {

  cat(
    "\nNo surrogate variables were identified for Sample_Group.\n"
  )

  sva_values <- NULL
  sv_names <- character(0)

} else {

  sva_values <- as.data.frame(
    sva_values
  )

  if (ncol(sva_values) == 0) {

    cat(
      "\nNo surrogate variables were identified for Sample_Group.\n"
    )

    sva_values <- NULL
    sv_names <- character(0)

  } else {

    colnames(sva_values) <- paste0(
      "SVA",
      seq_len(ncol(sva_values))
    )

    sv_names <- colnames(
      sva_values
    )

    cat(
      "\nNumber of surrogate variables:",
      length(sv_names),
      "\n"
    )
  }
}

pheno_after_sva <- pheno(
  rnbs
)

if (!is.null(sva_values)) {

  stopifnot(
    nrow(pheno_after_sva) ==
      nrow(sva_values)
  )

  extended_pheno_table <- cbind(
    pheno_after_sva,
    sva_values
  )

} else {

  extended_pheno_table <- pheno_after_sva
}

write.csv(
  extended_pheno_table,
  file.path(
    reportDir,
    "extended_pheno_UniLIFE_CellPC.csv"
  ),
  row.names = FALSE
)

cat(
  "\nSaved extended phenotype table.\n"
)

# 9. Phenotype preparation

pheno_df <- extended_pheno_table
if (!("Family_No" %in% names(pheno_df)) && "Family_No." %in% names(pheno_df)) {
  pheno_df$Family_No <- pheno_df[["Family_No."]]
}

cat("\nSample groups:\n")
print(table(pheno_df$Sample_Group))

cat("\nGender:\n")
print(table(pheno_df$Gender))

cat("\nFamilies:\n")
print(table(pheno_df$Family_No))

cat("\nAge:\n")
print(summary(pheno_df$Age))

pheno_df$Gender <- factor(
  pheno_df$Gender
)

pheno_df$Sex_for_analysis <- factor(
  pheno_df$Sex_for_analysis, levels = c("female", "male")
)

pheno_df$Family_No <- factor(
  pheno_df$Family_No
)

pheno_df$Batch <- factor(
  pheno_df$Batch
)

cat("\nSample_Group levels before setting reference:\n")
print(unique(pheno_df$Sample_Group))

pheno_df$Sample_Group <- factor(
  pheno_df$Sample_Group,
  levels = c(
    "Normal",
    "CP"
  )
)

# 10. Conversion to M-values

beta <- meth(
  rnbs,
  row.names = TRUE
)

cat(
  "Beta dimensions:",
  dim(beta),
  "\n"
)

cat(
  "Missing beta values:",
  sum(is.na(beta)),
  "\n"
)

epsilon <- 1e-6

beta_for_M <- pmin(
  pmax(
    beta,
    epsilon
  ),
  1 - epsilon
)

M <- log2(
  beta_for_M /
    (1 - beta_for_M)
)

cat(
  "Missing M-values:",
  sum(is.na(M)),
  "\n"
)

cat(
  "Infinite M-values:",
  sum(!is.finite(M)),
  "\n"
)

cat(
  "\nSamples in methylation matrix:",
  ncol(M),
  "\n"
)

cat(
  "Samples in phenotype table:",
  nrow(pheno_df),
  "\n"
)

stopifnot(
  ncol(M) ==
    nrow(pheno_df)
)

# 11. Design matrix

cell_pc_names <- paste0(
  "Cell_PC",
  1:5
)

model_variables <- c(
  "Sample_Group",
  "Age",
  "Sex_for_analysis",
  "Batch",
  cell_pc_names,
  sv_names
)

formula_string <- paste(
  "~",
  paste(
    model_variables,
    collapse = " + "
  )
)

cat(
  "\nFinal model:\n"
)

cat(
  formula_string,
  "\n"
)

design <- model.matrix(
  as.formula(formula_string),
  data = pheno_df
)

cat(
  "\nDesign dimensions:",
  dim(design),
  "\n"
)

cat(
  "\nDesign columns:\n"
)

print(
  colnames(design)
)

cat(
  "\nDesign rank:",
  qr(design)$rank,
  "/",
  ncol(design),
  "\n"
)

if (
  qr(design)$rank !=
  ncol(design)
) {

  stop(
    "Design matrix is not full rank."
  )
}

# 12. Family-adjusted limma model

library(limma)

family_block <- pheno_df$Family_No

corfit <- duplicateCorrelation(
  M,
  design = design,
  block = family_block
)

cat(
  "\nConsensus family correlation:",
  corfit$consensus.correlation,
  "\n"
)

fit <- lmFit(
  M,
  design = design,
  block = family_block,
  correlation = corfit$consensus.correlation
)

fit <- eBayes(
  fit,
  robust = TRUE
)

print(colnames(design))

cp_coef <- grep(
  "Sample_Group.*CP",
  colnames(design),
  value = TRUE
)

cat(
  "\nCP coefficient:",
  cp_coef,
  "\n"
)

if (length(cp_coef) != 1) {
  stop(
    "Could not uniquely identify the CP coefficient."
  )
}

# 13. Differentially methylated positions

dmp <- topTable(
  fit,
  coef = cp_coef,
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

dmp$Probe_ID <- rownames(dmp)

cat(
  "\nNumber of CpGs tested:",
  nrow(dmp),
  "\n"
)

# 14. Unadjusted beta means and delta beta

cp_idx <- pheno_df$Sample_Group == "CP"

control_idx <- pheno_df$Sample_Group != "CP"

cat(
  "\nCP samples:",
  sum(cp_idx),
  "\n"
)

cat(
  "Control samples:",
  sum(control_idx),
  "\n"
)

mean_CP_unadjusted <- rowMeans(
  beta[, cp_idx, drop = FALSE],
  na.rm = TRUE
)

mean_Control_unadjusted <- rowMeans(
  beta[, control_idx, drop = FALSE],
  na.rm = TRUE
)

delta_beta_unadjusted <-
  mean_CP_unadjusted -
  mean_Control_unadjusted
dmp$Mean_Beta_CP_Unadjusted <-
  mean_CP_unadjusted[dmp$Probe_ID]

dmp$Mean_Beta_Control_Unadjusted <-
  mean_Control_unadjusted[dmp$Probe_ID]

dmp$DeltaBeta_Unadjusted_CP_minus_Control <-
  delta_beta_unadjusted[dmp$Probe_ID]

# 15. Adjusted beta means and delta beta

pheno_as_control <- pheno_df
pheno_as_CP <- pheno_df

reference_group <- levels(pheno_df$Sample_Group)[1]

cat(
  "\nReference group:",
  reference_group,
  "\n"
)

pheno_as_control$Sample_Group <- factor(
  reference_group,
  levels = levels(pheno_df$Sample_Group)
)

pheno_as_CP$Sample_Group <- factor(
  "CP",
  levels = levels(pheno_df$Sample_Group)
)

design_control <- model.matrix(
  as.formula(formula_string),
  data = pheno_as_control
)

design_CP <- model.matrix(
  as.formula(formula_string),
  data = pheno_as_CP
)

stopifnot(
  identical(
    colnames(design_control),
    colnames(design)
  )
)

stopifnot(
  identical(
    colnames(design_CP),
    colnames(design)
  )
)

coef_matrix <- fit$coefficients

dim(coef_matrix)
colnames(coef_matrix)

mean_design_control <- colMeans(
  design_control
)

mean_design_CP <- colMeans(
  design_CP
)

adjusted_M_Control <- as.vector(
  coef_matrix %*%
    mean_design_control
)

adjusted_M_CP <- as.vector(
  coef_matrix %*%
    mean_design_CP
)

names(adjusted_M_Control) <-
  rownames(coef_matrix)

names(adjusted_M_CP) <-
  rownames(coef_matrix)

M_to_beta <- function(M) {

  2^M / (1 + 2^M)

}

adjusted_beta_Control <-
  M_to_beta(
    adjusted_M_Control
  )

adjusted_beta_CP <-
  M_to_beta(
    adjusted_M_CP
  )

adjusted_delta_beta <-
  adjusted_beta_CP -
  adjusted_beta_Control
dmp$Mean_Beta_CP_Adjusted <-
  adjusted_beta_CP[
    dmp$Probe_ID
  ]

dmp$Mean_Beta_Control_Adjusted <-
  adjusted_beta_Control[
    dmp$Probe_ID
  ]

dmp$DeltaBeta_Adjusted_CP_minus_Control <-
  adjusted_delta_beta[
    dmp$Probe_ID
  ]

head(
  dmp[, c(
    "Probe_ID",
    "logFC",
    "P.Value",
    "adj.P.Val",
    "Mean_Beta_CP_Unadjusted",
    "Mean_Beta_Control_Unadjusted",
    "DeltaBeta_Unadjusted_CP_minus_Control",
    "Mean_Beta_CP_Adjusted",
    "Mean_Beta_Control_Adjusted",
    "DeltaBeta_Adjusted_CP_minus_Control"
  )],
  20
)

# 16. EPICv2 annotation and DMP export

library(minfi)
library(
  IlluminaHumanMethylationEPICv2anno.20a1.hg38
)
anno <- minfi::getAnnotation(
  IlluminaHumanMethylationEPICv2anno.20a1.hg38
)

anno <- as.data.frame(
  anno
)

cat(
  "\nAnnotation dimensions:",
  dim(anno),
  "\n"
)

head(anno)
anno$Annotation_Probe_ID <-
  rownames(anno)
anno$CpG_ID <-
  sub(
    "_.*",
    "",
    anno$Annotation_Probe_ID
  )

dmp$CpG_ID <-
  sub(
    "_.*",
    "",
    dmp$Probe_ID
  )

annotation_match <- match(
  dmp$Probe_ID,
  anno$Annotation_Probe_ID
)

cat(
  "\nExact EPICv2 probe-ID matches:",
  sum(!is.na(annotation_match)),
  "of",
  nrow(dmp),
  "\n"
)
anno_matched <-
  anno[
    annotation_match,
    ,
    drop = FALSE
  ]

rownames(anno_matched) <- NULL
anno_matched$Annotation_Probe_ID <- NULL
anno_matched$CpG_ID <- NULL

dmp_annotated <- cbind(
  dmp,
  anno_matched
)

main_columns <- c(
  "Probe_ID",
  "CpG_ID",

  "logFC",
  "AveExpr",
  "t",
  "P.Value",
  "adj.P.Val",
  "B",

  "Mean_Beta_CP_Unadjusted",
  "Mean_Beta_Control_Unadjusted",
  "DeltaBeta_Unadjusted_CP_minus_Control",

  "Mean_Beta_CP_Adjusted",
  "Mean_Beta_Control_Adjusted",
  "DeltaBeta_Adjusted_CP_minus_Control"
)

other_columns <- setdiff(
  colnames(dmp_annotated),
  main_columns
)

dmp_annotated <- dmp_annotated[
  ,
  c(
    main_columns,
    other_columns
  )
]

master_file <- file.path(
  reportDir,
  "DMP_MASTER_Annotated_UniLIFE_CellPC_SVA_FamilyAdjusted.csv"
)

write.csv(
  dmp_annotated,
  master_file,
  row.names = FALSE
)

cat(
  "\nMaster annotated DMP file saved:\n",
  master_file,
  "\n"
)

cat(
  "\nTotal CpGs:",
  nrow(dmp_annotated),
  "\n"
)

cat(
  "Annotation matched:",
  sum(!is.na(annotation_match)),
  "\n"
)

cat(
  "FDR < 0.05:",
  sum(
    dmp_annotated$adj.P.Val < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Nominal P < 1e-4:",
  sum(
    dmp_annotated$P.Value < 1e-4,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "\nUnadjusted Delta beta range:\n"
)

print(
  range(
    dmp_annotated$DeltaBeta_Unadjusted_CP_minus_Control,
    na.rm = TRUE
  )
)

cat(
  "\nAdjusted Delta beta range:\n"
)

print(
  range(
    dmp_annotated$DeltaBeta_Adjusted_CP_minus_Control,
    na.rm = TRUE
  )
)

# 17. QQ plot and genomic inflation factor

pvals <- dmp_annotated$P.Value

pvals <- pvals[
  !is.na(pvals) &
    is.finite(pvals) &
    pvals > 0 &
    pvals <= 1
]

cat(
  "\nNumber of P-values used for QQ plot:",
  length(pvals),
  "\n"
)

if (!length(pvals)) stop("No valid P values for the QQ plot.")
chisq <- qchisq(
  pvals,
  df = 1,
  lower.tail = FALSE
)

lambda_gc <- median(
  chisq,
  na.rm = TRUE
) / qchisq(
  0.5,
  df = 1
)

cat(
  "\nLambda GC:",
  lambda_gc,
  "\n"
)

observed <- -log10(
  sort(pvals)
)

expected <- -log10(
  ppoints(length(pvals))
)

qq_df <- data.frame(
  Expected = expected,
  Observed = observed
)

library(ggplot2)

qq_plot <- ggplot(
  qq_df,
  aes(
    x = Expected,
    y = Observed
  )
) +

  geom_point(
    size = 1.2,
    alpha = 0.6
  ) +

  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed"
  ) +

  annotate(
    "text",
    x = Inf,
    y = -Inf,
    label = paste0("lambda[GC] == ", sprintf("%.3f", lambda_gc)),
    parse = TRUE,
    hjust = 1.2,
    vjust = -1.2,
    size = 5
  ) +

  labs(
    title = "QQ Plot of DMP Association P-values",
    x = expression(
      Expected~~-log[10](P)
    ),
    y = expression(
      Observed~~-log[10](P)
    )
  ) +

  theme_classic(
    base_size = 14
  )

print(qq_plot)

ggsave(
  filename = file.path(
    reportDir,
    "QQ_plot_DMP_UniLIFE_CellPC_Batch_be.pdf"
  ),
  plot = qq_plot,
  width = 6,
  height = 6
)

ggsave(
  filename = file.path(
    reportDir,
    "QQ_plot_DMP_UniLIFE_CellPC_Batch_be.png"
  ),
  plot = qq_plot,
  width = 6,
  height = 6,
  dpi = 300
)

cat(
  "\nQQ plot saved.\n"
)

# 18. DMRcate using family-adjusted limma statistics

library(DMRcate)
library(GenomicRanges)
library(IRanges)

dmrDir <- file.path(reportDir, "DMRcate_FamilyAdjusted")
dir.create(dmrDir, recursive = TRUE, showWarnings = FALSE)
dmr_site_fdr <- 0.05
dmr_lambda <- 1000
dmr_C <- 2
dmr_min_cpgs <- 2L

required_dmr_cols <- c("Probe_ID", "chr", "pos", "t", "P.Value",
                       "adj.P.Val", "DeltaBeta_Adjusted_CP_minus_Control")
if (!all(required_dmr_cols %in% names(dmp_annotated))) {
  stop("Missing DMRcate input columns: ",
       paste(setdiff(required_dmr_cols, names(dmp_annotated)), collapse = ", "))
}
dmr_input <- dmp_annotated[, required_dmr_cols]
dmr_input$chr <- as.character(dmr_input$chr)
dmr_input$pos <- suppressWarnings(as.numeric(as.character(dmr_input$pos)))
valid_dmr <- !is.na(dmr_input$chr) & grepl("^chr([0-9]+|X|Y)$", dmr_input$chr) &
  is.finite(dmr_input$pos) & dmr_input$pos > 0 &
  is.finite(dmr_input$t) & is.finite(dmr_input$P.Value) &
  dmr_input$P.Value >= 0 & dmr_input$P.Value <= 1 &
  is.finite(dmr_input$adj.P.Val) &
  is.finite(dmr_input$DeltaBeta_Adjusted_CP_minus_Control)
write.csv(dmr_input[!valid_dmr, ],
          file.path(dmrDir, "CpGs_excluded_invalid_annotation_or_statistics.csv"), row.names = FALSE)

# Fail on invalid inputs to preserve the tested CpG universe.
if (!all(valid_dmr)) {
  stop("Some DMRcate inputs are invalid. Review the exclusion audit before regional analysis.")
}
stopifnot(!anyDuplicated(paste(dmr_input$chr, dmr_input$pos, sep = ":")))

dmr_gr <- GenomicRanges::GRanges(
  seqnames = dmr_input$chr,
  ranges = IRanges::IRanges(start = as.integer(dmr_input$pos), width = 1L),
  stat = dmr_input$t,
  rawpval = dmr_input$P.Value,
  diff = dmr_input$DeltaBeta_Adjusted_CP_minus_Control,
  ind.fdr = dmr_input$adj.P.Val,
  is.sig = dmr_input$adj.P.Val < dmr_site_fdr
)
names(dmr_gr) <- dmr_input$Probe_ID
dmr_gr <- sort(dmr_gr)
dmr_annotation <- methods::new("CpGannotated", ranges = dmr_gr)
methods::validObject(dmr_annotation)
saveRDS(dmr_annotation, file.path(dmrDir, "CpGannotated_FamilyAdjusted.rds"))
write.csv(dmr_input, file.path(dmrDir, "DMRcate_CpG_inputs.csv"), row.names = FALSE)

writeLines(c(
  "DMRcate input: moderated t statistics and BH-adjusted P values from the existing family-blocked limma fit.",
  "No cpg.annotate refit: preserves duplicateCorrelation and robust eBayes results.",
  "Coordinates: GRCh38 from IlluminaHumanMethylationEPICv2anno.20a1.hg38.",
  "diff: adjusted delta-beta, CP minus control, on the 0-1 scale (not M-value logFC).",
  paste0("Site FDR = ", dmr_site_fdr, "; lambda = ", dmr_lambda,
         "; C = ", dmr_C, "; min.cpgs = ", dmr_min_cpgs, "; pcutoff = fdr."),
  "DMRcate output significance summaries are exported as provided; no additional invented region-FDR column.",
  "If no CpGs pass site FDR, no default DMRcate regions can be called; this is not an independent regional power test."
), file.path(dmrDir, "DMRcate_method.txt"))

n_sig_cpg <- sum(dmr_gr$is.sig)
empty_dmr <- data.frame(seqnames = character(), start = integer(),
                        end = integer(), width = integer(), strand = character())
if (n_sig_cpg == 0L) {
  dmr_status <- "No CpGs pass site BH FDR < 0.05; default DMRcate region calling not performed."
  write.csv(empty_dmr, file.path(dmrDir, "DMRcate_regions.csv"), row.names = FALSE)
  n_regions <- 0L
} else {
  dmr_result <- DMRcate::dmrcate(
    dmr_annotation, lambda = dmr_lambda, C = dmr_C,
    pcutoff = "fdr", min.cpgs = dmr_min_cpgs
  )
  saveRDS(dmr_result, file.path(dmrDir, "DMRcate_result.rds"))
  if (is.null(dmr_result)) {
    n_regions <- 0L
    dmr_status <- "DMRcate completed without returning regions."
    write.csv(empty_dmr, file.path(dmrDir, "DMRcate_regions.csv"), row.names = FALSE)
  } else {
    dmr_ranges <- DMRcate::extractRanges(dmr_result, genome = "hg38")
    saveRDS(dmr_ranges, file.path(dmrDir, "DMRcate_regions_GRCh38.rds"))
    dmr_table <- as.data.frame(dmr_ranges)
    for (nm in names(dmr_table)) {
      if (is.list(dmr_table[[nm]]) || methods::is(dmr_table[[nm]], "List")) {
        dmr_table[[nm]] <- vapply(as.list(dmr_table[[nm]]),
                                  function(z) paste(z, collapse = ";"), character(1))
      }
    }
    write.csv(dmr_table, file.path(dmrDir, "DMRcate_regions.csv"), row.names = FALSE)
    n_regions <- nrow(dmr_table)
    dmr_status <- paste("DMRcate completed; regions returned:", n_regions)
  }
}
writeLines(dmr_status, file.path(dmrDir, "DMRcate_status.txt"))
write.csv(data.frame(CpGs_tested = nrow(dmr_input),
                     CpGs_site_FDR_below_0.05 = n_sig_cpg,
                     Regions_returned = n_regions,
                     Status = dmr_status),
          file.path(dmrDir, "DMRcate_summary.csv"), row.names = FALSE)
cat("\n", dmr_status, "\n")

# 19. Software versions
capture.output(sessionInfo(), file = file.path(reportDir, "sessionInfo_revision.txt"))
