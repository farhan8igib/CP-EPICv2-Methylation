############################################################
## CP EPICv2 RnBeads pipeline
## Corrected SVA:
##   Target protected: Sample_Group
##   Known biological covariates included during SVA:
##   Age, Gender, Cell_PC1-Cell_PC5
##
## Imputation is explicitly controlled:
##   preprocessing: imputation.method = "none"
##   afterward:     KNN imputation using rnb.execute.imputation()
############################################################

############################################################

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

############################################################
## 1. Input paths
############################################################

setwd("****/RnBeads_CP")

dataDir <- file.path(getwd(), "data")
resultDir <- file.path(getwd(), "results")
datasetDir <- file.path(dataDir, "CP")
idatDir <- file.path(datasetDir, "dataset", "idat")
SampleSheet <- file.path(datasetDir, "dataset", "Hibe_Sample_Sheet_Normal.csv")
reportDir <- file.path(resultDir, "19_08_26_CPRnBeads__be_Batch_SVA_repeat")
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

# fftempdir()
getOption("fftempdir")
system("df -h")

rnb.options("filtering.greedycut")
rnb.options(
  filtering.snp = "3",
  filtering.sex.chromosomes.removal = TRUE,
  normalization.method = "wm.dasen",
  normalization.background.method = "none",
  imputation.method = "none"
)

## Confirm that preprocessing will NOT impute automatically.
## KNN imputation is performed explicitly after preprocessing below.
cat("\nImputation method during preprocessing:\n")
print(rnb.getOption("imputation.method"))
rnbs <- result$rnb.set
result <- rnb.run.preprocessing(rnbs, reportDir)
rnbs <- result$rnb.set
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
## Save preprocessed RnBSet
rnbsSaveDir <- file.path(reportDir, "CP_import")
save.rnb.set(rnbs, rnbsSaveDir, archive = TRUE)
args(rnb.execute.imputation)
rnb.getOption("imputation.method")
############################################################
## RnBeads imputation of remaining missing beta values
############################################################

## Check current missingness
beta_before <- meth(rnbs, row.names = TRUE)

cat("Missing values before imputation:",
    sum(is.na(beta_before)), "\n")

cat("CpGs with at least one NA:",
    sum(rowSums(is.na(beta_before)) > 0), "\n")
############################################################
## Set RnBeads imputation method
############################################################

rnb.options(
    imputation.method = "knn"
)

## Confirm
rnb.getOption("imputation.method")

############################################################
## Perform imputation using RnBeads
############################################################

rnbs_imputed <- rnb.execute.imputation(
    rnbs,
    method = rnb.getOption("imputation.method"),
    update.ff = TRUE
)

############################################################
## Check missingness after imputation
############################################################

beta_after <- meth(rnbs_imputed, row.names = TRUE)

cat("Missing values before:",
    sum(is.na(beta_before)), "\n")

cat("Missing values after:",
    sum(is.na(beta_after)), "\n")

cat("CpGs with NA after:",
    sum(rowSums(is.na(beta_after)) > 0), "\n")

cat("Samples with NA after:",
    sum(colSums(is.na(beta_after)) > 0), "\n")

############################################################
## Check RnBeads imputation flag
############################################################

isImputed(rnbs_imputed)

############################################################
## Save imputed RnBSet
############################################################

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
############################################################
## DOWNSTREAM ANALYSIS
##
## Starting point:
## rnbs_imputed = filtered + normalized + imputed RnBSet
##
## Pipeline:
## UniLIFE cell fractions
##       ↓
## Cell PCs
##       ↓
## SVA
##       ↓
## limma + family blocking
##       ↓
## DMPs
##       ↓
## DMRcate
############################################################

set.seed(1)

############################################################
## 1. Packages
############################################################

library(RnBeads)
library(RnBeads.hg38)
library(EpiDISH)
library(sva)
library(limma)
library(DMRcate)

############################################################
## 2. Use imputed RnBSet
############################################################

rnbs <- rnbs_imputed

beta <- meth(
    rnbs,
    row.names = TRUE
)

cat("Samples:", ncol(beta), "\n")
cat("CpGs:", nrow(beta), "\n")
cat("Missing beta values:", sum(is.na(beta)), "\n")

stopifnot(sum(is.na(beta)) == 0)


############################################################
## 3. UniLIFE cell-type estimation
############################################################

data(
    centUniLIFE.m,
    package = "EpiDISH"
)

cat("\nUniLIFE reference dimensions:\n")
print(dim(centUniLIFE.m))

cat("\nUniLIFE cell types:\n")
print(colnames(centUniLIFE.m))


############################################################
## Convert EPICv2 probe IDs to standard CpG IDs
##
## Example:
## cg18518599_BC11 -> cg18518599
############################################################

beta_unilife <- beta

rownames(beta_unilife) <-
    sub("_.*", "", rownames(beta_unilife))


############################################################
## Match UniLIFE CpGs
############################################################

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


############################################################
## Subset data and reference
############################################################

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


############################################################
## Checks
############################################################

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


############################################################
## Run EpiDISH UniLIFE
############################################################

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


############################################################
## Save UniLIFE fractions
############################################################

write.csv(
    propUniLIFE,
    file.path(
        reportDir,
        "UniLIFE_cell_fractions.csv"
    ),
    row.names = TRUE
)
############################################################
## 4. PCA of UniLIFE cell fractions
############################################################

cell_pca <- prcomp(
    propUniLIFE,
    center = TRUE,
    scale. = TRUE
)


############################################################
## Variance explained
############################################################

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


############################################################
## Keep first 5 cell PCs
############################################################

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
############################################################
## 5. Add cell PCs to RnBSet
############################################################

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
############################################################
## 6. Surrogate Variable Analysis using RnBeads
############################################################

library(sva)

############################################################
## Check that the new Cell PCs are present
############################################################

cat("\nPhenotype columns before SVA:\n")
print(colnames(pheno(rnbs)))

required_covariates <- c(
    "Sample_Group",
    "Age",
    "Gender",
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


############################################################
## IMPORTANT:
## Replace OLD cell fractions with NEW UniLIFE Cell PCs
############################################################

rnb.options(
    inference.targets.sva = "Sample_Group",
    inference.sva.num.method = "be",
    
    covariate.adjustment.columns = c(
        "Age",
        "Gender",
        "Batch",
        "Cell_PC1",
        "Cell_PC2",
        "Cell_PC3",
        "Cell_PC4",
        "Cell_PC5"
    )
)


############################################################
## Confirm settings
############################################################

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


############################################################
## Use a fresh report directory for SVA
############################################################

svaReportDir <- file.path(
    reportDir,
    "SVA_UniLIFE_CellPC"
)

dir.create(
    svaReportDir,
    recursive = TRUE,
    showWarnings = FALSE
)


############################################################
## Run SVA
############################################################

set.seed(1)

result_sva <- rnb.run.inference(
    rnbs,
    svaReportDir
)

rnbs <- result_sva$rnb.set


############################################################
## Retrieve SVA values
############################################################

sva_values <- get.covariates.sva(
  rnbs,
  "Sample_Group"
)

############################################################
## Handle zero-SV case
############################################################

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


############################################################
## Create complete phenotype table
############################################################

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
  
  ## No SVs: phenotype table stays unchanged
  extended_pheno_table <- pheno_after_sva
}


############################################################
## Save phenotype table
############################################################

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


############################################################
## Prepare phenotype for limma
############################################################

pheno_df <- extended_pheno_table

cat("\nSample groups:\n")
print(table(pheno_df$Sample_Group))

cat("\nGender:\n")
print(table(pheno_df$Gender))

cat("\nFamilies:\n")
print(table(pheno_df$Family_No))

cat("\nAge:\n")
print(summary(pheno_df$Age))


############################################################
## Set factors
############################################################

pheno_df$Gender <- factor(
  pheno_df$Gender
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


############################################################
## Extract beta values and convert to M-values
############################################################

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


############################################################
## Protect against beta exactly 0 or 1
############################################################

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


############################################################
## Check sample order
############################################################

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


############################################################
## Build final design matrix
############################################################

cell_pc_names <- paste0(
  "Cell_PC",
  1:5
)

## sv_names is character(0) when no SVs were found

model_variables <- c(
  "Sample_Group",
  "Age",
  "Gender",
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


############################################################
## Check rank
############################################################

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
############################################################
## 13. Estimate within-family correlation
############################################################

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
############################################################
## 14. Fit limma model with family blocking
############################################################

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
############################################################
## Identify CP coefficient
############################################################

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
############################################################
## 15. Extract complete DMP results
############################################################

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
############################################################
## 16. UNADJUSTED beta means and Delta beta
############################################################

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


############################################################
## Raw group mean beta values
############################################################

mean_CP_unadjusted <- rowMeans(
    beta[, cp_idx, drop = FALSE],
    na.rm = TRUE
)

mean_Control_unadjusted <- rowMeans(
    beta[, control_idx, drop = FALSE],
    na.rm = TRUE
)


############################################################
## Raw Delta beta = CP - Control
############################################################

delta_beta_unadjusted <-
    mean_CP_unadjusted -
    mean_Control_unadjusted
dmp$Mean_Beta_CP_Unadjusted <-
    mean_CP_unadjusted[dmp$Probe_ID]

dmp$Mean_Beta_Control_Unadjusted <-
    mean_Control_unadjusted[dmp$Probe_ID]

dmp$DeltaBeta_Unadjusted_CP_minus_Control <-
    delta_beta_unadjusted[dmp$Probe_ID]
############################################################
## 17. ADJUSTED beta means and Delta beta
############################################################

############################################################
## Create two copies of phenotype
############################################################

pheno_as_control <- pheno_df
pheno_as_CP <- pheno_df


############################################################
## Set everyone temporarily to Control or CP
############################################################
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
############################################################
## Counterfactual design matrices
############################################################

design_control <- model.matrix(
  as.formula(formula_string),
  data = pheno_as_control
)

design_CP <- model.matrix(
  as.formula(formula_string),
  data = pheno_as_CP
)


############################################################
## Ensure design columns are identical
############################################################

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
############################################################
## limma coefficients
##
## fit$coefficients:
## rows    = CpGs
## columns = model coefficients
############################################################

coef_matrix <- fit$coefficients

dim(coef_matrix)
colnames(coef_matrix)
############################################################
## Average covariate distribution
############################################################

mean_design_control <- colMeans(
    design_control
)

mean_design_CP <- colMeans(
    design_CP
)
############################################################
## Adjusted predicted M-values
############################################################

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
############################################################
## Convert M-value -> beta
############################################################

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
############################################################
## Adjusted Delta beta
############################################################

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
############################################################
## Check results
############################################################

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
############################################################
## 19. EPICv2 annotation
############################################################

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
############################################################
## Match annotation by full EPICv2 probe ID
############################################################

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
############################################################
## Master annotated DMP table
############################################################

dmp_annotated <- cbind(
    dmp,
    anno_matched
)
############################################################
## Arrange main result columns first
############################################################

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
############################################################
## Save MASTER annotated results
############################################################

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
############################################################
## Sanity checks
############################################################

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

############################################################
## QQ plot of DMP P-values
############################################################

## Extract valid raw P-values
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


############################################################
## Calculate genomic inflation factor lambda GC
############################################################

chisq <- qchisq(
  1 - pvals,
  df = 1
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


############################################################
## Prepare QQ plot data
############################################################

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


############################################################
## Make QQ plot
############################################################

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
    label = paste0(
      "\u03BBGC = ",
      round(lambda_gc, 3)
    ),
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


############################################################
## Save QQ plot
############################################################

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
