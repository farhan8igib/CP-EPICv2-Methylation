# Weighted gene co-expression network analysis (WGCNA) of DNA methylation data
# Batch-only network preparation; module-trait tests are exploratory.

# 1. PACKAGES

library(limma)
library(WGCNA)
library(matrixStats)
library(svglite)
library(ragg)

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

set.seed(12345)

try(
  WGCNA::allowWGCNAThreads(),
  silent = TRUE
)

# 2. PATHS

reportDir <- file.path("PATH_TO_PROJECT_DIRECTORY", "results", "EPICv2_results")
# Restrict to the master DMP probe list: filtering/replicate handling is upstream.
read_revision_beta <- function(path) {
  if (grepl("[.]csv([.]gz)?$", path)) {
    b <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  } else {
    if (!requireNamespace("RnBeads", quietly = TRUE)) stop("Install RnBeads to load the saved RnBSet.")
    rnb <- RnBeads::load.rnb.set(path)
    b <- as.matrix(RnBeads::meth(rnb, row.names = TRUE))
  }
  storage.mode(b) <- "double"
  master_path <- file.path(reportDir, "DMP_MASTER_Annotated_UniLIFE_CellPC_SVA_FamilyAdjusted.csv")
  if (!file.exists(master_path)) stop("Missing revised DMP master: ", master_path)
  master <- read.csv(master_path, check.names = FALSE, stringsAsFactors = FALSE)
  ids <- as.character(master$Probe_ID)
  if (!length(ids) || anyNA(ids) || anyDuplicated(ids)) stop("Master Probe_ID values must be present and unique.")
  if (is.null(rownames(b)) || anyNA(rownames(b)) || any(!nzchar(rownames(b)))) {
    stop("Beta input has no usable probe row names. Load the RnBSet with meth(..., row.names = TRUE).")
  }
  if (anyDuplicated(rownames(b))) stop("Duplicate beta row names.")
  absent <- setdiff(ids, rownames(b))
  if (length(absent)) {
    cat("\nExample beta row identifiers:\n")
    print(utils::head(rownames(b)))
    cat("\nExample master identifiers:\n")
    print(utils::head(ids))
    cat("\nExample unmatched master identifiers:\n")
    print(utils::head(absent))
    stop(length(absent), " master probes are absent from beta input. Check the identifiers printed above; probes have not been matched by row position.")
  }
  b <- b[ids, , drop = FALSE]
  if (any(!is.finite(b)) || any(b < 0 | b > 1)) stop("Beta values must be finite and between 0 and 1.")
  message("Using ", nrow(b), " revised master probes and ", ncol(b), " samples.")
  b
}

beta_file <- file.path(reportDir, "Beta_Normalized_wmDasen_KNNimputed.csv.gz")
if (!file.exists(beta_file)) {
  rnb_candidates <- file.path(reportDir, c("CP_import_KNN_imputed",
                                          "CP_import_KNN_imputed_extracted",
                                          "CP_import_KNN_imputed.zip"))
  rnb_candidates <- rnb_candidates[file.exists(rnb_candidates)]
  if (!length(rnb_candidates)) stop("No revised beta CSV or saved CP_import_KNN_imputed RnBSet in: ", reportDir)
  beta_file <- rnb_candidates[1]
}

pheno_file <- file.path(
  reportDir,
  "extended_pheno_UniLIFE_CellPC.csv"
)

output_dir <- file.path(reportDir, paste0(Sys.Date(), "_revision_WGCNA"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

figure_dir <- file.path(
  output_dir,
  "Figures"
)

table_dir <- file.path(
  output_dir,
  "Tables"
)

object_dir <- file.path(
  output_dir,
  "Objects"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  object_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 3. READ NORMALIZED BETA MATRIX

cat("\nReading beta matrix...\n")

beta <- read_revision_beta(beta_file)

storage.mode(beta) <- "double"

cat(
  "\nBeta matrix:",
  nrow(beta),
  "CpGs x",
  ncol(beta),
  "samples\n"
)

stopifnot(
  !anyNA(beta)
)

stopifnot(
  all(
    is.finite(beta)
  )
)

stopifnot(
  min(beta) >= 0
)

stopifnot(
  max(beta) <= 1
)

# 4. READ PHENOTYPE

pheno <- read.csv(
  pheno_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c(
    "",
    "NA",
    "N/A"
  )
)

if (!"Predicted Sex" %in% names(pheno)) stop("Predicted Sex is missing from the extended phenotype file.")
sex_revision <- tolower(trimws(as.character(pheno[["Predicted Sex"]])))
if (anyNA(sex_revision) || any(!sex_revision %in% c("male", "female", "m", "f"))) {
  stop("Check missing/unrecognised Predicted Sex values before analysis.")
}
pheno$Sex_for_analysis <- ifelse(sex_revision %in% c("male", "m"), "Male", "Female")
if (anyNA(pheno$Sample_Name) || anyDuplicated(pheno$Sample_Name)) stop("Sample_Name must be complete and unique.")

stopifnot(
  identical(
    colnames(beta),
    pheno$Sample_Name
  )
)

cat(
  "\nPASS: Beta and phenotype sample order identical.\n"
)

# 5. FORMAT BATCH + DISEASE

pheno$Sample_Group <- factor(
  pheno$Sample_Group,
  levels = c(
    "Normal",
    "CP"
  )
)

pheno$Batch <- factor(
  pheno$Batch
)

cat("\nDisease groups:\n")

print(
  table(
    pheno$Sample_Group
  )
)

cat("\nBatch:\n")

print(
  table(
    pheno$Batch
  )
)

# 6. CONVERT BETA TO M-VALUES

epsilon <- 1e-6

beta_safe <- pmin(
  pmax(
    beta,
    epsilon
  ),
  1 - epsilon
)

M <- log2(
  beta_safe /
    (1 - beta_safe)
)

rm(
  beta_safe
)

gc()

# 7. BATCH CORRECTION ONLY
# Age, Sex_for_analysis, Cell PCs and SVAs are NOT removed.

design_preserve <- model.matrix(
  ~ Sample_Group,
  data = pheno
)

cat(
  "\nRemoving Batch while preserving CP/Normal...\n"
)

M_batch_corrected <- limma::removeBatchEffect(
  M,
  batch = pheno$Batch,
  design = design_preserve
)

stopifnot(
  identical(
    colnames(M_batch_corrected),
    pheno$Sample_Name
  )
)

stopifnot(
  !anyNA(
    M_batch_corrected
  )
)

stopifnot(
  all(
    is.finite(
      M_batch_corrected
    )
  )
)

cat(
  "\nPASS: Batch-corrected M-value matrix created.\n"
)

saveRDS(
  M_batch_corrected,
  file.path(
    object_dir,
    "Mvalues_BatchCorrected_CPpreserved.rds"
  ),
  compress = FALSE
)

# 8. SELECT TOP 25,000 CpGs BY MAD

cat(
  "\nCalculating MAD...\n"
)

probe_mad <- matrixStats::rowMads(
  M_batch_corrected
)

names(
  probe_mad
) <- rownames(
  M_batch_corrected
)

valid_mad <- is.finite(
  probe_mad
) &
  probe_mad > 0

probe_mad <- probe_mad[
  valid_mad
]

number_cpgs <- 25000

selected_cpgs <- names(
  sort(
    probe_mad,
    decreasing = TRUE
  )
)[
  seq_len(
    min(
      number_cpgs,
      length(
        probe_mad
      )
    )
  )
]

cat(
  "\nCpGs selected:",
  length(
    selected_cpgs
  ),
  "\n"
)

selected_table <- data.frame(

  Probe_ID =
    selected_cpgs,

  CpG_ID =
    sub(
      "_.*",
      "",
      selected_cpgs
    ),

  MAD =
    probe_mad[
      selected_cpgs
    ],

  stringsAsFactors =
    FALSE
)

write.csv(
  selected_table,
  file.path(
    table_dir,
    "Top_25000_CpGs_by_MAD.csv"
  ),
  row.names = FALSE
)

# 9. CREATE WGCNA MATRIX
# Rows = samples; columns = CpGs

datExpr <- t(
  M_batch_corrected[
    selected_cpgs,
    ,
    drop = FALSE
  ]
)

datExpr <- as.data.frame(
  datExpr,
  check.names = FALSE
)

gsg <- WGCNA::goodSamplesGenes(
  datExpr,
  verbose = 3
)

if (!gsg$allOK) {

  cat(
    "\nWGCNA identified problematic samples/CpGs.\n"
  )

  if (
    sum(
      !gsg$goodSamples
    ) > 0
  ) {

    cat(
      "\nSamples removed:\n"
    )

    print(
      rownames(datExpr)[
        !gsg$goodSamples
      ]
    )
  }

  if (
    sum(
      !gsg$goodGenes
    ) > 0
  ) {

    cat(
      "\nCpGs removed:",
      sum(
        !gsg$goodGenes
      ),
      "\n"
    )
  }

  datExpr <- datExpr[
    gsg$goodSamples,
    gsg$goodGenes,
    drop = FALSE
  ]
}

pheno <- pheno[
  match(
    rownames(datExpr),
    pheno$Sample_Name
  ),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(datExpr),
    pheno$Sample_Name
  )
)

# 10. SAMPLE CLUSTERING

sampleTree <- hclust(
  dist(
    datExpr
  ),
  method = "average"
)

pdf(
  file.path(
    figure_dir,
    "01_Sample_Clustering.pdf"
  ),
  width = 14,
  height = 7
)

plot(
  sampleTree,
  main =
    "Sample clustering before network construction",
  xlab = "",
  sub = ""
)

dev.off()

# 11. SOFT THRESHOLD

powers <- c(
  1:10,
  seq(
    12,
    30,
    by = 2
  )
)

sft <- WGCNA::pickSoftThreshold(

  datExpr,

  powerVector =
    powers,

  networkType =
    "signed",

  corFnc =
    "bicor",

  corOptions = list(
    use =
      "pairwise.complete.obs",
    maxPOutliers =
      0.1
  ),

  verbose =
    5
)

fit <- as.data.frame(
  sft$fitIndices
)

signed_r2 <- -sign(
  fit$slope
) * fit$SFT.R.sq

soft_table <- data.frame(

  Power =
    fit$Power,

  Signed_R2 =
    signed_r2,

  Mean_Connectivity =
    fit$mean.k.
)

write.csv(
  soft_table,
  file.path(
    table_dir,
    "Soft_Threshold_Results.csv"
  ),
  row.names = FALSE
)

print(
  soft_table
)

pdf(
  file.path(
    figure_dir,
    "02_Soft_Threshold.pdf"
  ),
  width = 12,
  height = 6
)

par(
  mfrow = c(
    1,
    2
  )
)

plot(
  fit$Power,
  signed_r2,
  type = "n",
  xlab = "Power",
  ylab = "Signed R2",
  main = "Scale independence"
)

text(
  fit$Power,
  signed_r2,
  labels =
    fit$Power
)

abline(
  h = 0.80,
  lty = 2
)

plot(
  fit$Power,
  fit$mean.k.,
  type = "n",
  xlab = "Power",
  ylab = "Mean connectivity",
  main = "Mean connectivity"
)

text(
  fit$Power,
  fit$mean.k.,
  labels =
    fit$Power
)

dev.off()

# 12. Soft-thresholding power

saveRDS(list(datExpr = datExpr, pheno = pheno, probe_mad = probe_mad,
             selected_cpgs = selected_cpgs, output_dir = output_dir,
             figure_dir = figure_dir, table_dir = table_dir, object_dir = object_dir),
        file.path(object_dir, "WGCNA_before_power_choice.rds"))
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo_stage1.txt"))

# RESUME: power selected from the soft-threshold diagnostic plot.
soft_power <- 14L
if (length(soft_power) != 1L || is.na(soft_power)) {
  stop("Power choice required. Open ", file.path(figure_dir, "02_Soft_Threshold.pdf"),
       "; set soft_power above and run from the RESUME marker onward.", call. = FALSE)
}
if (!is.numeric(soft_power) || !is.finite(soft_power) || soft_power < 1 || soft_power != as.integer(soft_power)) {
  stop("soft_power must be a positive integer.")
}
writeLines(as.character(soft_power), file.path(table_dir, "Chosen_Soft_Power.txt"))

cat(
  "\nUsing soft-threshold power:",
  soft_power,
  "\n"
)

# 13. WGCNA NETWORK

net <- WGCNA::blockwiseModules(

  datExpr,

  power =
    soft_power,

  networkType =
    "signed",

  TOMType =
    "signed",

  corType =
    "bicor",

  maxPOutliers =
    0.1,

  minModuleSize =
    30,

  mergeCutHeight =
    0.25,

  deepSplit =
    2,

  numericLabels =
    TRUE,

  pamRespectsDendro =
    FALSE,

  maxBlockSize =
    ncol(
      datExpr
    ),

  reassignThreshold =
    0,

  saveTOMs =
    FALSE,

  verbose =
    5,

  randomSeed =
    12345
)

number_blocks <- length(
  net$dendrograms
)

cat(
  "\nNumber of blocks:",
  number_blocks,
  "\n"
)

# 14. MODULE COLORS

module_colors <- WGCNA::labels2colors(
  net$colors
)

names(
  module_colors
) <- colnames(
  datExpr
)

module_sizes <- sort(
  table(
    module_colors
  ),
  decreasing = TRUE
)

cat(
  "\nModule sizes:\n"
)

print(
  module_sizes
)

write.csv(
  data.frame(
    Module =
      names(
        module_sizes
      ),

    Number_of_CpGs =
      as.integer(
        module_sizes
      )
  ),
  file.path(
    table_dir,
    "Module_Sizes.csv"
  ),
  row.names = FALSE
)

module_assignment <- data.frame(

  Probe_ID =
    colnames(
      datExpr
    ),

  CpG_ID =
    sub(
      "_.*",
      "",
      colnames(
        datExpr
      )
    ),

  Module =
    module_colors,

  MAD =
    probe_mad[
      colnames(
        datExpr
      )
    ],

  stringsAsFactors =
    FALSE
)

write.csv(
  module_assignment,
  file.path(
    table_dir,
    "CpG_Module_Assignments.csv"
  ),
  row.names = FALSE
)

# 15. MODULE EIGENGENES

MEs <- WGCNA::orderMEs(
  net$MEs
)

rownames(
  MEs
) <- rownames(
  datExpr
)

write.csv(
  data.frame(
    Sample_Name =
      rownames(
        MEs
      ),

    MEs,

    check.names =
      FALSE
  ),
  file.path(
    table_dir,
    "Module_Eigengenes.csv"
  ),
  row.names = FALSE
)

# 16. MODULE DENDROGRAM

pdf(
  file.path(
    figure_dir,
    "03_WGCNA_Module_Dendrogram.pdf"
  ),
  width = 18,
  height = 9
)

WGCNA::plotDendroAndColors(

  net$dendrograms[[1]],

  module_colors[
    net$blockGenes[[1]]
  ],

  groupLabels =
    "Module colors",

  dendroLabels =
    FALSE,

  hang =
    0.03,

  addGuide =
    TRUE,

  guideHang =
    0.05
)

dev.off()

# 17. CREATE MODULE-TRAIT VARIABLES

pheno$Disease <- ifelse(
  pheno$Sample_Group == "CP",
  1,
  0
)

pheno$Age_WGCNA <- suppressWarnings(
  as.numeric(
    pheno$Age
  )
)

# Female = 0; Male = 1

sex_clean <- tolower(
  trimws(
    as.character(
      pheno$Sex_for_analysis
    )
  )
)

pheno$Sex_WGCNA <- ifelse(

  sex_clean %in%
    c(
      "male",
      "m"
    ),

  1,

  ifelse(
    sex_clean %in%
      c(
        "female",
        "f"
      ),
    0,
    NA_real_
  )
)

gmfcs_raw <- toupper(
  trimws(
    as.character(
      pheno$GMFCS
    )
  )
)

pheno$GMFCS_numeric <- ifelse(
  gmfcs_raw == "I",
  1,
  ifelse(
    gmfcs_raw == "II",
    2,
    ifelse(
      gmfcs_raw == "III",
      3,
      ifelse(
        gmfcs_raw == "IV",
        4,
        ifelse(
          gmfcs_raw == "V",
          5,
          NA_real_
        )
      )
    )
  )
)

# Controls remain NA
pheno$GMFCS_numeric[
  pheno$Sample_Group == "Normal"
] <- NA_real_

twin_raw <- tolower(
  trimws(
    as.character(
      pheno[[
        "CP-Twin gestiation"
      ]]
    )
  )
)

pheno$Twin_Gestation <- ifelse(

  twin_raw %in%
    c(
      "yes",
      "y",
      "twin"
    ),

  1,

  ifelse(
    twin_raw %in%
      c(
        "no",
        "n",
        "singleton"
      ),
    0,
    NA_real_
  )
)

term_raw <- trimws(
  as.character(
    pheno[[
      "Term (weeks)"
    ]]
  )
)

extract_weeks <- function(x) {

  has_number <- grepl(
    "[0-9]",
    x
  )

  out <- suppressWarnings(
    as.numeric(
      sub(
        ".*?([0-9]+\\.?[0-9]*).*",
        "\\1",
        x
      )
    )
  )

  out[
    !has_number
  ] <- NA_real_

  out
}

pheno$Gestational_Weeks <- extract_weeks(
  term_raw
)

full_term_text <- tolower(
  term_raw
) %in%
  c(
    "full term",
    "full-term",
    "fullterm",
    "term"
  )

# Full-term text alone has no numeric gestational age; leave it missing.

pheno$Preterm_Status <- ifelse(

  is.na(
    pheno$Gestational_Weeks
  ),

  NA_real_,

  ifelse(
    pheno$Gestational_Weeks < 37,
    1,
    0
  )
)
pheno$Preterm_Status[full_term_text] <- 0

pheno$Birth_Weight_g <- suppressWarnings(
  as.numeric(
    gsub(
      "[^0-9.]",
      "",
      as.character(
        pheno[[
          "Birth weight (grams)"
        ]]
      )
    )
  )
)

pheno$Low_Birth_Weight <- ifelse(

  is.na(
    pheno$Birth_Weight_g
  ),

  NA_real_,

  ifelse(
    pheno$Birth_Weight_g < 2500,
    1,
    0
  )
)

nicu_raw <- tolower(
  trimws(
    as.character(
      pheno[[
        "Admitted in NICU"
      ]]
    )
  )
)

pheno$NICU_Admission <- ifelse(

  nicu_raw %in%
    c(
      "yes",
      "y",
      "1"
    ),

  1,

  ifelse(
    nicu_raw %in%
      c(
        "no",
        "n",
        "0"
      ),
    0,
    NA_real_
  )
)

consang_raw <- tolower(
  trimws(
    as.character(
      pheno[[
        "Predicted Consanguinity"
      ]]
    )
  )
)

pheno$Predicted_Consanguinity <- ifelse(

  consang_raw %in%
    c(
      "related",
      "consanguineous",
      "yes"
    ),

  1,

  ifelse(
    consang_raw %in%
      c(
        "not related",
        "not-related",
        "non related",
        "non-related",
        "no"
      ),
    0,
    NA_real_
  )
)

for (
  x in paste0(
    "Cell_PC",
    1:5
  )
) {

  pheno[[x]] <- suppressWarnings(
    as.numeric(
      pheno[[x]]
    )
  )
}

# 18. MODULE-TRAIT MATRIX

traitData <- data.frame(

  Disease =
    pheno$Disease,

  Age =
    pheno$Age_WGCNA,

  Sex_for_analysis =
    pheno$Sex_WGCNA,

  GMFCS =
    pheno$GMFCS_numeric,

  Twin =
    pheno$Twin_Gestation,

  Gestational_Age =
    pheno$Gestational_Weeks,

  Preterm =
    pheno$Preterm_Status,

  Birth_Weight =
    pheno$Birth_Weight_g,

  Low_Birth_Weight =
    pheno$Low_Birth_Weight,

  NICU =
    pheno$NICU_Admission,

  Consanguinity =
    pheno$Predicted_Consanguinity,

  Cell_PC1 =
    pheno$Cell_PC1,

  Cell_PC2 =
    pheno$Cell_PC2,

  Cell_PC3 =
    pheno$Cell_PC3,

  Cell_PC4 =
    pheno$Cell_PC4,

  Cell_PC5 =
    pheno$Cell_PC5
)

rownames(
  traitData
) <- pheno$Sample_Name

stopifnot(
  identical(
    rownames(MEs),
    rownames(traitData)
  )
)

# 19. MODULE-TRAIT CORRELATION
# robustY=FALSE follows the WGCNA guidance for binary traits:
# https://edo98811.github.io/WGCNA_official_documentation/faq.html

moduleTraitCor <- WGCNA::bicor(

  MEs,

  traitData,

  use =
    "pairwise.complete.obs",

  maxPOutliers =
    0.1,
  robustY = FALSE  # binary/ordinal phenotype variables
)

moduleTraitN <- matrix(

  NA_integer_,

  nrow =
    ncol(MEs),

  ncol =
    ncol(traitData),

  dimnames = list(
    colnames(MEs),
    colnames(traitData)
  )
)

for (
  i in seq_len(
    ncol(MEs)
  )
) {

  for (
    j in seq_len(
      ncol(traitData)
    )
  ) {

    moduleTraitN[
      i,
      j
    ] <- sum(
      is.finite(
        MEs[[i]]
      ) &
        is.finite(
          traitData[[j]]
        )
    )
  }
}

moduleTraitP <- matrix(

  NA_real_,

  nrow =
    nrow(moduleTraitCor),

  ncol =
    ncol(moduleTraitCor),

  dimnames =
    dimnames(moduleTraitCor)
)

for (
  i in seq_len(
    nrow(moduleTraitCor)
  )
) {

  for (
    j in seq_len(
      ncol(moduleTraitCor)
    )
  ) {

    r <- moduleTraitCor[
      i,
      j
    ]

    n <- moduleTraitN[
      i,
      j
    ]

    if (
      is.finite(r) &&
      n > 2
    ) {

      moduleTraitP[
        i,
        j
      ] <- WGCNA::corPvalueStudent(
        r,
        nSamples = n
      )
    }
  }
}

moduleTraitFDR <- matrix(

  p.adjust(
    as.vector(
      moduleTraitP
    ),
    method = "BH"
  ),

  nrow =
    nrow(moduleTraitP),

  ncol =
    ncol(moduleTraitP),

  dimnames =
    dimnames(moduleTraitP)
)

write.csv(
  moduleTraitCor,
  file.path(
    table_dir,
    "Module_Trait_Correlations.csv"
  )
)

write.csv(
  moduleTraitP,
  file.path(
    table_dir,
    "Module_Trait_Pvalues.csv"
  )
)

write.csv(
  moduleTraitFDR,
  file.path(
    table_dir,
    "Module_Trait_FDR.csv"
  )
)

write.csv(
  moduleTraitN,
  file.path(
    table_dir,
    "Module_Trait_N.csv"
  )
)

# 20. MODULE-TRAIT HEATMAP

textMatrix <- matrix(

  paste0(
    sprintf(
      "%.2f",
      moduleTraitCor
    ),

    "\nP=",

    formatC(
      moduleTraitP,
      format = "e",
      digits = 1
    )
  ),

  nrow =
    nrow(moduleTraitCor),

  dimnames =
    dimnames(moduleTraitCor)
)

pdf(
  file.path(
    figure_dir,
    "04_Module_Trait_Heatmap.pdf"
  ),
  width = 14,
  height = 9
)

WGCNA::labeledHeatmap(

  Matrix =
    moduleTraitCor,

  xLabels =
    colnames(
      traitData
    ),

  yLabels =
    colnames(
      MEs
    ),

  ySymbols =
    colnames(
      MEs
    ),

  colorLabels =
    FALSE,

  colors =
    WGCNA::blueWhiteRed(
      50
    ),

  textMatrix =
    textMatrix,

  setStdMargins =
    FALSE,

  cex.text =
    0.65,

  zlim =
    c(
      -1,
      1
    ),

  main =
    "Module–trait relationships"
)

dev.off()

ragg::agg_png(
  file.path(
    figure_dir,
    "04_Module_Trait_Heatmap.png"
  ),
  width = 14,
  height = 9,
  units = "in",
  res = 300,
  background = "white"
)

WGCNA::labeledHeatmap(

  Matrix =
    moduleTraitCor,

  xLabels =
    colnames(
      traitData
    ),

  yLabels =
    colnames(
      MEs
    ),

  ySymbols =
    colnames(
      MEs
    ),

  colorLabels =
    FALSE,

  colors =
    WGCNA::blueWhiteRed(
      50
    ),

  textMatrix =
    textMatrix,

  setStdMargins =
    FALSE,

  cex.text =
    0.65,

  zlim =
    c(
      -1,
      1
    ),

  main =
    "Module–trait relationships"
)

dev.off()

svglite::svglite(
  file.path(
    figure_dir,
    "04_Module_Trait_Heatmap.svg"
  ),
  width = 14,
  height = 9
)

WGCNA::labeledHeatmap(

  Matrix =
    moduleTraitCor,

  xLabels =
    colnames(
      traitData
    ),

  yLabels =
    colnames(
      MEs
    ),

  ySymbols =
    colnames(
      MEs
    ),

  colorLabels =
    FALSE,

  colors =
    WGCNA::blueWhiteRed(
      50
    ),

  textMatrix =
    textMatrix,

  setStdMargins =
    FALSE,

  cex.text =
    0.65,

  zlim =
    c(
      -1,
      1
    ),

  main =
    "Module–trait relationships"
)

dev.off()

# 21. SAVE COMPLETE OBJECT

saveRDS(

  list(

    datExpr =
      datExpr,

    phenotype =
      pheno,

    M_batch_corrected =
      M_batch_corrected,

    selected_CpGs =
      selected_cpgs,

    module_colors =
      module_colors,

    module_sizes =
      module_sizes,

    module_eigengenes =
      MEs,

    traitData =
      traitData,

    moduleTraitCor =
      moduleTraitCor,

    moduleTraitP =
      moduleTraitP,

    moduleTraitFDR =
      moduleTraitFDR,

    network =
      net
  ),

  file.path(
    object_dir,
    "Complete_WGCNA_BatchCorrected.rds"
  ),

  compress =
    FALSE
)

cat(
  "\n============================================================\n"
)

cat(
  "WGCNA COMPLETE\n"
)

cat(
  "============================================================\n"
)

cat(
  "Samples:",
  nrow(datExpr),
  "\n"
)

cat(
  "CpGs:",
  ncol(datExpr),
  "\n"
)

cat(
  "Modules including grey:",
  length(module_sizes),
  "\n"
)

cat(
  "\nResults:\n",
  output_dir,
  "\n"
)

# MODULE–TRAIT FDR HEATMAP

moduleTraitFDR <- matrix(
  p.adjust(
    as.vector(moduleTraitP),
    method = "BH"
  ),
  nrow = nrow(moduleTraitP),
  ncol = ncol(moduleTraitP),
  dimnames = dimnames(moduleTraitP)
)

write.csv(
  moduleTraitFDR,
  file.path(
    table_dir,
    "Module_Trait_FDR.csv"
  )
)

fdrTextMatrix <- matrix(
  paste0(
    sprintf(
      "%.2f",
      moduleTraitCor
    ),
    "\nFDR=",
    formatC(
      moduleTraitFDR,
      format = "g",
      digits = 2
    )
  ),
  nrow = nrow(moduleTraitFDR),
  ncol = ncol(moduleTraitFDR),
  dimnames = dimnames(moduleTraitFDR)
)

pdf(
  file.path(
    figure_dir,
    "05_Module_Trait_FDR_Heatmap.pdf"
  ),
  width = 14,
  height = 9
)

WGCNA::labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(traitData),
  yLabels = colnames(MEs),
  ySymbols = colnames(MEs),
  colorLabels = FALSE,
  colors = WGCNA::blueWhiteRed(50),
  textMatrix = fdrTextMatrix,
  setStdMargins = FALSE,
  cex.text = 0.65,
  zlim = c(-1, 1),
  main = "Module–trait relationships (BH-FDR)"
)

dev.off()

ragg::agg_png(
  file.path(
    figure_dir,
    "05_Module_Trait_FDR_Heatmap.png"
  ),
  width = 14,
  height = 9,
  units = "in",
  res = 300,
  background = "white"
)

WGCNA::labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(traitData),
  yLabels = colnames(MEs),
  ySymbols = colnames(MEs),
  colorLabels = FALSE,
  colors = WGCNA::blueWhiteRed(50),
  textMatrix = fdrTextMatrix,
  setStdMargins = FALSE,
  cex.text = 0.65,
  zlim = c(-1, 1),
  main = "Module–trait relationships (BH-FDR)"
)

dev.off()

svglite::svglite(
  file.path(
    figure_dir,
    "05_Module_Trait_FDR_Heatmap.svg"
  ),
  width = 14,
  height = 9
)

WGCNA::labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(traitData),
  yLabels = colnames(MEs),
  ySymbols = colnames(MEs),
  colorLabels = FALSE,
  colors = WGCNA::blueWhiteRed(50),
  textMatrix = fdrTextMatrix,
  setStdMargins = FALSE,
  cex.text = 0.65,
  zlim = c(-1, 1),
  main = "Module–trait relationships (BH-FDR)"
)

dev.off()

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo_revision.txt"))
writeLines(as.character(Sys.time()), file.path(output_dir, "COMPLETE.txt"))
cat("\nResults saved in:\n", normalizePath(output_dir), "\n")
