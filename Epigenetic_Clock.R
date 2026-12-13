# Epigenetic clock analysis of EPICv2 DNA methylation data (CP vs control)
# Clocks: Wu, Horvath and Horvath Skin & Blood.
# Wu uses available CpGs and the 48-month inverse transformation.
# Group comparisons are exploratory and do not adjust for family correlation or SVA.

# ageAcc2 = residuals from DNAm age ~ chronological age

# 0. Setup

rm(list = ls())
gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

set.seed(12345)

cat("\n============================================================\n")
cat("STARTING FINAL 3-CLOCK EPIGENETIC CLOCK ANALYSIS\n")
cat("Wu uses published toddler.age = 48 month inverse transformation\n")
cat("============================================================\n")

# 1. Input and output paths

reportDir <- file.path("PATH_TO_PROJECT_DIRECTORY", "results", "EPICv2_results")

beta_file <- file.path(
  reportDir,
  "Beta_Normalized_wmDasen_KNNimputed.csv.gz"
)

pheno_file <- file.path(
  reportDir,
  "extended_pheno_UniLIFE_CellPC.csv"
)

run_date <- as.character(Sys.Date())

output_dir <- file.path(
  reportDir,
  paste0(
    run_date,
    "_revision_Epigenetic_Clocks"
  )
)

if (dir.exists(output_dir)) {
  output_dir <- file.path(output_dir, paste0("rerun_", format(Sys.time(), "%H%M%S")))
}
figure_dir <- file.path(output_dir, "01_Figures")
table_dir  <- file.path(output_dir, "02_Tables")
object_dir <- file.path(output_dir, "03_Objects")
log_dir    <- file.path(output_dir, "04_Logs")

for (d in c(output_dir, figure_dir, table_dir, object_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(beta_file)) {
  candidates <- file.path(reportDir, c("CP_import_KNN_imputed",
                                      "CP_import_KNN_imputed_extracted",
                                      "CP_import_KNN_imputed.zip"))
  candidates <- candidates[file.exists(candidates)]
  if (!length(candidates)) stop("No beta CSV or saved RnBSet found in: ", reportDir)
  beta_file <- candidates[1]
}
master_file <- file.path(reportDir, "DMP_MASTER_Annotated_UniLIFE_CellPC_SVA_FamilyAdjusted.csv")
if (!file.exists(master_file)) stop("Missing revised master probe list: ", master_file)

if (!file.exists(pheno_file)) {
  stop("Phenotype table not found:\n", pheno_file)
}

cat("\nBeta matrix     :", beta_file, "\n")
cat("Phenotype table :", pheno_file, "\n")
cat("Output folder   :", output_dir, "\n")

# 2. PACKAGES

cran_packages <- c(
  "ggplot2",
  "dplyr",
  "tidyr",
  "svglite"
)

missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_cran) > 0) {
  install.packages(missing_cran, dependencies = TRUE)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

if (!requireNamespace("methylclock", quietly = TRUE)) {
  BiocManager::install(
    "methylclock",
    ask = FALSE,
    update = FALSE
  )
}

if (!requireNamespace("methylclockData", quietly = TRUE)) {
  BiocManager::install(
    "methylclockData",
    ask = FALSE,
    update = FALSE
  )
}

suppressPackageStartupMessages({
  library(methylclock)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(svglite)
})

if (!all(c("DNAmAge", "checkClocks") %in% getNamespaceExports("methylclock"))) {
  stop("This script uses the methylclock DNAmAge/checkClocks API from the original analysis. The installed version has a different API; do not substitute its outputs without adapting the script.")
}
if (!"get_coefWu" %in% getNamespaceExports("methylclockData")) {
  stop("The installed methylclockData does not export get_coefWu; use a compatible version.")
}
cat("\nPackage versions:\n")
cat("methylclock     :", as.character(packageVersion("methylclock")), "\n")
cat("methylclockData :", as.character(packageVersion("methylclockData")), "\n")

# 3. HELPER FUNCTIONS

clean_sample_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", "", x)
  x
}

format_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(
      p < 0.0001,
      "<0.0001",
      formatC(p, format = "f", digits = 4)
    )
  )
}

save_plot_all <- function(plot_object, base_name, width, height) {

  ggsave(
    filename = file.path(figure_dir, paste0(base_name, ".png")),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )

  ggsave(
    filename = file.path(figure_dir, paste0(base_name, ".pdf")),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )

  ggsave(
    filename = file.path(figure_dir, paste0(base_name, ".svg")),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = svglite::svglite,
    bg = "white"
  )
}

# 4. READ NORMALIZED + KNN-IMPUTED BETA MATRIX

cat("\n============================================================\n")
cat("READING BETA MATRIX\n")
cat("============================================================\n")

if (grepl("[.]csv([.]gz)?$", beta_file)) {
  beta_matrix_raw <- as.matrix(read.csv(beta_file, row.names = 1,
                                        stringsAsFactors = FALSE, check.names = FALSE))
} else {
  if (!requireNamespace("RnBeads", quietly = TRUE)) stop("RnBeads is required to load the saved RnBSet.")
  rnbs_clock <- RnBeads::load.rnb.set(beta_file)
  beta_matrix_raw <- as.matrix(RnBeads::meth(rnbs_clock, row.names = TRUE))
}

# Use all retained master probes, regardless of DMP P value.
master <- read.csv(master_file, stringsAsFactors = FALSE, check.names = FALSE)
if (!"Probe_ID" %in% names(master)) stop("Master file lacks Probe_ID.")
retained_ids <- as.character(master$Probe_ID)
if (!length(retained_ids) || anyNA(retained_ids) || anyDuplicated(retained_ids) ||
    anyDuplicated(rownames(beta_matrix_raw))) stop("Missing or duplicated probe identifiers.")
missing_ids <- setdiff(retained_ids, rownames(beta_matrix_raw))
if (length(missing_ids)) stop(length(missing_ids), " master probes are absent from the beta input; use matching revised data.")
beta_matrix_raw <- beta_matrix_raw[retained_ids, , drop = FALSE]
write.csv(data.frame(Probe_ID = retained_ids),
          file.path(table_dir, "Revised_Master_Probes_Used.csv"), row.names = FALSE)

storage.mode(beta_matrix_raw) <- "double"
if (any(!is.finite(beta_matrix_raw))) stop("The revised KNN-imputed beta input contains missing/nonfinite values.")

probe_id_original <- trimws(rownames(beta_matrix_raw))
colnames(beta_matrix_raw) <- clean_sample_id(colnames(beta_matrix_raw))

cat("Probe rows          :", nrow(beta_matrix_raw), "\n")
cat("Samples             :", ncol(beta_matrix_raw), "\n")
cat("Missing beta values :", sum(is.na(beta_matrix_raw)), "\n")
cat("Beta range          :\n")
print(range(beta_matrix_raw, na.rm = TRUE))

if (anyDuplicated(colnames(beta_matrix_raw))) {
  stop("Duplicate sample IDs detected in beta matrix.")
}

beta_range <- range(beta_matrix_raw, na.rm = TRUE)

if (beta_range[1] < 0 || beta_range[2] > 1) {
  stop("Values outside beta-value range 0-1 were detected.")
}

# 5. CONVERT EPICv2 PROBE IDs TO CANONICAL CpG IDs

probe_id_canonical <- sub("_.*$", "", probe_id_original)

valid_cpg <- grepl("^cg[0-9]+$", probe_id_canonical)

cat("Rows with valid canonical cg ID:", sum(valid_cpg), "\n")
cat("Rows removed                    :", sum(!valid_cpg), "\n")

beta_matrix_raw <- beta_matrix_raw[
  valid_cpg,
  ,
  drop = FALSE
]

probe_id_original <- probe_id_original[valid_cpg]
probe_id_canonical <- probe_id_canonical[valid_cpg]

# 6. USE THE UPSTREAM REPLICATE-HANDLED PROBES
# No averaging or lowest-P selection is performed here.
if (anyDuplicated(probe_id_canonical)) {
  stop("Repeated canonical CpG IDs remain in the revised probe list. Review upstream replicate handling.")
}
write.csv(data.frame(Probe_ID = probe_id_original, CpG_ID = probe_id_canonical),
          file.path(table_dir, "Clock_Probe_ID_Mapping.csv"), row.names = FALSE)
beta_matrix <- beta_matrix_raw
rownames(beta_matrix) <- probe_id_canonical
rm(beta_matrix_raw)
gc()
cat("Final canonical CpGs:", nrow(beta_matrix), "\n")

# 7. READ PHENOTYPE TABLE

pheno <- read.csv(
  pheno_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA", "na", "N/A", "n/a")
)

# Preserve recorded Gender; use the predicted sex for analysis.
if (!"Predicted Sex" %in% names(pheno)) stop("Predicted Sex is missing from the extended phenotype file.")
pheno$Sex_for_analysis <- as.character(pheno[["Predicted Sex"]])

required_pheno <- c(
  "Sample_Name",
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

missing_pheno <- setdiff(required_pheno, colnames(pheno))

if (length(missing_pheno) > 0) {
  stop(
    paste0(
      "Missing phenotype columns:\n",
      paste(missing_pheno, collapse = "\n")
    )
  )
}

pheno$Sample_Clean <- clean_sample_id(pheno$Sample_Name)

if (anyDuplicated(pheno$Sample_Clean)) {
  stop("Duplicate Sample_Name values detected in phenotype table.")
}

pheno$Chronological_Age <- suppressWarnings(
  as.numeric(as.character(pheno$Age))
)

group_clean <- tolower(trimws(as.character(pheno$Sample_Group)))

pheno$Group <- ifelse(
  group_clean == "cp",
  "CP",
  ifelse(
    group_clean %in% c("normal", "control", "normal control"),
    "Control",
    NA_character_
  )
)

pheno$Group <- factor(
  pheno$Group,
  levels = c("Control", "CP")
)

pheno$Sex_for_analysis <- trimws(as.character(pheno$Sex_for_analysis))
pheno$Sex_for_analysis[pheno$Sex_for_analysis == ""] <- NA_character_

gender_clean <- tolower(pheno$Sex_for_analysis)
pheno$Sex_for_analysis <- ifelse(
  gender_clean %in% c("f", "female"),
  "Female",
  ifelse(
    gender_clean %in% c("m", "male"),
    "Male",
    pheno$Sex_for_analysis
  )
)

pheno$Sex_for_analysis <- factor(
  pheno$Sex_for_analysis,
  levels = c("Female", "Male")
)

pheno$Batch <- trimws(as.character(pheno$Batch))
pheno$Batch[pheno$Batch == ""] <- NA_character_
pheno$Batch <- factor(pheno$Batch)

cell_pc_names <- paste0("Cell_PC", 1:5)

for (v in cell_pc_names) {
  pheno[[v]] <- suppressWarnings(
    as.numeric(as.character(pheno[[v]]))
  )
}

cat("\n============================================================\n")
cat("PHENOTYPE SUMMARY\n")
cat("============================================================\n")
cat("Rows:", nrow(pheno), "\n\n")
cat("Group:\n")
print(table(pheno$Group, useNA = "ifany"))
cat("\nAge:\n")
print(summary(pheno$Chronological_Age))
cat("\nSex_for_analysis:\n")
print(table(pheno$Sex_for_analysis, useNA = "ifany"))
cat("\nBatch:\n")
print(table(pheno$Batch, useNA = "ifany"))

# 8. MATCH AND ALIGN SAMPLES

if (anyNA(pheno$Sample_Clean) || any(!nzchar(pheno$Sample_Clean))) stop("Missing phenotype sample IDs.")
if (!setequal(colnames(beta_matrix), pheno$Sample_Clean)) {
  stop("Beta and phenotype samples differ. Check the revised input files before continuing.")
}
common_samples <- intersect(
  colnames(beta_matrix),
  pheno$Sample_Clean
)

beta_only <- setdiff(colnames(beta_matrix), pheno$Sample_Clean)
pheno_only <- setdiff(pheno$Sample_Clean, colnames(beta_matrix))

cat("\n============================================================\n")
cat("SAMPLE MATCHING\n")
cat("============================================================\n")
cat("Beta samples      :", ncol(beta_matrix), "\n")
cat("Phenotype samples :", nrow(pheno), "\n")
cat("Matched samples   :", length(common_samples), "\n")
cat("Beta only         :", length(beta_only), "\n")
cat("Phenotype only    :", length(pheno_only), "\n")

if (length(common_samples) == 0) {
  stop("No samples matched between beta matrix and phenotype.")
}

beta_matrix <- beta_matrix[
  ,
  common_samples,
  drop = FALSE
]

pheno <- pheno[
  match(common_samples, pheno$Sample_Clean),
  ,
  drop = FALSE
]

stopifnot(
  identical(colnames(beta_matrix), pheno$Sample_Clean)
)

valid_samples <- is.finite(pheno$Chronological_Age) & !is.na(pheno$Group)

if (any(!valid_samples)) {
  cat("\nRemoving samples without chronological age or group:\n")
  print(pheno$Sample_Clean[!valid_samples])

  pheno <- pheno[
    valid_samples,
    ,
    drop = FALSE
  ]

  beta_matrix <- beta_matrix[
    ,
    pheno$Sample_Clean,
    drop = FALSE
  ]
}

stopifnot(
  identical(colnames(beta_matrix), pheno$Sample_Clean)
)

write.csv(
  pheno,
  file.path(table_dir, "Phenotype_Used_for_Epigenetic_Clock.csv"),
  row.names = FALSE,
  na = ""
)

cat("\nFinal clock-analysis samples:", nrow(pheno), "\n")
print(table(pheno$Group))

# 9. SAVE THE PREPARED BETA MATRIX
# Sample-level missing values should already have been imputed upstream.
if (any(!is.finite(beta_matrix))) stop("Nonfinite beta values remain in clock input.")
saveRDS(beta_matrix, file.path(object_dir, "Beta_Matrix_Prepared_for_Clock.rds"), compress = FALSE)

# 10. FINAL CLOCK COVERAGE — THREE CLOCKS ONLY

cat("\n============================================================\n")
cat("FINAL CLOCK CpG COVERAGE\n")
cat("============================================================\n")

clock_check <- methylclock::checkClocks(beta_matrix)

clock_total_cpgs <- c(
  Wu = 111,
  Horvath = 353,
  skinHorvath = 391
)

requested_clocks <- c(
  "Wu",
  "Horvath",
  "skinHorvath"
)

coverage_list <- vector("list", length(requested_clocks))
missing_cpg_list <- vector("list", length(requested_clocks))

for (i in seq_along(requested_clocks)) {

  clock_name <- requested_clocks[i]

  actual_name <- names(clock_check)[
    tolower(names(clock_check)) == tolower(clock_name)
  ]

  if (length(actual_name) == 0) {
    stop("Could not identify ", clock_name, " in checkClocks() output.")
  }

  actual_name <- actual_name[1]
  missing_cpgs <- as.character(clock_check[[actual_name]])

  n_missing <- length(missing_cpgs)
  n_required <- unname(clock_total_cpgs[clock_name])
  n_available <- n_required - n_missing
  available_percent <- 100 * n_available / n_required

  coverage_list[[i]] <- data.frame(
    Clock = clock_name,
    Required_CpGs = n_required,
    Available_CpGs = n_available,
    Missing_CpGs = n_missing,
    Available_Percent = available_percent,
    Pass_80_Percent = available_percent >= 80,
    stringsAsFactors = FALSE
  )

  if (n_missing > 0) {
    missing_cpg_list[[i]] <- data.frame(
      Clock = rep(clock_name, n_missing),
      Missing_CpG = missing_cpgs,
      stringsAsFactors = FALSE
    )
  } else {
    missing_cpg_list[[i]] <- data.frame(
      Clock = character(0),
      Missing_CpG = character(0),
      stringsAsFactors = FALSE
    )
  }
}

clock_coverage <- do.call(rbind, coverage_list)
missing_clock_cpgs <- do.call(rbind, missing_cpg_list)

print(clock_coverage, row.names = FALSE)

write.csv(
  clock_coverage,
  file.path(table_dir, "Clock_CpG_Coverage_3Clocks.csv"),
  row.names = FALSE
)

write.csv(
  missing_clock_cpgs,
  file.path(table_dir, "Clock_Missing_CpGs_3Clocks.csv"),
  row.names = FALSE
)

if (any(!clock_coverage$Pass_80_Percent)) {
  failed <- clock_coverage$Clock[!clock_coverage$Pass_80_Percent]
  stop(
    "Clock(s) with <80% CpG coverage: ",
    paste(failed, collapse = ", ")
  )
}

# 11. CALCULATE HORVATH + SKIN & BLOOD USING methylclock

cat("\n============================================================\n")
cat("CALCULATING HORVATH + skinHorvath WITH methylclock\n")
cat("============================================================\n")

methylclock_results <- methylclock::DNAmAge(
  x = beta_matrix,
  clocks = c("Horvath", "skinHorvath"),
  toBetas = FALSE,
  fastImp = FALSE,
  normalize = FALSE,
  age = pheno$Chronological_Age,
  cell.count = FALSE,
  min.perc = 0.80
)

methylclock_results <- as.data.frame(
  methylclock_results,
  stringsAsFactors = FALSE
)

cat("methylclock output columns:\n")
print(colnames(methylclock_results))

required_mc_cols <- c(
  "id",
  "Horvath",
  "ageAcc.Horvath",
  "ageAcc2.Horvath",
  "skinHorvath",
  "ageAcc.skinHorvath",
  "ageAcc2.skinHorvath"
)

missing_mc_cols <- setdiff(required_mc_cols, colnames(methylclock_results))

if (length(missing_mc_cols) > 0) {
  stop(
    paste0(
      "Expected methylclock columns missing:\n",
      paste(missing_mc_cols, collapse = "\n")
    )
  )
}

methylclock_results$id <- clean_sample_id(methylclock_results$id)

if (anyDuplicated(methylclock_results$id)) {
  stop("Duplicate IDs in methylclock output.")
}

methylclock_results <- methylclock_results[
  match(pheno$Sample_Clean, methylclock_results$id),
  ,
  drop = FALSE
]

if (any(is.na(methylclock_results$id))) {
  stop("Some phenotype samples could not be matched to methylclock output.")
}

stopifnot(
  identical(methylclock_results$id, pheno$Sample_Clean)
)

write.csv(
  methylclock_results,
  file.path(table_dir, "methylclock_Horvath_skinHorvath_RAW_Output.csv"),
  row.names = FALSE
)

# 12. CALCULATE Wu CLOCK USING THE PUBLISHED Wu INVERSE TRANSFORMATION
# Missing Wu CpGs are omitted; this is a reduced-CpG approximation.
# Source: https://doi.org/10.18632/aging.102399

cat("\n============================================================\n")
cat("CALCULATING Wu WITH PUBLISHED 48-MONTH INVERSE TRANSFORMATION\n")
cat("============================================================\n")

wu_coef <- as.data.frame(
  methylclockData::get_coefWu(),
  stringsAsFactors = FALSE
)

required_wu_coef_cols <- c("CpGmarker", "CoefficientTraining")

if (!all(required_wu_coef_cols %in% colnames(wu_coef))) {
  stop("Unexpected methylclockData Wu coefficient-table structure.")
}

wu_intercept <- wu_coef$CoefficientTraining[
  wu_coef$CpGmarker == "(Intercept)"
]

if (length(wu_intercept) != 1 || !is.finite(wu_intercept)) {
  stop("Could not obtain a single finite Wu intercept.")
}

wu_cpg_coef <- wu_coef[
  wu_coef$CpGmarker != "(Intercept)",
  c("CpGmarker", "CoefficientTraining"),
  drop = FALSE
]

if (nrow(wu_cpg_coef) != 111) {
  warning("Wu coefficient table contains ", nrow(wu_cpg_coef), " CpGs, expected 111.")
}

available_wu_cpgs <- wu_cpg_coef$CpGmarker[
  wu_cpg_coef$CpGmarker %in% rownames(beta_matrix)
]

missing_wu_cpgs <- setdiff(
  wu_cpg_coef$CpGmarker,
  rownames(beta_matrix)
)

wu_available_percent <- 100 *
  length(available_wu_cpgs) /
  nrow(wu_cpg_coef)

cat("Wu required CpGs  :", nrow(wu_cpg_coef), "\n")
cat("Wu available CpGs :", length(available_wu_cpgs), "\n")
cat("Wu missing CpGs   :", length(missing_wu_cpgs), "\n")
cat("Wu coverage       :", round(wu_available_percent, 2), "%\n")

if (wu_available_percent < 80) {
  stop("Wu CpG coverage is <80%.")
}

missing_wu_table <- wu_cpg_coef[
  wu_cpg_coef$CpGmarker %in% missing_wu_cpgs,
  ,
  drop = FALSE
]

wu_coef_rank <- wu_cpg_coef
wu_coef_rank$Absolute_Coefficient <- abs(wu_coef_rank$CoefficientTraining)
wu_coef_rank <- wu_coef_rank[
  order(-wu_coef_rank$Absolute_Coefficient),
  ,
  drop = FALSE
]
wu_coef_rank$Coefficient_Rank <- seq_len(nrow(wu_coef_rank))

missing_wu_table$Absolute_Coefficient <- abs(
  missing_wu_table$CoefficientTraining
)

missing_wu_table$Coefficient_Rank <- wu_coef_rank$Coefficient_Rank[
  match(missing_wu_table$CpGmarker, wu_coef_rank$CpGmarker)
]

missing_wu_table <- missing_wu_table[
  order(missing_wu_table$Coefficient_Rank),
  ,
  drop = FALSE
]

all_abs_weight <- sum(abs(wu_cpg_coef$CoefficientTraining))
missing_abs_weight <- sum(abs(missing_wu_table$CoefficientTraining))
missing_abs_weight_percent <- 100 * missing_abs_weight / all_abs_weight

cat("Wu missing absolute coefficient weight:",
    round(missing_abs_weight_percent, 2), "% of total\n")

write.csv(
  missing_wu_table,
  file.path(table_dir, "Wu_Missing_CpGs_and_Coefficients.csv"),
  row.names = FALSE
)

wu_coverage_note <- data.frame(
  Required_CpGs = nrow(wu_cpg_coef),
  Available_CpGs = length(available_wu_cpgs),
  Missing_CpGs = length(missing_wu_cpgs),
  Available_Percent = wu_available_percent,
  Missing_Absolute_Coefficient_Weight_Percent = missing_abs_weight_percent,
  stringsAsFactors = FALSE
)

write.csv(
  wu_coverage_note,
  file.path(table_dir, "Wu_Coverage_and_Missing_Weight_Summary.csv"),
  row.names = FALSE
)

wu_available_coef <- wu_cpg_coef[
  wu_cpg_coef$CpGmarker %in% available_wu_cpgs,
  ,
  drop = FALSE
]

wu_beta <- beta_matrix[
  wu_available_coef$CpGmarker,
  ,
  drop = FALSE
]

stopifnot(
  identical(rownames(wu_beta), wu_available_coef$CpGmarker)
)

weighted_wu_beta <- sweep(
  wu_beta,
  MARGIN = 1,
  STATS = wu_available_coef$CoefficientTraining,
  FUN = "*"
)

wu_linear_score <- wu_intercept + colSums(weighted_wu_beta)

TODDLER_AGE_MONTHS <- 48

wu_age_months <- ifelse(
  wu_linear_score <= 0,
  (TODDLER_AGE_MONTHS + 1) * exp(wu_linear_score) - 1,
  (TODDLER_AGE_MONTHS + 1) * wu_linear_score + TODDLER_AGE_MONTHS
)

wu_age_years <- wu_age_months / 12

names(wu_age_years) <- colnames(beta_matrix)
names(wu_linear_score) <- colnames(beta_matrix)

wu_output <- data.frame(
  id = colnames(beta_matrix),
  Wu_linear_score = as.numeric(wu_linear_score),
  Wu_months = as.numeric(wu_age_months),
  Wu = as.numeric(wu_age_years),
  stringsAsFactors = FALSE
)

write.csv(
  wu_output,
  file.path(table_dir, "Wu_Published_48month_RAW_Output.csv"),
  row.names = FALSE
)

cat("\nWu age summary in years:\n")
print(summary(wu_output$Wu))

# 13. CREATE FINAL SAMPLE-LEVEL CLOCK TABLE

clock_results <- data.frame(
  id = pheno$Sample_Clean,
  Chronological_Age = pheno$Chronological_Age,
  Group = pheno$Group,
  Sex_for_analysis = pheno$Sex_for_analysis,
  Batch = pheno$Batch,
  Cell_PC1 = pheno$Cell_PC1,
  Cell_PC2 = pheno$Cell_PC2,
  Cell_PC3 = pheno$Cell_PC3,
  Cell_PC4 = pheno$Cell_PC4,
  Cell_PC5 = pheno$Cell_PC5,
  stringsAsFactors = FALSE
)

clock_results$Wu <- wu_output$Wu[
  match(clock_results$id, wu_output$id)
]

clock_results$Horvath <- methylclock_results$Horvath[
  match(clock_results$id, methylclock_results$id)
]

clock_results$skinHorvath <- methylclock_results$skinHorvath[
  match(clock_results$id, methylclock_results$id)
]

if (any(!is.finite(clock_results$Wu))) {
  stop("Non-finite Wu ages detected.")
}

if (any(!is.finite(clock_results$Horvath))) {
  stop("Non-finite Horvath ages detected.")
}

if (any(!is.finite(clock_results$skinHorvath))) {
  stop("Non-finite skinHorvath ages detected.")
}

# 14. CALCULATE ageAcc AND ageAcc2 FOR ALL THREE CLOCKS
# ageAcc  = DNAm age - chronological age
# ageAcc2 = residuals from DNAm age ~ chronological age

final_clock_names <- c("Wu", "Horvath", "skinHorvath")

ageacc_model_list <- list()

for (clock_name in final_clock_names) {

  ageacc_name <- paste0("ageAcc.", clock_name)
  ageacc2_name <- paste0("ageAcc2.", clock_name)

  clock_results[[ageacc_name]] <-
    clock_results[[clock_name]] - clock_results$Chronological_Age

  age_model <- lm(
    clock_results[[clock_name]] ~ clock_results$Chronological_Age
  )

  clock_results[[ageacc2_name]] <- as.numeric(residuals(age_model))

  ageacc_model_list[[clock_name]] <- age_model
}

# 15. VALIDATE OUR ageAcc2 AGAINST methylclock FOR HORVATH / skinHorvath

ageacc2_validation <- data.frame(
  Clock = c("Horvath", "skinHorvath"),
  Correlation = NA_real_,
  Mean_Absolute_Difference = NA_real_,
  Maximum_Absolute_Difference = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(ageacc2_validation))) {

  clock_name <- ageacc2_validation$Clock[i]

  manual_col <- paste0("ageAcc2.", clock_name)
  package_col <- paste0("ageAcc2.", clock_name)

  manual_values <- clock_results[[manual_col]]
  package_values <- methylclock_results[[package_col]][
    match(clock_results$id, methylclock_results$id)
  ]

  diffs <- manual_values - package_values

  ageacc2_validation$Correlation[i] <- cor(
    manual_values,
    package_values,
    use = "complete.obs"
  )

  ageacc2_validation$Mean_Absolute_Difference[i] <- mean(
    abs(diffs),
    na.rm = TRUE
  )

  ageacc2_validation$Maximum_Absolute_Difference[i] <- max(
    abs(diffs),
    na.rm = TRUE
  )
}

cat("\n============================================================\n")
cat("ageAcc2 VALIDATION AGAINST methylclock\n")
cat("============================================================\n")
print(ageacc2_validation, row.names = FALSE)

write.csv(
  ageacc2_validation,
  file.path(table_dir, "ageAcc2_Validation_vs_methylclock.csv"),
  row.names = FALSE
)

# 16. CLOCK PERFORMANCE SUMMARY

performance_list <- vector("list", length(final_clock_names))

for (i in seq_along(final_clock_names)) {

  clock_name <- final_clock_names[i]

  x <- clock_results$Chronological_Age
  y <- clock_results[[clock_name]]

  valid <- is.finite(x) & is.finite(y)
  x <- x[valid]
  y <- y[valid]

  cor_test <- cor.test(x, y, method = "pearson")
  calibration_model <- lm(y ~ x)

  performance_list[[i]] <- data.frame(
    Clock = clock_name,
    N = length(x),
    Mean_Chronological_Age = mean(x),
    Mean_DNAm_Age = mean(y),
    Mean_DNAm_minus_Chronological = mean(y - x),
    Median_DNAm_minus_Chronological = median(y - x),
    Pearson_r = unname(cor_test$estimate),
    Pearson_P = cor_test$p.value,
    R_squared = summary(calibration_model)$r.squared,
    Regression_Intercept = unname(coef(calibration_model)[1]),
    Regression_Slope = unname(coef(calibration_model)[2]),
    MAE_years = mean(abs(y - x)),
    RMSE_years = sqrt(mean((y - x)^2)),
    stringsAsFactors = FALSE
  )
}

clock_performance <- do.call(rbind, performance_list)

cat("\n============================================================\n")
cat("CLOCK PERFORMANCE SUMMARY\n")
cat("============================================================\n")
print(clock_performance, row.names = FALSE)

write.csv(
  clock_performance,
  file.path(table_dir, "Clock_Performance_Summary_3Clocks.csv"),
  row.names = FALSE
)

# 17. CP vs CONTROL — EXPLORATORY ADJUSTED ageAcc2 MODELS
# ageAcc2 ~ Group + Chronological_Age + Sex_for_analysis + Batch + Cell_PC1-5
# Control is the reference level, so GroupCP = adjusted CP - Control.

cat("\n============================================================\n")
cat("CP vs CONTROL ageAcc2 — ADJUSTED MODELS\n")
cat("============================================================\n")

ageacc2_columns <- c(
  Wu = "ageAcc2.Wu",
  Horvath = "ageAcc2.Horvath",
  skinHorvath = "ageAcc2.skinHorvath"
)

adjusted_results_list <- vector("list", length(ageacc2_columns))
adjusted_models <- list()

for (i in seq_along(ageacc2_columns)) {

  clock_name <- names(ageacc2_columns)[i]
  outcome_name <- unname(ageacc2_columns[i])

  model_df <- data.frame(
    ageAcc2 = clock_results[[outcome_name]],
    Chronological_Age = clock_results$Chronological_Age,
    Group = factor(clock_results$Group, levels = c("Control", "CP")),
    Sex_for_analysis = clock_results$Sex_for_analysis,
    Batch = clock_results$Batch,
    Cell_PC1 = clock_results$Cell_PC1,
    Cell_PC2 = clock_results$Cell_PC2,
    Cell_PC3 = clock_results$Cell_PC3,
    Cell_PC4 = clock_results$Cell_PC4,
    Cell_PC5 = clock_results$Cell_PC5
  )

  model_df <- model_df[
    complete.cases(model_df),
    ,
    drop = FALSE
  ]

  if (nrow(model_df) < 10) {
    stop("Too few complete cases for adjusted ", clock_name, " model.")
  }

  if (length(unique(model_df$Group)) < 2) {
    stop("Both Control and CP are not represented in ", clock_name, " model.")
  }

  candidate_covars <- c(
    "Chronological_Age",
    "Sex_for_analysis",
    "Batch",
    "Cell_PC1",
    "Cell_PC2",
    "Cell_PC3",
    "Cell_PC4",
    "Cell_PC5"
  )

  covars_used <- candidate_covars[
    vapply(
      candidate_covars,
      function(v) {
        length(unique(model_df[[v]])) > 1
      },
      logical(1)
    )
  ]

  model_formula <- as.formula(
    paste(
      "ageAcc2 ~ Group",
      if (length(covars_used) > 0) {
        paste0(" + ", paste(covars_used, collapse = " + "))
      } else {
        ""
      }
    )
  )

  X <- model.matrix(model_formula, data = model_df)

  if (qr(X)$rank < ncol(X)) {
    stop(
      "Adjusted model is rank deficient for ", clock_name,
      ". Check Group/Batch/Sex_for_analysis/covariates before interpreting results."
    )
  }

  fit <- lm(model_formula, data = model_df)
  adjusted_models[[clock_name]] <- fit

  coef_table <- summary(fit)$coefficients

  if (!("GroupCP" %in% rownames(coef_table))) {
    stop("GroupCP coefficient not estimable for ", clock_name, ".")
  }

  conf <- confint(fit, "GroupCP", level = 0.95)

  control_values <- model_df$ageAcc2[model_df$Group == "Control"]
  cp_values <- model_df$ageAcc2[model_df$Group == "CP"]

  adjusted_results_list[[i]] <- data.frame(
    Clock = clock_name,
    Outcome = outcome_name,
    N = nrow(model_df),
    N_Control = sum(model_df$Group == "Control"),
    N_CP = sum(model_df$Group == "CP"),
    Mean_Control_ageAcc2 = mean(control_values),
    Mean_CP_ageAcc2 = mean(cp_values),
    Median_Control_ageAcc2 = median(control_values),
    Median_CP_ageAcc2 = median(cp_values),
    Adjusted_CP_minus_Control = unname(coef_table["GroupCP", "Estimate"]),
    SE = unname(coef_table["GroupCP", "Std. Error"]),
    T = unname(coef_table["GroupCP", "t value"]),
    P_value = unname(coef_table["GroupCP", "Pr(>|t|)"]),
    CI_low = unname(conf[1]),
    CI_high = unname(conf[2]),
    Covariates_Used = paste(covars_used, collapse = "; "),
    stringsAsFactors = FALSE
  )
}

ageacc_statistics <- do.call(rbind, adjusted_results_list)

# BH correction is across the three clocks only.
ageacc_statistics$FDR_BH_3Clocks <- p.adjust(
  ageacc_statistics$P_value,
  method = "BH"
)

ageacc_statistics$Direction <- ifelse(
  ageacc_statistics$Adjusted_CP_minus_Control > 0,
  "Higher ageAcc2 in CP",
  ifelse(
    ageacc_statistics$Adjusted_CP_minus_Control < 0,
    "Lower ageAcc2 in CP",
    "No difference"
  )
)

cat("\nExploratory adjusted results:\n")
print(ageacc_statistics, row.names = FALSE)

write.csv(
  ageacc_statistics,
  file.path(table_dir, "CP_vs_Control_ageAcc2_Adjusted_3Clocks.csv"),
  row.names = FALSE
)

saveRDS(
  adjusted_models,
  file.path(object_dir, "CP_vs_Control_ageAcc2_Adjusted_Models.rds")
)

# 17B. EXPORT FULL COEFFICIENT TABLES FROM ALL THREE ADJUSTED MODELS

full_model_coef_list <- lapply(
  names(adjusted_models),
  function(clock_name) {

    fit <- adjusted_models[[clock_name]]
    coef_tab <- summary(fit)$coefficients
    ci_tab <- confint(fit, level = 0.95)

    data.frame(
      Clock = clock_name,
      Term = rownames(coef_tab),
      Estimate = coef_tab[, "Estimate"],
      Std_Error = coef_tab[, "Std. Error"],
      T_value = coef_tab[, "t value"],
      P_value = coef_tab[, "Pr(>|t|)"],
      CI_low = ci_tab[rownames(coef_tab), 1],
      CI_high = ci_tab[rownames(coef_tab), 2],
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }
)

full_model_coefficients <- do.call(
  rbind,
  full_model_coef_list
)

write.csv(
  full_model_coefficients,
  file.path(table_dir, "CP_vs_Control_ageAcc2_Full_Model_Coefficients.csv"),
  row.names = FALSE
)

# 18. FINAL SAMPLE-LEVEL EXPORT

final_sample_table <- clock_results %>%
  dplyr::select(
    id,
    Group,
    Chronological_Age,
    Sex_for_analysis,
    Batch,
    Cell_PC1,
    Cell_PC2,
    Cell_PC3,
    Cell_PC4,
    Cell_PC5,
    Wu,
    ageAcc.Wu,
    ageAcc2.Wu,
    Horvath,
    ageAcc.Horvath,
    ageAcc2.Horvath,
    skinHorvath,
    ageAcc.skinHorvath,
    ageAcc2.skinHorvath
  )

write.csv(
  final_sample_table,
  file.path(table_dir, "FINAL_Sample_Level_Epigenetic_Clock_Results.csv"),
  row.names = FALSE,
  na = ""
)

saveRDS(
  final_sample_table,
  file.path(object_dir, "FINAL_Sample_Level_Epigenetic_Clock_Results.rds")
)

# 19. Supplementary FIGURE 3 — CHRONOLOGICAL AGE vs DNAm AGE
# All clocks share the chronological-age x-axis; DNAm-age y-axes may differ.

cat("\n============================================================\n")
cat("CREATING Supplementary FIGURE 3\n")
cat("============================================================\n")

clock_display <- c(
  Wu = "Wu",
  Horvath = "Horvath",
  skinHorvath = "Horvath Skin & Blood"
)

color_values <- c(
  Control = "#377EB8",
  CP = "#E41A1C"
)

clock_plot_data <- clock_results %>%
  dplyr::select(
    id,
    Group,
    Chronological_Age,
    Wu,
    Horvath,
    skinHorvath
  ) %>%
  tidyr::pivot_longer(
    cols = c(Wu, Horvath, skinHorvath),
    names_to = "Clock",
    values_to = "DNAm_Age"
  ) %>%
  dplyr::mutate(
    Clock_Label = factor(
      clock_display[Clock],
      levels = c(
        "Wu",
        "Horvath",
        "Horvath Skin & Blood"
      )
    ),
    Group = factor(Group, levels = c("Control", "CP"))
  )

x_min <- floor(
  min(clock_plot_data$Chronological_Age, na.rm = TRUE)
)

x_max <- ceiling(
  max(clock_plot_data$Chronological_Age, na.rm = TRUE)
)

x_lower <- max(0, x_min - 1)
x_upper <- x_max + 1

cat(
  "Common chronological-age x-axis for all clocks:",
  x_lower,
  "to",
  x_upper,
  "years\n"
)

fig1_stats <- clock_plot_data %>%
  dplyr::group_by(Clock_Label) %>%
  dplyr::group_modify(
    ~ {
      d <- .x[
        is.finite(.x$Chronological_Age) &
          is.finite(.x$DNAm_Age),
        ,
        drop = FALSE
      ]

      cor_test <- cor.test(
        d$Chronological_Age,
        d$DNAm_Age,
        method = "pearson"
      )

      fit <- lm(
        DNAm_Age ~ Chronological_Age,
        data = d
      )

      data.frame(
        N = nrow(d),
        Pearson_r = unname(cor_test$estimate),
        Pearson_P = cor_test$p.value,
        R_squared = summary(fit)$r.squared,
        y_min = min(d$DNAm_Age, na.rm = TRUE),
        y_max = max(d$DNAm_Age, na.rm = TRUE)
      )
    }
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    Stat_Label = paste0(
      "r = ", sprintf("%.2f", Pearson_r),
      "\nR² = ", sprintf("%.2f", R_squared),
      "\nP ",
      ifelse(
        Pearson_P < 0.0001,
        "< 0.0001",
        paste0("= ", format_p(Pearson_P))
      )
    ),
    label_x = x_lower + 0.05 * (x_upper - x_lower),
    label_y = y_max - 0.05 * pmax(y_max - y_min, 1)
  )

fig1 <- ggplot(
  clock_plot_data,
  aes(
    x = Chronological_Age,
    y = DNAm_Age,
    color = Group
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.65,
    color = "grey55"
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    color = "black",
    fill = "grey80",
    linewidth = 0.8,
    alpha = 0.35
  ) +
  geom_point(
    size = 2.3,
    alpha = 0.82
  ) +
  geom_text(
    data = fig1_stats,
    aes(
      x = label_x,
      y = label_y,
      label = Stat_Label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 3.4,
    color = "black",
    lineheight = 1.05
  ) +
  facet_wrap(
    ~ Clock_Label,
    nrow = 1,
    scales = "free_y"
  ) +
  scale_x_continuous(
    limits = c(x_lower, x_upper),
    breaks = pretty(c(x_lower, x_upper), n = 5)
  ) +
  scale_color_manual(
    values = color_values,
    breaks = c("Control", "CP"),
    drop = FALSE
  ) +
  labs(
    x = "Chronological age (years)",
    y = "DNAm age (years)",
    color = "Group"
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.title = element_text(
      face = "bold"
    ),
    axis.text = element_text(
      color = "black"
    ),
    legend.position = "bottom",
    panel.spacing = grid::unit(1.3, "lines")
  )

print(fig1)

save_plot_all(
  fig1,
  "Fig1_Chronological_vs_DNAm_Age_3Clocks",
  width = 13.5,
  height = 5.0
)

# 20. Supplementary FIGURE 3 — CP vs CONTROL ageAcc2
# The plot shows observed ageAcc2 distributions and adjusted group-effect CIs and P values.

cat("\n============================================================\n")
cat("CREATING Supplementary FIGURE 3\n")
cat("============================================================\n")

ageacc_long <- final_sample_table %>%
  dplyr::select(
    id,
    Group,
    ageAcc2.Wu,
    ageAcc2.Horvath,
    ageAcc2.skinHorvath
  ) %>%
  tidyr::pivot_longer(
    cols = starts_with("ageAcc2."),
    names_to = "Outcome",
    values_to = "ageAcc2"
  ) %>%
  dplyr::mutate(
    Clock = sub("^ageAcc2\\.", "", Outcome),
    Clock_Label = factor(
      clock_display[Clock],
      levels = c(
        "Wu",
        "Horvath",
        "Horvath Skin & Blood"
      )
    ),
    Group = factor(Group, levels = c("Control", "CP"))
  )

ageacc_descriptive <- ageacc_long %>%
  dplyr::group_by(Clock, Clock_Label, Group) %>%
  dplyr::summarise(
    N = sum(is.finite(ageAcc2)),
    Mean = mean(ageAcc2, na.rm = TRUE),
    SD = sd(ageAcc2, na.rm = TRUE),
    Median = median(ageAcc2, na.rm = TRUE),
    Q1 = unname(quantile(ageAcc2, 0.25, na.rm = TRUE)),
    Q3 = unname(quantile(ageAcc2, 0.75, na.rm = TRUE)),
    Minimum = min(ageAcc2, na.rm = TRUE),
    Maximum = max(ageAcc2, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  ageacc_descriptive,
  file.path(table_dir, "ageAcc2_Descriptive_Statistics_By_Group.csv"),
  row.names = FALSE
)

annotation_df <- ageacc_statistics %>%
  dplyr::mutate(
    Clock_Label = factor(
      clock_display[Clock],
      levels = c(
        "Wu",
        "Horvath",
        "Horvath Skin & Blood"
      )
    ),
    label = paste0(
      "95% CI: ",
      sprintf("%.2f", CI_low),
      " to ",
      sprintf("%.2f", CI_high),
      "\nP ",
      ifelse(
        P_value < 0.0001,
        "< 0.0001",
        paste0("= ", format_p(P_value))
      )
    )
  )

facet_y <- ageacc_long %>%
  dplyr::group_by(Clock_Label) %>%
  dplyr::summarise(
    ymin = min(ageAcc2, na.rm = TRUE),
    ymax = max(ageAcc2, na.rm = TRUE),
    yrange = ymax - ymin,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    y_position = ymax + ifelse(yrange > 0, 0.12 * yrange, 1)
  )

annotation_df <- annotation_df %>%
  dplyr::left_join(facet_y, by = "Clock_Label")

fig2 <- ggplot(
  ageacc_long,
  aes(
    x = Group,
    y = ageAcc2,
    fill = Group,
    color = Group
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.55,
    color = "grey55"
  ) +
  geom_violin(
    trim = FALSE,
    alpha = 0.18,
    linewidth = 0.55,
    width = 0.85
  ) +
  geom_boxplot(
    width = 0.26,
    outlier.shape = NA,
    alpha = 0.35,
    linewidth = 0.6
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 1.8,
    alpha = 0.72
  ) +
  geom_text(
    data = annotation_df,
    aes(
      x = 1.5,
      y = y_position,
      label = label
    ),
    inherit.aes = FALSE,
    size = 3.2,
    lineheight = 1.08,
    color = "black"
  ) +
  facet_wrap(
    ~ Clock_Label,
    scales = "free_y",
    nrow = 1
  ) +
  scale_fill_manual(
    values = color_values,
    breaks = c("Control", "CP"),
    drop = FALSE
  ) +
  scale_color_manual(
    values = color_values,
    breaks = c("Control", "CP"),
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.08, 0.22))
  ) +
  labs(
    x = "Group",
    y = "ageAcc2 (years)",
    fill = "Group",
    color = "Group"
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.title = element_text(
      face = "bold"
    ),
    axis.text = element_text(
      color = "black"
    ),
    legend.position = "bottom",
    panel.spacing = grid::unit(1.2, "lines")
  )

print(fig2)

save_plot_all(
  fig2,
  "Fig2_CP_vs_Control_ageAcc2_3Clocks",
  width = 12.5,
  height = 5.2
)

# 21. SAVE COMPLETE ANALYSIS OBJECT

final_analysis_object <- list(
  clock_coverage = clock_coverage,
  missing_clock_cpgs = missing_clock_cpgs,
  wu_missing_cpgs_with_coefficients = missing_wu_table,
  methylclock_Horvath_skinHorvath = methylclock_results,
  Wu_published_48month = wu_output,
  sample_level_results = final_sample_table,
  clock_performance = clock_performance,
  ageAcc2_validation = ageacc2_validation,
  ageAcc2_adjusted_statistics = ageacc_statistics,
  ageAcc2_descriptive_statistics = ageacc_descriptive,
  ageAcc2_full_model_coefficients = full_model_coefficients,
  ageAcc2_adjusted_models = adjusted_models,
  analysis_definition = list(
    Clocks = c("Wu", "Horvath", "skinHorvath"),
    Wu_method = "Wu coefficients applied to available CpGs; published inverse age transformation with toddler.age = 48 months",
    Wu_age_unit = "years after published month-scale prediction divided by 12",
    AgeAcceleration = "ageAcc2 = residuals from DNAm age ~ chronological age",
    CP_Control_model = paste0(
      "ageAcc2 ~ Group + Chronological_Age + Sex_for_analysis + Batch + Cell_PC1 + Cell_PC2 + ",
      "Cell_PC3 + Cell_PC4 + Cell_PC5"
    ),
    FDR = "Benjamini-Hochberg across the three final clocks"
  )
)

saveRDS(
  final_analysis_object,
  file.path(object_dir, "FINAL_Epigenetic_Clock_3Clocks_WuCorrected.rds")
)

# 22. WRITE SHORT ANALYSIS SUMMARY TEXT

summary_file <- file.path(
  output_dir,
  "ANALYSIS_SUMMARY.txt"
)

sink(summary_file)

cat("FINAL EPIGENETIC CLOCK ANALYSIS\n")
cat("================================\n\n")
cat("Date: ", run_date, "\n", sep = "")
cat("Samples: ", nrow(final_sample_table), "\n\n", sep = "")

cat("Final clocks:\n")
cat("1. Wu\n")
cat("2. Horvath\n")
cat("3. Horvath Skin & Blood (skinHorvath)\n\n")

cat("Wu calculation:\n")
cat("Wu coefficients from methylclockData were used for the available Wu CpGs.\n")
cat("The published inverse age transformation with toddler.age = 48 months was applied.\n")
cat("Absent Wu CpGs are omitted; this is a reduced-CpG approximation, not the complete published predictor.\n")
cat("The 80% coverage threshold is a run criterion, not a validation of prediction accuracy.\n")
cat("Final Wu age was converted from months to years by division by 12.\n\n")

cat("ageAcc2 definition:\n")
cat("Residuals from DNAm age ~ chronological age, calculated separately for each clock.\n\n")

cat("Exploratory CP vs Control model:\n")
cat("ageAcc2 ~ Group + Chronological_Age + Sex_for_analysis + Batch + Cell_PC1 + Cell_PC2 + Cell_PC3 + Cell_PC4 + Cell_PC5\n")
cat("Control is the reference group; GroupCP is adjusted CP minus Control.\n")
cat("Chronological age is included in the joint model; outcome-only residualization does not adjust all predictors for age.\n")
cat("BH FDR is calculated across the three final clocks.\n")
cat("These lm comparisons do not adjust for family correlation or SVA; interpret as exploratory.\n\n")

cat("CLOCK COVERAGE\n")
print(clock_coverage, row.names = FALSE)

cat("\nCLOCK PERFORMANCE\n")
print(clock_performance, row.names = FALSE)

cat("\nCP vs CONTROL ageAcc2 ADJUSTED RESULTS\n")
print(ageacc_statistics, row.names = FALSE)

cat("\nFULL ADJUSTED MODEL COEFFICIENTS\n")
print(full_model_coefficients, row.names = FALSE)

cat("\nageAcc2 DESCRIPTIVE STATISTICS BY GROUP\n")
print(ageacc_descriptive, row.names = FALSE)

cat("\nSupplementary FIGURE 3 NOTE\n")
cat("Supplementary FIGURE 3 displays only the adjusted 95% CI and adjusted P value.\n")
cat("The adjusted CP-Control effect estimate, SE, FDR, group summaries, sample sizes and covariates are stored in the CSV tables.\n")

sink()

# 23. SESSION INFO

writeLines(
  capture.output(sessionInfo()),
  con = file.path(log_dir, "sessionInfo.txt")
)

# 24. FINAL CONSOLE SUMMARY

cat("\n============================================================\n")
cat("FINAL ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")

cat("\nOutput folder:\n", output_dir, "\n", sep = "")

cat("\nFinal clocks:\n")
cat("1. Wu — published 48-month transformation\n")
cat("2. Horvath — methylclock\n")
cat("3. Horvath Skin & Blood — methylclock\n")

cat("\nPrimary outcome:\n")
cat("ageAcc2 for each clock\n")

cat("\nExploratory adjusted model:\n")
cat("ageAcc2 ~ Group + Chronological_Age + Sex_for_analysis + Batch + Cell_PC1 + Cell_PC2 + Cell_PC3 + Cell_PC4 + Cell_PC5\n")

cat("\nMain tables:\n")
cat("1. Clock_CpG_Coverage_3Clocks.csv\n")
cat("2. Clock_Performance_Summary_3Clocks.csv\n")
cat("3. FINAL_Sample_Level_Epigenetic_Clock_Results.csv\n")
cat("4. CP_vs_Control_ageAcc2_Adjusted_3Clocks.csv\n")
cat("5. CP_vs_Control_ageAcc2_Full_Model_Coefficients.csv\n")
cat("6. ageAcc2_Descriptive_Statistics_By_Group.csv\n")
cat("7. Wu_Missing_CpGs_and_Coefficients.csv\n")
cat("8. ageAcc2_Validation_vs_methylclock.csv\n")

cat("\nMain figures:\n")
cat("1. Fig1_Chronological_vs_DNAm_Age_3Clocks\n")
cat("2. Fig2_CP_vs_Control_ageAcc2_3Clocks\n")

cat("\n============================================================\n")

writeLines(c("Clock estimation, comparisons and figure exports completed.",
             paste("Master probe input:", master_file),
             "Group comparisons use lm and do not account for family correlation or SVA.",
             "Wu estimates use available CpGs; missing CpGs make this a reduced-CpG approximation."),
           file.path(output_dir, "COMPLETE.txt"))
