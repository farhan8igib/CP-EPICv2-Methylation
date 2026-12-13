# Gene-annotated DMP clinical and genetic association analyses
# Secondary analyses are exploratory and do not include SVA or family blocking.
# Part 1: Clinical associations using normalized beta values
# Select gene-annotated DMPs at nominal P < 1e-4 after upstream replicate handling.

# 0. CLEAN START

rm(list = ls())

gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

# 1. PACKAGES

library(dplyr)
library(tidyr)
library(ggplot2)
library(broom)
library(purrr)
library(stringr)

if (!requireNamespace("patchwork", quietly = TRUE)) {

  install.packages(
    "patchwork"
  )
}

library(patchwork)

wrap_text <- function(
    x,
    width = 70
) {

  stringr::str_wrap(
    x,
    width = width
  )
}

theme_publication_compact <- function(
    base_size = 9,
    title_size = 11,
    subtitle_size = 8.5,
    caption_size = 7.2,
    axis_title_size = 8.5,
    axis_text_size = 7.5
) {

  theme_classic(
    base_size = base_size
  ) +

    theme(

      plot.title = element_text(
        face = "bold",
        size = title_size,
        hjust = 0.5,
        margin = margin(
          b = 4
        )
      ),

      plot.subtitle = element_text(
        size = subtitle_size,
        hjust = 0.5,
        lineheight = 1.05,
        margin = margin(
          b = 6
        )
      ),

      plot.caption = element_text(
        size = caption_size,
        hjust = 0,
        lineheight = 1.05,
        margin = margin(
          t = 7
        )
      ),

      axis.title.x = element_text(
        size = axis_title_size,
        margin = margin(
          t = 6
        )
      ),

      axis.title.y = element_text(
        size = axis_title_size,
        margin = margin(
          r = 6
        )
      ),

      axis.text = element_text(
        size = axis_text_size,
        color = "black"
      ),

      strip.text = element_text(
        size = 8.5,
        face = "bold",
        lineheight = 1
      ),

      legend.title = element_text(
        size = 8
      ),

      legend.text = element_text(
        size = 7.5
      ),

      plot.margin = margin(
        t = 12,
        r = 18,
        b = 14,
        l = 18
      )
    )
}

# 2. INPUT PATHS

reportDir <- file.path("PATH_TO_PROJECT_DIRECTORY", "results", "EPICv2_results")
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
    stop("Beta input has no usable probe row names. The RnBSet must be read with row.names = TRUE.")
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
    stop(length(absent), " master probes are absent from beta input. Review the identifiers printed above; row-position matching is not used.")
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

dmp_file <- file.path(reportDir, "DMP_MASTER_Annotated_UniLIFE_CellPC_SVA_FamilyAdjusted.csv")

dmp_p_threshold <- 1e-4

if (!file.exists(beta_file)) {

  stop(
    "Beta file not found:\n",
    beta_file
  )
}

if (!file.exists(pheno_file)) {

  stop(
    "Phenotype file not found:\n",
    pheno_file
  )
}

if (!file.exists(dmp_file)) {

  stop(
    "DMP file not found:\n",
    dmp_file
  )
}

# 3. OUTPUT FOLDERS

analysis_date <- as.character(Sys.Date())

output_dir <- file.path(reportDir, paste0(Sys.Date(), "_revision_Clinical_Associations"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

table_dir <- file.path(
  output_dir,
  "Tables"
)

figure_dir <- file.path(
  output_dir,
  "Figures"
)

scatter_dir <- file.path(
  figure_dir,
  "Nominal_P_lt_0.05_Continuous_Plots"
)

boxplot_dir <- file.path(
  figure_dir,
  "Nominal_P_lt_0.05_Binary_Plots"
)

boss_dir <- file.path(
  output_dir,
  "PUBLICATION_SIGNIFICANT_PLOTS"
)

boss_nominal_dir <- file.path(
  boss_dir,
  "01_Nominal_P_lt_0.05"
)

boss_nominal_continuous_dir <- file.path(
  boss_nominal_dir,
  "Continuous_Line_Plots"
)

boss_nominal_binary_dir <- file.path(
  boss_nominal_dir,
  "Binary_Box_Plots"
)

boss_fdr_dir <- file.path(
  boss_dir,
  "02_BH_FDR_lt_0.05"
)

boss_fdr_continuous_dir <- file.path(
  boss_fdr_dir,
  "Continuous_Line_Plots"
)

boss_fdr_binary_dir <- file.path(
  boss_fdr_dir,
  "Binary_Box_Plots"
)

dirs_to_create <- c(
  table_dir,
  figure_dir,
  scatter_dir,
  boxplot_dir,
  boss_dir,
  boss_nominal_dir,
  boss_nominal_continuous_dir,
  boss_nominal_binary_dir,
  boss_fdr_dir,
  boss_fdr_continuous_dir,
  boss_fdr_binary_dir
)

for (d in dirs_to_create) {

  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# 4. READ DMP FILE

cat(
  "\n============================================================\n"
)

cat(
  "READ FINAL DMP FILE\n"
)

cat(
  "============================================================\n"
)

dmp <- read.csv(
  dmp_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"Probe_ID" %in% names(dmp) || anyNA(dmp$Probe_ID) || anyDuplicated(dmp$Probe_ID)) {
  stop("The revised DMP master must contain unique, nonmissing Probe_ID values.")
}
if (anyDuplicated(sub("_.*", "", dmp$Probe_ID))) {
  stop("Repeated canonical CpG IDs remain. Check upstream replicate handling; no lowest-P selection is performed here.")
}

cat(
  "DMP rows:",
  nrow(dmp),
  "\n"
)

cat(
  "DMP columns:",
  ncol(dmp),
  "\n"
)

required_dmp <- c(
  "Probe_ID",
  "CpG_ID",
  "P.Value",
  "adj.P.Val",
  "UCSC_RefGene_Name"
)

missing_dmp <- setdiff(
  required_dmp,
  colnames(dmp)
)

if (
  length(
    missing_dmp
  ) > 0
) {

  cat(
    "\nMissing DMP columns:\n"
  )

  print(
    missing_dmp
  )

  stop(
    "Required DMP columns are missing."
  )
}

# 5. CLEAN GENE ANNOTATION

dmp$Gene <- trimws(
  as.character(
    dmp$UCSC_RefGene_Name
  )
)

dmp$Gene[
  is.na(dmp$Gene) |
    dmp$Gene %in% c(
      "",
      "NA",
      "N/A",
      ".",
      "-"
    )
] <- NA_character_

dmp$P.Value <- suppressWarnings(
  as.numeric(
    dmp$P.Value
  )
)

dmp$adj.P.Val <- suppressWarnings(
  as.numeric(
    dmp$adj.P.Val
  )
)

# 6. SELECT ALL GENE-ANNOTATED DMPs WITH P < 1e-4

sig_dmp <- dmp %>%

  filter(
    !is.na(Gene),
    !is.na(CpG_ID),
    CpG_ID != "",
    is.finite(P.Value),
    P.Value < dmp_p_threshold
  ) %>%

  arrange(
    P.Value
  )

if (
  nrow(
    sig_dmp
  ) == 0
) {

  stop(
    "No gene-annotated CpGs found with P.Value < 1e-4."
  )
}

cat(
  "\n============================================================\n"
)

cat(
  "SIGNIFICANT GENE-ANNOTATED CpGs\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nP-value threshold:",
  dmp_p_threshold,
  "\n"
)

cat(
  "Number of unique significant gene-annotated CpGs:",
  nrow(sig_dmp),
  "\n"
)

print_columns <- intersect(
  c(
    "Probe_ID",
    "CpG_ID",
    "Gene",
    "P.Value",
    "adj.P.Val",
    "DeltaBeta_Adjusted_CP_minus_Control"
  ),
  colnames(sig_dmp)
)

print(
  sig_dmp[
    ,
    print_columns,
    drop = FALSE
  ],
  row.names = FALSE
)

write.csv(
  sig_dmp,
  file.path(
    table_dir,
    "GeneAnnotated_DMPs_Plt1e-4_Selected.csv"
  ),
  row.names = FALSE
)

# 7. READ NORMALIZED BETA MATRIX

cat(
  "\nReading normalized beta matrix...\n"
)

beta <- read_revision_beta(beta_file)

storage.mode(beta) <- "double"

cat(
  "\nBeta matrix dimensions:\n"
)

print(
  dim(beta)
)

cat(
  "\nMissing beta values:",
  sum(
    is.na(beta)
  ),
  "\n"
)

cat(
  "\nBeta range:\n"
)

print(
  range(
    beta,
    na.rm = TRUE
  )
)

if (
  anyNA(
    beta
  )
) {

  stop(
    "Beta matrix contains missing values."
  )
}

# 8. READ PHENOTYPE

pheno <- read.csv(
  pheno_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c(
    "",
    "NA",
    "N/A",
    "na",
    "n/a"
  )
)

if (!"Predicted Sex" %in% names(pheno)) stop("Predicted Sex is missing from the extended phenotype file.")
sex_revision <- tolower(trimws(as.character(pheno[["Predicted Sex"]])))
if (anyNA(sex_revision) || any(!sex_revision %in% c("male", "female", "m", "f"))) {
  stop("Check missing/unrecognised Predicted Sex values before analysis.")
}
pheno$Sex_for_analysis <- ifelse(sex_revision %in% c("male", "m"), "Male", "Female")
if (anyNA(pheno$Sample_Name) || anyDuplicated(pheno$Sample_Name)) stop("Sample_Name must be complete and unique.")

cat(
  "\nPhenotype dimensions:\n"
)

print(
  dim(pheno)
)

cat(
  "\nBeta samples:",
  ncol(beta),
  "\n"
)

cat(
  "Phenotype samples:",
  nrow(pheno),
  "\n"
)

cat(
  "\nExact same sample order:\n"
)

print(
  identical(
    colnames(beta),
    pheno$Sample_Name
  )
)

if (
  !identical(
    colnames(beta),
    pheno$Sample_Name
  )
) {

  stop(
    "Beta matrix and phenotype sample order do not match."
  )
}

cat(
  "\nPASS: sample order is identical.\n"
)

# 9. CHECK EXACT EPICv2 PROBE IDs

missing_probe_ids <- setdiff(
  sig_dmp$Probe_ID,
  rownames(beta)
)

if (
  length(
    missing_probe_ids
  ) > 0
) {

  cat(
    "\nMissing Probe_IDs:\n"
  )

  print(
    missing_probe_ids
  )

  stop(
    "Some selected Probe_IDs are missing from beta matrix."
  )
}

cat(
  "\nPASS: all selected Probe_IDs found.\n"
)

# 10. EXTRACT NORMALIZED BETA VALUES

beta_sig <- t(
  beta[
    sig_dmp$Probe_ID,
    ,
    drop = FALSE
  ]
)

beta_sig <- as.data.frame(
  beta_sig,
  check.names = FALSE
)

beta_sig$Sample_Name <- rownames(
  beta_sig
)

stopifnot(
  identical(
    beta_sig$Sample_Name,
    pheno$Sample_Name
  )
)

cat(
  "\nExtracted beta matrix:",
  nrow(beta_sig),
  "samples x",
  ncol(beta_sig) - 1,
  "CpGs\n"
)

# 11. RENAME Probe_ID COLUMNS TO CpG_ID

probe_to_cpg <- setNames(
  sig_dmp$CpG_ID,
  sig_dmp$Probe_ID
)

old_beta_names <- setdiff(
  colnames(beta_sig),
  "Sample_Name"
)

new_beta_names <- unname(
  probe_to_cpg[
    old_beta_names
  ]
)

if (
  anyDuplicated(
    new_beta_names
  )
) {

  stop(
    "Duplicated CpG_ID detected."
  )
}

colnames(beta_sig)[
  match(
    old_beta_names,
    colnames(beta_sig)
  )
] <- new_beta_names

# 12. COMBINE PHENOTYPE + CpG BETAS

dat <- cbind(
  pheno,
  beta_sig[
    ,
    sig_dmp$CpG_ID,
    drop = FALSE
  ]
)

cpg_annotation <- sig_dmp %>%

  transmute(
    CpG = CpG_ID,
    Probe_ID = Probe_ID,
    Gene = Gene,
    DMP_P_Value = P.Value,
    DMP_FDR = adj.P.Val
  )

cpgs <- cpg_annotation$CpG

write.csv(
  data.frame(
    Sample_Name = dat$Sample_Name,
    dat[
      ,
      cpgs,
      drop = FALSE
    ],
    check.names = FALSE
  ),
  file.path(
    table_dir,
    "GeneAnnotated_DMPs_Plt1e-4_Normalized_Beta_Values_94_Samples.csv"
  ),
  row.names = FALSE
)

# 13. CLEAN TEXT HELPER

clean_text <- function(x) {

  x <- trimws(
    as.character(x)
  )

  x[
    x %in% c(
      "",
      "NA",
      "N/A",
      "na",
      "n/a"
    )
  ] <- NA_character_

  x
}

# 14. SAMPLE GROUP

dat$Sample_Group <- clean_text(
  dat$Sample_Group
)

dat$Sample_Group <- factor(
  dat$Sample_Group,
  levels = c(
    "Normal",
    "CP"
  )
)

# 15. GMFCS

gmfcs_raw <- toupper(
  clean_text(
    dat$GMFCS
  )
)

dat$GMFCS_numeric <- ifelse(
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
          suppressWarnings(
            as.numeric(
              gmfcs_raw
            )
          )
        )
      )
    )
  )
)

# 16. TWIN GESTATION

twin_raw <- tolower(
  clean_text(
    dat[[
      "CP-Twin gestiation"
    ]]
  )
)

dat$Twin_Gestation <- ifelse(
  twin_raw %in% c(
    "yes",
    "y",
    "twin"
  ),
  "Yes",
  ifelse(
    twin_raw %in% c(
      "no",
      "n",
      "singleton"
    ),
    "No",
    NA_character_
  )
)

dat$Twin_Gestation <- factor(
  dat$Twin_Gestation,
  levels = c(
    "No",
    "Yes"
  )
)

# 17. GESTATIONAL WEEKS

term_raw <- clean_text(
  dat[[
    "Term (weeks)"
  ]]
)

extract_weeks <- function(x) {

  x <- as.character(
    x
  )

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

dat$Gestational_Weeks <- extract_weeks(
  term_raw
)

full_term_text <- tolower(
  term_raw
) %in% c(
  "full term",
  "full-term",
  "fullterm",
  "term"
)

# Full-term text without exact weeks is missing for gestational age.

# 18. PRETERM STATUS

dat$Preterm_Status <- ifelse(
  is.na(
    dat$Gestational_Weeks
  ),
  NA_character_,
  ifelse(
    dat$Gestational_Weeks < 37,
    "Yes",
    "No"
  )
)
dat$Preterm_Status[full_term_text] <- "No"

dat$Preterm_Status <- factor(
  dat$Preterm_Status,
  levels = c(
    "No",
    "Yes"
  )
)

# 19. BIRTH WEIGHT

dat$Birth_Weight_g <- suppressWarnings(
  as.numeric(
    gsub(
      "[^0-9.]",
      "",
      as.character(
        dat[[
          "Birth weight (grams)"
        ]]
      )
    )
  )
)

# 20. LOW BIRTH WEIGHT

dat$Low_Birth_Weight <- ifelse(
  is.na(
    dat$Birth_Weight_g
  ),
  NA_character_,
  ifelse(
    dat$Birth_Weight_g < 2500,
    "Yes",
    "No"
  )
)

dat$Low_Birth_Weight <- factor(
  dat$Low_Birth_Weight,
  levels = c(
    "No",
    "Yes"
  )
)

# 21. NICU

nicu_raw <- tolower(
  clean_text(
    dat[[
      "Admitted in NICU"
    ]]
  )
)

dat$NICU_Admission <- ifelse(
  nicu_raw %in% c(
    "yes",
    "y",
    "1"
  ),
  "Yes",
  ifelse(
    nicu_raw %in% c(
      "no",
      "n",
      "0"
    ),
    "No",
    NA_character_
  )
)

dat$NICU_Admission <- factor(
  dat$NICU_Admission,
  levels = c(
    "No",
    "Yes"
  )
)

# 22. PREDICTED CONSANGUINITY

consang_raw <- tolower(
  clean_text(
    dat[[
      "Predicted Consanguinity"
    ]]
  )
)

dat$Predicted_Consanguinity_Clean <- ifelse(
  consang_raw %in% c(
    "related",
    "consanguineous",
    "yes"
  ),
  "Related",
  ifelse(
    consang_raw %in% c(
      "not related",
      "not-related",
      "non related",
      "non-related",
      "no"
    ),
    "Not related",
    NA_character_
  )
)

dat$Predicted_Consanguinity_Clean <- factor(
  dat$Predicted_Consanguinity_Clean,
  levels = c(
    "Not related",
    "Related"
  )
)

# 23. DEFINE OUTCOMES

full_cohort_outcomes <- c(
  "Sample_Group",
  "Predicted_Consanguinity_Clean"
)

cp_only_outcomes <- c(
  "GMFCS_numeric",
  "Twin_Gestation",
  "Gestational_Weeks",
  "Preterm_Status",
  "Birth_Weight_g",
  "Low_Birth_Weight",
  "NICU_Admission"
)

clinical_vars <- c(
  full_cohort_outcomes,
  cp_only_outcomes
)

continuous_outcomes <- c(
  "GMFCS_numeric",
  "Gestational_Weeks",
  "Birth_Weight_g"
)

binary_outcomes <- c(
  "Sample_Group",
  "Predicted_Consanguinity_Clean",
  "Twin_Gestation",
  "Preterm_Status",
  "Low_Birth_Weight",
  "NICU_Admission"
)

# 24. FINAL COVARIATES

dat$Age <- suppressWarnings(
  as.numeric(
    as.character(
      dat$Age
    )
  )
)

dat$Sex_for_analysis <- clean_text(
  dat$Sex_for_analysis
)

dat$Sex_for_analysis <- factor(
  dat$Sex_for_analysis,
  levels = c(
    "Female",
    "Male"
  )
)

dat$Batch <- clean_text(
  dat$Batch
)

dat$Batch <- factor(
  dat$Batch
)

cell_pc_names <- paste0(
  "Cell_PC",
  1:5
)

for (v in cell_pc_names) {

  dat[[v]] <- suppressWarnings(
    as.numeric(
      as.character(
        dat[[v]]
      )
    )
  )
}

covariates <- c(
  "Age",
  "Sex_for_analysis",
  "Batch",
  "Cell_PC1",
  "Cell_PC2",
  "Cell_PC3",
  "Cell_PC4",
  "Cell_PC5"
)

cat(
  "\n============================================================\n"
)

cat(
  "FINAL COVARIATES — NO SVAs\n"
)

cat(
  "============================================================\n"
)

print(
  covariates
)

for (cg in cpgs) {

  dat[[cg]] <- suppressWarnings(
    as.numeric(
      as.character(
        dat[[cg]]
      )
    )
  )
}

# 25. CHECK REQUIRED VARIABLES

required_vars <- unique(
  c(
    cpgs,
    clinical_vars,
    covariates
  )
)

missing_vars <- setdiff(
  required_vars,
  colnames(dat)
)

if (
  length(
    missing_vars
  ) > 0
) {

  cat(
    "\nMissing variables:\n"
  )

  print(
    missing_vars
  )

  stop(
    "Required variables are missing."
  )
}

cat(
  "\nAll required variables were found.\n"
)

# 26. SANITY CHECK

cat(
  "\n============================================================\n"
)

cat(
  "SANITY CHECK\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nSample group:\n"
)

print(
  table(
    dat$Sample_Group,
    useNA = "ifany"
  )
)

cat(
  "\nSex_for_analysis:\n"
)

print(
  table(
    dat$Sex_for_analysis,
    useNA = "ifany"
  )
)

cat(
  "\nBatch:\n"
)

print(
  table(
    dat$Batch,
    useNA = "ifany"
  )
)

cat(
  "\nCP samples:\n"
)

print(
  sum(
    dat$Sample_Group == "CP",
    na.rm = TRUE
  )
)

cat(
  "\nNumber of selected significant CpGs:\n"
)

print(
  length(
    cpgs
  )
)

cat(
  "\nBeta range:\n"
)

print(
  range(
    as.matrix(
      dat[
        ,
        cpgs,
        drop = FALSE
      ]
    ),
    na.rm = TRUE
  )
)

for (v in clinical_vars) {

  cat(
    "\n--- ",
    v,
    " ---\n",
    sep = ""
  )

  print(
    summary(
      dat[[v]]
    )
  )
}

# 27. PREPARE DATA FOR ONE MODEL

prepare_model_data <- function(
    cpg,
    outcome,
    data
) {

  if (
    outcome %in%
    cp_only_outcomes
  ) {

    model_data <- data[
      !is.na(
        data$Sample_Group
      ) &
        data$Sample_Group == "CP",
      ,
      drop = FALSE
    ]

  } else {

    model_data <- data
  }

  vars_needed <- unique(
    c(
      outcome,
      cpg,
      covariates
    )
  )

  model_data <- model_data[
    ,
    vars_needed,
    drop = FALSE
  ]

  model_data <- model_data[
    complete.cases(
      model_data
    ),
    ,
    drop = FALSE
  ]

  model_data <- droplevels(
    model_data
  )

  return(
    model_data
  )
}

# 28. ASSOCIATION FUNCTION

run_adjusted_model <- function(
    cpg,
    outcome,
    data
) {

  model_data <- prepare_model_data(
    cpg = cpg,
    outcome = outcome,
    data = data
  )

  N <- nrow(
    model_data
  )

  if (
    N < 10
  ) {

    stop(
      paste0(
        "Too few complete samples: N = ",
        N
      )
    )
  }

  if (
    length(
      unique(
        model_data[[cpg]]
      )
    ) < 2
  ) {

    stop(
      "CpG has no variation."
    )
  }

  if (
    length(
      unique(
        model_data[[outcome]]
      )
    ) < 2
  ) {

    stop(
      "Outcome has no variation."
    )
  }

  model_covariates <- covariates

  keep_covariates <- vapply(
    model_covariates,

    function(v) {

      x <- model_data[[v]]

      if (
        is.factor(
          x
        )
      ) {

        return(
          nlevels(
            droplevels(
              x
            )
          ) >= 2
        )

      } else {

        return(
          length(
            unique(
              x
            )
          ) >= 2
        )
      }
    },

    logical(1)
  )

  model_covariates <- model_covariates[
    keep_covariates
  ]

  rhs <- paste(
    c(
      cpg,
      model_covariates
    ),
    collapse = " + "
  )

  model_formula <- as.formula(
    paste(
      outcome,
      "~",
      rhs
    )
  )

  if (
    outcome %in%
    continuous_outcomes
  ) {

    model <- lm(
      model_formula,
      data = model_data
    )

    tidy_result <- broom::tidy(
      model,
      conf.int = TRUE
    )

    result <- tidy_result[
      tidy_result$term == cpg,
      ,
      drop = FALSE
    ]

    result$Model <-
      "Linear regression"

    result$Effect_Type <-
      "Beta coefficient"

    result$Log_OR <-
      NA_real_

  } else {

    model <- glm(
      model_formula,
      data = model_data,
      family = binomial()
    )

    tmp <- broom::tidy(
      model,
      conf.int = FALSE
    )

    tmp <- tmp[
      tmp$term == cpg,
      ,
      drop = FALSE
    ]

    if (
      nrow(
        tmp
      ) == 0
    ) {

      stop(
        "CpG coefficient could not be estimated."
      )
    }

    logOR <- tmp$estimate

    SE <- tmp$std.error

    OR <- exp(
      logOR
    )

    CI_low <- exp(
      logOR -
        1.96 * SE
    )

    CI_high <- exp(
      logOR +
        1.96 * SE
    )

    result <- tmp

    result$estimate <-
      OR

    result$conf.low <-
      CI_low

    result$conf.high <-
      CI_high

    result$Log_OR <-
      logOR

    result$Model <-
      "Logistic regression"

    result$Effect_Type <-
      "Odds ratio"
  }

  if (
    nrow(
      result
    ) == 0
  ) {

    stop(
      "CpG coefficient could not be estimated."
    )
  }

  result$CpG <-
    cpg

  result$Parameter <-
    outcome

  result$N <-
    nobs(
      model
    )

  result$Population <- ifelse(
    outcome %in%
      cp_only_outcomes,
    "CP only",
    "All available samples"
  )

  result$Covariates_Used <- paste(
    model_covariates,
    collapse = "; "
  )

  return(
    result
  )
}

# 29. TEST ONE MODEL

cat(
  "\n============================================================\n"
)

cat(
  "TEST MODEL\n"
)

cat(
  "============================================================\n"
)

test_cpg <- cpgs[1]

test_result <- tryCatch(

  run_adjusted_model(
    cpg = test_cpg,
    outcome = "GMFCS_numeric",
    data = dat
  ),

  error = function(e) {

    message(
      "Test model failed: ",
      conditionMessage(
        e
      )
    )

    NULL
  }
)

if (
  !is.null(
    test_result
  )
) {

  print(
    as.data.frame(
      test_result
    ),
    row.names = FALSE
  )
}

# 30. RUN ALL MODELS

analysis_grid <- expand.grid(
  CpG = cpgs,
  Parameter = clinical_vars,
  stringsAsFactors = FALSE
)

cat(
  "\nTotal selected CpGs:",
  length(cpgs),
  "\n"
)

cat(
  "Clinical parameters:",
  length(clinical_vars),
  "\n"
)

cat(
  "Total planned tests:",
  nrow(analysis_grid),
  "\n"
)

result_list <- vector(
  "list",
  nrow(
    analysis_grid
  )
)

for (
  i in seq_len(
    nrow(
      analysis_grid
    )
  )
) {

  cg <- analysis_grid$CpG[i]

  outcome <- analysis_grid$Parameter[i]

  cat(
    "\n[",
    i,
    "/",
    nrow(
      analysis_grid
    ),
    "] ",
    cg,
    " × ",
    outcome,
    "\n",
    sep = ""
  )

  result_list[[i]] <- tryCatch(

    {

      tmp <- run_adjusted_model(
        cpg = cg,
        outcome = outcome,
        data = dat
      )

      tmp$Status <-
        "Success"

      tmp$Error_Message <-
        NA_character_

      tmp
    },

    error = function(e) {

      message(
        "FAILED: ",
        conditionMessage(
          e
        )
      )

      data.frame(

        term =
          cg,

        estimate =
          NA_real_,

        std.error =
          NA_real_,

        statistic =
          NA_real_,

        p.value =
          NA_real_,

        conf.low =
          NA_real_,

        conf.high =
          NA_real_,

        Log_OR =
          NA_real_,

        Model =
          ifelse(
            outcome %in%
              continuous_outcomes,
            "Linear regression",
            "Logistic regression"
          ),

        Effect_Type =
          ifelse(
            outcome %in%
              continuous_outcomes,
            "Beta coefficient",
            "Odds ratio"
          ),

        CpG =
          cg,

        Parameter =
          outcome,

        N =
          NA_integer_,

        Population =
          ifelse(
            outcome %in%
              cp_only_outcomes,
            "CP only",
            "All available samples"
          ),

        Covariates_Used =
          NA_character_,

        Status =
          "Failed",

        Error_Message =
          conditionMessage(
            e
          ),

        stringsAsFactors =
          FALSE
      )
    }
  )
}

# 31. COMBINE RESULTS

results <- dplyr::bind_rows(
  result_list
)

numeric_result_columns <- intersect(
  c(
    "estimate",
    "std.error",
    "statistic",
    "p.value",
    "conf.low",
    "conf.high",
    "Log_OR"
  ),
  colnames(results)
)

for (v in numeric_result_columns) {

  results[[v]] <- suppressWarnings(
    as.numeric(
      results[[v]]
    )
  )
}

# 32. ADD GENE / DMP INFORMATION

results <- dplyr::left_join(
  results,
  cpg_annotation,
  by = "CpG"
)

# 33. FDR

results$FDR_global <- p.adjust(
  results$p.value,
  method = "BH"
)

results <- results %>%

  dplyr::group_by(
    Parameter
  ) %>%

  dplyr::mutate(

    FDR_within_parameter = p.adjust(
      p.value,
      method = "BH"
    )

  ) %>%

  dplyr::ungroup()

# 34. OR PER 1% METHYLATION

results$OR_per_1pct <-
  NA_real_

results$CI_low_per_1pct <-
  NA_real_

results$CI_high_per_1pct <-
  NA_real_

logistic_rows <- (
  results$Model ==
    "Logistic regression"
)

valid_logistic <- logistic_rows &
  !is.na(
    results$Log_OR
  ) &
  is.finite(
    results$Log_OR
  )

results$OR_per_1pct[
  valid_logistic
] <- exp(
  results$Log_OR[
    valid_logistic
  ] * 0.01
)

results$CI_low_per_1pct[
  valid_logistic
] <- exp(
  (
    results$Log_OR[
      valid_logistic
    ] -
      1.96 *
      results$std.error[
        valid_logistic
      ]
  ) * 0.01
)

results$CI_high_per_1pct[
  valid_logistic
] <- exp(
  (
    results$Log_OR[
      valid_logistic
    ] +
      1.96 *
      results$std.error[
        valid_logistic
      ]
  ) * 0.01
)

# 35. DIRECTION

results$Direction <-
  NA_character_

results$Direction[
  results$Model ==
    "Linear regression" &
    !is.na(
      results$estimate
    ) &
    results$estimate > 0
] <- "Positive"

results$Direction[
  results$Model ==
    "Linear regression" &
    !is.na(
      results$estimate
    ) &
    results$estimate < 0
] <- "Negative"

results$Direction[
  results$Model ==
    "Logistic regression" &
    !is.na(
      results$Log_OR
    ) &
    results$Log_OR > 0
] <- "Positive"

results$Direction[
  results$Model ==
    "Logistic regression" &
    !is.na(
      results$Log_OR
    ) &
    results$Log_OR < 0
] <- "Negative"

# 36. SIGNIFICANCE

results$Significance <-
  "Not significant"

results$Significance[
  !is.na(
    results$p.value
  ) &
    results$p.value < 0.05
] <- "Nominal P < 0.05"

results$Significance[
  !is.na(
    results$FDR_within_parameter
  ) &
    results$FDR_within_parameter < 0.05
] <- "FDR < 0.05"

# 37. FINAL RESULTS TABLE

results_final <- results %>%

  dplyr::select(

    CpG,

    Probe_ID,

    Gene,

    DMP_P_Value,

    DMP_FDR,

    Parameter,

    Population,

    Model,

    Effect_Type,

    N,

    estimate,

    Log_OR,

    OR_per_1pct,

    CI_low_per_1pct,

    CI_high_per_1pct,

    Direction,

    std.error,

    statistic,

    p.value,

    FDR_within_parameter,

    FDR_global,

    conf.low,

    conf.high,

    Covariates_Used,

    Significance,

    Status,

    Error_Message
  ) %>%

  dplyr::arrange(
    FDR_within_parameter,
    p.value
  )

# 38. EXPORT TABLES

write.csv(
  results_final,
  file.path(
    table_dir,
    "ALL_GeneAnnotated_DMP_Plt1e-4_Clinical_Associations.csv"
  ),
  row.names = FALSE
)

sample_group_results <- results_final[
  results_final$Parameter ==
    "Sample_Group",
  ,
  drop = FALSE
]

write.csv(
  sample_group_results,
  file.path(
    table_dir,
    "Sample_Group_Associations_OR_per_1pct_Methylation.csv"
  ),
  row.names = FALSE
)

nominal_results <- results_final[
  !is.na(
    results_final$p.value
  ) &
    results_final$p.value < 0.05,
  ,
  drop = FALSE
]

write.csv(
  nominal_results,
  file.path(
    table_dir,
    "Nominal_P_lt_0.05_Associations.csv"
  ),
  row.names = FALSE
)

fdr_results <- results_final[
  !is.na(
    results_final$FDR_within_parameter
  ) &
    results_final$FDR_within_parameter < 0.05,
  ,
  drop = FALSE
]

write.csv(
  fdr_results,
  file.path(
    table_dir,
    "FDR_lt_0.05_Associations.csv"
  ),
  row.names = FALSE
)

failed_results <- results_final[
  results_final$Status ==
    "Failed",
  ,
  drop = FALSE
]

write.csv(
  failed_results,
  file.path(
    table_dir,
    "Failed_Association_Models.csv"
  ),
  row.names = FALSE
)

# 39. PRETTY LABELS

parameter_labels <- c(

  Sample_Group =
    "CP status\n(CP vs Normal)",

  Predicted_Consanguinity_Clean =
    "Consanguinity\n(Related vs Not related)",

  GMFCS_numeric =
    "GMFCS",

  Twin_Gestation =
    "Twin gestation\n(Yes vs No)",

  Gestational_Weeks =
    "Gestational age\n(weeks)",

  Preterm_Status =
    "Preterm birth\n(Yes vs No)",

  Birth_Weight_g =
    "Birth weight\n(g)",

  Low_Birth_Weight =
    "Low birth weight\n(Yes vs No)",

  NICU_Admission =
    "NICU admission\n(Yes vs No)"
)

parameter_order <- c(
  "Sample_Group",
  "Predicted_Consanguinity_Clean",
  "GMFCS_numeric",
  "Twin_Gestation",
  "Gestational_Weeks",
  "Preterm_Status",
  "Birth_Weight_g",
  "Low_Birth_Weight",
  "NICU_Admission"
)

parameter_label_order <- unname(
  parameter_labels[
    parameter_order
  ]
)

results_plot <- results_final

results_plot$CpG_Gene <- paste0(
  results_plot$Gene,
  " (",
  results_plot$CpG,
  ")"
)

results_plot$Parameter_Label <- factor(
  unname(
    parameter_labels[
      results_plot$Parameter
    ]
  ),
  levels = parameter_label_order,
  ordered = TRUE
)

sig_labels <- paste0(
  sig_dmp$Gene,
  " (",
  sig_dmp$CpG_ID,
  ")"
)

results_plot$CpG_Gene <- factor(
  results_plot$CpG_Gene,
  levels = rev(
    sig_labels
  )
)

# 40. ASSOCIATION HEATMAP

heatmap_dat <- results_plot[
  !is.na(
    results_plot$p.value
  ),
  ,
  drop = FALSE
]

heatmap_dat$Signed_LogP <-
  NA_real_

linear_idx <- heatmap_dat$Model ==
  "Linear regression"

heatmap_dat$Signed_LogP[
  linear_idx
] <- sign(
  heatmap_dat$estimate[
    linear_idx
  ]
) * -log10(
  heatmap_dat$p.value[
    linear_idx
  ]
)

logistic_idx <- heatmap_dat$Model ==
  "Logistic regression"

valid_heatmap_logistic <- logistic_idx &
  !is.na(
    heatmap_dat$OR_per_1pct
  ) &
  is.finite(
    heatmap_dat$OR_per_1pct
  ) &
  heatmap_dat$OR_per_1pct > 0

heatmap_dat$Signed_LogP[
  valid_heatmap_logistic
] <- sign(
  log(
    heatmap_dat$OR_per_1pct[
      valid_heatmap_logistic
    ]
  )
) * -log10(
  heatmap_dat$p.value[
    valid_heatmap_logistic
  ]
)

heatmap_dat$Symbol <-
  ""

heatmap_dat$Symbol[
  !is.na(
    heatmap_dat$p.value
  ) &
    heatmap_dat$p.value < 0.05
] <- "*"

heatmap_dat$Symbol[
  !is.na(
    heatmap_dat$FDR_within_parameter
  ) &
    heatmap_dat$FDR_within_parameter < 0.05
] <- "**"

p_heatmap <- ggplot(
  heatmap_dat,
  aes(
    x = Parameter_Label,
    y = CpG_Gene,
    fill = Signed_LogP
  )
) +

  geom_tile(
    color = "white",
    linewidth = 0.35
  ) +

  geom_text(
    aes(
      label = Symbol
    ),
    size = 4,
    fontface = "bold"
  ) +

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    na.value = "grey85",
    name = expression(
      "Signed " * -log[10]("nominal P")
    )
  ) +

  labs(

    title = wrap_text(
      "Gene-annotated DMP CpG–clinical associations",
      width = 80
    ),

    subtitle = wrap_text(
      paste0(
        "CpGs selected at DMP P < 1e-4; multivariable regression adjusted ",
        "for age, predicted sex, batch and Cell_PC1–Cell_PC5"
      ),
      width = 105
    ),

    caption = wrap_text(
      paste0(
        "Red = positive association; blue = negative association. ",
        "Color intensity represents nominal P-value evidence. ",
        "* nominal P < 0.05; ** BH-FDR < 0.05 within each clinical parameter."
      ),
      width = 125
    ),

    x = NULL,

    y = NULL
  ) +

  theme_publication_compact(
    base_size = 8.5,
    title_size = 11,
    subtitle_size = 8,
    caption_size = 7,
    axis_title_size = 8,
    axis_text_size = 7
  ) +

  theme(

    axis.text.x = element_text(
      angle = 42,
      hjust = 1,
      vjust = 1,
      size = 7.3,
      color = "black",
      lineheight = 0.95
    ),

    axis.text.y = element_text(
      size = 6.8,
      color = "black"
    ),

    legend.position = "right",

    legend.key.height = grid::unit(
      0.35,
      "cm"
    )
  )

ggsave(
  file.path(
    figure_dir,
    "Figure1_GeneAnnotated_DMP_Plt1e-4_Clinical_Association_Heatmap.png"
  ),
  p_heatmap,
  width = 14.5,
  height = 12.5,
  dpi = 600
)

ggsave(
  file.path(
    figure_dir,
    "Figure1_GeneAnnotated_DMP_Plt1e-4_Clinical_Association_Heatmap.pdf"
  ),
  p_heatmap,
  width = 14.5,
  height = 12.5
)

ggsave(
  file.path(
    figure_dir,
    "Figure1_GeneAnnotated_DMP_Plt1e-4_Clinical_Association_Heatmap.svg"
  ),
  p_heatmap,
  width = 14.5,
  height = 12.5
)

# 41. CONTINUOUS FOREST PLOT

linear_plot_dat <- results_plot[
  results_plot$Model ==
    "Linear regression" &
    !is.na(
      results_plot$estimate
    ),
  ,
  drop = FALSE
]

if (
  nrow(
    linear_plot_dat
  ) > 0
) {

  p_linear <- ggplot(
    linear_plot_dat,
    aes(
      x = estimate,
      y = CpG_Gene
    )
  ) +

    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey45"
    ) +

    geom_errorbarh(
      aes(
        xmin = conf.low,
        xmax = conf.high
      ),
      height = 0.12,
      color = "grey40"
    ) +

    geom_point(
      aes(
        color = Significance
      ),
      size = 2.6
    ) +

    facet_wrap(
      ~ Parameter_Label,
      scales = "free_x",
      ncol = 1
    ) +

    scale_color_manual(
      values = c(
        "Not significant" =
          "grey65",
        "Nominal P < 0.05" =
          "#E69F00",
        "FDR < 0.05" =
          "#D55E00"
      )
    ) +

    labs(

      title =
        "Continuous clinical outcomes",

      subtitle = wrap_text(
        paste0(
          "Adjusted CpG methylation regression coefficients with 95% confidence intervals; ",
          "adjusted for age, predicted sex, batch and Cell PCs"
        ),
        width = 95
      ),

      x =
        "Adjusted regression coefficient, beta (95% CI)",

      y =
        NULL,

      color =
        "Statistical evidence"
    ) +

    theme_classic(
      base_size = 11
    ) +

    theme(

      axis.text.y = element_text(
        size = 7.5,
        color = "black"
      ),

      axis.text.x = element_text(
        color = "black"
      ),

      strip.text = element_text(
        face = "bold",
        size = 11
      ),

      legend.position =
        "top"
    )

  ggsave(
    file.path(
      figure_dir,
      "Figure2_Continuous_Outcomes_Forest_Plot.png"
    ),
    p_linear,
    width = 10.5,
    height = 14.5,
    dpi = 600
  )

  ggsave(
    file.path(
      figure_dir,
      "Figure2_Continuous_Outcomes_Forest_Plot.pdf"
    ),
    p_linear,
    width = 10.5,
    height = 14.5
  )

  ggsave(
    file.path(
      figure_dir,
      "Figure2_Continuous_Outcomes_Forest_Plot.svg"
    ),
    p_linear,
    width = 10.5,
    height = 14.5
  )
}

# 42. BINARY FOREST PLOT

logistic_plot_dat <- results_plot[
  results_plot$Model ==
    "Logistic regression" &
    !is.na(
      results_plot$OR_per_1pct
    ) &
    !is.na(
      results_plot$CI_low_per_1pct
    ) &
    !is.na(
      results_plot$CI_high_per_1pct
    ),
  ,
  drop = FALSE
]

if (
  nrow(
    logistic_plot_dat
  ) > 0
) {

  p_logistic <- ggplot(
    logistic_plot_dat,
    aes(
      x = OR_per_1pct,
      y = CpG_Gene
    )
  ) +

    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      color = "grey45"
    ) +

    geom_errorbarh(
      aes(
        xmin = CI_low_per_1pct,
        xmax = CI_high_per_1pct
      ),
      height = 0.12,
      color = "grey40"
    ) +

    geom_point(
      aes(
        color = Significance
      ),
      size = 2.6
    ) +

    scale_x_log10() +

    facet_wrap(
      ~ Parameter_Label,
      scales = "free_x",
      ncol = 1
    ) +

    scale_color_manual(
      values = c(
        "Not significant" =
          "grey65",
        "Nominal P < 0.05" =
          "#0072B2",
        "FDR < 0.05" =
          "#D55E00"
      )
    ) +

    labs(

      title =
        "Binary clinical outcomes",

      subtitle = wrap_text(
        paste0(
          "Adjusted odds ratios per 1% increase in methylation; ",
          "adjusted for age, predicted sex, batch and Cell PCs"
        ),
        width = 95
      ),

      x =
        "Adjusted OR per 1% increase in methylation (95% CI)",

      y =
        NULL,

      color =
        "Statistical evidence"
    ) +

    theme_classic(
      base_size = 11
    ) +

    theme(

      axis.text.y = element_text(
        size = 7.5,
        color = "black"
      ),

      axis.text.x = element_text(
        color = "black"
      ),

      strip.text = element_text(
        face = "bold",
        size = 11
      ),

      legend.position =
        "top"
    )

  ggsave(
    file.path(
      figure_dir,
      "Figure3_Binary_Outcomes_OR_per_1pct_Forest_Plot.png"
    ),
    p_logistic,
    width = 10.5,
    height = 18.5,
    dpi = 600
  )

  ggsave(
    file.path(
      figure_dir,
      "Figure3_Binary_Outcomes_OR_per_1pct_Forest_Plot.pdf"
    ),
    p_logistic,
    width = 10.5,
    height = 18.5
  )

  ggsave(
    file.path(
      figure_dir,
      "Figure3_Binary_Outcomes_OR_per_1pct_Forest_Plot.svg"
    ),
    p_logistic,
    width = 10.5,
    height = 18.5
  )
}

# 43. INDIVIDUAL CONTINUOUS PLOTS — NOMINAL P < 0.05

continuous_sig <- results_final[
  results_final$Model ==
    "Linear regression" &
    !is.na(
      results_final$p.value
    ) &
    results_final$p.value < 0.05,
  ,
  drop = FALSE
]

if (
  nrow(
    continuous_sig
  ) > 0
) {

  for (
    i in seq_len(
      nrow(
        continuous_sig
      )
    )
  ) {

    cg <- continuous_sig$CpG[i]

    gene <- continuous_sig$Gene[i]

    outcome <- continuous_sig$Parameter[i]

    if (
      outcome %in%
      cp_only_outcomes
    ) {

      plot_dat <- dat[
        dat$Sample_Group ==
          "CP" &
          !is.na(
            dat[[cg]]
          ) &
          !is.na(
            dat[[outcome]]
          ),
        ,
        drop = FALSE
      ]

    } else {

      plot_dat <- dat[
        !is.na(
          dat[[cg]]
        ) &
          !is.na(
            dat[[outcome]]
          ),
        ,
        drop = FALSE
      ]
    }

    subtitle_text <- paste0(

      "Adjusted beta = ",

      formatC(
        continuous_sig$estimate[i],
        format = "f",
        digits = 3
      ),

      "; P = ",

      format.pval(
        continuous_sig$p.value[i],
        digits = 3
      ),

      "; FDR = ",

      format.pval(
        continuous_sig$FDR_within_parameter[i],
        digits = 3
      ),

      "; N = ",

      continuous_sig$N[i]
    )

    p <- ggplot(
      plot_dat,
      aes(
        x = .data[[outcome]],
        y = .data[[cg]]
      )
    ) +

      geom_point(
        size = 2.5,
        alpha = 0.75,
        color = "#0072B2"
      ) +

      geom_smooth(
        method = "lm",
        se = TRUE,
        linewidth = 0.85,
        color = "#D55E00",
        fill = "#F0E0D0"
      ) +

      labs(

        title = wrap_text(
          paste0(
            gene,
            " (",
            cg,
            ")"
          ),
          width = 55
        ),

        subtitle = wrap_text(
          subtitle_text,
          width = 85
        ),

        x = gsub(
          "\\n",
          " ",
          parameter_labels[[outcome]]
        ),

        y = paste0(
          "Normalized methylation beta value — ",
          cg
        )
      ) +

      theme_publication_compact(
        base_size = 8.5,
        title_size = 10.5,
        subtitle_size = 7.8,
        caption_size = 7,
        axis_title_size = 8,
        axis_text_size = 7
      )

    safe_gene <- gsub(
      "[^A-Za-z0-9]+",
      "_",
      gene
    )

    file_stub <- paste0(
      cg,
      "_",
      safe_gene,
      "_",
      outcome
    )

    ggsave(
      file.path(
        scatter_dir,
        paste0(
          file_stub,
          ".png"
        )
      ),
      p,
      width = 6.7,
      height = 5.8,
      dpi = 600
    )

    ggsave(
      file.path(
        scatter_dir,
        paste0(
          file_stub,
          ".pdf"
        )
      ),
      p,
      width = 6.7,
      height = 5.8
    )

    ggsave(
      file.path(
        scatter_dir,
        paste0(
          file_stub,
          ".svg"
        )
      ),
      p,
      width = 6.7,
      height = 5.8
    )
  }
}

# 44. INDIVIDUAL BINARY PLOTS — NOMINAL P < 0.05

binary_sig <- results_final[
  results_final$Model ==
    "Logistic regression" &
    !is.na(
      results_final$p.value
    ) &
    results_final$p.value < 0.05,
  ,
  drop = FALSE
]

if (
  nrow(
    binary_sig
  ) > 0
) {

  for (
    i in seq_len(
      nrow(
        binary_sig
      )
    )
  ) {

    cg <- binary_sig$CpG[i]

    gene <- binary_sig$Gene[i]

    outcome <- binary_sig$Parameter[i]

    if (
      outcome %in%
      cp_only_outcomes
    ) {

      plot_dat <- dat[
        dat$Sample_Group ==
          "CP" &
          !is.na(
            dat[[cg]]
          ) &
          !is.na(
            dat[[outcome]]
          ),
        ,
        drop = FALSE
      ]

    } else {

      plot_dat <- dat[
        !is.na(
          dat[[cg]]
        ) &
          !is.na(
            dat[[outcome]]
          ),
        ,
        drop = FALSE
      ]
    }

    subtitle_text <- paste0(

      "OR per 1% = ",

      formatC(
        binary_sig$OR_per_1pct[i],
        format = "f",
        digits = 3
      ),

      " (",

      formatC(
        binary_sig$CI_low_per_1pct[i],
        format = "f",
        digits = 3
      ),

      "–",

      formatC(
        binary_sig$CI_high_per_1pct[i],
        format = "f",
        digits = 3
      ),

      "); P = ",

      format.pval(
        binary_sig$p.value[i],
        digits = 3
      ),

      "; FDR = ",

      format.pval(
        binary_sig$FDR_within_parameter[i],
        digits = 3
      ),

      "; N = ",

      binary_sig$N[i]
    )

    p <- ggplot(
      plot_dat,
      aes(
        x = .data[[outcome]],
        y = .data[[cg]],
        fill = .data[[outcome]]
      )
    ) +

      geom_boxplot(
        width = 0.55,
        outlier.shape = NA,
        alpha = 0.70,
        linewidth = 0.6
      ) +

      geom_jitter(
        width = 0.12,
        size = 2,
        alpha = 0.70
      ) +

      scale_fill_manual(
        values = c(
          "#56B4E9",
          "#D55E00"
        )
      ) +

      labs(

        title = wrap_text(
          paste0(
            gene,
            " (",
            cg,
            ")"
          ),
          width = 55
        ),

        subtitle = wrap_text(
          subtitle_text,
          width = 85
        ),

        x =
          parameter_labels[[outcome]],

        y =
          "Normalized methylation beta value"
      ) +

      theme_publication_compact(
        base_size = 8.5,
        title_size = 10.5,
        subtitle_size = 7.8,
        caption_size = 7,
        axis_title_size = 8,
        axis_text_size = 7
      ) +

      theme(
        legend.position =
          "none"
      )

    safe_gene <- gsub(
      "[^A-Za-z0-9]+",
      "_",
      gene
    )

    file_stub <- paste0(
      cg,
      "_",
      safe_gene,
      "_",
      outcome
    )

    ggsave(
      file.path(
        boxplot_dir,
        paste0(
          file_stub,
          ".png"
        )
      ),
      p,
      width = 6.7,
      height = 5.8,
      dpi = 600
    )

    ggsave(
      file.path(
        boxplot_dir,
        paste0(
          file_stub,
          ".pdf"
        )
      ),
      p,
      width = 6.7,
      height = 5.8
    )

    ggsave(
      file.path(
        boxplot_dir,
        paste0(
          file_stub,
          ".svg"
        )
      ),
      p,
      width = 6.7,
      height = 5.8
    )
  }
}

# 45. BINARY COMPARISON LABELS

binary_comparison_text <- c(

  Sample_Group =
    "CP vs Normal",

  Predicted_Consanguinity_Clean =
    "Related vs Not related",

  Twin_Gestation =
    "Yes vs No",

  Preterm_Status =
    "Yes vs No",

  Low_Birth_Weight =
    "Yes vs No",

  NICU_Admission =
    "Yes vs No"
)

# 46. PUBLICATION PLOT FUNCTION

make_individual_plots <- function(
    result_subset,
    continuous_output_dir,
    binary_output_dir,
    significance_label
) {

  if (
    nrow(
      result_subset
    ) == 0
  ) {

    message(
      "No associations found for: ",
      significance_label
    )

    return(
      invisible(
        NULL
      )
    )
  }

  continuous_subset <- result_subset[
    result_subset$Model ==
      "Linear regression" &
      !is.na(
        result_subset$estimate
      ),
    ,
    drop = FALSE
  ]

  if (
    nrow(
      continuous_subset
    ) > 0
  ) {

    for (
      i in seq_len(
        nrow(
          continuous_subset
        )
      )
    ) {

      cg <- continuous_subset$CpG[i]

      gene <- continuous_subset$Gene[i]

      outcome <- continuous_subset$Parameter[i]

      model_plot_dat <- prepare_model_data(
        cpg = cg,
        outcome = outcome,
        data = dat
      )

      subtitle_text <- paste0(

        "Adjusted beta = ",

        formatC(
          continuous_subset$estimate[i],
          format = "f",
          digits = 3
        ),

        " (95% CI ",

        formatC(
          continuous_subset$conf.low[i],
          format = "f",
          digits = 3
        ),

        " to ",

        formatC(
          continuous_subset$conf.high[i],
          format = "f",
          digits = 3
        ),

        "); nominal P = ",

        format.pval(
          continuous_subset$p.value[i],
          digits = 3
        ),

        "; BH-FDR = ",

        format.pval(
          continuous_subset$FDR_within_parameter[i],
          digits = 3
        ),

        "; N = ",

        continuous_subset$N[i]
      )

      population_text <- ifelse(
        outcome %in%
          cp_only_outcomes,
        "CP participants only",
        "full cohort"
      )

      p_individual <- ggplot(
        model_plot_dat,
        aes(
          x = .data[[outcome]],
          y = .data[[cg]]
        )
      ) +

        geom_point(
          size = 2.5,
          alpha = 0.75,
          color = "#0072B2"
        ) +

        geom_smooth(
          method = "lm",
          se = TRUE,
          linewidth = 0.9,
          color = "#D55E00",
          fill = "#F0E0D0"
        ) +

        labs(

          title = wrap_text(
            paste0(
              gene,
              " (",
              cg,
              ") — ",
              gsub(
                "\n",
                " ",
                parameter_labels[[outcome]]
              )
            ),
            width = 62
          ),

          subtitle = wrap_text(
            subtitle_text,
            width = 92
          ),

          caption = wrap_text(
            paste0(
              significance_label,
              ". Analysis population: ",
              population_text,
              ". Model adjusted for age, predicted sex, batch and Cell_PC1–Cell_PC5."
            ),
            width = 105
          ),

          x = gsub(
            "\n",
            " ",
            parameter_labels[[outcome]]
          ),

          y = paste0(
            "Normalized methylation beta value — ",
            cg
          )
        ) +

        theme_publication_compact(
          base_size = 8.5,
          title_size = 10.5,
          subtitle_size = 7.8,
          caption_size = 7,
          axis_title_size = 8,
          axis_text_size = 7
        )

      safe_gene <- gsub(
        "[^A-Za-z0-9]+",
        "_",
        gene
      )

      file_stub <- paste0(
        cg,
        "_",
        safe_gene,
        "_",
        outcome
      )

      ggsave(
        file.path(
          continuous_output_dir,
          paste0(
            file_stub,
            ".png"
          )
        ),
        p_individual,
        width = 7.2,
        height = 6.1,
        dpi = 600
      )

      ggsave(
        file.path(
          continuous_output_dir,
          paste0(
            file_stub,
            ".pdf"
          )
        ),
        p_individual,
        width = 7.2,
        height = 6.1
      )

      ggsave(
        file.path(
          continuous_output_dir,
          paste0(
            file_stub,
            ".svg"
          )
        ),
        p_individual,
        width = 7.2,
        height = 6.1
      )
    }
  }

  binary_subset <- result_subset[
    result_subset$Model ==
      "Logistic regression" &
      !is.na(
        result_subset$OR_per_1pct
      ),
    ,
    drop = FALSE
  ]

  if (
    nrow(
      binary_subset
    ) > 0
  ) {

    for (
      i in seq_len(
        nrow(
          binary_subset
        )
      )
    ) {

      cg <- binary_subset$CpG[i]

      gene <- binary_subset$Gene[i]

      outcome <- binary_subset$Parameter[i]

      model_plot_dat <- prepare_model_data(
        cpg = cg,
        outcome = outcome,
        data = dat
      )

      subtitle_text <- paste0(

        "Adjusted OR per 1% methylation = ",

        formatC(
          binary_subset$OR_per_1pct[i],
          format = "f",
          digits = 3
        ),

        " (95% CI ",

        formatC(
          binary_subset$CI_low_per_1pct[i],
          format = "f",
          digits = 3
        ),

        " to ",

        formatC(
          binary_subset$CI_high_per_1pct[i],
          format = "f",
          digits = 3
        ),

        "); nominal P = ",

        format.pval(
          binary_subset$p.value[i],
          digits = 3
        ),

        "; BH-FDR = ",

        format.pval(
          binary_subset$FDR_within_parameter[i],
          digits = 3
        ),

        "; N = ",

        binary_subset$N[i]
      )

      comparison_text <-
        binary_comparison_text[[outcome]]

      population_text <- ifelse(
        outcome %in%
          cp_only_outcomes,
        "CP participants only",
        "full cohort"
      )

      p_individual <- ggplot(
        model_plot_dat,
        aes(
          x = .data[[outcome]],
          y = .data[[cg]],
          fill = .data[[outcome]]
        )
      ) +

        geom_boxplot(
          width = 0.55,
          outlier.shape = NA,
          alpha = 0.70,
          linewidth = 0.65
        ) +

        geom_jitter(
          width = 0.12,
          size = 2,
          alpha = 0.72
        ) +

        scale_fill_manual(
          values = c(
            "#56B4E9",
            "#D55E00"
          )
        ) +

        labs(

          title = wrap_text(
            paste0(
              gene,
              " (",
              cg,
              ") — ",
              gsub(
                "\n",
                " ",
                parameter_labels[[outcome]]
              )
            ),
            width = 62
          ),

          subtitle = wrap_text(
            subtitle_text,
            width = 92
          ),

          caption = wrap_text(
            paste0(
              significance_label,
              ". Logistic comparison: ",
              comparison_text,
              ". Analysis population: ",
              population_text,
              ". Model adjusted for age, predicted sex, batch and Cell_PC1–Cell_PC5."
            ),
            width = 105
          ),

          x = paste0(
            gsub(
              "\n",
              " ",
              parameter_labels[[outcome]]
            ),
            " [",
            comparison_text,
            "]"
          ),

          y = paste0(
            "Normalized methylation beta value — ",
            cg
          )
        ) +

        theme_publication_compact(
          base_size = 8.5,
          title_size = 10.5,
          subtitle_size = 7.8,
          caption_size = 7,
          axis_title_size = 8,
          axis_text_size = 7
        ) +

        theme(
          legend.position = "none"
        )

      safe_gene <- gsub(
        "[^A-Za-z0-9]+",
        "_",
        gene
      )

      file_stub <- paste0(
        cg,
        "_",
        safe_gene,
        "_",
        outcome
      )

      ggsave(
        file.path(
          binary_output_dir,
          paste0(
            file_stub,
            ".png"
          )
        ),
        p_individual,
        width = 7.2,
        height = 6.1,
        dpi = 600
      )

      ggsave(
        file.path(
          binary_output_dir,
          paste0(
            file_stub,
            ".pdf"
          )
        ),
        p_individual,
        width = 7.2,
        height = 6.1
      )

      ggsave(
        file.path(
          binary_output_dir,
          paste0(
            file_stub,
            ".svg"
          )
        ),
        p_individual,
        width = 7.2,
        height = 6.1
      )
    }
  }
}

# 47. PUBLICATION NOMINAL PLOTS

make_individual_plots(
  result_subset =
    nominal_results,

  continuous_output_dir =
    boss_nominal_continuous_dir,

  binary_output_dir =
    boss_nominal_binary_dir,

  significance_label =
    "Nominal P < 0.05"
)

# 48. PUBLICATION FDR PLOTS

make_individual_plots(
  result_subset =
    fdr_results,

  continuous_output_dir =
    boss_fdr_continuous_dir,

  binary_output_dir =
    boss_fdr_binary_dir,

  significance_label =
    "BH-FDR < 0.05"
)

# 49. HEATMAP DIAGNOSTIC

heatmap_diagnostic <- results_final %>%

  mutate(

    Heatmap_Value_Available = case_when(

      Model ==
        "Linear regression" &
        !is.na(p.value) &
        !is.na(estimate) ~
        TRUE,

      Model ==
        "Logistic regression" &
        !is.na(p.value) &
        !is.na(OR_per_1pct) ~
        TRUE,

      TRUE ~
        FALSE
    )
  )

write.csv(
  heatmap_diagnostic,
  file.path(
    table_dir,
    "Heatmap_Cell_Diagnostic.csv"
  ),
  row.names = FALSE
)

# 50. FINAL SUMMARY

cat(
  "\n============================================================\n"
)

cat(
  "FINAL CLINICAL ASSOCIATION ANALYSIS COMPLETE\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nDMP selection threshold: P < ",
  dmp_p_threshold,
  "\n",
  sep = ""
)

cat(
  "Gene-annotated significant CpGs:",
  length(cpgs),
  "\n"
)

cat(
  "Full-cohort outcomes:",
  length(full_cohort_outcomes),
  "\n"
)

cat(
  "CP-only outcomes:",
  length(cp_only_outcomes),
  "\n"
)

cat(
  "Covariates:",
  length(covariates),
  "\n"
)

cat(
  "Total planned tests:",
  nrow(analysis_grid),
  "\n"
)

cat(
  "Successful tests:",
  sum(
    results_final$Status ==
      "Success",
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Failed tests:",
  sum(
    results_final$Status ==
      "Failed",
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Nominal P < 0.05:",
  nrow(nominal_results),
  "\n"
)

cat(
  "Within-parameter BH-FDR < 0.05:",
  nrow(fdr_results),
  "\n"
)

cat(
  "\nOutput folder:\n",
  output_dir,
  "\n"
)

cat(
  "\nNO SVAs were used.\n"
)

cat(
  "\n============================================================\n"
)

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo_revision.txt"))
writeLines(as.character(Sys.time()), file.path(output_dir, "COMPLETE.txt"))
cat("\nResults saved in:\n", normalizePath(output_dir), "\n")

# Part 2: Genetic-group methylation comparisons and figures

# 0. CLEAN START

rm(list = ls())

gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

# 1. PACKAGES

required_packages <- c(
  "dplyr",
  "ggplot2",
  "emmeans"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (
  length(
    missing_packages
  ) > 0
) {

  install.packages(
    missing_packages
  )
}

library(dplyr)

library(ggplot2)

library(emmeans)

# 2. INPUT FILES

reportDir <- file.path("PATH_TO_PROJECT_DIRECTORY", "results", "EPICv2_results")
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
    stop("Beta input has no usable probe row names. The RnBSet must be read with row.names = TRUE.")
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
    stop(length(absent), " master probes are absent from beta input. Review the identifiers printed above; row-position matching is not used.")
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

dmp_file <- file.path(reportDir, "DMP_MASTER_Annotated_UniLIFE_CellPC_SVA_FamilyAdjusted.csv")

dmp_p_threshold <- 1e-4

if (
  !file.exists(
    beta_file
  )
) {

  stop(
    "Beta file not found:\n",
    beta_file
  )
}

if (
  !file.exists(
    pheno_file
  )
) {

  stop(
    "Phenotype file not found:\n",
    pheno_file
  )
}

if (
  !file.exists(
    dmp_file
  )
) {

  stop(
    "DMP file not found:\n",
    dmp_file
  )
}

# 3. OUTPUT

analysis_date <- as.character(Sys.Date())

output_dir <- file.path(reportDir, paste0(Sys.Date(), "_revision_Genetic_Group_Comparisons"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

figure_dir <- file.path(
  output_dir,
  "Figures"
)

table_dir <- file.path(
  output_dir,
  "Tables"
)

detail_dir <- file.path(
  output_dir,
  "Details"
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
  detail_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 4. READ DMP FILE

cat(
  "\n============================================================\n"
)

cat(
  "READING FINAL DMP FILE\n"
)

cat(
  "============================================================\n"
)

dmp <- read.csv(
  dmp_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"Probe_ID" %in% names(dmp) || anyNA(dmp$Probe_ID) || anyDuplicated(dmp$Probe_ID)) {
  stop("The revised DMP master must contain unique, nonmissing Probe_ID values.")
}
if (anyDuplicated(sub("_.*", "", dmp$Probe_ID))) {
  stop("Repeated canonical CpG IDs remain. Check upstream replicate handling; no lowest-P selection is performed here.")
}

required_dmp_columns <- c(
  "Probe_ID",
  "CpG_ID",
  "P.Value",
  "adj.P.Val",
  "UCSC_RefGene_Name"
)

missing_dmp_columns <- setdiff(
  required_dmp_columns,
  colnames(dmp)
)

if (
  length(
    missing_dmp_columns
  ) > 0
) {

  stop(
    "Missing DMP columns: ",
    paste(
      missing_dmp_columns,
      collapse = ", "
    )
  )
}

dmp$Gene <- trimws(
  as.character(
    dmp$UCSC_RefGene_Name
  )
)

dmp$Gene[
  is.na(dmp$Gene) |
    dmp$Gene %in% c(
      "",
      "NA",
      "N/A",
      ".",
      "-"
    )
] <- NA_character_

dmp$P.Value <- suppressWarnings(
  as.numeric(
    dmp$P.Value
  )
)

dmp$adj.P.Val <- suppressWarnings(
  as.numeric(
    dmp$adj.P.Val
  )
)

# 5. SELECT ALL UNIQUE GENE-ANNOTATED DMP CpGs WITH P < 1e-4

sig_dmp <- dmp %>%

  filter(
    !is.na(Gene),
    !is.na(CpG_ID),
    CpG_ID != "",
    is.finite(P.Value),
    P.Value < dmp_p_threshold
  ) %>%

  arrange(
    P.Value
  )

if (
  nrow(
    sig_dmp
  ) == 0
) {

  stop(
    "No gene-annotated CpGs found at DMP P.Value < 1e-4."
  )
}

cat(
  "\n============================================================\n"
)

cat(
  "SELECTED SIGNIFICANT GENE-ANNOTATED CpGs\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nThreshold:",
  dmp_p_threshold,
  "\n"
)

cat(
  "Number of CpGs:",
  nrow(sig_dmp),
  "\n"
)

print(
  sig_dmp[
    ,
    intersect(
      c(
        "Probe_ID",
        "CpG_ID",
        "Gene",
        "P.Value",
        "adj.P.Val",
        "DeltaBeta_Adjusted_CP_minus_Control"
      ),
      colnames(sig_dmp)
    ),
    drop = FALSE
  ],
  row.names = FALSE
)

write.csv(
  sig_dmp,
  file.path(
    table_dir,
    "GeneAnnotated_DMPs_Plt1e-4_Selected.csv"
  ),
  row.names = FALSE
)

cpg_annotation <- data.frame(

  Probe_ID =
    sig_dmp$Probe_ID,

  CpG =
    sig_dmp$CpG_ID,

  Gene =
    sig_dmp$Gene,

  DMP_P_Value =
    sig_dmp$P.Value,

  DMP_FDR =
    sig_dmp$adj.P.Val,

  stringsAsFactors = FALSE
)

# 6. READ NORMALIZED BETA MATRIX

cat(
  "\nReading normalized beta matrix...\n"
)

beta <- read_revision_beta(beta_file)

storage.mode(
  beta
) <- "double"

cat(
  "\nBeta dimensions:\n"
)

print(
  dim(
    beta
  )
)

cat(
  "\nMissing beta values:",
  sum(
    is.na(
      beta
    )
  ),
  "\n"
)

cat(
  "\nBeta range:\n"
)

print(
  range(
    beta,
    na.rm = TRUE
  )
)

if (
  anyNA(
    beta
  )
) {

  stop(
    "Beta matrix contains missing values."
  )
}

# 7. READ PHENOTYPE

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

cat(
  "\nBeta samples:",
  ncol(beta),
  "\n"
)

cat(
  "Phenotype samples:",
  nrow(pheno),
  "\n"
)

cat(
  "\nExact same sample order:\n"
)

print(
  identical(
    colnames(beta),
    pheno$Sample_Name
  )
)

if (
  !identical(
    colnames(beta),
    pheno$Sample_Name
  )
) {

  stop(
    "Beta matrix and phenotype sample order are not identical."
  )
}

# 8. CHECK EXACT EPICv2 Probe_IDs

missing_probe_ids <- setdiff(
  cpg_annotation$Probe_ID,
  rownames(beta)
)

if (
  length(
    missing_probe_ids
  ) > 0
) {

  cat(
    "\nMissing Probe_IDs:\n"
  )

  print(
    missing_probe_ids
  )

  stop(
    "Some selected DMP probes are missing from the beta matrix."
  )
}

cat(
  "\nPASS: all selected Probe_IDs found in beta matrix.\n"
)

# 9. EXTRACT SAMPLE-LEVEL NORMALIZED BETA VALUES

beta_sig <- t(
  beta[
    cpg_annotation$Probe_ID,
    ,
    drop = FALSE
  ]
)

beta_sig <- as.data.frame(
  beta_sig,
  check.names = FALSE
)

beta_sig$Sample_Name <- rownames(
  beta_sig
)

stopifnot(
  identical(
    beta_sig$Sample_Name,
    pheno$Sample_Name
  )
)

probe_to_cpg <- setNames(
  cpg_annotation$CpG,
  cpg_annotation$Probe_ID
)

original_probe_columns <- setdiff(
  colnames(beta_sig),
  "Sample_Name"
)

new_cpg_columns <- unname(
  probe_to_cpg[
    original_probe_columns
  ]
)

if (
  anyDuplicated(
    new_cpg_columns
  )
) {

  stop(
    "Duplicated CpG_IDs detected after Probe_ID conversion."
  )
}

colnames(beta_sig)[
  match(
    original_probe_columns,
    colnames(beta_sig)
  )
] <- new_cpg_columns

# 10. CREATE ANALYSIS DATA

dat <- cbind(
  pheno,
  beta_sig[
    ,
    cpg_annotation$CpG,
    drop = FALSE
  ]
)

write.csv(
  data.frame(
    Sample_Name =
      dat$Sample_Name,

    dat[
      ,
      cpg_annotation$CpG,
      drop = FALSE
    ],

    check.names = FALSE
  ),
  file.path(
    table_dir,
    "GeneAnnotated_DMPs_Plt1e-4_Normalized_Beta_Values_94_Samples.csv"
  ),
  row.names = FALSE
)

# 11. SAMPLE COLUMN

sample_col <- "Sample_Name"

clean_sample <- function(x) {

  gsub(
    "\\s+",
    "",
    trimws(
      as.character(
        x
      )
    )
  )
}

dat$Sample_for_Plot <- clean_sample(
  dat[[sample_col]]
)

# 12. GENETIC GROUPS

if (
  !"Updated Genetic Status" %in%
  names(
    dat
  )
) {

  stop(
    "'Updated Genetic Status' column not found."
  )
}

status <- toupper(
  trimws(
    as.character(
      dat[[
        "Updated Genetic Status"
      ]]
    )
  )
)

sample_group_clean <- toupper(
  trimws(
    as.character(
      dat$Sample_Group
    )
  )
)

dat$Genetic_Group <- NA_character_

dat$Genetic_Group[
  !is.na(
    sample_group_clean
  ) &
    sample_group_clean == "NORMAL"
] <- "Control"

dat$Genetic_Group[
  is.na(
    dat$Genetic_Group
  ) &
    !is.na(
      status
    ) &
    status %in% c(
      "BLANK",
      "BLANK(CNV)",
      "BLANK (CNV)"
    )
] <- "Blank"

dat$Genetic_Group[
  is.na(
    dat$Genetic_Group
  ) &
    !is.na(
      status
    ) &
    status == "VUS"
] <- "VUS"

dat$Genetic_Group[
  is.na(
    dat$Genetic_Group
  ) &
    !is.na(
      status
    ) &
    status %in% c(
      "P",
      "LP",
      "P/LP",
      "LP/P",
      "PATHOGENIC",
      "LIKELY PATHOGENIC",
      "PATHOGENIC/LIKELY PATHOGENIC",
      "LIKELY PATHOGENIC/PATHOGENIC"
    )
] <- "Solved"

if (
  any(
    is.na(
      dat$Genetic_Group
    )
  )
) {

  cat(
    "\n============================================================\n"
  )

  cat(
    "UNCLASSIFIED GENETIC STATUS VALUES\n"
  )

  cat(
    "============================================================\n"
  )

  unclassified_check <- unique(
    dat[
      is.na(
        dat$Genetic_Group
      ),
      c(
        "Sample_Name",
        "Sample_Group",
        "Updated Genetic Status"
      ),
      drop = FALSE
    ]
  )

  print(
    unclassified_check
  )

  write.csv(
    unclassified_check,
    file.path(
      table_dir,
      "UNCLASSIFIED_Genetic_Status_Check.csv"
    ),
    row.names = FALSE
  )

  stop(
    paste0(
      "Some samples were not classified into Control / Blank / VUS / Solved. ",
      "Check UNCLASSIFIED_Genetic_Status_Check.csv."
    )
  )
}

dat$Genetic_Group <- factor(
  dat$Genetic_Group,
  levels = c(
    "Control",
    "Blank",
    "VUS",
    "Solved"
  )
)

cat(
  "\n============================================================\n"
)

cat(
  "GENETIC GROUP COUNTS\n"
)

cat(
  "============================================================\n"
)

print(
  table(
    dat$Genetic_Group
  )
)

write.csv(
  dat[
    ,
    c(
      "Sample_Name",
      "Sample_Group",
      "Updated Genetic Status",
      "Genetic_Group"
    ),
    drop = FALSE
  ],
  file.path(
    table_dir,
    "Genetic_Group_Classification_Check.csv"
  ),
  row.names = FALSE
)

# 14. COVARIATES

covariates <- c(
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
  covariates,
  names(dat)
)

if (
  length(
    missing_covariates
  ) > 0
) {

  stop(
    "Missing covariates: ",
    paste(
      missing_covariates,
      collapse = ", "
    )
  )
}

dat$Age <- suppressWarnings(
  as.numeric(
    dat$Age
  )
)

dat$Sex_for_analysis <- factor(
  trimws(
    as.character(
      dat$Sex_for_analysis
    )
  )
)

dat$Batch <- factor(
  trimws(
    as.character(
      dat$Batch
    )
  )
)

for (
  x in paste0(
    "Cell_PC",
    1:5
  )
) {

  dat[[x]] <- suppressWarnings(
    as.numeric(
      dat[[x]]
    )
  )
}

cat(
  "\n============================================================\n"
)

cat(
  "COVARIATES USED\n"
)

cat(
  "============================================================\n"
)

print(
  covariates
)

cat(
  "\nNO SVAs are included.\n"
)

# 15. BOOTSTRAP FUNCTION

bootstrap_mean_ci <- function(
    x,
    nboot = 2000
) {

  x <- x[
    is.finite(
      x
    )
  ]

  n <- length(
    x
  )

  if (
    n == 0
  ) {

    return(
      data.frame(
        Mean = NA_real_,
        CI_Low = NA_real_,
        CI_High = NA_real_,
        N = 0
      )
    )
  }

  if (
    n == 1
  ) {

    return(
      data.frame(
        Mean = x,
        CI_Low = NA_real_,
        CI_High = NA_real_,
        N = 1
      )
    )
  }

  boot_means <- replicate(

    nboot,

    mean(
      sample(
        x,
        size = n,
        replace = TRUE
      )
    )
  )

  data.frame(

    Mean = mean(
      x
    ),

    CI_Low = as.numeric(
      quantile(
        boot_means,
        0.025
      )
    ),

    CI_High = as.numeric(
      quantile(
        boot_means,
        0.975
      )
    ),

    N = n
  )
}

# 16. P FORMAT

format_p <- function(p) {

  if (
    is.na(
      p
    )
  ) {

    return(
      "NA"
    )
  }

  if (
    p < 0.0001
  ) {

    return(
      format(
        p,
        scientific = TRUE,
        digits = 2
      )
    )
  }

  formatC(
    p,
    format = "f",
    digits = 4
  )
}

# 17. STAR FORMAT

p_to_star <- function(p) {

  if (
    is.na(
      p
    )
  ) {

    return(
      ""
    )
  }

  if (
    p < 0.001
  ) {

    return(
      "***"
    )
  }

  if (
    p < 0.01
  ) {

    return(
      "**"
    )
  }

  if (
    p < 0.05
  ) {

    return(
      "*"
    )
  }

  return(
    ""
  )
}

# 18. SIGNIFICANCE BRACKET FUNCTION

add_significance_brackets <- function(
    p,
    sig_pairs,
    y_max,
    y_range
) {

  if (
    nrow(
      sig_pairs
    ) == 0
  ) {

    return(
      p
    )
  }

  sig_pairs <- sig_pairs[
    order(
      sig_pairs$p.value
    ),
    ,
    drop = FALSE
  ]

  if (
    nrow(
      sig_pairs
    ) > 3
  ) {

    sig_pairs <- sig_pairs[
      1:3,
      ,
      drop = FALSE
    ]
  }

  group_position <- c(
    "Control" = 1,
    "Blank" = 2,
    "VUS" = 3,
    "Solved" = 4
  )

  base_y <- y_max +
    0.07 *
    y_range

  step_y <- 0.075 *
    y_range

  for (
    j in seq_len(
      nrow(
        sig_pairs
      )
    )
  ) {

    pieces <- strsplit(
      as.character(
        sig_pairs$contrast[j]
      ),
      " - ",
      fixed = TRUE
    )[[1]]

    if (
      length(
        pieces
      ) != 2
    ) {

      next
    }

    g1 <- pieces[1]

    g2 <- pieces[2]

    if (
      !g1 %in%
      names(
        group_position
      ) ||
      !g2 %in%
      names(
        group_position
      )
    ) {

      next
    }

    x1 <- unname(
      group_position[g1]
    )

    x2 <- unname(
      group_position[g2]
    )

    y <- base_y +
      (j - 1) *
      step_y

    tick <- 0.015 *
      y_range

    p <- p +

      annotate(
        "segment",
        x = x1,
        xend = x2,
        y = y,
        yend = y,
        linewidth = 0.42
      ) +

      annotate(
        "segment",
        x = x1,
        xend = x1,
        y = y,
        yend = y - tick,
        linewidth = 0.42
      ) +

      annotate(
        "segment",
        x = x2,
        xend = x2,
        y = y,
        yend = y - tick,
        linewidth = 0.42
      ) +

      annotate(
        "text",
        x = (
          x1 + x2
        ) / 2,
        y = y +
          0.017 *
          y_range,
        label = p_to_star(
          sig_pairs$p.value[j]
        ),
        size = 4,
        fontface = "bold"
      )
  }

  return(
    p
  )
}

# 19. MAIN FIGURE FUNCTION

make_publication_plot <- function(
    input_data,
    methylation_column,
    display_gene,
    display_cpg
) {

  plot_dat <- input_data

  if (
    !methylation_column %in%
    names(
      plot_dat
    )
  ) {

    stop(
      "Methylation column not found: ",
      methylation_column
    )
  }

  plot_dat$Methylation <- suppressWarnings(
    as.numeric(
      plot_dat[[
        methylation_column
      ]]
    )
  )

  needed <- unique(
    c(
      "Methylation",
      "Genetic_Group",
      covariates
    )
  )

  plot_dat <- plot_dat[
    complete.cases(
      plot_dat[
        ,
        needed,
        drop = FALSE
      ]
    ),
    ,
    drop = FALSE
  ]

  plot_dat <- droplevels(
    plot_dat
  )

  model_covariates <- covariates

  keep_covariates <- vapply(
    model_covariates,

    function(v) {

      x <- plot_dat[[v]]

      length(
        unique(
          na.omit(
            as.character(
              x
            )
          )
        )
      ) >= 2
    },

    logical(1)
  )

  model_covariates <- model_covariates[
    keep_covariates
  ]

  if (
    length(
      model_covariates
    ) > 0
  ) {

    cov_formula <- as.formula(
      paste(
        "Methylation ~",
        paste(
          model_covariates,
          collapse = " + "
        )
      )
    )

    cov_model <- lm(
      cov_formula,
      data = plot_dat
    )

    plot_dat$Adjusted_Methylation <- (
      residuals(
        cov_model
      ) +
        mean(
          plot_dat$Methylation,
          na.rm = TRUE
        )
    )

  } else {

    plot_dat$Adjusted_Methylation <-
      plot_dat$Methylation
  }

  kw <- kruskal.test(
    Adjusted_Methylation ~ Genetic_Group,
    data = plot_dat
  )

  kruskal_p <- kw$p.value

  if (
    length(
      model_covariates
    ) > 0
  ) {

    full_formula <- as.formula(
      paste(
        "Methylation ~ Genetic_Group +",
        paste(
          model_covariates,
          collapse = " + "
        )
      )
    )

  } else {

    full_formula <-
      Methylation ~ Genetic_Group
  }

  full_model <- lm(
    full_formula,
    data = plot_dat
  )

  emm <- emmeans::emmeans(
    full_model,
    specs = "Genetic_Group"
  )

  pairwise_obj <- emmeans::contrast(
    emm,
    method = "pairwise",
    adjust = "tukey"
  )

  pairwise_table <- as.data.frame(
    summary(
      pairwise_obj
    )
  )

  sig_pairs <- pairwise_table[
    !is.na(
      pairwise_table$p.value
    ) &
      pairwise_table$p.value <
      0.05,
    ,
    drop = FALSE
  ]

  control_values <- plot_dat$Adjusted_Methylation[
    plot_dat$Genetic_Group ==
      "Control"
  ]

  control_mean <- mean(
    control_values,
    na.rm = TRUE
  )

  group_names <- c(
    "Control",
    "Blank",
    "VUS",
    "Solved"
  )

  set.seed(
    12345
  )

  summary_list <- lapply(
    seq_along(
      group_names
    ),
    function(i) {

      g <- group_names[i]

      tmp <- bootstrap_mean_ci(
        plot_dat$Adjusted_Methylation[
          plot_dat$Genetic_Group ==
            g
        ],
        nboot = 2000
      )

      tmp$Genetic_Group <-
        g

      tmp$Group_X <-
        i

      tmp
    }
  )

  summary_dat <- bind_rows(
    summary_list
  )

  counts <- sapply(
    group_names,
    function(g) {

      sum(
        plot_dat$Genetic_Group ==
          g
      )
    }
  )

  x_labels <- paste0(
    group_names,
    "\n(n=",
    counts,
    ")"
  )

  plot_dat$Group_X <- as.numeric(
    plot_dat$Genetic_Group
  )

  set.seed(
    100
  )

  plot_dat$Jitter_X <- (
    plot_dat$Group_X +
      runif(
        nrow(
          plot_dat
        ),
        -0.075,
        0.075
      )
  )

  observed_min <- min(
    plot_dat$Adjusted_Methylation,
    na.rm = TRUE
  )

  observed_max <- max(
    plot_dat$Adjusted_Methylation,
    na.rm = TRUE
  )

  y_range <- observed_max -
    observed_min

  if (
    !is.finite(
      y_range
    ) ||
    y_range == 0
  ) {

    y_range <-
      0.01
  }

  extra_top <- ifelse(

    nrow(
      sig_pairs
    ) == 0,

    0.12,

    0.15 +
      min(
        nrow(
          sig_pairs
        ),
        3
      ) *
      0.08
  )

  y_upper <- observed_max +
    extra_top *
    y_range

  y_lower <- observed_min -
    0.04 *
    y_range

  footnote_text <- paste0(

    "Overall comparison across the 4 genetic groups: Kruskal-Wallis test. ",

    "Group means and 95% CIs are based on 2,000 bootstrap resamples of covariate-adjusted methylation.\n",

    "Pairwise brackets: adjusted linear model + emmeans contrasts with Tukey correction; ",

    "only P<0.05 comparisons are shown. ",

    "* P<0.05; ** P<0.01; *** P<0.001."

  )

  p <- ggplot() +

    geom_hline(
      yintercept =
        control_mean,
      linetype =
        "dashed",
      linewidth =
        0.40,
      color =
        "#A8C8D8"
    ) +

    geom_point(
      data =
        plot_dat,
      aes(
        x =
          Jitter_X,
        y =
          Adjusted_Methylation,
        color =
          Genetic_Group
      ),
      size =
        1.9,
      alpha =
        0.70
    ) +

    geom_errorbar(
      data =
        summary_dat,
      aes(
        x =
          Group_X,
        ymin =
          CI_Low,
        ymax =
          CI_High
      ),
      width =
        0.07,
      linewidth =
        0.55,
      color =
        "#444444"
    ) +

    geom_segment(
      data =
        summary_dat,
      aes(
        x =
          Group_X - 0.10,
        xend =
          Group_X + 0.10,
        y =
          Mean,
        yend =
          Mean
      ),
      linewidth =
        0.72,
      color =
        "#333333"
    ) +

  annotate(
    "text",
    x =
      0.72,
    y =
      y_upper -
      0.025 *
      y_range,
    label =
      paste0(
        "Kruskal-Wallis P = ",
        format_p(
          kruskal_p
        )
      ),
    hjust =
      0,
    vjust =
      1,
    size =
      3.2
  ) +

    scale_color_manual(
      values = c(
        "Control" =
          "#4F9FD1",
        "Blank" =
          "#E2B547",
        "VUS" =
          "#A98261",
        "Solved" =
          "#D95F76"
      ),
      drop =
        FALSE
    ) +

    scale_x_continuous(
      breaks = c(
        1,
        2,
        3,
        4
      ),
      labels =
        x_labels,
      limits = c(
        0.55,
        5.05
      ),
      expand = c(
        0,
        0
      )
    ) +

    scale_y_continuous(
      limits = c(
        y_lower,
        y_upper
      ),
      expand = c(
        0,
        0
      )
    ) +

    labs(

      title = paste0(
        display_gene,
        " methylation by genetic group"
      ),

      subtitle =
        "Mean ± bootstrap 95% CI",

      x =
        NULL,

      y = paste0(
        display_gene,
        " (",
        display_cpg,
        ") adjusted methylation (β)"
      ),

      caption =
        footnote_text
    ) +

    theme_classic(
      base_size =
        11
    ) +

    theme(

      plot.title =
        element_text(
          size =
            13.5,
          face =
            "bold",
          hjust =
            0.5
        ),

      plot.subtitle =
        element_text(
          size =
            9.3,
          hjust =
            0.5,
          margin =
            margin(
              b = 7
            )
        ),

      axis.title.y =
        element_text(
          size =
            10.5,
          face =
            "bold",
          margin =
            margin(
              r = 8
            )
        ),

      axis.text.x =
        element_text(
          size =
            10,
          color =
            "black",
          lineheight =
            0.95
        ),

      axis.text.y =
        element_text(
          size =
            9.3,
          color =
            "black"
        ),

      plot.caption =
        element_text(
          size =
            7.6,
          color =
            "#333333",
          hjust =
            0,
          lineheight =
            1.20,
          margin =
            margin(
              t = 12
            )
        ),

      legend.position =
        "none",

      plot.margin =
        margin(
          15,
          35,
          10,
          15
        )
    )

  p <- add_significance_brackets(
    p =
      p,
    sig_pairs =
      sig_pairs,
    y_max =
      observed_max,
    y_range =
      y_range
  )

  return(
    list(

      plot =
        p,

      pairwise =
        pairwise_table,

      kruskal_p =
        kruskal_p,

      summary =
        summary_dat,

      model_covariates =
        model_covariates
    )
  )
}

# 20. RUN ALL SIGNIFICANT GENE-ANNOTATED CpGs

overall_results_list <- list()

pairwise_results_list <- list()

summary_results_list <- list()

for (
  i in seq_len(
    nrow(
      cpg_annotation
    )
  )
) {

  cg <-
    cpg_annotation$CpG[i]

  gene <-
    cpg_annotation$Gene[i]

  if (
    !cg %in%
    names(
      dat
    )
  ) {

    warning(
      paste(
        "Missing CpG:",
        cg
      )
    )

    next
  }

  cat(
    "\nGenerating publication figure ",
    i,
    "/",
    nrow(cpg_annotation),
    ": ",
    gene,
    " (",
    cg,
    ")\n",
    sep = ""
  )

  res <- make_publication_plot(

    input_data =
      dat,

    methylation_column =
      cg,

    display_gene =
      gene,

    display_cpg =
      cg
  )

  safe_gene <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    gene
  )

  file_stub <- paste0(
    cg,
    "_",
    safe_gene,
    "_PUBLICATION"
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        file_stub,
        ".jpg"
      )
    ),
    res$plot,
    width =
      8.5,
    height =
      6.5,
    dpi =
      600,
    bg =
      "white"
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        file_stub,
        ".pdf"
      )
    ),
    res$plot,
    width =
      8.5,
    height =
      6.5,
    bg =
      "white"
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        file_stub,
        ".svg"
      )
    ),
    res$plot,
    width =
      8.5,
    height =
      6.5,
    bg =
      "white"
  )

  temp_pair <- res$pairwise

  temp_pair$Gene <-
    gene

  temp_pair$CpG <-
    cg

  temp_pair$Probe_ID <-
    cpg_annotation$Probe_ID[
      cpg_annotation$CpG ==
        cg
    ][1]

  pairwise_results_list[[
    length(
      pairwise_results_list
    ) + 1
  ]] <- temp_pair

  temp_summary <- res$summary

  temp_summary$Gene <-
    gene

  temp_summary$CpG <-
    cg

  temp_summary$Probe_ID <-
    cpg_annotation$Probe_ID[
      cpg_annotation$CpG ==
        cg
    ][1]

  summary_results_list[[
    length(
      summary_results_list
    ) + 1
  ]] <- temp_summary

  temp_overall <- data.frame(

    Gene =
      gene,

    CpG =
      cg,

    Probe_ID =
      cpg_annotation$Probe_ID[
        cpg_annotation$CpG ==
          cg
      ][1],

    DMP_P_Value =
      cpg_annotation$DMP_P_Value[
        cpg_annotation$CpG ==
          cg
      ][1],

    DMP_FDR =
      cpg_annotation$DMP_FDR[
        cpg_annotation$CpG ==
          cg
      ][1],

    Kruskal_Wallis_P =
      res$kruskal_p,

    Covariates_Used =
      paste(
        res$model_covariates,
        collapse = "; "
      ),

    stringsAsFactors =
      FALSE
  )

  overall_results_list[[
    length(
      overall_results_list
    ) + 1
  ]] <- temp_overall
}

# 21. COMBINE TABLES

if (
  length(
    overall_results_list
  ) == 0
) {

  stop(
    "No CpG analyses completed."
  )
}

overall_results <- bind_rows(
  overall_results_list
)

pairwise_results <- bind_rows(
  pairwise_results_list
)

group_summary_results <- bind_rows(
  summary_results_list
)

# 22. BH-FDR FOR KRUSKAL-WALLIS

overall_results$Kruskal_Wallis_BH_FDR <- p.adjust(
  overall_results$Kruskal_Wallis_P,
  method =
    "BH"
)

overall_results <- overall_results[
  order(
    overall_results$Kruskal_Wallis_P
  ),
  ,
  drop = FALSE
]

# 23. SAVE TABLES

write.csv(
  overall_results,
  file.path(
    table_dir,
    "GeneAnnotated_DMP_Plt1e-4_Kruskal_Wallis_Results.csv"
  ),
  row.names =
    FALSE
)

write.csv(
  pairwise_results,
  file.path(
    table_dir,
    "GeneAnnotated_DMP_Plt1e-4_Adjusted_Pairwise_Tukey.csv"
  ),
  row.names =
    FALSE
)

write.csv(
  group_summary_results,
  file.path(
    table_dir,
    "GeneAnnotated_DMP_Plt1e-4_Adjusted_Group_Means_Bootstrap_CI.csv"
  ),
  row.names =
    FALSE
)

significant_overall <- overall_results[
  !is.na(
    overall_results$Kruskal_Wallis_P
  ) &
    overall_results$Kruskal_Wallis_P <
    0.05,
  ,
  drop = FALSE
]

write.csv(
  significant_overall,
  file.path(
    table_dir,
    "Kruskal_Wallis_Nominal_P_lt_0.05.csv"
  ),
  row.names = FALSE
)

fdr_overall <- overall_results[
  !is.na(
    overall_results$Kruskal_Wallis_BH_FDR
  ) &
    overall_results$Kruskal_Wallis_BH_FDR <
    0.05,
  ,
  drop = FALSE
]

write.csv(
  fdr_overall,
  file.path(
    table_dir,
    "Kruskal_Wallis_BH_FDR_lt_0.05.csv"
  ),
  row.names = FALSE
)

# 24. WRITE DETAILS TEXT FILE

details_file <- file.path(
  detail_dir,
  "README_Figure_Statistics.txt"
)

details_text <- c(

  "FINAL PUBLICATION-STYLE GENETIC-GROUP METHYLATION FIGURES",
  "========================================================",
  "",

  "DATE",
  "----",
  as.character(Sys.Date()),
  "",

  "CpG SELECTION",
  "-------------",
  "All unique CpG sites with DMP P.Value < 1e-4 and a non-empty UCSC gene annotation were selected.",
  "Replicate probes were handled upstream; this script does not choose probes by P value.",
  "",

  "GROUPS",
  "------",
  "Control = Sample_Group Normal",
  "Blank = Blank + Blank(CNV)",
  "VUS = VUS",
  "Solved = P / LP / P/LP / LP/P / Pathogenic / Likely Pathogenic",
  "",

  "ADJUSTED METHYLATION",
  "--------------------",
  "Plotted methylation values are adjusted for:",
  paste(
    covariates,
    collapse = " + "
  ),
  "",
  "No surrogate variables are included.",
  "Covariate effects are removed with a linear model.",
  "The residual is added back to the overall CpG mean.",
  "Genetic_Group is not removed during this visualization adjustment.",
  "",

  "OVERALL P VALUE",
  "---------------",
  "The P value shown on each figure is from the Kruskal-Wallis test across the four genetic groups using covariate-adjusted methylation values.",
  "BH-FDR across all selected CpG Kruskal-Wallis tests is provided in the output table.",
  "",

  "PAIRWISE COMPARISONS",
  "--------------------",
  "Pairwise comparisons are based on:",
  "Methylation ~ Genetic_Group + Age + Sex_for_analysis + Batch + Cell_PC1 + Cell_PC2 + Cell_PC3 + Cell_PC4 + Cell_PC5",
  "",
  "Estimated marginal means are obtained using emmeans.",
  "Pairwise contrasts use Tukey correction.",
  "Only Tukey-adjusted P < 0.05 comparisons are shown as brackets.",
  "",

  "STAR NOTATION",
  "-------------",
  "*   P < 0.05",
  "**  P < 0.01",
  "*** P < 0.001",
  "",

  "BOOTSTRAP",
  "---------",
  "The short horizontal line represents the group mean.",
  "Whiskers represent bootstrap 95% confidence intervals based on 2,000 resamples.",
  "",

  "DASHED LINE",
  "-----------",
  "The dashed horizontal line represents the adjusted Control-group mean.",
  "",

  "OUTPUTS",
  "-------",
  paste0(
    "Figures: ",
    figure_dir
  ),
  paste0(
    "Tables: ",
    table_dir
  )
)

writeLines(
  details_text,
  con =
    details_file
)

# 25. DONE

cat(
  "\n============================================================\n"
)

cat(
  "PUBLICATION GENETIC-GROUP FIGURES COMPLETE\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nDMP threshold: P < ",
  dmp_p_threshold,
  "\n",
  sep = ""
)

cat(
  "Gene-annotated significant CpGs analysed:",
  nrow(
    overall_results
  ),
  "\n"
)

cat(
  "Nominal Kruskal-Wallis P < 0.05:",
  nrow(
    significant_overall
  ),
  "\n"
)

cat(
  "BH-FDR < 0.05:",
  nrow(
    fdr_overall
  ),
  "\n"
)

cat(
  "\nFigures:\n",
  figure_dir,
  "\n"
)

cat(
  "\nTables:\n",
  table_dir,
  "\n"
)

cat(
  "\nDetails:\n",
  details_file,
  "\n"
)

cat(
  "\nNO SVAs were used.\n"
)

cat(
  "\n============================================================\n"
)

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo_revision.txt"))
writeLines(as.character(Sys.time()), file.path(output_dir, "COMPLETE.txt"))
cat("\nResults saved in:\n", normalizePath(output_dir), "\n")

# Part 3: Continuous clinical associations and partial correlations (CP only)

# 0. CLEAN START

rm(list = ls())

gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

# 1. PACKAGES

library(dplyr)
library(broom)

# 2. INPUT PATHS

reportDir <- file.path("PATH_TO_PROJECT_DIRECTORY", "results", "EPICv2_results")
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
    stop("Beta input has no usable probe row names. The RnBSet must be read with row.names = TRUE.")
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
    stop(length(absent), " master probes are absent from beta input. Review the identifiers printed above; row-position matching is not used.")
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

dmp_file <- file.path(reportDir, "DMP_MASTER_Annotated_UniLIFE_CellPC_SVA_FamilyAdjusted.csv")

# 3. OUTPUT

output_dir <- file.path(reportDir, paste0(Sys.Date(), "_revision_Continuous_Associations_Partial_r"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 4. CHECK INPUT FILES

if (!file.exists(beta_file)) {
  stop("Beta file not found:\n", beta_file)
}

if (!file.exists(pheno_file)) {
  stop("Phenotype file not found:\n", pheno_file)
}

if (!file.exists(dmp_file)) {
  stop("DMP file not found:\n", dmp_file)
}

# 5. READ DMP FILE

dmp <- read.csv(
  dmp_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"Probe_ID" %in% names(dmp) || anyNA(dmp$Probe_ID) || anyDuplicated(dmp$Probe_ID)) {
  stop("The revised DMP master must contain unique, nonmissing Probe_ID values.")
}
if (anyDuplicated(sub("_.*", "", dmp$Probe_ID))) {
  stop("Repeated canonical CpG IDs remain. Check upstream replicate handling; no lowest-P selection is performed here.")
}

required_dmp <- c(
  "Probe_ID",
  "CpG_ID",
  "P.Value",
  "adj.P.Val",
  "UCSC_RefGene_Name"
)

missing_dmp <- setdiff(
  required_dmp,
  colnames(dmp)
)

if (length(missing_dmp) > 0) {

  stop(
    paste(
      "Missing DMP columns:",
      paste(
        missing_dmp,
        collapse = ", "
      )
    )
  )
}

# 6. CLEAN GENE ANNOTATION

dmp$Gene <- trimws(
  as.character(
    dmp$UCSC_RefGene_Name
  )
)

dmp$Gene[
  is.na(dmp$Gene) |
    dmp$Gene %in% c(
      "",
      "NA",
      "N/A",
      ".",
      "-"
    )
] <- NA_character_

dmp$P.Value <- suppressWarnings(
  as.numeric(
    dmp$P.Value
  )
)

dmp$adj.P.Val <- suppressWarnings(
  as.numeric(
    dmp$adj.P.Val
  )
)

# 7. SELECT ALL GENE-ANNOTATED DMPs WITH P < 1e-4

selected_dmp <- dmp %>%

  filter(
    !is.na(Gene),
    !is.na(CpG_ID),
    CpG_ID != "",
    is.finite(P.Value),
    P.Value < 1e-4
  ) %>%

  arrange(
    P.Value
  )

if (nrow(selected_dmp) == 0) {

  stop(
    "No gene-annotated DMPs found with P.Value < 1e-4."
  )
}

cat(
  "\nSelected CpGs:",
  nrow(selected_dmp),
  "\n"
)

write.csv(
  selected_dmp,
  file.path(
    output_dir,
    "Selected_GeneAnnotated_DMPs_Plt1e-4.csv"
  ),
  row.names = FALSE
)

# 8. READ BETA MATRIX

cat(
  "\nReading normalized beta matrix...\n"
)

beta <- read_revision_beta(beta_file)

storage.mode(beta) <- "double"

cat(
  "\nBeta dimensions:\n"
)

print(
  dim(beta)
)

cat(
  "\nMissing beta values:",
  sum(is.na(beta)),
  "\n"
)

if (anyNA(beta)) {

  stop(
    "Beta matrix contains missing values."
  )
}

# 9. READ PHENOTYPE

pheno <- read.csv(
  pheno_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c(
    "",
    "NA",
    "N/A",
    "na",
    "n/a"
  )
)

if (!"Predicted Sex" %in% names(pheno)) stop("Predicted Sex is missing from the extended phenotype file.")
sex_revision <- tolower(trimws(as.character(pheno[["Predicted Sex"]])))
if (anyNA(sex_revision) || any(!sex_revision %in% c("male", "female", "m", "f"))) {
  stop("Check missing/unrecognised Predicted Sex values before analysis.")
}
pheno$Sex_for_analysis <- ifelse(sex_revision %in% c("male", "m"), "Male", "Female")
if (anyNA(pheno$Sample_Name) || anyDuplicated(pheno$Sample_Name)) stop("Sample_Name must be complete and unique.")

# 10. SAMPLE ORDER CHECK

cat(
  "\nBeta samples:",
  ncol(beta),
  "\n"
)

cat(
  "Phenotype samples:",
  nrow(pheno),
  "\n"
)

cat(
  "Exact sample order:",
  identical(
    colnames(beta),
    pheno$Sample_Name
  ),
  "\n"
)

if (
  !identical(
    colnames(beta),
    pheno$Sample_Name
  )
) {

  stop(
    "Beta matrix and phenotype sample order do not match."
  )
}

# 11. CHECK Probe_IDs

missing_probes <- setdiff(
  selected_dmp$Probe_ID,
  rownames(beta)
)

if (length(missing_probes) > 0) {

  print(
    missing_probes
  )

  stop(
    "Some selected Probe_IDs are missing from beta matrix."
  )
}

# 12. EXTRACT BETAS

beta_selected <- t(
  beta[
    selected_dmp$Probe_ID,
    ,
    drop = FALSE
  ]
)

beta_selected <- as.data.frame(
  beta_selected,
  check.names = FALSE
)

probe_to_cpg <- setNames(
  selected_dmp$CpG_ID,
  selected_dmp$Probe_ID
)

old_beta_names <- colnames(
  beta_selected
)

new_beta_names <- unname(
  probe_to_cpg[
    old_beta_names
  ]
)

if (anyDuplicated(new_beta_names)) {

  stop(
    "Duplicated canonical CpG_ID detected."
  )
}

colnames(
  beta_selected
) <- new_beta_names

# 13. COMBINE PHENO + BETAS

dat <- cbind(
  pheno,
  beta_selected
)

cpgs <- selected_dmp$CpG_ID

# 14. CLEAN TEXT

clean_text <- function(x) {

  x <- trimws(
    as.character(x)
  )

  x[
    x %in% c(
      "",
      "NA",
      "N/A",
      "na",
      "n/a"
    )
  ] <- NA_character_

  x
}

# 15. SAMPLE GROUP

dat$Sample_Group <- clean_text(
  dat$Sample_Group
)

dat$Sample_Group <- factor(
  dat$Sample_Group,
  levels = c(
    "Normal",
    "CP"
  )
)

# 16. GMFCS

gmfcs_raw <- toupper(
  clean_text(
    dat$GMFCS
  )
)

dat$GMFCS_numeric <- ifelse(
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
          suppressWarnings(
            as.numeric(
              gmfcs_raw
            )
          )
        )
      )
    )
  )
)

# 17. GESTATIONAL AGE

term_raw <- clean_text(
  dat[[
    "Term (weeks)"
  ]]
)

extract_weeks <- function(x) {

  x <- as.character(x)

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

dat$Gestational_Weeks <- extract_weeks(
  term_raw
)

full_term_text <- tolower(
  term_raw
) %in% c(
  "full term",
  "full-term",
  "fullterm",
  "term"
)

# 18. BIRTH WEIGHT

dat$Birth_Weight_g <- suppressWarnings(
  as.numeric(
    gsub(
      "[^0-9.]",
      "",
      as.character(
        dat[[
          "Birth weight (grams)"
        ]]
      )
    )
  )
)

# 19. FORMAT COVARIATES

dat$Age <- suppressWarnings(
  as.numeric(
    as.character(
      dat$Age
    )
  )
)

dat$Sex_for_analysis <- clean_text(
  dat$Sex_for_analysis
)

dat$Sex_for_analysis <- factor(
  dat$Sex_for_analysis,
  levels = c(
    "Female",
    "Male"
  )
)

dat$Batch <- clean_text(
  dat$Batch
)

dat$Batch <- factor(
  dat$Batch
)

cell_pc_names <- paste0(
  "Cell_PC",
  1:5
)

for (v in cell_pc_names) {

  dat[[v]] <- suppressWarnings(
    as.numeric(
      as.character(
        dat[[v]]
      )
    )
  )
}

# 20. COVARIATES

covariates <- c(
  "Age",
  "Sex_for_analysis",
  "Batch",
  "Cell_PC1",
  "Cell_PC2",
  "Cell_PC3",
  "Cell_PC4",
  "Cell_PC5"
)

# 21. CONTINUOUS OUTCOMES

continuous_outcomes <- c(
  "GMFCS_numeric",
  "Gestational_Weeks",
  "Birth_Weight_g"
)

# 22. MAKE CpGs NUMERIC

for (cg in cpgs) {

  dat[[cg]] <- suppressWarnings(
    as.numeric(
      as.character(
        dat[[cg]]
      )
    )
  )
}

# 23. PREPARE MODEL DATA

prepare_model_data <- function(
    cpg,
    outcome,
    data
) {

  model_data <- data[
    !is.na(
      data$Sample_Group
    ) &
      data$Sample_Group == "CP",
    ,
    drop = FALSE
  ]

  vars_needed <- unique(
    c(
      outcome,
      cpg,
      covariates
    )
  )

  model_data <- model_data[
    ,
    vars_needed,
    drop = FALSE
  ]

  model_data <- model_data[
    complete.cases(
      model_data
    ),
    ,
    drop = FALSE
  ]

  model_data <- droplevels(
    model_data
  )

  model_data
}

# 24. RUN CONTINUOUS MODEL

run_adjusted_model <- function(
    cpg,
    outcome,
    data
) {

  model_data <- prepare_model_data(
    cpg = cpg,
    outcome = outcome,
    data = data
  )

  N <- nrow(
    model_data
  )

  if (N < 10) {

    stop(
      paste0(
        "Too few complete samples: N = ",
        N
      )
    )
  }

  if (
    length(
      unique(
        model_data[[cpg]]
      )
    ) < 2
  ) {

    stop(
      "CpG has no variation."
    )
  }

  if (
    length(
      unique(
        model_data[[outcome]]
      )
    ) < 2
  ) {

    stop(
      "Outcome has no variation."
    )
  }

  model_covariates <- covariates

  keep_covariates <- vapply(

    model_covariates,

    function(v) {

      x <- model_data[[v]]

      if (is.factor(x)) {

        return(
          nlevels(
            droplevels(x)
          ) >= 2
        )

      } else {

        return(
          length(
            unique(x)
          ) >= 2
        )
      }
    },

    logical(1)
  )

  model_covariates <- model_covariates[
    keep_covariates
  ]

  rhs <- paste(
    c(
      cpg,
      model_covariates
    ),
    collapse = " + "
  )

  model_formula <- as.formula(
    paste(
      outcome,
      "~",
      rhs
    )
  )

  model <- lm(
    model_formula,
    data = model_data
  )

  tidy_result <- broom::tidy(
    model,
    conf.int = TRUE
  )

  result <- tidy_result[
    tidy_result$term == cpg,
    ,
    drop = FALSE
  ]

  if (nrow(result) == 0) {

    stop(
      "CpG coefficient could not be estimated."
    )
  }

  result$Model <- "Linear regression"

  result$Effect_Type <- "Beta coefficient"

  result$Log_OR <- NA_real_

  residual_df <- df.residual(
    model
  )

  result$Partial_r <- (
    result$statistic /
      sqrt(
        result$statistic^2 +
          residual_df
      )
  )

  result$CpG <- cpg

  result$Parameter <- outcome

  result$N <- nobs(
    model
  )

  result$Population <- "CP only"

  result$Covariates_Used <- paste(
    model_covariates,
    collapse = "; "
  )

  result
}

# 25. RUN ALL MODELS

analysis_grid <- expand.grid(
  CpG = cpgs,
  Parameter = continuous_outcomes,
  stringsAsFactors = FALSE
)

cat(
  "\nSelected CpGs:",
  length(cpgs),
  "\n"
)

cat(
  "Continuous outcomes:",
  length(continuous_outcomes),
  "\n"
)

cat(
  "Total tests:",
  nrow(analysis_grid),
  "\n"
)

result_list <- vector(
  "list",
  nrow(
    analysis_grid
  )
)

for (
  i in seq_len(
    nrow(
      analysis_grid
    )
  )
) {

  cg <- analysis_grid$CpG[i]

  outcome <- analysis_grid$Parameter[i]

  cat(
    "\n[",
    i,
    "/",
    nrow(analysis_grid),
    "] ",
    cg,
    " × ",
    outcome,
    "\n",
    sep = ""
  )

  result_list[[i]] <- tryCatch(

    {

      tmp <- run_adjusted_model(
        cpg = cg,
        outcome = outcome,
        data = dat
      )

      tmp$Status <- "Success"

      tmp$Error_Message <- NA_character_

      tmp
    },

    error = function(e) {

      message(
        "FAILED: ",
        conditionMessage(e)
      )

      data.frame(

        term =
          cg,

        estimate =
          NA_real_,

        std.error =
          NA_real_,

        statistic =
          NA_real_,

        p.value =
          NA_real_,

        conf.low =
          NA_real_,

        conf.high =
          NA_real_,

        Log_OR =
          NA_real_,

        Partial_r =
          NA_real_,

        Model =
          "Linear regression",

        Effect_Type =
          "Beta coefficient",

        CpG =
          cg,

        Parameter =
          outcome,

        N =
          NA_integer_,

        Population =
          "CP only",

        Covariates_Used =
          NA_character_,

        Status =
          "Failed",

        Error_Message =
          conditionMessage(e),

        stringsAsFactors =
          FALSE
      )
    }
  )
}

# 26. COMBINE

results <- bind_rows(
  result_list
)

numeric_result_columns <- intersect(
  c(
    "estimate",
    "std.error",
    "statistic",
    "p.value",
    "conf.low",
    "conf.high",
    "Log_OR",
    "Partial_r"
  ),
  colnames(results)
)

for (v in numeric_result_columns) {

  results[[v]] <- suppressWarnings(
    as.numeric(
      results[[v]]
    )
  )
}

# 27. ADD DMP INFORMATION

cpg_annotation <- selected_dmp %>%

  transmute(

    CpG = CpG_ID,

    Probe_ID = Probe_ID,

    Gene = Gene,

    DMP_P_Value = P.Value,

    DMP_FDR = adj.P.Val
  )

results <- left_join(
  results,
  cpg_annotation,
  by = "CpG"
)

# 28. GLOBAL BH-FDR

results$FDR_global <- p.adjust(
  results$p.value,
  method = "BH"
)

# 29. WITHIN-PARAMETER BH-FDR

results <- results %>%

  group_by(
    Parameter
  ) %>%

  mutate(

    FDR_within_parameter = p.adjust(
      p.value,
      method = "BH"
    )

  ) %>%

  ungroup()

# 30. OR COLUMNS

results$OR_per_1pct <- NA_real_

results$CI_low_per_1pct <- NA_real_

results$CI_high_per_1pct <- NA_real_

# 31. DIRECTION

results$Direction <- NA_character_

results$Direction[
  !is.na(
    results$estimate
  ) &
    results$estimate > 0
] <- "Positive"

results$Direction[
  !is.na(
    results$estimate
  ) &
    results$estimate < 0
] <- "Negative"

# 32. SIGNIFICANCE

results$Significance <- "Not significant"

results$Significance[
  !is.na(
    results$p.value
  ) &
    results$p.value < 0.05
] <- "Nominal P < 0.05"

results$Significance[
  !is.na(
    results$FDR_within_parameter
  ) &
    results$FDR_within_parameter < 0.05
] <- "FDR < 0.05"

# 33. FINAL TABLE

results_final <- results %>%

  select(

    CpG,

    Probe_ID,

    Gene,

    DMP_P_Value,

    DMP_FDR,

    Parameter,

    Population,

    Model,

    Effect_Type,

    N,

    estimate,

    Partial_r,

    Log_OR,

    OR_per_1pct,

    CI_low_per_1pct,

    CI_high_per_1pct,

    Direction,

    std.error,

    statistic,

    p.value,

    FDR_within_parameter,

    FDR_global,

    conf.low,

    conf.high,

    Covariates_Used,

    Significance,

    Status,

    Error_Message
  ) %>%

  arrange(
    FDR_within_parameter,
    p.value
  )

# 34. SAVE COMPLETE TABLE

write.csv(
  results_final,
  file.path(
    output_dir,
    "ALL_Continuous_Associations_SameOldColumns_With_Partial_r.csv"
  ),
  row.names = FALSE
)

# 35. NOMINAL RESULTS

nominal_results <- results_final[
  !is.na(
    results_final$p.value
  ) &
    results_final$p.value < 0.05,
  ,
  drop = FALSE
]

write.csv(
  nominal_results,
  file.path(
    output_dir,
    "Continuous_Nominal_P_lt_0.05_SameOldColumns_With_Partial_r.csv"
  ),
  row.names = FALSE
)

# 36. FDR RESULTS

fdr_results <- results_final[
  !is.na(
    results_final$FDR_within_parameter
  ) &
    results_final$FDR_within_parameter < 0.05,
  ,
  drop = FALSE
]

write.csv(
  fdr_results,
  file.path(
    output_dir,
    "Continuous_FDR_lt_0.05_SameOldColumns_With_Partial_r.csv"
  ),
  row.names = FALSE
)

# 37. FAILED MODELS

failed_results <- results_final[
  results_final$Status == "Failed",
  ,
  drop = FALSE
]

write.csv(
  failed_results,
  file.path(
    output_dir,
    "Failed_Continuous_Association_Models.csv"
  ),
  row.names = FALSE
)

# 38. DISPLAY COLUMN NAMES

cat(
  "\n============================================================\n"
)

cat(
  "FINAL COLUMN NAMES\n"
)

cat(
  "============================================================\n"
)

print(
  colnames(
    results_final
  )
)

# 39. DISPLAY MAIN RESULTS

cat(
  "\n============================================================\n"
)

cat(
  "FIRST RESULTS\n"
)

cat(
  "============================================================\n"
)

print(
  head(
    results_final,
    20
  ),
  row.names = FALSE
)

# 40. CHECK PARTIAL r DIRECTION

valid_rows <- (
  !is.na(
    results_final$estimate
  ) &
    !is.na(
      results_final$Partial_r
    )
)

direction_agreement <- (
  sign(
    results_final$estimate[
      valid_rows
    ]
  ) ==
    sign(
      results_final$Partial_r[
        valid_rows
      ]
    )
)

cat(
  "\nDirection agreement between estimate and Partial_r:\n"
)

print(
  table(
    direction_agreement,
    useNA = "ifany"
  )
)

# 41. FINAL SUMMARY

cat(
  "\n============================================================\n"
)

cat(
  "ANALYSIS COMPLETE\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nCpGs:",
  length(cpgs),
  "\n"
)

cat(
  "Continuous outcomes:",
  length(continuous_outcomes),
  "\n"
)

cat(
  "Total tests:",
  nrow(analysis_grid),
  "\n"
)

cat(
  "Successful:",
  sum(
    results_final$Status == "Success",
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Failed:",
  sum(
    results_final$Status == "Failed",
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Nominal P < 0.05:",
  nrow(nominal_results),
  "\n"
)

cat(
  "FDR < 0.05:",
  nrow(fdr_results),
  "\n"
)

cat(
  "\nOutput folder:\n",
  output_dir,
  "\n"
)

cat(
  "\nONLY NEW COLUMN = Partial_r\n"
)

cat(
  "All other result columns retained from old association analysis.\n"
)

cat(
  "\n============================================================\n"
)

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo_revision.txt"))
writeLines(as.character(Sys.time()), file.path(output_dir, "COMPLETE.txt"))
cat("\nResults saved in:\n", normalizePath(output_dir), "\n")
