# Clinical/perinatal factors versus methylation PC1–PC10
# Uses the saved filtered, normalised, imputed RnBSet.

library(RnBeads)
library(RnBeads.hg38)

# 1. Input and output folders

reportDir <- file.path("PATH_TO_PROJECT_DIRECTORY", "results", "EPICv2_results")

stopifnot(dir.exists(reportDir))

rnbset_dir <- file.path(reportDir, "CP_import_KNN_imputed")

if (!file.exists(file.path(rnbset_dir, "rnb.set.RData"))) {

  zip_file <- file.path(reportDir, "CP_import_KNN_imputed.zip")
  extract_dir <- file.path(reportDir, "CP_import_KNN_imputed_extracted")

  saved_files <- if (dir.exists(extract_dir)) {
    list.files(
      extract_dir,
      pattern = "^rnb\\.set\\.RData$",
      recursive = TRUE,
      full.names = TRUE
    )
  } else {
    character(0)
  }

  if (!length(saved_files)) {

    if (!file.exists(zip_file)) {
      stop("Cannot find the saved RnBSet folder or ZIP in: ", reportDir)
    }

    dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
    unzip(zip_file, exdir = extract_dir)

    saved_files <- list.files(
      extract_dir,
      pattern = "^rnb\\.set\\.RData$",
      recursive = TRUE,
      full.names = TRUE
    )
  }

  if (length(saved_files) != 1L) {
    stop("Expected one rnb.set.RData file. Found: ",
         length(saved_files), ". Check the extracted folders.")
  }

  rnbset_dir <- dirname(saved_files)
}

out_dir <- file.path(
  reportDir,
  paste0(Sys.Date(), "_revision_PCA_all_clinical_factors")
)

if (dir.exists(out_dir)) {
  out_dir <- file.path(
    out_dir,
    paste0("rerun_", format(Sys.time(), "%H%M%S"))
  )
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("RnBSet folder:\n", rnbset_dir, "\n")
cat("Output folder:\n", out_dir, "\n")

# 2. Load data

rnbs <- load.rnb.set(rnbset_dir)

beta <- meth(rnbs, row.names = TRUE)
pheno <- as.data.frame(pheno(rnbs))

numeric_vars <- c(
  "Term (weeks)",
  "Birth weight (grams)",
  "NICU- Duration (days)"
)

categorical_vars <- c(
  "Predicted Consanguinity",
  "CP-Twin gestiation",
  "Admitted in NICU",
  "CP Type",
  "GMFCS"
)

all_vars <- c(numeric_vars, categorical_vars)

required <- c("Sample_Name", "Sample_Group", all_vars)

if (!all(required %in% names(pheno))) {
  stop(
    "Missing phenotype columns: ",
    paste(setdiff(required, names(pheno)), collapse = ", ")
  )
}

# Both objects are retrieved from the same RnBSet in sample order.
stopifnot(ncol(beta) == nrow(pheno))

sample_ids <- as.character(pheno$Sample_Name)

if (anyNA(sample_ids) ||
    any(!nzchar(trimws(sample_ids))) ||
    anyDuplicated(sample_ids)) {
  stop("Missing or duplicated Sample_Name values.")
}

group <- trimws(as.character(pheno$Sample_Group))

if (anyNA(group) || any(!group %in% c("CP", "Normal"))) {
  stop("Unexpected Sample_Group values; expected CP and Normal.")
}

is_case <- group == "CP"
is_ctrl <- group == "Normal"

cat("\nSamples:", ncol(beta), "\n")
cat("CpGs:", nrow(beta), "\n")
print(table(group))

# 3. Clean clinical values and check numeric entries

clean_text <- function(x) {

  x <- trimws(as.character(x))

  missing <- is.na(x) |
    tolower(x) %in% c("", "na", "n/a", "null", "unknown", "not known")

  x[missing] <- NA_character_
  x
}

# Keep the recorded entries unchanged for reference.
write.csv(
  pheno[, c("Sample_Name", "Sample_Group", all_vars), drop = FALSE],
  file.path(out_dir, "00_Original_clinical_values.csv"),
  row.names = FALSE
)

# Convert explicit units only. Do not infer a number from an imprecise entry.
parse_clinical_numeric <- function(x, variable) {

  raw <- clean_text(x)
  text <- tolower(raw)
  text <- gsub(",", "", text, fixed = TRUE)
  text <- gsub("[[:space:]]+", " ", text)

  value <- rep(NA_real_, length(text))
  note <- rep("Missing in source", length(text))
  recognised <- is.na(text)
  number_pattern <- "^[0-9]+([.][0-9]+)?$"

  plain <- !is.na(text) & grepl(number_pattern, text)
  value[plain] <- suppressWarnings(as.numeric(text[plain]))
  note[plain] <- "Numeric value retained in the column's stated units"
  recognised[plain] <- TRUE

  if (variable == "Term (weeks)") {
    weeks <- !is.na(text) &
      grepl("^[0-9]+([.][0-9]+)?[ ]*(w|wk|wks|week|weeks)$", text)
    value[weeks] <- as.numeric(sub("[ ]*(w|wk|wks|week|weeks)$", "", text[weeks]))
    note[weeks] <- "Explicit week suffix removed"
    recognised[weeks] <- TRUE

    full_term <- !is.na(text) &
      text %in% c("full term", "full-term", "fullterm", "term")
    note[full_term] <- "Full term recorded; exact weeks unavailable, retained as NA"
    recognised[full_term] <- TRUE
  }

  if (variable == "Birth weight (grams)") {
    grams <- !is.na(text) &
      grepl("^[0-9]+([.][0-9]+)?[ ]*(g|gm|gms|gram|grams)$", text)
    value[grams] <- as.numeric(sub("[ ]*(g|gm|gms|gram|grams)$", "", text[grams]))
    note[grams] <- "Explicit gram suffix removed"
    recognised[grams] <- TRUE
  }

  if (variable == "NICU- Duration (days)") {
    days <- !is.na(text) &
      grepl("^[0-9]+([.][0-9]+)?[ ]*(d|day|days)$", text)
    value[days] <- as.numeric(sub("[ ]*(d|day|days)$", "", text[days]))
    note[days] <- "Explicit day suffix removed"
    recognised[days] <- TRUE

    hours <- !is.na(text) &
      grepl("^[0-9]+([.][0-9]+)?[ ]*(h|hr|hrs|hour|hours)$", text)
    value[hours] <- as.numeric(sub("[ ]*(h|hr|hrs|hour|hours)$", "", text[hours])) / 24
    note[hours] <- "Hours divided by 24 to obtain days"
    recognised[hours] <- TRUE

    few_days <- !is.na(text) & text %in% c("few days", "a few days")
    note[few_days] <- "Exact duration unavailable, retained as NA"
    recognised[few_days] <- TRUE
  }

  invalid <- !recognised | (!is.na(value) & !is.finite(value))
  note[invalid] <- "Unexpected numeric entry: review required"

  list(value = value, note = note, invalid = invalid)
}

clinical <- pheno[, all_vars, drop = FALSE]
conversion_audit <- list()
review_audit <- list()

for (v in all_vars) {

  x <- clean_text(clinical[[v]])

  if (v %in% numeric_vars) {

    parsed <- parse_clinical_numeric(x, v)
    clinical[[v]] <- parsed$value

    conversion_audit[[length(conversion_audit) + 1L]] <- data.frame(
      Sample_Name = sample_ids,
      Variable = v,
      Recorded_value = as.character(pheno[[v]]),
      Numeric_value = parsed$value,
      Conversion_note = parsed$note,
      stringsAsFactors = FALSE
    )

    if (any(parsed$invalid)) {
      bad <- parsed$invalid
      review_audit[[length(review_audit) + 1L]] <- data.frame(
        Sample_Name = sample_ids[bad],
        Variable = v,
        Recorded_value = x[bad],
        stringsAsFactors = FALSE
      )
    }

  } else {

    clinical[[v]] <- tolower(x)
  }
}

write.csv(
  do.call(rbind, conversion_audit),
  file.path(out_dir, "Numeric_conversion_audit.csv"),
  row.names = FALSE
)

if (length(review_audit)) {

  write.csv(
    do.call(rbind, review_audit),
    file.path(out_dir, "Numeric_values_needing_review.csv"),
    row.names = FALSE
  )

  stop(
    "Some numeric fields contain unexpected values. ",
    "Review Numeric_values_needing_review.csv before continuing."
  )
}

# Preserve term status descriptively; this does not add another statistical test.
term_recorded <- tolower(clean_text(pheno[["Term (weeks)"]]))
clinical$Recorded_full_term <- ifelse(
  is.na(term_recorded),
  NA_character_,
  ifelse(term_recorded %in% c("full term", "full-term", "fullterm", "term"),
         "Full term; exact weeks not recorded", NA_character_)
)

# 4. Calculate methylation PCs using all retained CpGs
# Centre each CpG across samples; no unit-variance scaling.
# Calculate in chunks to reduce memory use.

cat("\nCalculating methylation PCs...\n")

n_samples <- ncol(beta)
sample_matrix <- matrix(0, n_samples, n_samples)
chunk_size <- 10000L

for (first in seq.int(1L, nrow(beta), by = chunk_size)) {

  last <- min(first + chunk_size - 1L, nrow(beta))
  block_raw <- as.matrix(beta[first:last, , drop = FALSE])
  block <- matrix(
    as.numeric(block_raw),
    nrow = nrow(block_raw),
    ncol = ncol(block_raw)
  )

  if (any(!is.finite(block))) {
    stop("Missing or non-finite beta values found.")
  }

  block <- sweep(block, 1, rowMeans(block), FUN = "-")
  sample_matrix <- sample_matrix + base::t(block) %*% block
}

eig <- eigen(sample_matrix, symmetric = TRUE)
eigenvalues <- pmax(eig$values, 0)

if (sum(eigenvalues) == 0) {
  stop("No methylation variation available.")
}

n_available <- sum(eigenvalues > max(eigenvalues) * 1e-10)

if (n_available < 10L) {
  stop("Fewer than 10 non-zero methylation PCs are available.")
}

pc_cols <- paste0("PC", 1:10)

pc_scores <- sweep(
  eig$vectors[, 1:10, drop = FALSE],
  2,
  sqrt(eigenvalues[1:10]),
  FUN = "*"
)

rownames(pc_scores) <- sample_ids
colnames(pc_scores) <- pc_cols

pc_variance <- data.frame(
  PC = pc_cols,
  Variance_percent = 100 * eigenvalues[1:10] / sum(eigenvalues)
)

pc_variance$Cumulative_percent <- cumsum(
  pc_variance$Variance_percent
)

write.csv(
  pc_variance,
  file.path(out_dir, "01_PC_variance.csv"),
  row.names = FALSE
)

write.csv(
  cbind(
    data.frame(Sample_Name = sample_ids, Sample_Group = group),
    clinical,
    as.data.frame(pc_scores)
  ),
  file.path(out_dir, "02_PC_scores_and_clinical_data.csv"),
  row.names = FALSE
)

saveRDS(
  pc_scores,
  file.path(out_dir, "Methylation_PC_scores.rds")
)

# 5. Function for one clinical factor–PC test

test_one <- function(pc, x, is_num) {

  ok <- is.finite(pc) & !is.na(x)
  if (is_num) ok <- ok & is.finite(x)

  pc <- pc[ok]
  x <- x[ok]

  sizes <- if (is_num) {
    ""
  } else {
    tab <- table(x)
    paste(
      paste(names(tab), as.integer(tab), sep = ": "),
      collapse = "; "
    )
  }

  ans <- data.frame(
    Test = "Not tested",
    N = length(x),
    Groups = sizes,
    Rho = NA_real_,
    P_value = NA_real_,
    Note = "",
    stringsAsFactors = FALSE
  )

  if (length(x) < 3L ||
      length(unique(x)) < 2L ||
      length(unique(pc)) < 2L) {

    ans$Note <- "Insufficient observations or no variation"
    return(ans)
  }

  if (is_num) {

    fit <- cor.test(
      pc, x,
      method = "spearman",
      exact = FALSE
    )

    ans$Test <- "Spearman"
    ans$Rho <- unname(fit$estimate)
    ans$P_value <- fit$p.value

  } else {

    f <- factor(x)

    if (nlevels(f) == 2L) {

      fit <- wilcox.test(pc ~ f, exact = FALSE)
      ans$Test <- "Wilcoxon"

    } else {

      fit <- kruskal.test(pc, f)
      ans$Test <- "Kruskal-Wallis"
    }

    ans$P_value <- fit$p.value

    if (any(table(f) < 5L)) {
      ans$Note <- "At least one category has fewer than 5 observations"
    }
  }

  ans
}

# 6. Test each factor against PC1–PC10

cp_only_vars <- c(
  "Admitted in NICU",
  "NICU- Duration (days)",
  "CP Type",
  "GMFCS"
)

results <- list()
coverage <- list()

for (v in all_vars) {

  x <- clinical[[v]]
  is_num <- v %in% numeric_vars
  available <- !is.na(x)

  n_case <- sum(available & is_case)
  n_ctrl <- sum(available & is_ctrl)

  # Specified CP-only factors remain CP-only.
  # For other factors, use CP only if no control data are available.
  cp_only <- v %in% cp_only_vars || n_ctrl == 0L

  use <- if (cp_only) {
    is_case
  } else {
    rep(TRUE, nrow(pheno))
  }

  population <- if (cp_only) "CP only" else "Whole cohort"

  coverage[[length(coverage) + 1L]] <- data.frame(
    Variable = v,
    Population_tested = population,
    CP_available = n_case,
    CP_missing = sum(is_case) - n_case,
    Controls_available = n_ctrl,
    Controls_missing = sum(is_ctrl) - n_ctrl,
    CP_used = sum(use & is_case & available),
    Controls_used = sum(use & is_ctrl & available)
  )

  for (pc in pc_cols) {

    res <- test_one(
      pc_scores[use, pc],
      x[use],
      is_num
    )

    results[[length(results) + 1L]] <- cbind(
      Variable = v,
      Population = population,
      PC = pc,
      res
    )
  }
}

results <- do.call(rbind, results)
coverage <- do.call(rbind, coverage)

# BH correction across all successfully performed tests.
results$FDR <- NA_real_
tested <- is.finite(results$P_value)

results$FDR[tested] <- p.adjust(
  results$P_value[tested],
  method = "BH"
)

# 7. Save full results and data availability

write.csv(
  results,
  file.path(out_dir, "clinical_factors_vs_PCs_long.csv"),
  row.names = FALSE
)

write.csv(
  coverage,
  file.path(out_dir, "clinical_data_availability.csv"),
  row.names = FALSE
)

# 8. Wide table: P value (FDR)

wide_input <- results[, c("Variable", "PC"), drop = FALSE]
wide_input$Cell <- "Not tested"

wide_input$Cell[tested] <- sprintf(
  "%.3g (%.3g)",
  results$P_value[tested],
  results$FDR[tested]
)

wide <- reshape(
  wide_input,
  idvar = "PC",
  timevar = "Variable",
  direction = "wide"
)

names(wide) <- sub("^Cell\\.", "", names(wide))
wide <- wide[match(pc_cols, wide$PC), , drop = FALSE]

write.csv(
  wide,
  file.path(out_dir, "clinical_factors_vs_PCs_wide.csv"),
  row.names = FALSE
)

# 9. Summary by clinical factor

summary_tab <- do.call(
  rbind,
  lapply(split(results, results$Variable), function(d) {

    valid <- is.finite(d$P_value)

    best <- if (any(valid)) {
      which.min(replace(d$P_value, !valid, Inf))
    } else {
      NA_integer_
    }

    data.frame(
      Variable = d$Variable[1],
      Population = d$Population[1],
      N = d$N[1],
      Groups = d$Groups[1],
      Tests_performed = sum(valid),
      Lowest_P = if (any(valid)) d$P_value[best] else NA_real_,
      Lowest_P_PC = if (any(valid)) d$PC[best] else NA_character_,
      Min_FDR = if (any(valid)) min(d$FDR[valid]) else NA_real_,
      PCs_FDR_below_0.05 = if (any(valid)) {
        sum(d$FDR[valid] < 0.05)
      } else {
        NA_integer_
      }
    )
  })
)

rownames(summary_tab) <- NULL

write.csv(
  summary_tab,
  file.path(out_dir, "clinical_factors_vs_PCs_summary.csv"),
  row.names = FALSE
)

# 10. Save methods and software versions

writeLines(
  c(
    paste("Input RnBSet:", rnbset_dir),
    paste("CpGs used:", nrow(beta)),
    paste("Samples:", n_samples),
    "PCA uses normalised, imputed beta values before covariate adjustment.",
    "Each CpG centred across samples; no unit-variance scaling.",
    "First 10 whole-cohort methylation PCs examined.",
    "NICU admission, NICU duration, CP type and GMFCS tested within CP cases.",
    "Other factors tested across the cohort when control data are available.",
    "Each test uses available observations; missing values are not imputed.",
    "Numeric factors: Spearman correlation.",
    "Explicit week and gram suffixes removed; NICU hours converted to days by dividing by 24.",
    "Full term does not specify exact weeks; few days does not specify exact NICU duration.",
    "These imprecise entries remain NA in numeric tests; original records and conversions are exported.",
    "Categorical factors: Wilcoxon or Kruskal-Wallis tests.",
    "BH correction across all successfully performed tests.",
    "Tests are exploratory and do not adjust for within-family correlation.",
    "No significant PC association does not exclude confounding or CpG-specific effects.",
    "This is an additional analysis during revision."
  ),
  file.path(out_dir, "README.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(out_dir, "sessionInfo.txt")
)

writeLines(
  "PCA, clinical association tests and all exports completed.",
  file.path(out_dir, "COMPLETE.txt")
)

# 11. Print results

print(pc_variance, row.names = FALSE)
print(coverage, row.names = FALSE)
print(summary_tab, row.names = FALSE)

cat("\nResults saved in:\n", normalizePath(out_dir), "\n")
