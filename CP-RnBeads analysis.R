#!/usr/bin/env Rscript

############################################################
## EPICv2 CP Rnbeads — ANALYSIS
##
## limma adjustment:
##   Sample_Group + Gender + Age + SVA 
##   + cell composition (minfi)
##
## 
##
## The complete analysis is run from IDAT files.
## Every run is saved in a new date-time-stamped folder.
############################################################

options(stringsAsFactors = FALSE)
set.seed(1)

############################################################
## 0. Install/load packages
############################################################

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc.packages <- c(
  "RnBeads",
  "RnBeads.hg38",
  "EpiDISH",
  "limma",
  "DMRcate",
  "sva"
)

cran.packages <- c(
  "ggplot2",
  "ggrepel",
  "pheatmap",
  "dplyr",
  "tidyr"
)

for (pkg in bioc.packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

for (pkg in cran.packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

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
## 1. Input paths and unique output folder
############################################################

dataDir <- file.path(getwd(), "data")
resultDir <- file.path(getwd(), "results")
datasetDir <- file.path(dataDir, "CP")
idatDir <- file.path(datasetDir, "dataset", "idat")
SampleSheet <- file.path(datasetDir, "dataset", "sample_sheet.csv")
reportDir <- file.path(resultDir, "CP_RnBeads")

## RnBeads Data Juggler web
rnb.run.dj()

### Set global (analysis) options

rnb.options(identifiers.column = "Sample")

rnb.getOption("identifiers.column")

theme_set(theme_bw())


-------------------------------------------------------
  
  
  ### Data Import
  
  data.source <- c(idatDir, SampleSheet)


# [running time: ~2-5 min]

result <- rnb.run.import(data.source, data.type="infinium.idat.dir", 
                         dir.reports=reportDir)


rnbs <- result$rnb.set

-----------------------------------------------------------------------
  
  ### `RnBSet` Objects
  Datasets are loaded into `RnBSet` objects. There are different types of them:
  * `RnBSet`: general object (mother class)
* `RnBeadRawSet`: raw array data
* `RnBeadSet`: parsed array data
* `RnBiseqSet`: bisulfite sequencing data



##Save `RnBSet` objects to disk.
rnbsSaveDir <- file.path(resultDir, "rnbSet_CP_minfi")

rnbs <- result$rnb.set

save.rnb.set(rnbs, rnbsSaveDir, archive=FALSE)


##Load saved `RnBSet` objects from disk.
rnbs.reloaded <- load.rnb.set(rnbsSaveDir)
rnbs.reloaded

rm(rnbs.reloaded) # clean up the work space
----------------------------------------------------------
  
  ### Quality Control
  Run the quality controle module.

# [running time: ~2-4 min]

rnbs <- result$rnb.set

QC=rnb.run.qc(rnbs, reportDir)

------------------------------------------------------------
  library(ff)

  dir.create("~/fftemp", showWarnings = FALSE)

options(fftempdir = "~/fftemp")


packageVersion("RnBeads")

packageVersion("ff")

packageVersion("RnBeads.hg38")

R.version.string
  


sessionInfo()

##Check whether ff is really using the new directory

fftempdir()


library(ff)

x <- ff(vmode = "double", dim = c(100000, 100))

getOption("fftempdir")

system("df -h")

rnb.options("filtering.greedycut")


library(ff)

x <- ff(vmode="double", dim=c(100000,100))

  ### Preprocessing and normalization 
  
  ##BS Data: specify covergae thresholds. Here: removing sites that have coverage less than 10 in 50 % of the samples
  
  
  ##rnb.options(filtering.coverage.threshold=10,filtering.low.coverage.masking=TRue, filtering.missing.value.quantile=0.5)
  
  rnb.options(filtering.snp = "3", filtering.sex.chromosomes.removal = TRUE,
              normalization.method = "wm.dasen" , normalization.background.method = "none"  )


rnbs <- result$rnb.set

# [running time: ~5-6 min]
result = rnb.run.preprocessing(rnbs, reportDir)

rnbs <- result$rnb.set


#Save `RnBSet` objects to disk.
rnbsSaveDir <- file.path(resultDir, "CP_import")
save.rnb.set ( CGL1Agematched.Rnbset    , rnbsSaveDir, archive=TRUE)


##Load saved `RnBSet` objects from disk.
rnbs.reloaded <- load.rnb.set(rnbsSaveDir)
rnbs.reloaded
----------------------------------------------------------------------
  ## perform covariete inference using minfi package after preprocessing:
  
  library(minfi) #library(ENmix)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
library(IlluminaHumanMethylationEPICv2manifest)


if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("FlowSorted.Blood.EPIC")

library(FlowSorted.Blood.EPIC)


mm <- meth(rnbs, row.names=TRUE)
rownames(mm) <- sub("_.*", "", rownames(mm))
IDOLOptimizedCpGsBloodv2<- IDOLOptimizedCpGs[which(IDOLOptimizedCpGs%in%rownames(mm))]
identical(rownames(IDOLOptimizedCpGs.compTable[IDOLOptimizedCpGsBloodv2,]), IDOLOptimizedCpGsBloodv2)
propEPIC <- 
  projectCellType_CP(
    mm[IDOLOptimizedCpGsBloodv2, ],
    IDOLOptimizedCpGs.compTable[IDOLOptimizedCpGsBloodv2,],
    contrastWBC = NULL, nonnegative = TRUE,
    lessThanOne = FALSE
  )

## add the new cell type compositions to the rnbs: 

propEPIC <- as.data.frame(propEPIC)
rnbs <- addPheno(rnbs,propEPIC$CD8T , "CD8T")
rnbs <- addPheno(rnbs,propEPIC$CD4T , "CD4T")
rnbs <- addPheno(rnbs,propEPIC$Mono , "Mono")
rnbs <- addPheno(rnbs,propEPIC$Neu , "Neu")
rnbs <- addPheno(rnbs,propEPIC$NK , "NK")
rnbs <- addPheno(rnbs,propEPIC$Bcell , "Bcell")
---------------------------------------------------------------------
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("sva", update = FALSE, ask = FALSE)


  library(sva)    
              

 ### Covariate Inference
                       
                       
                       ##Surrogate variable analysis for hidden confounders 
                       
                       
                       rnb.options( inference.targets.sva=c("Sample_Group"),
                                    inference.sva.num.method="be" )
                     
                     result <- rnb.run.inference(rnbs, reportDir)
                     
                     rnbs <- result$rnb.set
                     
                     ---------------------------------------------------------------------
                     
                     
                     
                     --------------------------------------------------------------------------------------------
                       
                       
                       ### Exploratory Analysis
                       
                       Set options for the exploratory analysis module:
                       
                       rnb.options(
                         exploratory.region.profiles="")
                     
                     
                     __[Optional]__ Run the exploratory analysis module.
                     
                     # [running time: ~120 min]
                     rnb.run.exploratory(rnbs, reportDir)
                     
                     
                     ------------------------------------------------------------------------------------
                       
                       ##Differential methylation analysis 
                       
                       if (!require("BiocManager", quietly = TRUE))
                         install.packages("BiocManager")
                     BiocManager::install(version = "3.20")
                     
                     
                     install.packages('https://cran.r-project.org/src/contrib/Archive/dbplyr/dbplyr_2.3.4.tar.gz', repos = NULL)
                     install.packages("BiocManager")
                     library(BiocManager)
                     
                     install.packages("dbplyr")
                     library(dbplyr)
                     
                     library(ff)
                     rnb.options(import.idat.platform = "probesEPICv2")
                     
                     rnbs <- result$rnb.set
                     
                     
                   
                     -------
                       
                       ## or another Diff methylation adjusting for the cell types of minfi package: 
                       rnb.options (differential.adjustment.sva= TRUE, differential.adjustment.celltype = FALSE,
                                    differential.comparison.columns= "Sample_Group",
                                    covariate.adjustment.columns = c("Age", "Gender",
                                                                     "CD8T",  "CD4T","Mono",  "Neu", "NK", "Bcell"))
                  
                     
                     
                     ## Enrichment analysis
                     
                     rnb.options("differential.enrichment.go"=TRUE)
                     
                     rnb.options("differential.enrichment.lola"=TRUE)   
                      
                     
                     
                     
                     result<- rnb.run.differential (rnbs, reportDir)
                     
                     
                     
                     Or
                     # Specify the sample annotation table columns for which
                     # differential methylation is to be computed
                     cmp.cols <- "Type"
                     
                     # Specify the region types
                     reg.types <- c("genes", "promoters")
                     
                     diffmeth <- rnb.execute.computeDiffMeth(rnbs, cmp.cols, region.types=reg.types)
                     
                     
                     -------------------------------------------------------------------------
                       
                       ## tracks and tables (to extract the beta-values)
                       
                       rnb.options(export.to.csv=TRUE)
                     result <- rnb.run.tnt(rnbs, reportDir)                     

                     
                  
                     -------------------------------------------------------------------------
                       ##GO and Kegg pathway analysis:
                       
                       if (!require("BiocManager", quietly = TRUE))
                         install.packages("BiocManager")
                     
                     BiocManager::install("methylGSA")
                     
                     library(methylGSA)
                     library(missMethyl)
                     library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
                     
                     
                     #add the differntially methylated cpgsites :  
                     
              
                     ##Example:
                     
                     sig_cpg <- c( "cg23681426_TC21",  
                                      "cg00099912_TC21",  
                                      "cg23786580_TC21",  
                                      "cg02155337_BC21",  
                                      "cg12473912_TC11",  
                                      "cg09183220_BC21"  
                     )
                     
                    Go <- gometh(sig.cpg=sig_cpg, collection="GO",
                                                    array.type = "EPIC_V2",
                                                    sig.genes= FALSE, 
                     )
                     
                     
                     kegg<- gometh(sig.cpg=sig_cpg, collection="KEGG", 
                                                      array.type = "EPIC_V2", 
                                   sig.genes= TRUE
                     )
                     
                     
                     
                     
                     
                     --------------------------------------------------
                       
                     
                
                     
                     
                     
                     
                     
                     Quantify differential methylation for selected comparisons and region types. We use the donor's sex as a covariate in p-value computation.
```{r}
# [running time: ~1 min per comparison]
dm <- rnb.execute.computeDiffMeth(rnbs, cmpCols, 
                                  region.types=regionTypes,columns.adj = "gender")
```

Inspect the results of the differential methylation analysis. The result is an `RnBDiffMeth` object.
```{r}
class(dm)
```

`RnBeads` provides methods for extracting information on the performed comparisons.
```{r}
get.comparisons(dm)
get.region.types(dm)
get.comparison.groupsizes(dm)
get.comparison.grouplabels(dm)
```

P-values for differential methylation can be obtained using the `limma` (default), `ttest`, and `refFreeEWAS` methods. They can be specified using `rnb.options(differential.site.test.method=...)`.

```{r}
get.site.test.method(dm)
```

For downstream analysis, you might want to extract tables from the differential methylation analysis, for instance to execute further filtering steps or to do manual enrichment analysis.

...for each CpG.
```{r message=FALSE}
comparison <- get.comparisons(dm)[1]
comparison
dmt.sites <- get.table(dm, comparison, "sites", return.data.frame=TRUE)
str(dmt.sites)
head(dmt.sites[order(dmt.sites$combinedRank),])
```

...for each promoter
```{r message=FALSE}
dmt.promoters <- get.table(dm, comparison, "promoters", return.data.frame=TRUE)
str(dmt.promoters)
head(dmt.promoters[order(dmt.promoters$combinedRank),])
```

Display differential methylation using volcano plots.

```{r}
plot(dmt.promoters[, "mean.mean.diff"], -log10(dmt.promoters[, "comb.p.adj.fdr"]),
     xlab="mean difference", ylab="-log10(combined p-value)", col="blue")
```

Select differentially methylated CpGs and plot the distribution of methylation differences.

__a)__ using the combined ranking strategy employed in `RnBeads`
```{r}
dms <- dmt.sites[order(dmt.sites[,"combinedRank"]),]
boxplot(dms[, "mean.diff"], dms[1:100, "mean.diff"], dms[1:1000, "mean.diff"],
        col="steelblue", las=2)
```

__b)__ using a more traditional cutoff-based approach
```{r}
whichDiffmeth <- abs(dms[, "mean.diff"])>0.2 & dms$diffmeth.p.adj.fdr<0.05
dms.cutoff <- dms[whichDiffmeth, ]
nrow(dms.cutoff) # number of differentially methylated CpGs
boxplot(dms.cutoff[, "mean.diff"], col="steelblue", las=2)


## Enrichment analysis

rnb.options("differential.enrichment.go"=TRUE)



rnb.options("differential.enrichment.lola"=TRUE)


enrich.go <- performGoEnrichment.diffMeth(rnbs, diffmeth, verbose=TRUE)



rnb.options(export.to.csv=TRUE)
rnb.run.tnt(rnbs, report.dir)

```

---
  
  
  
  
  
  
  
  
  
  ## R Markdown
  
This is an R Markdown document. Markdown is a simple formatting syntax for authoring HTML, PDF, and MS Word documents. For more details on using R Markdown see <http://rmarkdown.rstudio.com>.

When you click the **Knit** button a document will be generated that includes both content as well as the output of any embedded R code chunks within the document. You can embed an R code chunk like this:
  
  ```{r cars}
summary(cars)
```

## Including Plots

You can also embed plots, for example:
  
  ```{r pressure, echo=FALSE}
plot(pressure)
```

Note that the `echo = FALSE` parameter was added to the code chunk to prevent printing of the R code that generated the plot.



## R Markdown

This is an R Markdown document. Markdown is a simple formatting syntax for authoring HTML, PDF, and MS Word documents. For more details on using R Markdown see <http://rmarkdown.rstudio.com>.

When you click the **Knit** button a document will be generated that includes both content as well as the output of any embedded R code chunks within the document. You can embed an R code chunk like this:
  
  ```{r cars}
summary(cars)
```

## Including Plots

You can also embed plots, for example:
  
  ```{r pressure, echo=FALSE}
plot(pressure)
```

Note that the `echo = FALSE` parameter was added to the code chunk to prevent printing of the R code that generated the plot.



















run.timestamp <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")

analysis.label <- paste0(
  "Analysis1_NoComBat_",
  "Limma_SentrixID_Age_Gender_UniLIFE19_",
  run.timestamp
)

analysis.dir <- file.path(
  data.dir,
  "EPICv2_Three_Analysis_Strategy",
  analysis.label
)

dirs <- list(
  root = analysis.dir,
  reports_import = file.path(analysis.dir, "01_RnBeads_Import"),
  reports_qc = file.path(analysis.dir, "02_RnBeads_QC"),
  reports_preprocess = file.path(analysis.dir, "03_RnBeads_Preprocessing"),
  reports_exploratory = file.path(analysis.dir, "04_RnBeads_Exploratory"),
  objects = file.path(analysis.dir, "05_Objects"),
  cell = file.path(analysis.dir, "06_UniLIFE_Cell_Deconvolution"),
  design = file.path(analysis.dir, "07_Design_and_Diagnostics"),
  dmp = file.path(analysis.dir, "08_DMP"),
  dmr = file.path(analysis.dir, "09_DMR"),
  plots = file.path(analysis.dir, "10_Plots"),
  logs = file.path(analysis.dir, "11_Logs")
)

invisible(lapply(
  dirs,
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))

log.file <- file.path(
  dirs$logs,
  paste0("Analysis1_console_", run.timestamp, ".log")
)

sink(log.file, split = TRUE)

on.exit({
  while (sink.number(type = "message") > 0) sink(type = "message")
  while (sink.number() > 0) sink()
}, add = TRUE)

cat("Analysis started:", format(Sys.time()), "\n")
cat("Output directory:\n", analysis.dir, "\n\n")

if (!dir.exists(idat.dir)) {
  stop("IDAT directory does not exist: ", idat.dir)
}

if (!file.exists(sample.annotation.txt)) {
  stop("Sample sheet does not exist: ", sample.annotation.txt)
}

idat.files <- list.files(
  idat.dir,
  pattern = "\\.idat$",
  ignore.case = TRUE,
  full.names = TRUE
)

if (length(idat.files) == 0L || length(idat.files) %% 2L != 0L) {
  stop("An invalid number of IDAT files was detected: ", length(idat.files))
}

cat("IDAT files:", length(idat.files), "\n")
cat("Estimated samples:", length(idat.files) / 2L, "\n")

############################################################
## 2. Read and validate the sample sheet
############################################################

sample.sheet <- read.delim(
  sample.annotation.txt,
  header = TRUE,
  sep = "\t",
  quote = "\"",
  comment.char = "",
  check.names = FALSE,
  colClasses = "character"
)

required.metadata.columns <- c(
  "Sample_Name",
  "Sample_Group",
  "Gender",
  "Age",
  "Sentrix_ID",
  "Sentrix_Position",
  "Company"
)

missing.columns <- setdiff(
  required.metadata.columns,
  colnames(sample.sheet)
)

if (length(missing.columns) > 0L) {
  stop(
    "Required sample-sheet columns are missing: ",
    paste(missing.columns, collapse = ", ")
  )
}

sample.sheet$Sample_Name <- trimws(sample.sheet$Sample_Name)
sample.sheet$Sentrix_ID <- trimws(sample.sheet$Sentrix_ID)
sample.sheet$Sentrix_Position <- trimws(sample.sheet$Sentrix_Position)

if (anyNA(sample.sheet$Sample_Name) ||
    any(sample.sheet$Sample_Name == "") ||
    anyDuplicated(sample.sheet$Sample_Name)) {
  stop("Sample_Name contains missing, blank or duplicated values.")
}

sample.sheet$Basename_check <- paste0(
  sample.sheet$Sentrix_ID,
  "_",
  sample.sheet$Sentrix_Position
)

if (anyDuplicated(sample.sheet$Basename_check)) {
  duplicate.table <- sample.sheet[
    duplicated(sample.sheet$Basename_check) |
      duplicated(sample.sheet$Basename_check, fromLast = TRUE),
    c(
      "Sample_Name",
      "Sentrix_ID",
      "Sentrix_Position",
      "Basename_check"
    ),
    drop = FALSE
  ]

  write.csv(
    duplicate.table,
    file.path(dirs$logs, "Duplicated_Basenames.csv"),
    row.names = FALSE
  )

  stop(
    "Duplicated Sentrix_ID/Sentrix_Position combinations were found. ",
    "See Duplicated_Basenames.csv."
  )
}

sample.sheet.rnb <- sample.sheet[
  ,
  setdiff(colnames(sample.sheet), "Basename_check"),
  drop = FALSE
]

sample.annotation.csv <- file.path(
  dirs$root,
  "sample_sheet_RnBeads_validated.csv"
)

write.csv(
  sample.sheet.rnb,
  sample.annotation.csv,
  row.names = FALSE,
  quote = TRUE,
  na = ""
)

sample.sheet.check <- read.csv(
  sample.annotation.csv,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  colClasses = "character"
)

stopifnot(
  nrow(sample.sheet.check) == nrow(sample.sheet.rnb),
  identical(
    sample.sheet.check$Sample_Name,
    sample.sheet.rnb$Sample_Name
  ),
  identical(
    sample.sheet.check$Sentrix_ID,
    sample.sheet.rnb$Sentrix_ID
  ),
  identical(
    sample.sheet.check$Sentrix_Position,
    sample.sheet.rnb$Sentrix_Position
  )
)

write.csv(
  sample.sheet,
  file.path(dirs$logs, "Sample_Sheet_Validated.csv"),
  row.names = FALSE
)

############################################################
## 3. RnBeads import
############################################################

rnb.options(
  assembly = "hg38",
  identifiers.column = "Sample_Name"
)

data.source <- c(
  idat.dir,
  sample.annotation.csv
)

import.result <- rnb.run.import(
  data.source = data.source,
  data.type = "infinium.idat.dir",
  dir.reports = dirs$reports_import
)

if (!is.list(import.result) || !"rnb.set" %in% names(import.result)) {
  stop("RnBeads import did not return the expected rnb.set object.")
}

rnb.set.raw <- import.result$rnb.set

saveRDS(
  rnb.set.raw,
  file.path(dirs$objects, "rnb_set_raw_EPICv2.rds")
)

pheno.raw <- as.data.frame(
  pheno(rnb.set.raw),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

write.csv(
  pheno.raw,
  file.path(dirs$objects, "Imported_Phenotype.csv"),
  row.names = FALSE
)

cat("\nImported object:\n")
print(rnb.set.raw)

############################################################
## 4. RnBeads QC
############################################################

available.options <- names(rnb.options())

qc.args <- list(qc = TRUE)

if ("qc.cnv" %in% available.options) {
  qc.args$qc.cnv <- TRUE
}

if ("qc.cnv.refbased" %in% available.options) {
  qc.args$qc.cnv.refbased <- FALSE
}

do.call(rnb.options, qc.args)

qc.report <- rnb.run.qc(
  rnb.set = rnb.set.raw,
  dir.reports = dirs$reports_qc,
  close.report = TRUE,
  show.report = FALSE
)

saveRDS(
  qc.report,
  file.path(dirs$objects, "RnBeads_QC_Report.rds")
)

## rnb.run.qc() creates a report and does not return a filtered RnBSet.
rnb.set.after.qc <- rnb.set.raw

############################################################
## 5. RnBeads preprocessing
############################################################

rnb.options(
  normalization = TRUE,
  normalization.method = "scaling.internal",
  normalization.background.method = "sesame.noobsb",
  filtering.greedycut = TRUE,
  filtering.greedycut.pvalue.threshold = 0.05,
  filtering.snp = "any",
  filtering.cross.reactive = TRUE,
  filtering.sex.chromosomes.removal = TRUE,
  filtering.missing.value.quantile = 0.5
)

preprocessing.result <- rnb.run.preprocessing(
  rnb.set = rnb.set.after.qc,
  dir.reports = dirs$reports_preprocess
)

if (!is.list(preprocessing.result) ||
    !"rnb.set" %in% names(preprocessing.result)) {
  stop("RnBeads preprocessing did not return component 'rnb.set'.")
}

rnb.set.processed <- preprocessing.result$rnb.set

saveRDS(
  preprocessing.result,
  file.path(dirs$objects, "RnBeads_Preprocessing_Result.rds")
)

saveRDS(
  rnb.set.processed,
  file.path(dirs$objects, "rnb_set_preprocessed_EPICv2.rds")
)

preprocess.summary <- data.frame(
  Item = c(
    "Samples_before",
    "Samples_after",
    "Sites_before",
    "Sites_after"
  ),
  Value = c(
    length(samples(rnb.set.raw)),
    length(samples(rnb.set.processed)),
    nrow(sites(rnb.set.raw)),
    nrow(sites(rnb.set.processed))
  )
)

write.csv(
  preprocess.summary,
  file.path(dirs$objects, "Preprocessing_Counts.csv"),
  row.names = FALSE
)

############################################################
## 6. Official RnBeads exploratory report
############################################################

exploratory.report <- rnb.run.exploratory(
  rnb.set = rnb.set.processed,
  dir.reports = dirs$reports_exploratory,
  close.report = TRUE,
  show.report = FALSE
)

saveRDS(
  exploratory.report,
  file.path(dirs$objects, "RnBeads_Exploratory_Report.rds")
)

############################################################
## 7. Extract beta values and EPICv2 annotation
############################################################

beta.epicv2 <- as.matrix(
  meth(
    rnb.set.processed,
    type = "sites",
    row.names = TRUE
  )
)

storage.mode(beta.epicv2) <- "double"

site.annotation <- as.data.frame(
  annotation(rnb.set.processed),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!identical(
  rownames(beta.epicv2),
  rownames(site.annotation)
)) {
  stop("Beta matrix and annotation rows are not identically aligned.")
}

if (!"Name" %in% colnames(site.annotation)) {
  stop("The RnBeads annotation does not contain column 'Name'.")
}

if (anyDuplicated(rownames(beta.epicv2))) {
  stop("Duplicated full EPICv2 probe identifiers were detected.")
}

if (anyNA(beta.epicv2) || any(!is.finite(beta.epicv2))) {
  stop("Processed beta matrix contains missing or non-finite values.")
}

if (min(beta.epicv2) < 0 || max(beta.epicv2) > 1) {
  stop("Processed beta values are outside the range 0–1.")
}

sample.names <- colnames(beta.epicv2)
base.cpg.ids <- as.character(site.annotation$Name)

if (anyNA(base.cpg.ids) ||
    any(!grepl("^cg[0-9]{8}$", base.cpg.ids))) {
  stop("Invalid standard CpG identifiers occur in annotation$Name.")
}

if (anyDuplicated(base.cpg.ids)) {
  stop(
    "Multiple processed EPICv2 rows map to the same biological CpG. ",
    "Replicate handling must be resolved before continuing."
  )
}

saveRDS(
  beta.epicv2,
  file.path(dirs$objects, "Normalized_Filtered_Beta_EPICv2.rds")
)

write.csv(
  data.frame(
    Probe_ID = rownames(beta.epicv2),
    CpG = base.cpg.ids,
    site.annotation,
    check.names = FALSE
  ),
  file.path(dirs$objects, "EPICv2_Processed_Probe_Annotation.csv"),
  row.names = FALSE
)

############################################################
## 8. UniLIFE 19-cell deconvolution
############################################################

## Preserve beta.epicv2 with full suffixed EPICv2 identifiers.
beta.epidish <- beta.epicv2
rownames(beta.epidish) <- base.cpg.ids

data(centUniLIFE.m, package = "EpiDISH")
unilife.reference <- as.matrix(centUniLIFE.m)

common.cpgs <- intersect(
  rownames(beta.epidish),
  rownames(unilife.reference)
)

if (length(common.cpgs) < 500L) {
  stop("Fewer than 500 UniLIFE reference CpGs overlap the dataset.")
}

beta.unilife <- beta.epidish[
  common.cpgs,
  ,
  drop = FALSE
]

reference.unilife <- unilife.reference[
  common.cpgs,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(beta.unilife),
    rownames(reference.unilife)
  )
)

epidish.rpc <- EpiDISH::epidish(
  beta.m = beta.unilife,
  ref.m = reference.unilife,
  method = "RPC"
)

if (!"estF" %in% names(epidish.rpc)) {
  stop("EpiDISH did not return estimated fractions in estF.")
}

cell.props <- as.data.frame(
  epidish.rpc$estF,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

rownames(cell.props) <- colnames(beta.unilife)

required.cell.types <- c(
  "B",
  "CD4T",
  "CD8T",
  "Mono",
  "nRBC",
  "Gran",
  "NK",
  "aCD4Tnv",
  "aBaso",
  "aCD4Tmem",
  "aBmem",
  "aBnv",
  "aTreg",
  "aCD8Tmem",
  "aCD8Tnv",
  "aEos",
  "aNK",
  "aNeu",
  "aMono"
)

missing.cell.types <- setdiff(
  required.cell.types,
  colnames(cell.props)
)

if (length(missing.cell.types) > 0L) {
  stop(
    "Missing UniLIFE cell types: ",
    paste(missing.cell.types, collapse = ", ")
  )
}

cell.props.19 <- cell.props[
  ,
  required.cell.types,
  drop = FALSE
]

if (!identical(rownames(cell.props.19), sample.names)) {
  stop("UniLIFE sample order differs from the beta-matrix order.")
}

if (anyNA(cell.props.19) ||
    any(!is.finite(as.matrix(cell.props.19)))) {
  stop("UniLIFE estimates contain missing or non-finite values.")
}

saveRDS(
  cell.props.19,
  file.path(dirs$cell, "UniLIFE_19_Cell_Fractions.rds")
)

write.csv(
  cell.props.19,
  file.path(dirs$cell, "UniLIFE_19_Cell_Fractions.csv"),
  row.names = TRUE
)

cell.summary <- data.frame(
  Cell_Type = colnames(cell.props.19),
  Minimum = apply(cell.props.19, 2, min),
  Q1 = apply(cell.props.19, 2, quantile, probs = 0.25),
  Median = apply(cell.props.19, 2, median),
  Mean = apply(cell.props.19, 2, mean),
  Q3 = apply(cell.props.19, 2, quantile, probs = 0.75),
  Maximum = apply(cell.props.19, 2, max),
  SD = apply(cell.props.19, 2, sd),
  row.names = NULL
)

write.csv(
  cell.summary,
  file.path(dirs$cell, "UniLIFE_19_Cell_Fraction_Summary.csv"),
  row.names = FALSE
)

############################################################
## 9. Align phenotype data
############################################################

pheno.data <- as.data.frame(
  pheno(rnb.set.processed),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"Sample_Name" %in% colnames(pheno.data)) {
  stop("Processed phenotype table lacks Sample_Name.")
}

pheno.data$Sample_Name <- trimws(
  as.character(pheno.data$Sample_Name)
)

if (anyDuplicated(pheno.data$Sample_Name)) {
  stop("Processed phenotype data contain duplicated Sample_Name.")
}

rownames(pheno.data) <- pheno.data$Sample_Name

missing.samples <- setdiff(sample.names, rownames(pheno.data))

if (length(missing.samples) > 0L) {
  stop(
    "Methylation samples absent from phenotype data: ",
    paste(missing.samples, collapse = ", ")
  )
}

pheno.aligned <- pheno.data[
  sample.names,
  ,
  drop = FALSE
]

stopifnot(
  identical(rownames(pheno.aligned), sample.names),
  identical(rownames(cell.props.19), sample.names)
)

write.csv(
  pheno.aligned,
  file.path(dirs$objects, "Processed_Phenotype_Aligned.csv"),
  row.names = TRUE
)

############################################################
## 10. Cell-fraction plots and group comparisons
############################################################

cell.plot.data <- data.frame(
  Sample_Name = sample.names,
  Sample_Group = pheno.aligned$Sample_Group,
  cell.props.19,
  check.names = FALSE
)

cell.plot.long <- cell.plot.data %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(required.cell.types),
    names_to = "Cell_Type",
    values_to = "Proportion"
  )

cell.plot.long$Cell_Type <- factor(
  cell.plot.long$Cell_Type,
  levels = required.cell.types
)

cell.plot.long$Sample_Group <- factor(
  trimws(as.character(cell.plot.long$Sample_Group))
)

cell.plot <- ggplot(
  cell.plot.long,
  aes(
    x = Sample_Group,
    y = Proportion,
    fill = Sample_Group
  )
) +
  geom_violin(trim = FALSE, alpha = 0.55) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    alpha = 0.75
  ) +
  geom_jitter(
    aes(colour = Sample_Group),
    width = 0.10,
    size = 1,
    alpha = 0.65,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ Cell_Type,
    scales = "free_y",
    ncol = 4
  ) +
  labs(
    title = "UniLIFE-estimated cell fractions",
    x = NULL,
    y = "Estimated proportion"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(dirs$cell, "UniLIFE_19_Cell_Types_Faceted.pdf"),
  cell.plot,
  width = 13,
  height = 12
)

ggsave(
  file.path(dirs$cell, "UniLIFE_19_Cell_Types_Faceted.png"),
  cell.plot,
  width = 13,
  height = 12,
  dpi = 300
)

group.levels <- levels(droplevels(cell.plot.long$Sample_Group))

if (length(group.levels) == 2L) {
  cell.tests <- lapply(
    required.cell.types,
    function(cell.name) {
      current <- cell.plot.long[
        cell.plot.long$Cell_Type == cell.name,
        ,
        drop = FALSE
      ]

      x <- current$Proportion[
        current$Sample_Group == group.levels[1]
      ]

      y <- current$Proportion[
        current$Sample_Group == group.levels[2]
      ]

      test <- wilcox.test(x, y, exact = FALSE)

      data.frame(
        Cell_Type = cell.name,
        Group_1 = group.levels[1],
        Group_2 = group.levels[2],
        Group_1_N = length(x),
        Group_2_N = length(y),
        Group_1_Median = median(x),
        Group_2_Median = median(y),
        Median_Difference = median(y) - median(x),
        P_Value = test$p.value
      )
    }
  )

  cell.tests <- do.call(rbind, cell.tests)
  cell.tests$FDR <- p.adjust(cell.tests$P_Value, method = "BH")
  cell.tests <- cell.tests[order(cell.tests$FDR), ]

  write.csv(
    cell.tests,
    file.path(dirs$cell, "UniLIFE_CP_vs_Control_Wilcoxon.csv"),
    row.names = FALSE
  )
}

############################################################
## 11. Prepare the Analysis-1 limma model
############################################################

model.data <- pheno.aligned

required.model.variables <- c(
  "Sample_Group",
  "Gender",
  "Age",
  "Sentrix_ID"
)

missing.model.variables <- setdiff(
  required.model.variables,
  colnames(model.data)
)

if (length(missing.model.variables) > 0L) {
  stop(
    "Required model variables are missing: ",
    paste(missing.model.variables, collapse = ", ")
  )
}

model.data$Sample_Group <- factor(
  trimws(as.character(model.data$Sample_Group))
)

if (!"Control" %in% levels(model.data$Sample_Group)) {
  stop(
    "Sample_Group does not contain the required Control level. ",
    "Observed levels: ",
    paste(levels(model.data$Sample_Group), collapse = ", ")
  )
}

model.data$Sample_Group <- relevel(
  model.data$Sample_Group,
  ref = "Control"
)

model.data$Gender <- factor(
  trimws(as.character(model.data$Gender))
)

model.data$Age <- suppressWarnings(
  as.numeric(trimws(as.character(model.data$Age)))
)

## Preserve full, non-scientific Sentrix IDs as factor levels.
model.data$Sentrix_ID <- factor(
  trimws(as.character(model.data$Sentrix_ID))
)

if (anyNA(model.data[
  ,
  required.model.variables,
  drop = FALSE
])) {
  stop("Missing values occur in required model variables.")
}

## UniLIFE estimates all 19 cell types.
## nRBC is invariant in this dataset and cannot be estimated.
## aCD4Tnv is omitted as the compositional reference fraction.
reference.cell.type <- "aCD4Tnv"

cell.types.for.model <- setdiff(
  required.cell.types,
  c("nRBC", reference.cell.type)
)

cell.covariates <- cell.props.19[
  rownames(model.data),
  cell.types.for.model,
  drop = FALSE
]

model.data.complete <- cbind(
  model.data,
  cell.covariates
)

design.formula <- as.formula(
  paste(
    "~ Sample_Group + Gender + Age + Sentrix_ID +",
    paste(cell.types.for.model, collapse = " + ")
  )
)

design <- model.matrix(
  design.formula,
  data = model.data.complete
)

design.rank <- qr(design)$rank
residual.df <- nrow(design) - design.rank
nonestimable <- limma::nonEstimable(design)

design.summary <- data.frame(
  Item = c(
    "Analysis",
    "ComBat",
    "Batch_corrected",
    "Limma_formula",
    "Samples",
    "Design_columns",
    "Design_rank",
    "Residual_df",
    "Cell_reference_omitted",
    "Invariant_cell_excluded"
  ),
  Value = c(
    analysis.label,
    "No",
    "None",
    paste(deparse(design.formula), collapse = " "),
    nrow(design),
    ncol(design),
    design.rank,
    residual.df,
    reference.cell.type,
    "nRBC"
  )
)

write.csv(
  design,
  file.path(dirs$design, "Limma_Design_Matrix.csv"),
  row.names = TRUE
)

write.csv(
  design.summary,
  file.path(dirs$design, "Analysis_Design_Summary.csv"),
  row.names = FALSE
)

capture.output(
  {
    cat("Design formula:\n")
    print(design.formula)
    cat("\nDesign dimensions:\n")
    print(dim(design))
    cat("\nDesign rank:", design.rank, "\n")
    cat("Residual df:", residual.df, "\n")
    cat("\nNon-estimable coefficients:\n")
    print(nonestimable)
    cat("\nSample_Group by Sentrix_ID:\n")
    print(table(
      model.data.complete$Sample_Group,
      model.data.complete$Sentrix_ID
    ))
    cat("\nCompany by Sentrix_ID:\n")
    print(table(
      model.data.complete$Company,
      model.data.complete$Sentrix_ID
    ))
  },
  file = file.path(
    dirs$design,
    "Design_and_Confounding_Diagnostics.txt"
  )
)

if (design.rank < ncol(design)) {
  stop("The Analysis-1 limma design matrix is rank deficient.")
}

if (!is.null(nonestimable)) {
  stop(
    "Non-estimable coefficients: ",
    paste(nonestimable, collapse = ", ")
  )
}

if (!"Sample_GroupCP" %in% colnames(design)) {
  stop(
    "Expected coefficient Sample_GroupCP is absent. Columns are: ",
    paste(colnames(design), collapse = ", ")
  )
}

if (residual.df < 5L) {
  warning("The model has fewer than five residual degrees of freedom.")
}

############################################################
## 12. Build beta and M-value matrices for limma
############################################################

analysis.samples <- rownames(design)

beta.limma <- beta.epicv2[
  ,
  analysis.samples,
  drop = FALSE
]

epsilon <- 1e-6

beta.for.m <- pmin(
  pmax(beta.limma, epsilon),
  1 - epsilon
)

M.matrix <- log2(
  beta.for.m / (1 - beta.for.m)
)

stopifnot(
  identical(colnames(M.matrix), rownames(design))
)

if (anyNA(M.matrix) || any(!is.finite(M.matrix))) {
  stop("The M-value matrix contains missing or non-finite values.")
}

saveRDS(
  M.matrix,
  file.path(dirs$objects, "M_Values_No_ComBat.rds")
)

############################################################
## 13. DMP analysis with limma
############################################################

fit.M <- limma::lmFit(
  M.matrix,
  design
)

fit.M <- limma::eBayes(
  fit.M,
  robust = TRUE
)

dmp.results <- limma::topTable(
  fit.M,
  coef = "Sample_GroupCP",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

dmp.results$Probe_ID <- rownames(dmp.results)
dmp.results$CpG <- sub("_.*$", "", dmp.results$Probe_ID)

## Beta-scale group means and effect sizes.
group.control <- model.data.complete$Sample_Group == "Control"
group.cp <- model.data.complete$Sample_Group == "CP"

if (!any(group.control) || !any(group.cp)) {
  stop("Both Control and CP samples are required.")
}

mean.beta.control <- rowMeans(
  beta.limma[, group.control, drop = FALSE],
  na.rm = TRUE
)

mean.beta.cp <- rowMeans(
  beta.limma[, group.cp, drop = FALSE],
  na.rm = TRUE
)

dmp.results$Mean_Beta_Control <- mean.beta.control[
  dmp.results$Probe_ID
]

dmp.results$Mean_Beta_CP <- mean.beta.cp[
  dmp.results$Probe_ID
]

dmp.results$Delta_Beta <- (
  dmp.results$Mean_Beta_CP -
    dmp.results$Mean_Beta_Control
)

dmp.results$Direction <- ifelse(
  dmp.results$Delta_Beta > 0,
  "Hypermethylated_in_CP",
  ifelse(
    dmp.results$Delta_Beta < 0,
    "Hypomethylated_in_CP",
    "No_change"
  )
)

## Attach RnBeads annotation without duplicating ID columns.
annotation.output <- site.annotation
annotation.output$Probe_ID <- rownames(annotation.output)

identifier.columns <- intersect(
  c("Name", "Probe_ID", "CpG"),
  colnames(annotation.output)
)

annotation.extra <- annotation.output[
  ,
  setdiff(colnames(annotation.output), identifier.columns),
  drop = FALSE
]

annotation.extra$Probe_ID <- rownames(annotation.output)

dmp.results <- merge(
  dmp.results,
  annotation.extra,
  by = "Probe_ID",
  all.x = TRUE,
  sort = FALSE
)

dmp.results <- dmp.results[
  match(
    rownames(limma::topTable(
      fit.M,
      coef = "Sample_GroupCP",
      number = Inf,
      adjust.method = "BH",
      sort.by = "P"
    )),
    dmp.results$Probe_ID
  ),
  ,
  drop = FALSE
]

rownames(dmp.results) <- NULL

write.csv(
  dmp.results,
  file.path(
    dirs$dmp,
    "Analysis1_All_CpGs_Limma_NoComBat.csv"
  ),
  row.names = FALSE
)

saveRDS(
  dmp.results,
  file.path(
    dirs$dmp,
    "Analysis1_All_CpGs_Limma_NoComBat.rds"
  )
)

fdr.significant <- dmp.results[
  !is.na(dmp.results$adj.P.Val) &
    dmp.results$adj.P.Val < 0.05,
  ,
  drop = FALSE
]

exploratory.cpgs <- dmp.results[
  !is.na(dmp.results$P.Value) &
    dmp.results$P.Value < 0.001 &
    abs(dmp.results$Delta_Beta) >= 0.05,
  ,
  drop = FALSE
]

top100.cpgs <- head(dmp.results, 100)

write.csv(
  fdr.significant,
  file.path(dirs$dmp, "Analysis1_FDR05_DMPs.csv"),
  row.names = FALSE
)

write.csv(
  exploratory.cpgs,
  file.path(
    dirs$dmp,
    "Analysis1_Exploratory_p0.001_absDeltaBeta0.05.csv"
  ),
  row.names = FALSE
)

write.csv(
  top100.cpgs,
  file.path(dirs$dmp, "Analysis1_Top100_Ranked_CpGs.csv"),
  row.names = FALSE
)

############################################################
## 14. Genomic inflation
############################################################

valid.p <- dmp.results$P.Value[
  is.finite(dmp.results$P.Value) &
    dmp.results$P.Value > 0 &
    dmp.results$P.Value <= 1
]

lambda.gc <- median(
  qchisq(1 - valid.p, df = 1),
  na.rm = TRUE
) / qchisq(0.5, df = 1)

############################################################
## 15. DMRcate
############################################################

dmr.annotation <- DMRcate::cpg.annotate(
  datatype = "array",
  object = M.matrix,
  what = "M",
  arraytype = "EPICv2",
  epicv2Filter = "mean",
  epicv2Remap = FALSE,
  analysis.type = "differential",
  design = design,
  contrasts = FALSE,
  coef = "Sample_GroupCP",
  fdr = 1
)

saveRDS(
  dmr.annotation,
  file.path(dirs$dmr, "Analysis1_DMRcate_CpG_Annotation.rds")
)

dmr.output <- DMRcate::dmrcate(
  dmr.annotation,
  lambda = 1000,
  C = 2
)

saveRDS(
  dmr.output,
  file.path(dirs$dmr, "Analysis1_DMRcate_Output.rds")
)

dmr.ranges <- DMRcate::extractRanges(
  dmr.output,
  genome = "hg38"
)

saveRDS(
  dmr.ranges,
  file.path(dirs$dmr, "Analysis1_DMRs_GRanges.rds")
)

dmr.table <- as.data.frame(dmr.ranges)

if (nrow(dmr.table) > 0L) {
  dmr.table$DMR_ID <- paste0(
    dmr.table$seqnames,
    ":",
    dmr.table$start,
    "-",
    dmr.table$end
  )
  dmr.table <- dmr.table[
    ,
    c("DMR_ID", setdiff(colnames(dmr.table), "DMR_ID")),
    drop = FALSE
  ]
}

write.csv(
  dmr.table,
  file.path(dirs$dmr, "Analysis1_DMRs_CP_vs_Control.csv"),
  row.names = FALSE
)

############################################################
## 16. Volcano plot
############################################################

plot.data <- dmp.results
plot.data$minus_log10_p <- -log10(
  pmax(plot.data$P.Value, .Machine$double.xmin)
)

plot.data$Category <- "Not_selected"
plot.data$Category[
  plot.data$P.Value < 0.001 &
    plot.data$Delta_Beta >= 0.05
] <- "Hyper"
plot.data$Category[
  plot.data$P.Value < 0.001 &
    plot.data$Delta_Beta <= -0.05
] <- "Hypo"

volcano <- ggplot(
  plot.data,
  aes(
    x = Delta_Beta,
    y = minus_log10_p
  )
) +
  geom_point(
    aes(colour = Category),
    alpha = 0.55,
    size = 1
  ) +
  geom_vline(
    xintercept = c(-0.05, 0.05),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.001),
    linetype = "dashed"
  ) +
  labs(
    title = "Analysis 1: CP versus Control",
    subtitle = "No ComBat; limma adjusted for Sentrix_ID, age, gender and UniLIFE composition",
    x = expression(Delta * beta),
    y = expression(-log[10] * "(raw P value)")
  ) +
  theme_bw(base_size = 12)

ggsave(
  file.path(dirs$plots, "Analysis1_Volcano.pdf"),
  volcano,
  width = 8,
  height = 6
)

ggsave(
  file.path(dirs$plots, "Analysis1_Volcano.png"),
  volcano,
  width = 8,
  height = 6,
  dpi = 300
)

############################################################
## 17. QQ plot
############################################################

observed <- sort(valid.p)
expected <- ppoints(length(observed))

qq.data <- data.frame(
  Expected = -log10(expected),
  Observed = -log10(observed)
)

qq.plot <- ggplot(
  qq.data,
  aes(x = Expected, y = Observed)
) +
  geom_point(alpha = 0.55, size = 1) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  labs(
    title = "Analysis 1 EWAS QQ plot",
    subtitle = paste0("Lambda GC = ", round(lambda.gc, 3)),
    x = expression("Expected " * -log[10](P)),
    y = expression("Observed " * -log[10](P))
  ) +
  theme_bw(base_size = 12)

ggsave(
  file.path(dirs$plots, "Analysis1_QQ.pdf"),
  qq.plot,
  width = 6,
  height = 6
)

ggsave(
  file.path(dirs$plots, "Analysis1_QQ.png"),
  qq.plot,
  width = 6,
  height = 6,
  dpi = 300
)

############################################################
## 18. Manhattan plot
############################################################

chr.column <- intersect(
  c("Chromosome", "chr", "CHR"),
  colnames(plot.data)
)

pos.column <- intersect(
  c("Coordinate", "pos", "Position", "MAPINFO"),
  colnames(plot.data)
)

if (length(chr.column) > 0L && length(pos.column) > 0L) {
  manhattan.data <- plot.data[
    !is.na(plot.data[[chr.column[1]]]) &
      !is.na(plot.data[[pos.column[1]]]),
    ,
    drop = FALSE
  ]

  manhattan.data$CHR <- gsub(
    "^chr",
    "",
    as.character(manhattan.data[[chr.column[1]]]),
    ignore.case = TRUE
  )

  manhattan.data$BP <- as.numeric(
    manhattan.data[[pos.column[1]]]
  )

  chromosome.levels <- c(as.character(1:22), "X", "Y")
  manhattan.data$CHR <- factor(
    manhattan.data$CHR,
    levels = chromosome.levels
  )

  manhattan.data <- manhattan.data[
    !is.na(manhattan.data$CHR) &
      is.finite(manhattan.data$BP),
    ,
    drop = FALSE
  ]

  chromosome.info <- manhattan.data %>%
    group_by(CHR) %>%
    summarise(chr_len = max(BP), .groups = "drop") %>%
    mutate(offset = cumsum(lag(chr_len, default = 0)))

  manhattan.data <- manhattan.data %>%
    left_join(chromosome.info, by = "CHR") %>%
    mutate(BP_cumulative = BP + offset)

  chromosome.axis <- manhattan.data %>%
    group_by(CHR) %>%
    summarise(
      Center = (min(BP_cumulative) + max(BP_cumulative)) / 2,
      .groups = "drop"
    )

  manhattan <- ggplot(
    manhattan.data,
    aes(
      x = BP_cumulative,
      y = minus_log10_p,
      colour = CHR
    )
  ) +
    geom_point(alpha = 0.55, size = 0.7) +
    scale_x_continuous(
      breaks = chromosome.axis$Center,
      labels = chromosome.axis$CHR
    ) +
    guides(colour = "none") +
    labs(
      title = "Analysis 1 EWAS Manhattan plot",
      x = "Chromosome",
      y = expression(-log[10] * "(raw P value)")
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )

  ggsave(
    file.path(dirs$plots, "Analysis1_Manhattan.pdf"),
    manhattan,
    width = 13,
    height = 6
  )

  ggsave(
    file.path(dirs$plots, "Analysis1_Manhattan.png"),
    manhattan,
    width = 13,
    height = 6,
    dpi = 300
  )
} else {
  warning(
    "A chromosome/position column pair was not found; ",
    "the Manhattan plot was skipped."
  )
}

############################################################
## 19. Heatmap of top 100 ranked CpGs
############################################################

top.probes <- intersect(
  top100.cpgs$Probe_ID,
  rownames(beta.limma)
)

if (length(top.probes) >= 2L) {
  heatmap.beta <- beta.limma[
    top.probes,
    ,
    drop = FALSE
  ]

  row.sd <- apply(heatmap.beta, 1, sd)
  heatmap.beta <- heatmap.beta[
    is.finite(row.sd) & row.sd > 0,
    ,
    drop = FALSE
  ]

  heatmap.annotation <- model.data.complete[
    colnames(heatmap.beta),
    intersect(
      c(
        "Sample_Group",
        "Gender",
        "Company",
        "Sentrix_ID",
        "Nationality",
        "consanguinity"
      ),
      colnames(model.data.complete)
    ),
    drop = FALSE
  ]

  heatmap.annotation[] <- lapply(
    heatmap.annotation,
    function(x) factor(as.character(x))
  )

  pdf(
    file.path(dirs$plots, "Analysis1_Top100_Heatmap.pdf"),
    width = 11,
    height = 13
  )

  pheatmap::pheatmap(
    heatmap.beta,
    scale = "row",
    annotation_col = heatmap.annotation,
    labels_row = sub("_.*$", "", rownames(heatmap.beta)),
    show_colnames = FALSE,
    fontsize_row = 5,
    main = "Top 100 ranked CpGs — Analysis 1"
  )

  dev.off()

  png(
    file.path(dirs$plots, "Analysis1_Top100_Heatmap.png"),
    width = 3300,
    height = 3900,
    res = 300
  )

  pheatmap::pheatmap(
    heatmap.beta,
    scale = "row",
    annotation_col = heatmap.annotation,
    labels_row = sub("_.*$", "", rownames(heatmap.beta)),
    show_colnames = FALSE,
    fontsize_row = 5,
    main = "Top 100 ranked CpGs — Analysis 1"
  )

  dev.off()
}

############################################################
## 20. PCA based on top ranked CpGs
############################################################

pca.probes <- intersect(
  head(dmp.results$Probe_ID, 1000),
  rownames(beta.limma)
)

if (length(pca.probes) >= 2L) {
  pca.input <- t(beta.limma[
    pca.probes,
    ,
    drop = FALSE
  ])

  pca.fit <- prcomp(
    pca.input,
    center = TRUE,
    scale. = TRUE
  )

  variance.explained <- (
    pca.fit$sdev^2 / sum(pca.fit$sdev^2)
  ) * 100

  pca.data <- data.frame(
    Sample_Name = rownames(pca.fit$x),
    PC1 = pca.fit$x[, 1],
    PC2 = pca.fit$x[, 2],
    Sample_Group = model.data.complete[
      rownames(pca.fit$x),
      "Sample_Group"
    ],
    Sentrix_ID = model.data.complete[
      rownames(pca.fit$x),
      "Sentrix_ID"
    ],
    Company = model.data.complete[
      rownames(pca.fit$x),
      "Company"
    ]
  )

  pca.plot <- ggplot(
    pca.data,
    aes(
      x = PC1,
      y = PC2,
      colour = Sample_Group,
      shape = Company
    )
  ) +
    geom_point(size = 3, alpha = 0.8) +
    labs(
      title = "Analysis 1 PCA of top 1000 ranked CpGs",
      x = paste0("PC1 (", round(variance.explained[1], 1), "%)"),
      y = paste0("PC2 (", round(variance.explained[2], 1), "%)")
    ) +
    theme_bw(base_size = 12)

  ggsave(
    file.path(dirs$plots, "Analysis1_Top1000_PCA.pdf"),
    pca.plot,
    width = 8,
    height = 6
  )

  ggsave(
    file.path(dirs$plots, "Analysis1_Top1000_PCA.png"),
    pca.plot,
    width = 8,
    height = 6,
    dpi = 300
  )

  write.csv(
    pca.data,
    file.path(dirs$plots, "Analysis1_Top1000_PCA_Coordinates.csv"),
    row.names = FALSE
  )
}

############################################################
## 21. Final summary and reproducibility files
############################################################

analysis.summary <- data.frame(
  Metric = c(
    "Analysis",
    "Run_timestamp",
    "Samples",
    "CpGs_tested",
    "ComBat_applied",
    "ComBat_batch",
    "Limma_adjustment",
    "Design_rank",
    "Residual_df",
    "Best_raw_P",
    "Best_FDR",
    "FDR05_DMPs",
    "Exploratory_DMPs_p0.001_absDeltaBeta0.05",
    "DMRs_returned",
    "Lambda_GC"
  ),
  Value = c(
    "Analysis 1",
    run.timestamp,
    ncol(M.matrix),
    nrow(M.matrix),
    "No",
    "None",
    paste(
      "Sample_Group + Gender + Age + Sentrix_ID +",
      "UniLIFE 19-cell composition",
      "(nRBC invariant; aCD4Tnv reference)"
    ),
    design.rank,
    residual.df,
    min(dmp.results$P.Value, na.rm = TRUE),
    min(dmp.results$adj.P.Val, na.rm = TRUE),
    nrow(fdr.significant),
    nrow(exploratory.cpgs),
    nrow(dmr.table),
    lambda.gc
  ),
  stringsAsFactors = FALSE
)

write.csv(
  analysis.summary,
  file.path(dirs$root, "Analysis1_Final_Summary.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(dirs$logs, "sessionInfo.txt")
)

writeLines(
  c(
    "ANALYSIS 1",
    "No ComBat correction.",
    paste0(
      "Limma formula: ",
      paste(deparse(design.formula), collapse = " ")
    ),
    paste0("Output directory: ", analysis.dir)
  ),
  con = file.path(dirs$root, "README_Analysis1.txt")
)

saveRDS(
  list(
    analysis.label = analysis.label,
    run.timestamp = run.timestamp,
    design.formula = design.formula,
    design = design,
    fit.M = fit.M,
    dmp.results = dmp.results,
    lambda.gc = lambda.gc,
    dmr.ranges = dmr.ranges
  ),
  file.path(dirs$objects, "Analysis1_Complete_Results_Object.rds")
)

cat("\n============================================================\n")
cat("ANALYSIS 1 COMPLETED\n")
cat("No ComBat correction\n")
cat("Output directory:\n", analysis.dir, "\n")
cat("Finished:", format(Sys.time()), "\n")
cat("============================================================\n")

sink()


############################################################
## methylGSA enrichment analysis for EPICv2
##
## Analysis 2:
## ComBat Company
## Limma: Sentrix ID + Age + Gender + UniLIFE19
##
## Important:
## methylGSA 1.29.0 does not directly support EPICv2.
## Therefore, this script creates a custom EPICv2 FullAnnot.
############################################################


############################################################
## 0. General settings
############################################################

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

set.seed(1234)


############################################################
## 1. Install packages if missing
############################################################

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

cran.packages <- c(
  "ggplot2",
  "dplyr",
  "stringr",
  "forcats",
  "scales",
  "viridis",
  "patchwork"
)

bioc.packages <- c(
  "methylGSA",
  "minfi",
  "IlluminaHumanMethylationEPICv2anno.20a1.hg38",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "reactome.db"
)

for (pkg in cran.packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

for (pkg in bioc.packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    
    BiocManager::install(
      pkg,
      ask = FALSE,
      update = FALSE
    )
  }
}


############################################################
## 2. Load packages
############################################################

suppressPackageStartupMessages({
  
  library(methylGSA)
  library(minfi)
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
  
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(reactome.db)
  
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(forcats)
  library(scales)
  library(viridis)
  library(patchwork)
})


############################################################
## 3. Confirm methylGSA version
############################################################

cat(
  "methylGSA version:",
  as.character(packageVersion("methylGSA")),
  "\n"
)

cat(
  "Default methylglm array.type:",
  formals(methylGSA::methylglm)$array.type,
  "\n\n"
)


############################################################
## 4. Input DMP file
############################################################

dmp.file <- paste0(
  "PATH_TO_PROJECT_DIRECTORY/",
  "EPICv2_Three_Analysis_Strategy/",
  "Analysis2_ComBatCompany_Limma_SentrixID_Age_Gender_",
  "UniLIFE19_2026-07-22_11-32-13/",
  "08_DMP/",
  "Analysis2_All_CpGs_Limma_ComBatCompany.csv"
)

if (!file.exists(dmp.file)) {
  
  stop(
    "Input DMP file was not found:\n",
    dmp.file
  )
}

cat("Reading:\n", dmp.file, "\n\n")

dmp <- read.csv(
  dmp.file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat(
  "DMP dimensions:",
  nrow(dmp),
  "rows x",
  ncol(dmp),
  "columns\n\n"
)

print(colnames(dmp))


############################################################
## 5. Check required columns
############################################################

required.columns <- c(
  "CpG",
  "P.Value"
)

missing.columns <- setdiff(
  required.columns,
  colnames(dmp)
)

if (length(missing.columns) > 0L) {
  
  stop(
    "Required columns missing: ",
    paste(missing.columns, collapse = ", ")
  )
}


############################################################
## 6. Output directories
############################################################

analysis.dir <- dirname(
  dirname(dmp.file)
)

output.dir <- file.path(
  analysis.dir,
  "12_methylGSA_EPICv2"
)

table.dir <- file.path(
  output.dir,
  "01_Tables"
)

figure.dir <- file.path(
  output.dir,
  "02_Figures"
)

annotation.dir <- file.path(
  output.dir,
  "03_Annotation"
)

log.dir <- file.path(
  output.dir,
  "04_Run_Information"
)

dir.create(
  table.dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure.dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  annotation.dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  log.dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat(
  "\nOutput directory:\n",
  output.dir,
  "\n"
)


############################################################
## 7. Clean CpG IDs and p-values
############################################################

dmp.clean <- dmp %>%
  
  mutate(
    
    CpG_original = as.character(CpG),
    
    CpG = stringr::str_extract(
      as.character(CpG),
      "cg[0-9]{8}"
    ),
    
    P.Value = suppressWarnings(
      as.numeric(P.Value)
    )
  ) %>%
  
  filter(
    !is.na(CpG),
    !is.na(P.Value),
    is.finite(P.Value),
    P.Value >= 0,
    P.Value <= 1
  )

if (nrow(dmp.clean) == 0L) {
  
  stop(
    "No valid CpGs and p-values remained after cleaning."
  )
}


############################################################
## 8. Collapse repeated EPICv2 probes
##
## A biological CpG can be represented by multiple EPICv2
## probe designs. Keep the smallest limma p-value per CpG.
############################################################

cpg.statistics <- dmp.clean %>%
  
  group_by(CpG) %>%
  
  summarise(
    
    P.Value = min(
      P.Value,
      na.rm = TRUE
    ),
    
    Number_of_rows = n(),
    
    .groups = "drop"
  )

## methylglm does not allow exact zero p-values.
cpg.statistics$P.Value[
  cpg.statistics$P.Value == 0
] <- .Machine$double.xmin

cpg.pval <- cpg.statistics$P.Value

names(cpg.pval) <- cpg.statistics$CpG

stopifnot(
  anyDuplicated(names(cpg.pval)) == 0L,
  !anyNA(cpg.pval),
  all(is.finite(cpg.pval)),
  all(cpg.pval > 0),
  all(cpg.pval <= 1)
)

cat(
  "\nUnique biological CpGs:",
  length(cpg.pval),
  "\n"
)

cat(
  "CpGs represented more than once:",
  sum(cpg.statistics$Number_of_rows > 1),
  "\n"
)


############################################################
## 9. Load official EPICv2 hg38 annotation
############################################################

epicv2.gr <- minfi::getAnnotation(
  IlluminaHumanMethylationEPICv2anno.20a1.hg38
)

cat(
  "\nEPICv2 annotation object length:",
  length(epicv2.gr),
  "\n"
)


############################################################
## 10. Convert annotation without using duplicate row names
##
## row.names = NULL is essential here.
############################################################

epicv2.annotation <- as.data.frame(
  epicv2.gr,
  row.names = NULL,
  optional = TRUE
)

cat(
  "EPICv2 annotation dimensions:",
  nrow(epicv2.annotation),
  "rows x",
  ncol(epicv2.annotation),
  "columns\n\n"
)

cat("EPICv2 annotation columns:\n")
print(colnames(epicv2.annotation))


############################################################
## 11. Detect probe identifier column
############################################################

possible.probe.columns <- c(
  "Name",
  "name",
  "Probe_ID",
  "IlmnID",
  "ID"
)

probe.column <- intersect(
  possible.probe.columns,
  colnames(epicv2.annotation)
)

if (length(probe.column) > 0L) {
  
  probe.column <- probe.column[1]
  
  epicv2.annotation$Probe_ID_EPICv2 <- as.character(
    epicv2.annotation[[probe.column]]
  )
  
} else {
  
  ## Fallback to names from the GRanges object.
  epicv2.annotation$Probe_ID_EPICv2 <- names(
    epicv2.gr
  )
}

if (
  all(
    is.na(epicv2.annotation$Probe_ID_EPICv2)
  )
) {
  
  stop(
    "Could not obtain EPICv2 probe identifiers."
  )
}


############################################################
## 12. Detect gene annotation column
############################################################

possible.gene.columns <- c(
  "geneNames",
  "GeneNames",
  "geneName",
  "GeneName",
  "UCSC_RefGene_Name",
  "SYMBOL",
  "Gene",
  "Genes"
)

gene.column <- intersect(
  possible.gene.columns,
  colnames(epicv2.annotation)
)

if (length(gene.column) == 0L) {
  
  gene.like.columns <- colnames(epicv2.annotation)[
    grepl(
      "gene|symbol",
      colnames(epicv2.annotation),
      ignore.case = TRUE
    )
  ]
  
  stop(
    "No gene annotation column was detected.\n\n",
    "Gene-like columns:\n",
    paste(gene.like.columns, collapse = ", "),
    "\n\nAll columns:\n",
    paste(colnames(epicv2.annotation), collapse = ", ")
  )
}

gene.column <- gene.column[1]

cat(
  "\nGene annotation column selected:",
  gene.column,
  "\n"
)


############################################################
## 13. Create biological CpG identifiers
############################################################

epicv2.annotation$CpG <- stringr::str_extract(
  epicv2.annotation$Probe_ID_EPICv2,
  "cg[0-9]{8}"
)

epicv2.annotation$Gene_raw <- as.character(
  epicv2.annotation[[gene.column]]
)


############################################################
## 14. Retain the first annotated gene per probe
##
## This follows methylGSA's built-in getAnnot() behaviour:
## when multiple genes are separated by semicolons, the first
## gene is retained.
############################################################

first.gene <- function(x) {
  
  x <- as.character(x)
  
  if (
    is.na(x) ||
    trimws(x) == "" ||
    x == "." ||
    x == "-"
  ) {
    return(NA_character_)
  }
  
  ## Standardize separators.
  x <- gsub(
    "\\s*[,|/]\\s*",
    ";",
    x
  )
  
  gene <- strsplit(
    x,
    split = ";",
    fixed = TRUE
  )[[1]][1]
  
  gene <- trimws(gene)
  
  if (
    gene == "" ||
    gene == "." ||
    gene == "-" ||
    gene == "NA"
  ) {
    return(NA_character_)
  }
  
  gene
}

epicv2.annotation$Gene <- vapply(
  epicv2.annotation$Gene_raw,
  first.gene,
  FUN.VALUE = character(1)
)


############################################################
## 15. Create one unique gene mapping per biological CpG
##
## Several EPICv2 probe IDs can collapse to the same cg ID.
## methylGSA requires unique CpG row names.
############################################################

cpg.annotation.candidates <- epicv2.annotation %>%
  
  transmute(
    CpG = CpG,
    Gene = Gene,
    Probe_ID_EPICv2 = Probe_ID_EPICv2
  ) %>%
  
  filter(
    !is.na(CpG),
    CpG != "",
    !is.na(Gene),
    Gene != ""
  ) %>%
  
  arrange(
    CpG,
    Gene,
    Probe_ID_EPICv2
  )


############################################################
## 16. Resolve duplicate CpG mappings
##
## For each biological CpG, retain one gene mapping.
## If replicate probe designs have different genes, the first
## alphabetically ordered non-empty gene is retained.
############################################################

cpg.annotation.unique <- cpg.annotation.candidates %>%
  
  group_by(CpG) %>%
  
  summarise(
    
    UCSC_RefGene_Name = first(Gene),
    
    Number_of_EPICv2_annotations = n(),
    
    Number_of_unique_genes = n_distinct(Gene),
    
    All_candidate_genes = paste(
      sort(unique(Gene)),
      collapse = ";"
    ),
    
    .groups = "drop"
  )

stopifnot(
  anyDuplicated(cpg.annotation.unique$CpG) == 0L
)

cat(
  "\nUnique annotated biological CpGs:",
  nrow(cpg.annotation.unique),
  "\n"
)

cat(
  "CpGs with multiple candidate genes:",
  sum(cpg.annotation.unique$Number_of_unique_genes > 1),
  "\n"
)


############################################################
## 17. Restrict annotation to CpGs in your DMP table
############################################################

cpg.annotation.used <- cpg.annotation.unique %>%
  
  filter(
    CpG %in% names(cpg.pval)
  )

if (nrow(cpg.annotation.used) == 0L) {
  
  stop(
    "No overlap was found between DMP CpGs and EPICv2 annotation."
  )
}

cat(
  "DMP CpGs with gene annotation:",
  nrow(cpg.annotation.used),
  "\n"
)

cat(
  "DMP CpGs without gene annotation:",
  length(cpg.pval) - nrow(cpg.annotation.used),
  "\n"
)


############################################################
## 18. Construct FullAnnot manually
##
## Do not use prepareAnnot() here.
##
## FullAnnot requires:
## - row names = unique CpG IDs
## - Name
## - UCSC_RefGene_Name
############################################################

FullAnnot <- data.frame(
  
  Name = cpg.annotation.used$CpG,
  
  UCSC_RefGene_Name =
    cpg.annotation.used$UCSC_RefGene_Name,
  
  stringsAsFactors = FALSE,
  
  check.names = FALSE
)

rownames(FullAnnot) <- FullAnnot$Name

stopifnot(
  anyDuplicated(rownames(FullAnnot)) == 0L,
  all(rownames(FullAnnot) == FullAnnot$Name),
  !anyNA(FullAnnot$UCSC_RefGene_Name),
  all(FullAnnot$UCSC_RefGene_Name != "")
)

cat(
  "\nFullAnnot dimensions:",
  nrow(FullAnnot),
  "rows x",
  ncol(FullAnnot),
  "columns\n"
)

cat("\nExample FullAnnot rows:\n")
print(head(FullAnnot, 20))


############################################################
## 19. Restrict CpG p-values to FullAnnot
############################################################

common.cpgs <- intersect(
  names(cpg.pval),
  rownames(FullAnnot)
)

cpg.pval.used <- cpg.pval[
  common.cpgs
]

## Reorder FullAnnot to exactly match cpg.pval.
FullAnnot <- FullAnnot[
  names(cpg.pval.used),
  ,
  drop = FALSE
]

stopifnot(
  all(names(cpg.pval.used) == rownames(FullAnnot)),
  anyDuplicated(names(cpg.pval.used)) == 0L
)

cat(
  "\nCpGs supplied to methylGSA:",
  length(cpg.pval.used),
  "\n"
)

cat(
  "Unique genes represented:",
  length(unique(FullAnnot$UCSC_RefGene_Name)),
  "\n"
)


############################################################
## 20. Save annotation files
############################################################

write.csv(
  cpg.statistics,
  file.path(
    annotation.dir,
    "Analysis2_All_CpG_Pvalues.csv"
  ),
  row.names = FALSE
)

write.csv(
  cpg.annotation.unique,
  file.path(
    annotation.dir,
    "EPICv2_All_Unique_CpG_Gene_Annotations.csv"
  ),
  row.names = FALSE
)

write.csv(
  cpg.annotation.used,
  file.path(
    annotation.dir,
    "Analysis2_EPICv2_CpG_Gene_Annotations_Used.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    CpG = names(cpg.pval.used),
    P.Value = as.numeric(cpg.pval.used)
  ),
  file.path(
    annotation.dir,
    "Analysis2_CpG_Pvalues_Used_By_methylGSA.csv"
  ),
  row.names = FALSE
)

write.csv(
  FullAnnot,
  file.path(
    annotation.dir,
    "Analysis2_EPICv2_FullAnnot.csv"
  ),
  row.names = FALSE
)

saveRDS(
  FullAnnot,
  file.path(
    annotation.dir,
    "Analysis2_EPICv2_FullAnnot.rds"
  )
)

saveRDS(
  cpg.pval.used,
  file.path(
    annotation.dir,
    "Analysis2_CpG_Pvalues_Used_By_methylGSA.rds"
  )
)


############################################################
## 21. Function to run methylglm
##
## array.type is not needed because FullAnnot is supplied.
############################################################

run.methylglm <- function(
    gs.type,
    cpg.vector,
    annotation.object
) {
  
  cat(
    "\nRunning methylglm:",
    gs.type,
    "\n"
  )
  
  result <- methylGSA::methylglm(
    
    cpg.pval = cpg.vector,
    
    FullAnnot = annotation.object,
    
    GS.type = gs.type,
    
    minsize = 10,
    
    maxsize = 500,
    
    parallel = FALSE
  )
  
  result <- as.data.frame(
    result,
    row.names = NULL
  )
  
  if (!"Description" %in% colnames(result)) {
    result$Description <- as.character(result$ID)
  }
  
  result$ID <- as.character(result$ID)
  result$Description <- as.character(result$Description)
  result$Size <- as.numeric(result$Size)
  result$pvalue <- as.numeric(result$pvalue)
  result$padj <- as.numeric(result$padj)
  
  result <- result[
    order(
      result$pvalue,
      result$padj
    ),
    ,
    drop = FALSE
  ]
  
  rownames(result) <- NULL
  
  cat(
    gs.type,
    "completed:",
    nrow(result),
    "gene sets tested\n"
  )
  
  result
}


############################################################
## 22. Run GO
############################################################

go.results <- run.methylglm(
  
  gs.type = "GO",
  
  cpg.vector = cpg.pval.used,
  
  annotation.object = FullAnnot
)


############################################################
## 23. Run KEGG
############################################################

kegg.results <- run.methylglm(
  
  gs.type = "KEGG",
  
  cpg.vector = cpg.pval.used,
  
  annotation.object = FullAnnot
)


############################################################
## 24. Run Reactome
############################################################

reactome.results <- run.methylglm(
  
  gs.type = "Reactome",
  
  cpg.vector = cpg.pval.used,
  
  annotation.object = FullAnnot
)


############################################################
## 25. Add database and significance labels
############################################################

prepare.results <- function(
    result,
    database
) {
  
  result %>%
    
    mutate(
      
      Database = database,
      
      Significance = case_when(
        
        !is.na(padj) & padj < 0.001 ~
          "FDR < 0.001",
        
        !is.na(padj) & padj < 0.01 ~
          "FDR < 0.01",
        
        !is.na(padj) & padj < 0.05 ~
          "FDR < 0.05",
        
        TRUE ~
          "Not significant"
      )
    ) %>%
    
    arrange(
      pvalue,
      padj
    )
}

go.results <- prepare.results(
  go.results,
  "GO"
)

kegg.results <- prepare.results(
  kegg.results,
  "KEGG"
)

reactome.results <- prepare.results(
  reactome.results,
  "Reactome"
)


############################################################
## 26. Significant results
############################################################

go.significant <- go.results %>%
  
  filter(
    !is.na(padj),
    padj < 0.05
  )

kegg.significant <- kegg.results %>%
  
  filter(
    !is.na(padj),
    padj < 0.05
  )

reactome.significant <- reactome.results %>%
  
  filter(
    !is.na(padj),
    padj < 0.05
  )


############################################################
## 27. Save result tables
############################################################

write.csv(
  go.results,
  file.path(
    table.dir,
    "Analysis2_methylGSA_GO_All.csv"
  ),
  row.names = FALSE
)

write.csv(
  kegg.results,
  file.path(
    table.dir,
    "Analysis2_methylGSA_KEGG_All.csv"
  ),
  row.names = FALSE
)

write.csv(
  reactome.results,
  file.path(
    table.dir,
    "Analysis2_methylGSA_Reactome_All.csv"
  ),
  row.names = FALSE
)

write.csv(
  go.significant,
  file.path(
    table.dir,
    "Analysis2_methylGSA_GO_FDR05.csv"
  ),
  row.names = FALSE
)

write.csv(
  kegg.significant,
  file.path(
    table.dir,
    "Analysis2_methylGSA_KEGG_FDR05.csv"
  ),
  row.names = FALSE
)

write.csv(
  reactome.significant,
  file.path(
    table.dir,
    "Analysis2_methylGSA_Reactome_FDR05.csv"
  ),
  row.names = FALSE
)

all.results <- bind_rows(
  go.results,
  kegg.results,
  reactome.results
)

write.csv(
  all.results,
  file.path(
    table.dir,
    "Analysis2_methylGSA_All_Databases.csv"
  ),
  row.names = FALSE
)


############################################################
## 28. Save top 25 tables
############################################################

write.csv(
  head(go.results, 25),
  file.path(
    table.dir,
    "Analysis2_methylGSA_GO_Top25.csv"
  ),
  row.names = FALSE
)

write.csv(
  head(kegg.results, 25),
  file.path(
    table.dir,
    "Analysis2_methylGSA_KEGG_Top25.csv"
  ),
  row.names = FALSE
)

write.csv(
  head(reactome.results, 25),
  file.path(
    table.dir,
    "Analysis2_methylGSA_Reactome_Top25.csv"
  ),
  row.names = FALSE
)


############################################################
## 29. Summary table
############################################################

summary.table <- data.frame(
  
  Database = c(
    "GO",
    "KEGG",
    "Reactome"
  ),
  
  Gene_sets_tested = c(
    nrow(go.results),
    nrow(kegg.results),
    nrow(reactome.results)
  ),
  
  Raw_P_less_than_0.05 = c(
    
    sum(
      go.results$pvalue < 0.05,
      na.rm = TRUE
    ),
    
    sum(
      kegg.results$pvalue < 0.05,
      na.rm = TRUE
    ),
    
    sum(
      reactome.results$pvalue < 0.05,
      na.rm = TRUE
    )
  ),
  
  FDR_less_than_0.05 = c(
    
    nrow(go.significant),
    
    nrow(kegg.significant),
    
    nrow(reactome.significant)
  )
)

write.csv(
  summary.table,
  file.path(
    table.dir,
    "Analysis2_methylGSA_Summary.csv"
  ),
  row.names = FALSE
)

cat("\nEnrichment summary:\n")
print(summary.table)


############################################################
## 30. Publication-ready plot function
##
## If FDR-significant pathways exist:
## plot up to 20 significant pathways.
##
## Otherwise:
## plot the top 20 pathways by raw p-value and label the
## result as exploratory.
############################################################

make.enrichment.plot <- function(
    result,
    database.name,
    number = 20
) {
  
  significant <- result %>%
    
    filter(
      !is.na(padj),
      padj < 0.05
    )
  
  if (nrow(significant) > 0L) {
    
    plot.data <- significant %>%
      
      arrange(
        padj,
        pvalue
      ) %>%
      
      slice_head(
        n = number
      )
    
    plot.data$PlotP <- plot.data$padj
    
    x.label <- expression(
      -log[10]("FDR-adjusted P value")
    )
    
    subtitle.text <- paste0(
      nrow(significant),
      " pathway(s) passed FDR < 0.05"
    )
    
  } else {
    
    plot.data <- result %>%
      
      filter(
        !is.na(pvalue)
      ) %>%
      
      arrange(
        pvalue
      ) %>%
      
      slice_head(
        n = number
      )
    
    plot.data$PlotP <- plot.data$pvalue
    
    x.label <- expression(
      -log[10]("raw P value")
    )
    
    subtitle.text <- paste0(
      "No pathway passed FDR < 0.05; ",
      "top pathways shown by raw P value"
    )
  }
  
  if (nrow(plot.data) == 0L) {
    return(NULL)
  }
  
  plot.data <- plot.data %>%
    
    mutate(
      
      PlotP = pmax(
        PlotP,
        .Machine$double.xmin
      ),
      
      MinusLog10P = -log10(
        PlotP
      ),
      
      Description_wrapped = stringr::str_wrap(
        Description,
        width = 50
      ),
      
      Description_wrapped =
        forcats::fct_reorder(
          Description_wrapped,
          MinusLog10P
        )
    )
  
  ggplot(
    plot.data,
    aes(
      x = MinusLog10P,
      y = Description_wrapped,
      size = Size,
      colour = PlotP
    )
  ) +
    
    geom_point(
      alpha = 0.9
    ) +
    
    scale_size_continuous(
      name = "Gene-set size",
      range = c(3.5, 10)
    ) +
    
    scale_colour_viridis_c(
      name = "P value",
      option = "magma",
      direction = -1,
      trans = "log10",
      labels = scales::label_scientific(
        digits = 2
      )
    ) +
    
    labs(
      title = paste0(
        database.name,
        " enrichment"
      ),
      subtitle = subtitle.text,
      x = x.label,
      y = NULL,
      caption = paste0(
        "methylGSA methylglm; official EPICv2 hg38 annotation; ",
        "gene-set size restricted to 10–500 genes"
      )
    ) +
    
    theme_classic(
      base_size = 12
    ) +
    
    theme(
      
      plot.title = element_text(
        face = "bold",
        size = 15
      ),
      
      plot.subtitle = element_text(
        size = 10.5,
        margin = margin(
          b = 10
        )
      ),
      
      axis.title.x = element_text(
        face = "bold",
        margin = margin(
          t = 8
        )
      ),
      
      axis.text.x = element_text(
        colour = "black"
      ),
      
      axis.text.y = element_text(
        colour = "black",
        size = 9.5
      ),
      
      legend.title = element_text(
        face = "bold"
      ),
      
      plot.caption = element_text(
        size = 8,
        hjust = 0,
        margin = margin(
          t = 10
        )
      ),
      
      plot.margin = margin(
        12,
        20,
        12,
        12
      )
    )
}


############################################################
## 31. Create plots
############################################################

go.plot <- make.enrichment.plot(
  go.results,
  "Gene Ontology",
  number = 20
)

kegg.plot <- make.enrichment.plot(
  kegg.results,
  "KEGG",
  number = 20
)

reactome.plot <- make.enrichment.plot(
  reactome.results,
  "Reactome",
  number = 20
)


############################################################
## 32. Save publication figures
############################################################

save.figure <- function(
    plot.object,
    filename,
    width = 10,
    height = 8
) {
  
  if (is.null(plot.object)) {
    return(invisible(NULL))
  }
  
  ggsave(
    file.path(
      figure.dir,
      paste0(filename, ".pdf")
    ),
    plot.object,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf
  )
  
  ggsave(
    file.path(
      figure.dir,
      paste0(filename, ".tiff")
    ),
    plot.object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  ggsave(
    file.path(
      figure.dir,
      paste0(filename, ".png")
    ),
    plot.object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

save.figure(
  go.plot,
  "Figure_Analysis2_methylGSA_GO"
)

save.figure(
  kegg.plot,
  "Figure_Analysis2_methylGSA_KEGG"
)

save.figure(
  reactome.plot,
  "Figure_Analysis2_methylGSA_Reactome"
)


############################################################
## 33. Combined figure
############################################################

available.plots <- Filter(
  Negate(is.null),
  list(
    go.plot,
    kegg.plot,
    reactome.plot
  )
)

if (length(available.plots) > 0L) {
  
  combined.plot <- patchwork::wrap_plots(
    available.plots,
    ncol = 1,
    guides = "collect"
  ) +
    
    patchwork::plot_annotation(
      
      title = paste0(
        "Pathway enrichment of CP-associated ",
        "DNA methylation signals"
      ),
      
      subtitle = paste0(
        "Analysis 2: ComBat Company; limma adjusted for ",
        "Sentrix ID, age, gender and UniLIFE19 cell proportions"
      ),
      
      theme = theme(
        
        plot.title = element_text(
          face = "bold",
          size = 17
        ),
        
        plot.subtitle = element_text(
          size = 11
        )
      )
    ) &
    
    theme(
      legend.position = "right"
    )
  
  save.figure(
    combined.plot,
    "Figure_Analysis2_methylGSA_Combined",
    width = 11,
    height = 20
  )
}


############################################################
## 34. Save R objects
############################################################

saveRDS(
  go.results,
  file.path(
    output.dir,
    "Analysis2_methylGSA_GO_Result.rds"
  )
)

saveRDS(
  kegg.results,
  file.path(
    output.dir,
    "Analysis2_methylGSA_KEGG_Result.rds"
  )
)

saveRDS(
  reactome.results,
  file.path(
    output.dir,
    "Analysis2_methylGSA_Reactome_Result.rds"
  )
)


############################################################
## 35. Save run information
############################################################

capture.output(
  {
    
    cat("methylGSA EPICv2 analysis\n")
    cat("==========================\n\n")
    
    cat("Input file:\n")
    cat(dmp.file, "\n\n")
    
    cat("methylGSA version:\n")
    cat(
      as.character(
        packageVersion("methylGSA")
      ),
      "\n\n"
    )
    
    cat("EPICv2 gene column:\n")
    cat(gene.column, "\n\n")
    
    cat("Input biological CpGs:\n")
    cat(length(cpg.pval), "\n\n")
    
    cat("CpGs with gene annotation:\n")
    cat(length(cpg.pval.used), "\n\n")
    
    cat("Unique genes:\n")
    cat(
      length(
        unique(
          FullAnnot$UCSC_RefGene_Name
        )
      ),
      "\n\n"
    )
    
    cat("Enrichment summary:\n")
    print(summary.table)
    
    cat("\nSession information:\n")
    print(sessionInfo())
  },
  
  file = file.path(
    log.dir,
    "Analysis2_methylGSA_Run_Information.txt"
  )
)


############################################################
## 36. Display top results
############################################################

cat("\nTop GO pathways:\n")

print(
  go.results %>%
    
    select(
      ID,
      Description,
      Size,
      pvalue,
      padj
    ) %>%
    
    slice_head(
      n = 15
    )
)

cat("\nTop KEGG pathways:\n")

print(
  kegg.results %>%
    
    select(
      ID,
      Description,
      Size,
      pvalue,
      padj
    ) %>%
    
    slice_head(
      n = 15
    )
)

cat("\nTop Reactome pathways:\n")

print(
  reactome.results %>%
    
    select(
      ID,
      Description,
      Size,
      pvalue,
      padj
    ) %>%
    
    slice_head(
      n = 15
    )
)


############################################################
## 37. Final message
############################################################

cat("\n")
cat("============================================================\n")
cat("methylGSA EPICv2 analysis completed\n")
cat("============================================================\n")

cat("\nResults:\n")
cat(output.dir, "\n")

cat("\nTables:\n")
cat(table.dir, "\n")

cat("\nFigures:\n")
cat(figure.dir, "\n")

cat("\nAnnotation:\n")
cat(annotation.dir, "\n")

cat("============================================================\n")
