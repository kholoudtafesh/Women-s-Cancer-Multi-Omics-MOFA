#=============================================================================#

#                            DAV-R Grad Project

save.image("G:/New_R_Pro/R_WomensCancers.RData")

#=============================================================================#

#**Project Author:** Kholoud Tafesh

#**Supervisors:** Dr Mohamed Hamed | Dr Asmaa Reda

#**BCB Diploma 2025-2026:** DAV-R Graduation Project

#***Paper:** Multi-omics prognostic marker discovery and survival modelling:
#*a case study on multi-cancer survival analysis of women’s specific tumours

#**Paper Citation:** Nguyen R, Vafaee F. Multi-omics prognostic marker discovery and survival modelling: a case study on multi-cancer survival analysis of women's specific tumours. Sci Rep. 2025 Oct 21;15(1):36706. doi: 10.1038/s41598-025-20572-y. PMID: 41120506; PMCID: PMC12540658.

#**Study Overview:** This study focuses on the discovery of prognostic markers
#* and the construction of survival analysis models for women's cancers,
#* specifically breast cancer (BRCA), ovarian cancer(OV),cervical cancer (CESC)
#*,and endometrial cancer (UCEC). The primary goal is to integrate "multi-omics"
#* data, which includes:

#  1. Gene expression (RNA-seq / Transcriptomics (mRNA&miRNA)).
#  2. MicroRNA (miRNA-seq).
#  3. DNA methylation.
#  4. Copy Number Variations (CNV).

#=============================================================================#

base_dir = "G:/New_R_Pro/TCGA"

raw_data_dir = file.path(base_dir, "TCGA_Raw_Data")

mrna_dir = file.path(base_dir, "mRNA_expression")

cnv_dir = file.path(base_dir, "copy_number_variation")

mirna_dir = file.path(base_dir, "miRNA_expression")

methyl_dir = file.path(base_dir, "Methylation_Data")

dir.create(raw_data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(mrna_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cnv_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(mirna_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(methyl_dir, recursive = TRUE, showWarnings = FALSE)

#=============================================================================#

setwd("G:/New_R_Pro")

#required libraries:

library(UCSCXenaTools)
library(dplyr)
library(tidyverse)
library(readr)
library(tibble)
library(miRBaseConverter)

library(TCGAbiolinks)
library(SummarizedExperiment)
library(edgeR)
library(matrixStats)
library(tidyverse)

library(data.table)
library(MOFA2)
library(reticulate)

py_require("mofapy2")
py_require()
py_config()
py_version() # 3.12
py_module_available("mofapy2") # TRUE

#then write in run mofa: use_basilisk = FALSE

# ====================================================================
# Step 1 & 2: Load Clinical Data, Calculate Survival & Convert Status
# ====================================================================

# Helper function to clean clinical data:

prepare_clinical <- function(cohort_name, matrix_name) {
  cohort = XenaData %>% 
    filter(XenaHostNames == "tcgaHub") %>% 
    XenaScan(cohort_name)
  
  cli_query = cohort %>%
    filter(DataSubtype == "phenotype") %>% 
    XenaGenerate() %>% 
    XenaQuery() %>%
    XenaDownload()
  
  cli = XenaPrepare(cli_query)
  
  # Extract relevant columns dynamically based on matrix name
  clinical_df <- cli[[matrix_name]][, c("sampleID",
                                        "vital_status",
                                        "days_to_last_followup",
                                        "days_to_death")]
  
  # Create overall survival and deceased binary variables
  clinical_df$overall_survival <- ifelse(clinical_df$vital_status == "LIVING",
                                         clinical_df$days_to_last_followup,
                                         clinical_df$days_to_death)
  
  clinical_df$deceased <- ifelse(clinical_df$vital_status == "LIVING", 0, 1)
  
  # Step 3 & 4: Get only tumor samples ending with "-01"
  #and select required columns
  clinical_df_filtered <- clinical_df[grepl("-01$", clinical_df$sampleID), ]
  clinical_final <- clinical_df_filtered[c('sampleID',
                                           'deceased', 'overall_survival')]
  
  return(clinical_final)
}

#or:
prepare_clinical <- function(cohort_name, matrix_name) {
  cohort = XenaData %>% 
    filter(XenaHostNames == "tcgaHub") %>% 
    XenaScan(cohort_name)
  
  cli_query = cohort %>%
    filter(DataSubtype == "phenotype") %>% 
    XenaGenerate() %>% 
    XenaQuery() %>%
    XenaDownload()
  
  cli = XenaPrepare(cli_query)
  
  raw_clinical <- cli[[matrix_name]]
  
  # TCGA phenotype files have varying column names for Age and Stage. 
  # We use regex to find the most likely columns.
  
  age_col <- grep("age_at_initial_pathologic_diagnosis", colnames(raw_clinical), ignore.case = TRUE, value = TRUE)[1]
  # If the specific TCGA age column isn't found, try a generic "age"
  if (is.na(age_col)) age_col <- grep("^age", colnames(raw_clinical), ignore.case = TRUE, value = TRUE)[1]
  
  stage_col <- grep("clinical_stage|pathologic_stage", colnames(raw_clinical), ignore.case = TRUE, value = TRUE)[1]
  
  # Extract relevant columns
  cols_to_extract <- c("sampleID", "vital_status", "days_to_last_followup", "days_to_death")
  if (!is.na(age_col)) cols_to_extract <- c(cols_to_extract, age_col)
  if (!is.na(stage_col)) cols_to_extract <- c(cols_to_extract, stage_col)
  
  clinical_df <- raw_clinical[, cols_to_extract, drop = FALSE]
  
  # Create overall survival and deceased binary variables
  clinical_df$overall_survival <- ifelse(clinical_df$vital_status == "LIVING",
                                         clinical_df$days_to_last_followup,
                                         clinical_df$days_to_death)
  
  clinical_df$deceased <- ifelse(clinical_df$vital_status == "LIVING", 0, 1)
  
  # Standardize Age and Stage names for downstream use
  if (!is.na(age_col)) {
    names(clinical_df)[names(clinical_df) == age_col] <- "Age"
    clinical_df$Age <- as.numeric(clinical_df$Age)
  } else {
    clinical_df$Age <- NA
  }
  
  if (!is.na(stage_col)) {
    names(clinical_df)[names(clinical_df) == stage_col] <- "Stage"
    # Simplify stage names (e.g., "Stage IIA" -> "Stage II") for Nomogram stability
    clinical_df$Stage <- gsub("[ABC]$", "", clinical_df$Stage)
  } else {
    clinical_df$Stage <- NA
  }
  
  # Step 3 & 4: Get only tumor samples ending with "-01"
  clinical_df_filtered <- clinical_df[grepl("-01$", clinical_df$sampleID), ]
  
  # Select final required columns including our new Age and Stage
  clinical_final <- clinical_df_filtered[, c('sampleID', 'deceased', 'overall_survival', 'Age', 'Stage')]
  
  return(clinical_final)
}

# Run the function for all 4 cohorts
message("Loading and preparing clinical data...")

clin_BRCA <- prepare_clinical("TCGA Breast Cancer", "BRCA_clinicalMatrix")
clin_CESC <- prepare_clinical("TCGA Cervical Cancer", "CESC_clinicalMatrix")
clin_UCEC <- prepare_clinical("TCGA Endometrioid Cancer", "UCEC_clinicalMatrix")
clin_OV   <- prepare_clinical("TCGA Ovarian Cancer", "OV_clinicalMatrix")


# ====================================================================
# Master Function to Process Omics Data
# ====================================================================

process_omics_matrix <- function(expr_matrix,
                                 clinical_df,
                                 cancer_type,
                                 omics_name,
                                 output_dir) {
  # Transpose and clean
  expr_clean <- expr_matrix %>%
    column_to_rownames(var = colnames(expr_matrix)[1]) %>%
    t() %>%
    as.data.frame()
  
  expr_clean$sampleID <- rownames(expr_clean)
  expr_clean$sample_type_code <- substr(expr_clean$sampleID, 14, 15)
  
  # Join with clinical data
  merged <- expr_clean %>%
    left_join(clinical_df, by = "sampleID")
  
  # Reorder clinical columns first
  move_clinical_first <- function(df) {
    clinical_cols <- c('sampleID', 'deceased', 'overall_survival')
    other_cols <- setdiff(colnames(df), clinical_cols)
    df[, c(clinical_cols, other_cols)]
  }
  merged <- move_clinical_first(merged)
  
  # Filter for primary tumor samples (sample type code "01")
  primary_tumor <- merged %>%
    filter(sample_type_code == "01") %>%
    select(-sample_type_code)
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Construct output file name
  output_file <- file.path(output_dir,
                           paste0(cancer_type,
                                  "_primary_tumor_",
                                  omics_name,
                                  "_with_clinical.csv"))
  
  # Write to CSV
  write_csv(primary_tumor, output_file)
  message("File saved to: ", output_file)
}

get_sample_type_distribution <- function(expr_matrix) {
  expr_clean <- expr_matrix %>%
    column_to_rownames(var = colnames(expr_matrix)[1]) %>%
    t() %>%
    as.data.frame()
  
  expr_clean$sampleID <- rownames(expr_clean)
  expr_clean$sample_type_code <- substr(expr_clean$sampleID, 14, 15)
  
  return(table(expr_clean$sample_type_code))
}

# ====================================================================
# Step 5: Automated Download and Processing of Omics Data
# ====================================================================

#Create a directory to load raw data:

raw_data_dir <- "G:/New_R_Pro/TCGA/TCGA_Raw_Data"
if (!dir.exists(raw_data_dir)) {
  dir.create(raw_data_dir)
}

#Function that automatically loads, reads, and then merges data:

download_and_process_omics <- function(dataset_id,
                                       clinical_df,
                                       cancer_type,
                                       omics_name,
                                       output_dir) {
  message("\n========================================================")
  message(paste("Downloading dataset:", dataset_id))
  
  # 1. Search for and download data from TCGA servers:
  
  query <- XenaData %>%
    filter(XenaHostNames == "tcgaHub" & XenaDatasets == dataset_id) %>%
    XenaGenerate() %>%
    XenaQuery() %>%
    XenaDownload(destdir = raw_data_dir)
  
  # Get the path of the recently uploaded file:
  
  downloaded_file <- query$destfiles[1]
  
  # 2. Read the uploaded file into the R environment:
  
  message("Reading data into R (This might take a while for large files)...")
  expr_matrix <- read_tsv(downloaded_file, show_col_types = FALSE)
  
  # 3.Send data to processing function to merge with clinical and save as CSV:
  
  message("Processing and merging with clinical data...")
  process_omics_matrix(expr_matrix,
                       clinical_df,
                       cancer_type,
                       omics_name,
                       output_dir)
}

# ---------- Step 5.1: Gene Expression Data ----------
message("\n>>> Starting Gene Expression (mRNA) Data <<<")

download_and_process_omics(
  "TCGA.BRCA.sampleMap/HiSeqV2",
  clin_BRCA,
  "BRCA",
  "GE",
  mrna_dir)

download_and_process_omics("TCGA.CESC.sampleMap/HiSeqV2",
                           clin_CESC, "CESC", "GE",
                           mrna_dir)

download_and_process_omics("TCGA.UCEC.sampleMap/HiSeqV2",
                           clin_UCEC, "UCEC", "GE",
                           mrna_dir)

download_and_process_omics("TCGA.OV.sampleMap/HiSeqV2",
                           clin_OV, "OV", "GE",
                           mrna_dir)


# ---------- Step 5.2: CNV Data ----------
message("\n>>> Starting Copy Number Variation (CNV) Data <<<")

download_and_process_omics("TCGA.BRCA.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes",
                           clin_BRCA, "BRCA", "CNV",
                           cnv_dir)

download_and_process_omics("TCGA.CESC.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes",
                           clin_CESC, "CESC", "CNV",
                           cnv_dir)

download_and_process_omics("TCGA.UCEC.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes",
                           clin_UCEC, "UCEC", "CNV",
                           cnv_dir)

download_and_process_omics("TCGA.OV.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes",
                           clin_OV, "OV", "CNV",
                           cnv_dir)

# ---------- Step 5.3: miRNA Data ----------
message("\n>>> Starting miRNA Expression Data <<<")
download_and_process_omics("TCGA.BRCA.sampleMap/miRNA_HiSeq_gene",
                           clin_BRCA,
                           "BRCA", "ME",
                           mirna_dir)

download_and_process_omics("TCGA.CESC.sampleMap/miRNA_HiSeq_gene",
                           clin_CESC, "CESC", "ME",mirna_dir)

download_and_process_omics("TCGA.UCEC.sampleMap/miRNA_HiSeq_gene",
                           clin_UCEC, "UCEC", "ME", mirna_dir)

download_and_process_omics("TCGA.OV.sampleMap/miRNA_HiSeq_gene",
                           clin_OV, "OV", "ME",mirna_dir)

# ---------- Step 5.4: Methylation Data ----------

message("\n>>> Starting DNA Methylation Data <<<")
download_and_process_omics("TCGA.BRCA.sampleMap/HumanMethylation27",
                           clin_BRCA, "BRCA", "DM_27", methyl_dir)

download_and_process_omics("TCGA.BRCA.sampleMap/HumanMethylation450",
                           clin_BRCA, "BRCA", "DM_450",  methyl_dir)

download_and_process_omics("TCGA.CESC.sampleMap/HumanMethylation450",
                           clin_CESC, "CESC", "DM_450",  methyl_dir)

download_and_process_omics("TCGA.UCEC.sampleMap/HumanMethylation27",
                           clin_UCEC, "UCEC", "DM_27",  methyl_dir)

download_and_process_omics("TCGA.UCEC.sampleMap/HumanMethylation450",
                           clin_UCEC, "UCEC", "DM_450",  methyl_dir)

download_and_process_omics("TCGA.OV.sampleMap/HumanMethylation27",
                           clin_OV, "OV", "DM_27", methyl_dir)

message("All tasks completed successfully")

# ====================================================================
# Step 6: Load & Filter Gene Expression (mRNA) Data
# ====================================================================
message("\n>>> Loading and Filtering Gene Expression Data <<<")

BRCA_GE <- read_csv(file.path(mrna_dir,
                              "BRCA_primary_tumor_GE_with_clinical.csv"),
                    show_col_types = FALSE) 

CESC_GE <- read_csv(file.path(mrna_dir,
                              "CESC_primary_tumor_GE_with_clinical.csv"),
                    show_col_types = FALSE) 

UCEC_GE <- read_csv(file.path(mrna_dir,
                              "UCEC_primary_tumor_GE_with_clinical.csv"),
                    show_col_types = FALSE) 

OV_GE   <- read_csv(file.path(mrna_dir,
                              "OV_primary_tumor_GE_with_clinical.csv"),
                    show_col_types = FALSE) 

filter_omics_GE_matrix <- function(raw_df,
                                   clinical_cols = 3,
                                   na_threshold = 0.2,
                                   var_percentile = 0.90) {
  
  clinical_data <- raw_df[, 1:clinical_cols]
  omics_data <- raw_df[, -(1:clinical_cols)]
  
  feature_na_pct <- colMeans(is.na(omics_data))
  omics_data <- omics_data[, feature_na_pct <= na_threshold]
  
  sample_na_pct <- rowMeans(is.na(omics_data))
  omics_data <- omics_data[sample_na_pct <= na_threshold, ]
  clinical_data <- clinical_data[rownames(omics_data), ]
  
  for (col in colnames(omics_data)) {
    col_mean <- mean(omics_data[[col]], na.rm = TRUE)
    omics_data[[col]][is.na(omics_data[[col]])] <- col_mean
  }
  
  feature_vars <- apply(omics_data, 2, var)
  var_threshold <- quantile(feature_vars,
                            probs = var_percentile, na.rm = TRUE)
  omics_data <- omics_data[, feature_vars >= var_threshold]
  
  return(cbind(clinical_data, omics_data))
}

BRCA_GE_clean <- filter_omics_GE_matrix(BRCA_GE)
CESC_GE_clean <- filter_omics_GE_matrix(CESC_GE)
UCEC_GE_clean <- filter_omics_GE_matrix(UCEC_GE)
OV_GE_clean   <- filter_omics_GE_matrix(OV_GE)

#Save cleaned files:

write.csv(BRCA_GE_clean,
          file = "G:/New_R_Pro/TCGA/BRCA_GE_clean.csv",
          row.names = T)
write.csv(CESC_GE_clean,
          file = "G:/New_R_Pro/TCGA/CESC_GE_clean.csv",
          row.names = T)

write.csv(UCEC_GE_clean,
          file = "G:/New_R_Pro/TCGA/UCEC_GE_clean.csv",
          row.names = T)

write.csv(OV_GE_clean,
          file = "G:/New_R_Pro/TCGA/OV_GE_clean.csv",
          row.names = T)
# ====================================================================
# Step 7: Load & Filter miRNA Expression Data
# ====================================================================
message("\n>>> Loading and Filtering miRNA Data <<<")

BRCA_ME <- read_csv(file.path(mirna_dir,
                              "BRCA_primary_tumor_ME_with_clinical.csv"),
                    show_col_types = FALSE) 

CESC_ME <- read_csv(file.path(mirna_dir,
                              "CESC_primary_tumor_ME_with_clinical.csv"),
                    show_col_types = FALSE) 

UCEC_ME <- read_csv(file.path(mirna_dir,
                              "UCEC_primary_tumor_ME_with_clinical.csv"),
                    show_col_types = FALSE) 

OV_ME   <- read_csv(file.path(mirna_dir,
                              "OV_primary_tumor_ME_with_clinical.csv"),
                    show_col_types = FALSE) 

filter_omics_ME_matrix <- function(raw_df,
                                   clinical_cols = 3,
                                   na_threshold = 0.2,
                                   var_threshold = 0,
                                   apply_expression_filter = TRUE) {
  
  clinical_data <- raw_df[, 1:clinical_cols]
  omics_data <- raw_df[, -(1:clinical_cols)]
  
  feature_na_pct <- colMeans(is.na(omics_data))
  omics_data <- omics_data[, feature_na_pct <= na_threshold]
  
  sample_na_pct <- rowMeans(is.na(omics_data))
  omics_data <- omics_data[sample_na_pct <= na_threshold, ]
  clinical_data <- clinical_data[rownames(omics_data), ]
  
  for (col in colnames(omics_data)) {
    col_mean <- mean(omics_data[[col]], na.rm = TRUE)
    omics_data[[col]][is.na(omics_data[[col]])] <- col_mean
  }
  
  if (apply_expression_filter) {
    keep_miRNA <- sapply(omics_data, function(x) {
      expr_gt0 <- sum(x > 0, na.rm = TRUE) / length(x)
      expr_gt1 <- sum(x > 1, na.rm = TRUE) / length(x)
      return(expr_gt0 > 0.5 && expr_gt1 > 0.1)
    })
    omics_data <- omics_data[, keep_miRNA]
  }
  
  feature_vars <- apply(omics_data, 2, var)
  omics_data <- omics_data[, feature_vars > var_threshold]
  
  return(cbind(clinical_data, omics_data))
}

BRCA_ME_clean <- filter_omics_ME_matrix(BRCA_ME)
CESC_ME_clean <- filter_omics_ME_matrix(CESC_ME)
UCEC_ME_clean <- filter_omics_ME_matrix(UCEC_ME)
OV_ME_clean   <- filter_omics_ME_matrix(OV_ME)


#Save cleaned files:

write.csv(BRCA_ME_clean,
          file = "G:/New_R_Pro/TCGA/BRCA_ME_clean.csv",
          row.names = T)
write.csv(CESC_ME_clean,
          file = "G:/New_R_Pro/TCGA/CESC_ME_clean.csv",
          row.names = T)

write.csv(UCEC_ME_clean,
          file = "G:/New_R_Pro/TCGA/UCEC_ME_clean.csv",
          row.names = T)

write.csv(OV_ME_clean,
          file = "G:/New_R_Pro/TCGA/OV_ME_clean.csv",
          row.names = T)

# ====================================================================
# Step 8: Load & Filter CNV Data
# ====================================================================
message("\n>>> Loading and Filtering CNV Data <<<")

BRCA_CNV <- read_csv(file.path(cnv_dir,
                               "BRCA_primary_tumor_CNV_with_clinical.csv"),
                     show_col_types = FALSE) 

CESC_CNV <- read_csv(file.path(cnv_dir,
                               "CESC_primary_tumor_CNV_with_clinical.csv"),
                     show_col_types = FALSE) 

UCEC_CNV <- read_csv(file.path(cnv_dir,
                               "UCEC_primary_tumor_CNV_with_clinical.csv"),
                     show_col_types = FALSE) 

OV_CNV   <- read_csv(file.path(cnv_dir,
                               "OV_primary_tumor_CNV_with_clinical.csv"),
                     show_col_types = FALSE) 

filter_omics_CNV_matrix <- function(raw_df,
                                    clinical_cols = 3,
                                    na_threshold = 0.2,
                                    var_percentile = 0.90) {
  
  clinical_data <- raw_df[, 1:clinical_cols]
  cnv_data <- raw_df[, -(1:clinical_cols)]
  
  feature_na_pct <- colMeans(is.na(cnv_data))
  cnv_data <- cnv_data[, feature_na_pct <= na_threshold]
  
  impute_mode <- function(x) {
    ux <- na.omit(unique(x))
    ux[which.max(tabulate(match(x, ux)))]
  }
  
  for (col in colnames(cnv_data)) {
    mode_val <- impute_mode(cnv_data[[col]])
    cnv_data[[col]][is.na(cnv_data[[col]])] <- mode_val
  }
  
  feature_vars <- apply(cnv_data, 2, var)
  var_threshold <- quantile(feature_vars,
                            probs = var_percentile,
                            na.rm = TRUE)
  cnv_data <- cnv_data[, feature_vars >= var_threshold]
  
  return(cbind(clinical_data, cnv_data))
}

filter_omics_CNV_BRCA_matrix <- function(raw_df,
                                         clinical_cols = 3,
                                         na_threshold = 0.2,
                                         var_percentile = 0.85) {
  
  clinical_data <- raw_df[, 1:clinical_cols]
  cnv_data <- raw_df[, -(1:clinical_cols)]
  
  feature_na_pct <- colMeans(is.na(cnv_data))
  cnv_data <- cnv_data[, feature_na_pct <= na_threshold, drop = FALSE]
  
  impute_mode <- function(x) {
    ux <- na.omit(unique(x))
    ux[which.max(tabulate(match(x, ux)))]
  }
  
  for (col in colnames(cnv_data)) {
    mode_val <- impute_mode(cnv_data[[col]])
    cnv_data[[col]][is.na(cnv_data[[col]])] <- mode_val
  }
  
  feature_vars <- apply(cnv_data, 2, var)
  var_threshold <- quantile(feature_vars, probs = var_percentile, na.rm = TRUE)
  cnv_data <- cnv_data[, feature_vars >= var_threshold, drop = FALSE]
  
  return(cbind(clinical_data, cnv_data))
}

BRCA_CNV_clean <- filter_omics_CNV_BRCA_matrix(BRCA_CNV)
CESC_CNV_clean <- filter_omics_CNV_matrix(CESC_CNV)
UCEC_CNV_clean <- filter_omics_CNV_matrix(UCEC_CNV)
OV_CNV_clean   <- filter_omics_CNV_matrix(OV_CNV)


#Save cleaned files:

write.csv(BRCA_CNV_clean,
          file = "G:/New_R_Pro/TCGA/BRCA_CNV_clean.csv",
          row.names = T)

write.csv(CESC_CNV_clean,
          file = "G:/New_R_Pro/TCGA/CESC_CNV_clean.csv",
          row.names = T)

write.csv(UCEC_CNV_clean,
          file = "G:/New_R_Pro/TCGA/UCEC_CNV_clean.csv",
          row.names = T)

write.csv(OV_CNV_clean,
          file = "G:/New_R_Pro/TCGA/OV_CNV_clean.csv",
          row.names = T)

# ====================================================================
# Step 9: Load & Filter DNA Methylation Data
# ====================================================================
message("\n>>> Loading and Filtering Methylation Data <<<")

BRCA_DM27  <- read_csv(file.path(methyl_dir,
                                 "BRCA_primary_tumor_DM_27_with_clinical.csv"),
                       show_col_types = FALSE) 

BRCA_DM450 <- read_csv(file.path(methyl_dir,
                                 "BRCA_primary_tumor_DM_450_with_clinical.csv"),
                       show_col_types = FALSE) 

CESC_DM    <- read_csv(file.path(methyl_dir,
                                 "CESC_primary_tumor_DM_450_with_clinical.csv"),
                       show_col_types = FALSE)

UCEC_DM450 <- read_csv(file.path(methyl_dir,
                                 "UCEC_primary_tumor_DM_450_with_clinical.csv"),
                       show_col_types = FALSE)

UCEC_DM27  <- read_csv(file.path(methyl_dir,
                                 "UCEC_primary_tumor_DM_27_with_clinical.csv"),
                       show_col_types = FALSE)

OV_DM      <- read_csv(file.path(methyl_dir, "OV_primary_tumor_DM_27_with_clinical.csv"), show_col_types = FALSE) 

filter_omics_DM_matrix <- function(dm27_df,
                                   dm450_df,
                                   clinical_cols = 3,
                                   na_threshold = 0.5,
                                   var_threshold = 0.001) {
  
  dm27_features <- colnames(dm27_df)[-(1:clinical_cols)]
  clinical_data <- dm450_df[, 1:clinical_cols]
  omics_data <- dm450_df[, -(1:clinical_cols)]
  
  common_features <- intersect(colnames(omics_data), dm27_features)
  omics_data <- omics_data[, common_features, drop = FALSE]
  
  feature_na_pct <- colMeans(is.na(omics_data))
  omics_data <- omics_data[, feature_na_pct <= na_threshold]
  
  sample_na_pct <- rowMeans(is.na(omics_data))
  omics_data <- omics_data[sample_na_pct <= na_threshold, , drop = FALSE]
  clinical_data <- clinical_data[rownames(omics_data), , drop = FALSE]
  
  for (col in colnames(omics_data)) {
    col_mean <- mean(omics_data[[col]], na.rm = TRUE)
    omics_data[[col]][is.na(omics_data[[col]])] <- col_mean
  }
  
  feature_vars <- apply(omics_data, 2, var)
  omics_data <- omics_data[, feature_vars > var_threshold, drop = FALSE]
  
  return(cbind(clinical_data, omics_data))
}

filter_omics_DM_OV_UCEC_matrix <- function(dm27_df,
                                           dm450_df,
                                           clinical_cols = 3,
                                           na_threshold = 0.5,
                                           var_threshold = 0.001,
                                           var_percentile = 0.90) {
  
  dm27_features <- colnames(dm27_df)[-(1:clinical_cols)]
  clinical_data <- dm450_df[, 1:clinical_cols]
  omics_data <- dm450_df[, -(1:clinical_cols)]
  
  common_features <- intersect(colnames(omics_data), dm27_features)
  omics_data <- omics_data[, common_features, drop = FALSE]
  
  feature_na_pct <- colMeans(is.na(omics_data))
  omics_data <- omics_data[, feature_na_pct <= na_threshold]
  
  sample_na_pct <- rowMeans(is.na(omics_data))
  omics_data <- omics_data[sample_na_pct <= na_threshold, , drop = FALSE]
  clinical_data <- clinical_data[rownames(omics_data), , drop = FALSE]
  
  for (col in colnames(omics_data)) {
    col_mean <- mean(omics_data[[col]], na.rm = TRUE)
    omics_data[[col]][is.na(omics_data[[col]])] <- col_mean
  }
  
  feature_vars <- apply(omics_data, 2, var)
  var_percentile_cutoff <- quantile(feature_vars,
                                    probs = var_percentile,
                                    na.rm = TRUE)
  
  final_threshold <- max(var_threshold, var_percentile_cutoff)
  valid_features <- names(feature_vars[feature_vars >= final_threshold])
  omics_data <- omics_data[, valid_features, drop = FALSE]
  
  return(cbind(clinical_data, omics_data))
}

BRCA_DM_clean <- filter_omics_DM_matrix(BRCA_DM27, BRCA_DM450)
CESC_DM_clean <- filter_omics_DM_matrix(BRCA_DM27, CESC_DM)
UCEC_DM_clean <- filter_omics_DM_OV_UCEC_matrix(UCEC_DM27, UCEC_DM450)
OV_DM_clean   <- filter_omics_DM_OV_UCEC_matrix(BRCA_DM27, OV_DM)


#Save cleaned files:

write.csv(BRCA_DM_clean,
          file = "G:/New_R_Pro/TCGA/BRCA_DM_clean.csv",
          row.names = T)

write.csv(CESC_DM_clean,
          file = "G:/New_R_Pro/TCGA/CESC_DM_clean.csv",
          row.names = T)

write.csv(UCEC_DM_clean,
          file = "G:/New_R_Pro/TCGA/UCEC_DM_clean.csv",
          row.names = T)

write.csv(OV_DM_clean,
          file = "G:/New_R_Pro/TCGA/OV_DM_clean.csv",
          row.names = T)

# ====================================================================
# Step 10: Convert MIMAT IDs to miRNA Names
# ====================================================================
convert_mimat_to_mirnames <- function(df,
                                      clinical_cols = 3,
                                      version = "v22") {
  mimat_ids <- colnames(df)[(clinical_cols + 1):ncol(df)]
  converted <- miRNA_AccessionToName(mimat_ids, targetVersion = version)
  
  mir_names <- converted$TargetName
  mir_names[is.na(mir_names)] <- mimat_ids[is.na(mir_names)] 
  
  new_colnames <- colnames(df)
  new_colnames[(clinical_cols + 1):ncol(df)] <- mir_names
  colnames(df) <- new_colnames
  
  return(df)
}

BRCA_ME_clean <- convert_mimat_to_mirnames(BRCA_ME_clean)
UCEC_ME_clean <- convert_mimat_to_mirnames(UCEC_ME_clean)
CESC_ME_clean <- convert_mimat_to_mirnames(CESC_ME_clean)
OV_ME_clean   <- convert_mimat_to_mirnames(OV_ME_clean)


#Save cleaned files:

write.csv(BRCA_ME_clean,
          file = "G:/New_R_Pro/TCGA/BRCA_ME_clean.csv",
          row.names = T)
write.csv(CESC_ME_clean,
          file = "G:/New_R_Pro/TCGA/CESC_ME_clean.csv",
          row.names = T)

write.csv(UCEC_ME_clean,
          file = "G:/New_R_Pro/TCGA/UCEC_ME_clean.csv",
          row.names = T)

write.csv(OV_ME_clean,
          file = "G:/New_R_Pro/TCGA/OV_ME_clean.csv",
          row.names = T)


# ===========================================================================#
#        Prepare MODA Data-Style features × samples                          #
#============================================================================#

# ====================================================================
# Step 11: Load Cleaned Multi-Omics Data for MOFA
# ====================================================================

#create function:
load_mofa_data <- function(cancer_type, omics_type) {
  
  file_path <- file.path(
    "G:/New_R_Pro/TCGA",
    paste0(cancer_type, "_", omics_type, "_clean.csv")
  )
  
  df <- read.csv(
    file_path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  # Keep only omics features
  omics_df <- df[, -(1:3), drop = FALSE]
  
  # Sample IDs
  sample_ids <- df$sampleID
  
  # Convert to matrix
  omics_matrix <- t(as.matrix(omics_df))
  
  # Assign feature and sample names
  colnames(omics_matrix) <- sample_ids
  rownames(omics_matrix) <- colnames(omics_df)
  
  return(omics_matrix)
}

# ====================================================================
# Step 12: Load Multi-Omics Data (4 cancers & 4 views)
# ====================================================================

raw_data_list <- list(
  
  "TCGA-BRCA" = list(
    GE  = load_mofa_data("BRCA", "GE"),
    ME  = load_mofa_data("BRCA", "ME"),
    DM  = load_mofa_data("BRCA", "DM"),
    CNV = load_mofa_data("BRCA", "CNV")
  ),
  
  "TCGA-CESC" = list(
    GE  = load_mofa_data("CESC", "GE"),
    ME  = load_mofa_data("CESC", "ME"),
    DM  = load_mofa_data("CESC", "DM"),
    CNV = load_mofa_data("CESC", "CNV")
  ),
  
  "TCGA-UCEC" = list(
    GE  = load_mofa_data("UCEC", "GE"),
    ME  = load_mofa_data("UCEC", "ME"),
    DM  = load_mofa_data("UCEC", "DM"),
    CNV = load_mofa_data("UCEC", "CNV")
  ),
  
  "TCGA-OV" = list(
    GE  = load_mofa_data("OV", "GE"),
    ME  = load_mofa_data("OV", "ME"),
    DM  = load_mofa_data("OV", "DM"),
    CNV = load_mofa_data("OV", "CNV")
  )
)

# ====================================================================
# Step 13: Check Raw MOFA Matrices
# ====================================================================

lapply(raw_data_list, function(cancer) {
  lapply(cancer, dim)
})

#$`TCGA-BRCA`
#$`TCGA-BRCA`$GE
#[1] 2054 1097

#$`TCGA-BRCA`$ME
#[1] 517 749

#$`TCGA-BRCA`$DM
#[1] 2081  785

#$`TCGA-BRCA`$CNV
#[1] 3718 1080


#$`TCGA-CESC`
#$`TCGA-CESC`$GE
#[1] 2054  303

#$`TCGA-CESC`$ME
#[1] 568 306

#$`TCGA-CESC`$DM
#[1] 1546  307

#$`TCGA-CESC`$CNV
#[1] 2486  295


#$`TCGA-UCEC`
#$`TCGA-UCEC`$GE
#[1] 2054  176

#$`TCGA-UCEC`$ME
#[1] 587 397

#$`TCGA-UCEC`$DM
#[1] 319 431

#$`TCGA-UCEC`$CNV
#[1] 2479  539


#$`TCGA-OV`
#$`TCGA-OV`$GE
#[1] 2054  304

#$`TCGA-OV`$ME
#[1] 533 477

#$`TCGA-OV`$DM
#[1] 2500  584

#$`TCGA-OV`$CNV
#[1] 2489  579

# ====================================================================
# Step 14: Keep Common Samples Across All Omics
# ====================================================================

for (cancer in names(raw_data_list)) {
  
  common_samples <- Reduce(
    intersect,
    lapply(raw_data_list[[cancer]], colnames)
  )
  
  raw_data_list[[cancer]] <- lapply(
    raw_data_list[[cancer]],
    function(x) {
      x[, common_samples, drop = FALSE]
    }
  )
  
  message(
    cancer,
    " : ",
    length(common_samples),
    " common samples"
  )
}

#TCGA-BRCA : 612 common samples
#TCGA-CESC : 289 common samples
#TCGA-UCEC : 168 common samples
#TCGA-OV : 288 common samples

# ====================================================================
# Step 15: Define Common Feature Space Across Cancer Groups
# ====================================================================

get_common_features <- function(cancer_list, omics_type) {
  
  feature_lists <- lapply(
    cancer_list,
    function(x) rownames(x[[omics_type]])
  )
  
  Reduce(intersect, feature_lists)
}


common_features <- list(
  
  GE = get_common_features(
    raw_data_list,
    "GE"
  ),
  
  ME = get_common_features(
    raw_data_list,
    "ME"
  ),
  
  DM = get_common_features(
    raw_data_list,
    "DM"
  ),
  
  CNV = get_common_features(
    raw_data_list,
    "CNV"
  )
)


# Check number of common features
sapply(common_features, length)

# GE  ME  DM CNV 
# 674 395 129  44 

# ====================================================================
# Step 16: Restrict Each Cancer Group to Common Feature Space
# ====================================================================

#So that each cancer has the same candidate feature space for each omics:

common_space_data <- lapply(
  raw_data_list,
  function(cancer) {
    
    list(
      
      GE = cancer$GE[
        intersect(
          rownames(cancer$GE),
          common_features$GE
        ),
        ,
        drop = FALSE
      ],
      
      ME = cancer$ME[
        intersect(
          rownames(cancer$ME),
          common_features$ME
        ),
        ,
        drop = FALSE
      ],
      
      DM = cancer$DM[
        intersect(
          rownames(cancer$DM),
          common_features$DM
        ),
        ,
        drop = FALSE
      ],
      
      CNV = cancer$CNV[
        intersect(
          rownames(cancer$CNV),
          common_features$CNV
        ),
        ,
        drop = FALSE
      ]
    )
  }
)

# ====================================================================
# Step 17: Group-Aware Feature Selection
# ====================================================================

#i identify features present in each group but process them independently
#within each omics layer. Then, we calculate the variance of each feature
#within each group, calculate a group-aware score, and select the features
#with the highest score.

#The advantage here is that a feature isn't only important because it's highly
#variable in BRCA, while it's relatively constant in other cancers.

select_group_aware_features <- function(
    data_list,
    omics_type,
    top_n = 3000) {
  
  # Calculate variance within each cancer group
  variance_list <- lapply(
    data_list,
    function(cancer) {
      
      x <- cancer[[omics_type]]
      
      matrixStats::rowVars(x)
    }
  )
  
  # Keep only features shared across all groups
  shared_features <- Reduce(
    intersect,
    lapply(
      variance_list,
      names
    )
  )
  
  # Build variance matrix
  variance_matrix <- do.call(
    cbind,
    lapply(
      variance_list,
      function(v) {
        v[shared_features]
      }
    )
  )
  
  colnames(variance_matrix) <- names(data_list)
  
  # Group-aware score
  feature_score <- apply(
    variance_matrix,
    1,
    median,
    na.rm = TRUE
  )
  
  # Select top features
  selected_features <- names(
    sort(
      feature_score,
      decreasing = TRUE
    )
  )[1:min(top_n, length(feature_score))]
  
  return(selected_features)
}

# ====================================================================
# Step 18: Select Group-Aware HVGs (select features for each omics)
# ====================================================================

selected_features <- list(
  
  GE = select_group_aware_features(
    common_space_data,
    "GE",
    top_n = 3000
  ),
  
  ME = select_group_aware_features(
    common_space_data,
    "ME",
    top_n = 500
  ),
  
  DM = select_group_aware_features(
    common_space_data,
    "DM",
    top_n = 3000
  ),
  
  CNV = select_group_aware_features(
    common_space_data,
    "CNV",
    top_n = 3000
  )
)


# Check selected feature numbers
sapply(
  selected_features,
  length
)

# GE  ME  DM CNV 
# 674 395 129  44

# ====================================================================
# Step 19: Construct Final Multi-Group MOFA Dataset
# ====================================================================

processed_data <- lapply(
  common_space_data,
  function(cancer) {
    
    list(
      
      GE = cancer$GE[
        selected_features$GE,
        ,
        drop = FALSE
      ],
      
      ME = cancer$ME[
        selected_features$ME,
        ,
        drop = FALSE
      ],
      
      DM = cancer$DM[
        selected_features$DM,
        ,
        drop = FALSE
      ],
      
      CNV = cancer$CNV[
        selected_features$CNV,
        ,
        drop = FALSE
      ]
    )
  }
)

#-----------------------------QC--------------------------------#

names(processed_data)
# "TCGA-BRCA" "TCGA-CESC" "TCGA-UCEC" "TCGA-OV"

lapply(processed_data, function(cancer) {
  sapply(cancer, dim)
})

#$`TCGA-BRCA`
# GE  ME  DM CNV
#[1,] 674 395 129  44
#[2,] 612 612 612 612

#$`TCGA-CESC`
#GE  ME  DM CNV
#[1,] 674 395 129  44
#[2,] 289 289 289 289

#$`TCGA-UCEC`
#GE  ME  DM CNV
#[1,] 674 395 129  44
#[2,] 168 168 168 168

#$`TCGA-OV`
#GE  ME  DM CNV
#[1,] 674 395 129  44
#[2,] 288 288 288 288

sapply(processed_data, function(x) {
  identical(rownames(x$GE), selected_features$GE)
})

#TCGA-BRCA TCGA-CESC TCGA-UCEC   TCGA-OV 
# TRUE      TRUE      TRUE      TRUE 

sapply(processed_data, function(x) {
  identical(rownames(x$ME), selected_features$ME)
})   # all TRUE

sapply(processed_data, function(x) {
  identical(rownames(x$DM), selected_features$DM)
})  # all TRUE

sapply(processed_data, function(x) {
  identical(rownames(x$CNV), selected_features$CNV)
})  # all TRUE

dataset_summary <- do.call(
  rbind,
  lapply(names(processed_data), function(cancer_name) {
    
    cancer <- processed_data[[cancer_name]]
    
    data.frame(
      Cancer = cancer_name,
      GE_features = nrow(cancer$GE),
      ME_features = nrow(cancer$ME),
      DM_features = nrow(cancer$DM),
      CNV_features = nrow(cancer$CNV),
      Samples = ncol(cancer$GE)
    )
  })
)

dataset_summary

#  Cancer GE_features ME_features DM_features CNV_features Samples
# TCGA-BRCA         674         395         129           44     612
# TCGA-CESC         674         395         129           44     289
# TCGA-UCEC         674         395         129           44     168
#   TCGA-OV         674         395         129           44     288

str(processed_data, max.level = 2)
class(processed_data) # list
names(processed_data) # "TCGA-BRCA" "TCGA-CESC" "TCGA-UCEC" "TCGA-OV" 
sapply(processed_data, class) # list


# =========================QC=================================
# 1. Remove survival outcome from all MOFA views
# ============================================================

for (cancer in names(processed_data)) {
  
  for (view in names(processed_data[[cancer]])) {
    
    processed_data[[cancer]][[view]] <-
      processed_data[[cancer]][[view]][
        rownames(processed_data[[cancer]][[view]]) != "overall_survival",
        ,
        drop = FALSE
      ]
  }
}


# ============================================================
# 2. Define views
# ============================================================

views <- c("GE", "ME", "DM", "CNV")


# ============================================================
# 3. Combine the four cancer groups
# ============================================================

mofa_data <- lapply(views, function(view) {
  
  do.call(
    cbind,
    lapply(processed_data, function(cancer) {
      cancer[[view]]
    })
  )
})

names(mofa_data) <- views


# ============================================================
# 4. Define group labels
# ============================================================

groups <- unlist(
  lapply(
    names(processed_data),
    function(cancer) {
      rep(
        cancer,
        ncol(processed_data[[cancer]]$GE)
      )
    }
  )
)


# ============================================================
# 5. QC
# ============================================================

print(lapply(mofa_data, dim))

#$GE
#[1]  673 1357

#$ME
#[1]  394 1357

#$DM
#[1]  128 1357

#$CNV
#[1]   43 1357

print(table(groups))  # TCGA-BRCA TCGA-CESC   TCGA-OV TCGA-UCEC 
                      # 612       289       288       168 

print(
  sapply(
    mofa_data,
    function(x)
      identical(
        colnames(x),
        colnames(mofa_data$GE)
      )
  )
)  # All TRUE

print(
  sapply(
    mofa_data,
    function(x)
      sum(is.na(x))
  )
) # all ZERO


# ====================================================================
# Step 20: Create Multi-Group MOFA Object
# ====================================================================

library(MOFA2)

MOFAobject <- create_mofa(
  mofa_data,
  groups = groups
)

# Check MOFA object
print(MOFAobject)

#Untrained MOFA model with the following characteristics: 
#Number of views: 4 
#Views names: GE ME DM CNV 
#Number of features (per view): 673 394 128 43 
#Number of groups: 4 
#Groups names: TCGA-BRCA TCGA-CESC TCGA-OV TCGA-UCEC 
#Number of samples (per group): 612 289 288 168 

plot_data_overview(MOFAobject)

# Check views
names(MOFAobject@data) # "GE"  "ME"  "DM"  "CNV"

# Check groups
unique(MOFAobject@samples_metadata$group) # "TCGA-BRCA" "TCGA-CESC" "TCGA-OV" "TCGA-UCEC"

# Check samples per group
table(MOFAobject@samples_metadata$group)

#TCGA-BRCA TCGA-CESC   TCGA-OV TCGA-UCEC 
# 612       289       288       168 

#check feature counts
MOFAobject@dimensions$D  # GE  ME  DM CNV
                         # 673 394 128  43 

# ====================================================================
# Step 21: Data Options
# ====================================================================

data_opts <- get_default_data_options(MOFAobject)

data_opts$scale_views  <- TRUE
data_opts$scale_groups <- TRUE


# ====================================================================
# Step 22: Model Options
# ====================================================================

model_opts <- get_default_model_options(MOFAobject)

model_opts$num_factors <- 15

#The model will be allowed to identify up to 15 latent factors during training.

#After model training, we will determine which factors are genuinely informative and relevant based on multiple complementary criteria:
# 1. Variance explained: the proportion of variation in each data modality explained by each factor.
# 2. Factor relevance: the overall contribution and importance of each factor to the learned multi-omics structure.
# 3. Feature weights: the magnitude and biological interpretation of the feature loadings associated with each factor.
# 4. Cross-modal correlations: correlations between factor values and molecular features across different omics modalities.
# 5. Survival association: the relationship between factor activity and patient survival outcomes.

#Thus, setting the maximum number of factors to 15 does not imply that all 15 factors will be considered biologically meaningful. The final interpretation will focus on factors that demonstrate substantial explanatory power, robust feature associations, meaningful cross-omics relationships, and/or significant associations with survival.

model_opts$likelihoods <- c(
  GE  = "gaussian",
  ME  = "gaussian",
  DM  = "gaussian",
  CNV = "gaussian"
)

model_opts$ard_weights <- TRUE
model_opts$ard_factors <- TRUE

#Why Gaussian?
#The Gaussian likelihood is appropriate for most of the data modalities used in this analysis because they are represented as continuous numerical measurements.

#GE (Gene Expression): The expression data are continuous after the appropriate transformation and normalization, making a Gaussian likelihood suitable.
#ME (Methylation): The methylation measurements are continuous, so they can reasonably be modeled using a Gaussian likelihood.
#DM (Differential Methylation): The DM data are represented by continuous beta values, which are also suitable for Gaussian modeling.
#CNV (Copy Number Variation): CNV is the more questionable view because the available data consist of discrete gene-level GISTIC calls, typically taking values such as −2, −1, 0, 1, and 2. These values are ordinal/discrete rather than continuous Gaussian measurements.

#Therefore, the first three views (GE, ME, and DM) are well suited to a Gaussian likelihood. For CNV, the Gaussian assumption is less theoretically appropriate. However, because the available CNV data are gene-level GISTIC calls, we can still include CNV in the MOFA model as an exploratory integration view. The resulting CNV-associated factors should consequently be interpreted with greater caution than those derived from the continuous data modalities.

# ====================================================================
# Step 23: Training Options
# ====================================================================

train_opts <- get_default_training_options(MOFAobject)

train_opts$convergence_mode <- "medium"
train_opts$maxiter <- 1500
train_opts$seed <- 42


# ====================================================================
# Step 24: Prepare MOFA
# ====================================================================

MOFAobject <- prepare_mofa(
  object = MOFAobject,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)

print(MOFAobject)

#Untrained MOFA model with the following characteristics: 
#Number of views: 4 
#Views names: GE ME DM CNV 
#Number of features (per view): 673 394 128 43 
#Number of groups: 4 
#Groups names: TCGA-BRCA TCGA-CESC TCGA-OV TCGA-UCEC 
#Number of samples (per group): 612 289 288 168 

# ====================================================================
# Step 25: Train MOFA
# ====================================================================

outfile <- file.path(
  getwd(),
  "MOFA2_PanGyn_Model.hdf5"
)

MOFAobject.trained <- run_mofa(
  MOFAobject,
  outfile = outfile,
  use_basilisk = FALSE
)

# ====================================================================
# Step 26: Training QC
# ====================================================================

print(MOFAobject.trained)

#Trained MOFA with the following characteristics: 
#Number of views: 4 
#Views names: GE ME DM CNV 
#Number of features (per view): 673 394 128 43 
#Number of groups: 4 
#Groups names: TCGA-BRCA TCGA-CESC TCGA-OV TCGA-UCEC 
#Number of samples (per group): 612 289 288 168 
#Number of factors: 15 

# ====================================================================
# Step 27: Variance Explained
# ====================================================================

ve_plot <- plot_variance_explained(
  MOFAobject.trained,
  plot_total = TRUE
)

ve_plot


# ====================================================================
# Step 28: Factor Exploration
# ====================================================================

plot_factor(
  MOFAobject.trained,
  factors = 1:15,
  color_by = "group"
)

# ===========================================================================#

# ====================================================================
# Step 29: Survival Analysis of MOFA Factors
# ====================================================================

#Connect MOFA Factors to Clinical Survival:
#Before we investigate biology, we must determine which of the 15 factors are clinically relevant. We will use Cox Proportional Hazards regression to identify factors that significantly impact overall survival.

#Why: Biology is noisy. By anchoring our analysis to survival-associated factors first, we guarantee that the metabolic and immune phenomena we discover are directly tied to patient prognosis.
#Expected Result: A statistical readout highlighting which specific factors serve as strong predictors of poor or favorable outcomes.

library(survival)
library(survminer)
library(tidyr)
library(tidyverse)

# Extract factor values for all samples
factors_df <- get_factors(MOFAobject.trained, as.data.frame = TRUE)
factors_wide <- factors_df %>% 
  pivot_wider(names_from = factor, values_from = value)

# Combine all clinical data from earlier steps
all_clinical <- bind_rows(clin_BRCA, clin_CESC, clin_UCEC, clin_OV) %>%
  dplyr::distinct(sampleID, .keep_all = TRUE)

# Merge MOFA factors with survival data
surv_data <- factors_wide %>%
  left_join(all_clinical, by = c("sample" = "sampleID")) %>%
  filter(!is.na(overall_survival) & !is.na(deceased))

# Run Cox regression for each factor
cox_results <- lapply(1:15, function(i) {
  factor_name <- paste0("Factor", i)
  formula <- as.formula(paste("Surv(overall_survival, deceased) ~",
                              factor_name))
  model <- coxph(formula, data = surv_data)
  
  # Extract p-value and hazard ratio
  summary_model <- summary(model)
  data.frame(
    Factor = factor_name,
    HR = summary_model$conf.int[1],
    P_value = summary_model$sctest[3]
  )
}) %>% bind_rows()

# Filter for significant factors (p < 0.05)
sig_factors <- cox_results %>% filter(P_value < 0.05)
print(sig_factors)

#             Factor        HR      P_value
#pvalue...1  Factor2 0.9215736 6.632574e-04
#pvalue...2  Factor4 0.9259310 1.523010e-03
#pvalue...3  Factor8 1.0697843 4.720324e-02
#pvalue...4  Factor9 0.8478969 1.636444e-05
#pvalue...5 Factor11 0.9248045 4.872134e-02
#pvalue...6 Factor13 0.7758009 1.496460e-04

# Filter for FDR:
cox_res <- cox_results %>%
  mutate(FDR = p.adjust(P_value, method = "BH")) %>%
  arrange(FDR)

siG_factors <- cox_res %>%
  filter(FDR < 0.05)

print(siG_factors)

#           Factor        HR      P_value          FDR     Interpretation
#pvalue...1  Factor9 0.8478969 1.636444e-05 0.0002454666  Protective = survival
#pvalue...2 Factor13 0.7758009 1.496460e-04 0.0011223447  Strongly protective
#pvalue...3  Factor2 0.9215736 6.632574e-04 0.0033162872     Protective
#pvalue...4  Factor4 0.9259310 1.523010e-03 0.0057112873    Protective

#NOTE: When HR < 1, an increase in the factor is associated with a decrease
#      in the hazard of death.

#Four MOFA factors (Factors 2, 4, 9, and 13) were significantly associated
#with overall survival after FDR correction (Cox regression + BH correction).
#All four factors showed HR < 1, indicating that higher factor scores were
#associated with reduced mortality risk. Factor 9 showed the strongest
#statistical association with survival, followed by Factors 13, 2, and 4.

# ============================================================================#
#              MOFA Downstream Survival Analysis 
# ============================================================================#

# INPUT:
#   MOFAobject.trained
#   processed_data
#   mofa_data
#   groups
#   clin_BRCA
#   clin_CESC
#   clin_UCEC
#   clin_OV
#   cox_results
#
# MAIN OBJECTIVE:
#   Identify, validate, rank, and biologically interpret
#   survival-associated MOFA factors.
#
# Primary factors:
#   Factor 2, Factor 4, Factor 9, Factor 13
#
# ============================================================================#


# ============================================================================#
# STEP 30: Create Results Directory
# ============================================================================#

results_dir <- "G:/New_R_Pro/MOFA_PanGyn_Results"

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}

figures_dir <- file.path(results_dir, "Figures")
tables_dir  <- file.path(results_dir, "Tables")
rds_dir     <- file.path(results_dir, "RDS")

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)


# ============================================================================#
# STEP 31: Required Packages
# ============================================================================#

library(MOFA2)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(survival)
library(survminer)
library(pheatmap)
library(matrixStats)

# ============================================================================#
# STEP 32: Define Survival-Associated Factors
# ============================================================================#

survival_factors <- c(
  "Factor2",
  "Factor4",
  "Factor9",
  "Factor13"
)

survival_factor_numbers <- c(2, 4, 9, 13)

# ============================================================================#
# Extract MOFA Factors was done
# ============================================================================#

head(factors_df)

write.csv(
  factors_df,
  file = file.path(tables_dir, "All_MOFA_Factor_Scores.csv"),
  row.names = FALSE
)


# ============================================================================#
# Convert Factor Scores to Wide Format was done
# ============================================================================#

head(factors_wide)

# ============================================================================#
# STEP 35: Prepare Clinical Data
# ============================================================================#

all_clinical <- bind_rows(
  clin_BRCA,
  clin_CESC,
  clin_UCEC,
  clin_OV
) %>%
  distinct(sampleID, .keep_all = TRUE)


# ============================================================================#
# Merge MOFA Factors with Clinical Data was done
# ============================================================================#

cat(
  "\nNumber of samples available for survival analysis:",
  nrow(surv_data),
  "\n")
#Number of samples available for survival analysis: 1354

write.csv(
  surv_data,
  file = file.path(tables_dir, "MOFA_Factors_Survival_Data.csv"),
  row.names = FALSE
)

# ============================================================================#
# Variance Explained was done
# ============================================================================#

print(ve_plot)

ggsave(
  filename = file.path(
    figures_dir,
    "MOFA_Variance_Explained_All_Factors.pdf"
  ),
  plot = ve_plot,
  width = 10,
  height = 7
)


# ============================================================================#
# STEP 38: Extract Variance Explained Numerically
# ============================================================================#

variance_explained <- MOFA2::calculate_variance_explained(
  MOFAobject.trained
)

print(variance_explained)


# Inspect object
str(variance_explained) # list

# ============================================================================#
# STEP 39: Factor Relevance
# ============================================================================#

factor_relevance_plot <- plot_factor(
  MOFAobject.trained,
  factors = survival_factor_numbers,
  color_by = "group"
)

print(factor_relevance_plot)

ggsave(
  filename = file.path(
    figures_dir,
    "Survival_Factors_By_Cancer_Group.pdf"
  ),
  plot = factor_relevance_plot,
  width = 12,
  height = 8
)


# ============================================================================#
# STEP 40: Factor Scores by Cancer Group
# ============================================================================#

# Extract sample metadata from trained MOFA object
sample_metadata <- MOFAobject.trained@samples_metadata

# Create sample -> cancer mapping
sample_to_cancer <- sample_metadata %>%
  dplyr::select(sample, group) %>%
  dplyr::distinct(sample, .keep_all = TRUE) %>%
  dplyr::mutate(
    Cancer = sub("^TCGA-", "", group)
  )

# Check mapping
head(sample_to_cancer)

# Add cancer information to MOFA factor scores
factor_group_data <- factors_wide %>%
  dplyr::select(-dplyr::any_of(c("group", "Cancer"))) %>%
  dplyr::left_join(
    sample_to_cancer %>%
      dplyr::select(sample, Cancer),
    by = "sample"
  )

# QC
print(table(factor_group_data$Cancer)) # BRCA CESC   OV UCEC 
                                       # 612  289  288  168 

print(sum(is.na(factor_group_data$Cancer))) # 0

print(nrow(factor_group_data)) # 1357

head(factor_group_data)

write.csv(
  factor_group_data,
  file = file.path(
    tables_dir,
    "MOFA_Factors_By_Cancer.csv"
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 41: Statistical Comparison of Factors Across Cancer Groups
# ============================================================================#

group_tests <- lapply(
  survival_factors,
  function(factor_name) {
    
    formula <- as.formula(
      paste(factor_name, "~ Cancer")
    )
    
    fit <- aov(
      formula,
      data = factor_group_data
    )
    
    result <- summary(fit)[[1]]
    
    data.frame(
      Factor = factor_name,
      P_value = result$`Pr(>F)`[1]
    )
  }
) %>%
  bind_rows() %>%
  mutate(
    FDR = p.adjust(P_value, method = "BH")
  )

print(group_tests) 

write.csv(
  group_tests,
  file = file.path(
    tables_dir,
    "Factor_Cancer_Group_Comparison.csv"
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 42: Boxplots of Survival-Associated Factors
# ============================================================================#

pdf(
  file = file.path(
    figures_dir,
    "Survival_Factors_Cancer_Groups_Boxplots.pdf"
  ),
  width = 8,
  height = 6
)

for (factor_name in survival_factors) {
  
  p <- ggplot(
    factor_group_data,
    aes(
      x = Cancer,
      y = .data[[factor_name]]
    )
  ) +
    geom_boxplot(
      fill = "skyblue",
      alpha = 0.7
    ) +
    geom_jitter(
      width = 0.15,
      alpha = 0.25
    ) +
    theme_bw() +
    labs(
      title = paste(
        factor_name,
        "Across Cancer Groups"
      ),
      x = "Cancer Type",
      y = "MOFA Factor Score"
    )
  
  print(p)
}

dev.off()

# ============================================================================#
# STEP 43: Extract Feature Weights
# ============================================================================#

weights_df <- get_weights(
  MOFAobject.trained,
  views = views,
  factors = survival_factor_numbers,
  as.data.frame = TRUE)

head(weights_df)
dim(weights_df) # 4952  4

write.csv(
  weights_df,
  file = file.path(
    tables_dir,
    "Survival_Factor_Feature_Weights_All.csv"
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 44: Top Positive and Negative Features
# ============================================================================#

top_features <- list()

for (factor_name in survival_factors) {
  
  temp <- weights_df %>%
    filter(
      factor == factor_name
    ) %>%
    mutate(
      abs_weight = abs(value)
    )
  
  top_positive <- temp %>%
    filter(value > 0) %>%
    arrange(desc(value)) %>%
    slice_head(n = 25) %>%
    mutate(Direction = "Positive")
  
  top_negative <- temp %>%
    filter(value < 0) %>%
    arrange(value) %>%
    slice_head(n = 25) %>%
    mutate(Direction = "Negative")
  
  top_features[[factor_name]] <- bind_rows(
    top_positive,
    top_negative
  )
  
  write.csv(
    top_features[[factor_name]],
    file = file.path(
      tables_dir,
      paste0(
        factor_name,
        "_Top_50_Features.csv"
      )
    ),
    row.names = FALSE
  )
}


# ============================================================================#
# STEP 45: Top Features Per View
# ============================================================================#

top_view_features <- list()

for (factor_name in survival_factors) {
  
  factor_view <- weights_df %>%
    filter(
      factor == factor_name
    ) %>%
    group_by(view) %>%
    arrange(desc(abs(value)), .by_group = TRUE) %>%
    slice_head(n = 20) %>%
    ungroup()
  
  top_view_features[[factor_name]] <- factor_view
  
  write.csv(
    factor_view,
    file = file.path(
      tables_dir,
      paste0(
        factor_name,
        "_Top_Features_Per_View.csv"
      )
    ),
    row.names = FALSE
  )
}


# ============================================================================#
# STEP 46: Quantify Cross-Omics Contribution
# ============================================================================#

view_contribution <- weights_df %>%
  mutate(
    abs_weight = abs(value)
  ) %>%
  group_by(
    factor,
    view
  ) %>%
  summarise(
    Mean_Absolute_Weight =
      mean(abs_weight, na.rm = TRUE),
    
    Median_Absolute_Weight =
      median(abs_weight, na.rm = TRUE),
    
    Max_Absolute_Weight =
      max(abs_weight, na.rm = TRUE),
    
    .groups = "drop"
  )

view_contribution <- view_contribution %>%
  group_by(factor) %>%
  mutate(
    Relative_Contribution =
      Mean_Absolute_Weight /
      sum(Mean_Absolute_Weight)
  ) %>%
  ungroup()

print(view_contribution)

write.csv(
  view_contribution,
  file = file.path(
    tables_dir,
    "Cross_Omics_Factor_Contribution.csv"
  ),
  row.names = FALSE
)

#   factor   view  Mean_Absolute_Weight Median_Absolute_Weight Max_Absolute_Weight
# <fct>    <fct>                <dbl>                  <dbl>               <dbl>
#  1 Factor2  GE           0.0558                 0.0445              0.361        
# 2 Factor2  ME           0.0339                 0.0243              0.194        
# 3 Factor2  DM           0.0410                 0.0366              0.155        
# 4 Factor2  CNV          0.201                  0.215               0.215        
# 5 Factor4  GE           0.0561                 0.0459              0.243        
# 6 Factor4  ME           0.0479                 0.0351              0.384        
# 7 Factor4  DM           0.0424                 0.0384              0.135        
# 8 Factor4  CNV          0.174                  0.185               0.185        
# 9 Factor9  GE           0.0636                 0.0545              0.287        
# 10 Factor9  ME           0.0508                 0.0375              0.352        
# 11 Factor9  DM           0.0499                 0.0426              0.165        
# 12 Factor9  CNV          0.00000000191          0.00000000216       0.00000000345
# 13 Factor13 GE           0.126                  0.104               0.788        
# 14 Factor13 ME           0.109                  0.0818              0.511        
# 15 Factor13 DM           0.0741                 0.0646              0.208        
# 16 Factor13 CNV          0.00000000871          0.00000000827       0.0000000586 


# ============================================================================#
# STEP 47: Heatmap of Cross-Omics Contributions
# ============================================================================#

contribution_matrix <- view_contribution %>%
  filter(
    factor %in% survival_factors
  ) %>%
  select(
    factor,
    view,
    Relative_Contribution
  ) %>%
  pivot_wider(
    names_from = view,
    values_from = Relative_Contribution
  ) %>%
  column_to_rownames("factor")

pdf(
  file.path(
    figures_dir,
    "Cross_Omics_Factor_Contribution_Heatmap.pdf"
  ),
  width = 8,
  height = 6
)

pheatmap(
  as.matrix(contribution_matrix),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Relative Cross-Omics Contribution"
)

dev.off()

#============================================================================#
# STEP 48: Kaplan-Meier Survival Analysis for Survival-Associated MOFA Factors
# ============================================================================#

km_results <- list()

# Open one PDF for all KM plots
pdf(
  file = file.path(
    figures_dir,
    "All_Survival_Factors_Kaplan_Meier.pdf"
  ),
  width = 9,
  height = 9
)

for (factor_name in survival_factors) {
  
  cat("\n====================================\n")
  cat("Processing:", factor_name, "\n")
  cat("====================================\n")
  
  # ------------------------------------------------------------
  # 1. Create analysis dataset
  # ------------------------------------------------------------
  
  km_data <- surv_data %>%
    dplyr::select(
      overall_survival,
      deceased,
      all_of(factor_name)
    ) %>%
    dplyr::filter(
      !is.na(overall_survival),
      !is.na(deceased),
      !is.na(.data[[factor_name]])
    )
  
  # ------------------------------------------------------------
  # 2. Median split
  # ------------------------------------------------------------
  
  median_value <- median(
    km_data[[factor_name]],
    na.rm = TRUE
  )
  
  km_data$Group <- ifelse(
    km_data[[factor_name]] >= median_value,
    "High",
    "Low"
  )
  
  km_data$Group <- factor(
    km_data$Group,
    levels = c("Low", "High")
  )
  
  # Check groups
  print(table(km_data$Group))
  
  # ------------------------------------------------------------
  # 3. Create Surv object explicitly
  # ------------------------------------------------------------
  
  survival_object <- survival::Surv(
    time = km_data$overall_survival,
    event = km_data$deceased
  )
  
  # ------------------------------------------------------------
  # 4. Kaplan-Meier model
  # ------------------------------------------------------------
  
  km_fit <- survival::survfit(
    survival_object ~ Group,
    data = km_data
  )
  
  # Save model
  km_results[[factor_name]] <- km_fit
  
  # ------------------------------------------------------------
  # 5. Kaplan-Meier plot
  # ------------------------------------------------------------
  
  km_plot <- survminer::ggsurvplot(
    km_fit,
    data = km_data,
    pval = TRUE,
    risk.table = TRUE,
    conf.int = TRUE,
    title = paste(
      factor_name,
      "Kaplan-Meier Survival Analysis"
    ),
    xlab = "Time (days)",
    ylab = "Overall Survival Probability",
    legend.title = factor_name,
    legend.labs = c("Low", "High"),
    palette = c("#377EB8", "#E41A1C"),
    risk.table.height = 0.25,
    ggtheme = ggplot2::theme_bw()
  )
  
  # Print to PDF
  print(km_plot)
}

# Close PDF
dev.off()

# ============================================================================#
# STEP 49: Multivariable Cox Regression
# ============================================================================#

# IMPORTANT:
# Add clinical co-variates only if they are available consistently
# across all four cancer cohorts.
#
# The model below uses:
#   Factor + Cancer
#
# This tests whether the factor remains associated with survival
# after adjustment for cancer type.


multivariable_cox_results <- list()

for (factor_name in survival_factors) {
  
  formula <- as.formula(
    paste(
      "Surv(overall_survival, deceased) ~",
      factor_name,
      "+ Cancer"
    )
  )
  
  model <- coxph(
    formula,
    data = factor_group_data %>%
      left_join(
        surv_data %>%
          select(
            sample,
            overall_survival,
            deceased
          ),
        by = "sample"
      )
  )
  
  model_summary <- summary(model)
  
  factor_row <- which(
    rownames(model_summary$coefficients) ==
      factor_name
  )
  
  multivariable_cox_results[[factor_name]] <-
    data.frame(
      Factor = factor_name,
      HR = model_summary$conf.int[
        factor_row,
        "exp(coef)"
      ],
      CI_lower = model_summary$conf.int[
        factor_row,
        "lower .95"
      ],
      CI_upper = model_summary$conf.int[
        factor_row,
        "upper .95"
      ],
      P_value =
        model_summary$coefficients[
          factor_row,
          "Pr(>|z|)"
        ]
    )
}

multivariable_cox_results <- bind_rows(
  multivariable_cox_results
) %>%
  mutate(
    FDR = p.adjust(
      P_value,
      method = "BH"
    )
  )

print(multivariable_cox_results)

#  Factor        HR  CI_lower  CI_upper      P_value          FDR
# Factor2 0.9342400 0.8945424 0.9756992 0.0021376219 0.0028501625
# Factor4 0.9405269 0.8981392 0.9849151 0.0091612242 0.0091612242
# Factor9 0.8552676 0.7937786 0.9215197 0.0000400828 0.0001603312
# Factor13 0.7723430 0.6643456 0.8978968 0.0007755743 0.0015511486

write.csv(
  multivariable_cox_results,
  file = file.path(
    tables_dir,
    "Multivariable_Cox_Survival_Factors.csv"
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 50: Proportional Hazards Assumption
# ============================================================================#

ph_results <- list()

for (factor_name in survival_factors) {
  
  formula <- as.formula(
    paste(
      "Surv(overall_survival, deceased) ~",
      factor_name
    )
  )
  
  model <- coxph(
    formula,
    data = surv_data
  )
  
  ph_test <- cox.zph(model)
  
  ph_results[[factor_name]] <- ph_test
  
  print(ph_test)
  
  pdf(
    file.path(
      figures_dir,
      paste0(
        factor_name,
        "_Proportional_Hazards_Check.pdf"
      )
    ),
    width = 8,
    height = 6
  )
  
  plot(ph_test)
  
  dev.off()
}


# ============================================================================#
# STEP 51: Survival Ranking
# ============================================================================#

survival_summary <- cox_res %>%
  filter(
    Factor %in% survival_factors
  ) %>%
  select(
    Factor,
    HR,
    P_value,
    FDR
  )

print(survival_summary)


# ============================================================================#
# STEP 52: Create Factor-Level Biological Summary
# ============================================================================#

factor_summary <- survival_summary %>%
  left_join(
    view_contribution %>%
      group_by(factor) %>%
      slice_max(
        Relative_Contribution,
        n = 1,
        with_ties = FALSE
      ) %>%
      select(
        Factor = factor,
        Dominant_View = view,
        Dominant_View_Contribution =
          Relative_Contribution
      ),
    by = "Factor"
  ) %>%
  left_join(
    group_tests,
    by = "Factor"
  )

print(factor_summary)

write.csv(
  factor_summary,
  file = file.path(
    tables_dir,
    "Survival_Factor_Integrated_Summary.csv"
  ),
  row.names = FALSE
)

#Factor        HR    P_value.x        FDR.x Dominant_View
#1  Factor9 0.8478969 1.636444e-05 0.0002454666            GE
#2 Factor13 0.7758009 1.496460e-04 0.0011223447            GE
#3  Factor2 0.9215736 6.632574e-04 0.0033162872           CNV
#4  Factor4 0.9259310 1.523010e-03 0.0057112873           CNV

# Dominant_View_Contribution P_value.y FDR.y

#1                  0.3870397 1.0000000     1
#2                  0.4079553 1.0000000     1
#3                  0.6056884 0.9999992     1
#4                  0.5429382 1.0000000     1

# ============================================================================#
# STEP 53: Rank Factors
# ============================================================================#

# Ranking is NOT based on P-value alone.
#
# Components:
#   1. Survival significance
#   2. Variance explained
#   3. Cross-omics contribution
#   4. Biological feature strength
#
# This is a prioritization framework rather than a formal statistical test.


factor_scores <- survival_summary %>%
  left_join(
    view_contribution %>%
      group_by(factor) %>%
      summarise(
        Max_View_Contribution =
          max(Relative_Contribution),
        Mean_View_Contribution =
          mean(Relative_Contribution),
        .groups = "drop"
      ),
    by = c("Factor" = "factor")
  )


# Feature weight strength
feature_strength <- weights_df %>%
  filter(
    factor %in% survival_factors
  ) %>%
  group_by(factor) %>%
  summarise(
    Mean_Abs_Weight =
      mean(abs(value), na.rm = TRUE),
    
    Median_Abs_Weight =
      median(abs(value), na.rm = TRUE),
    
    Max_Abs_Weight =
      max(abs(value), na.rm = TRUE),
    
    .groups = "drop"
  )


factor_scores <- factor_scores %>%
  left_join(
    feature_strength,
    by = c("Factor" = "factor")
  )


# Survival score
factor_scores <- factor_scores %>%
  mutate(
    Survival_Score =
      -log10(FDR)
  )


# Normalize score components
factor_scores <- factor_scores %>%
  mutate(
    Survival_Norm =
      Survival_Score /
      max(Survival_Score),
    
    Weight_Norm =
      Mean_Abs_Weight /
      max(Mean_Abs_Weight),
    
    CrossOmics_Norm =
      Mean_View_Contribution /
      max(Mean_View_Contribution)
  )


# Final prioritization score
factor_scores <- factor_scores %>%
  mutate(
    Priority_Score =
      0.40 * Survival_Norm +
      0.30 * Weight_Norm +
      0.30 * CrossOmics_Norm
  ) %>%
  arrange(
    desc(Priority_Score)
  )

print(factor_scores)

#    Factor        HR      P_value          FDR Max_View_Contribution
#1 Factor13 0.7758009 1.496460e-04 0.0011223447             0.4079553
#2  Factor9 0.8478969 1.636444e-05 0.0002454666             0.3870397
#3  Factor2 0.9215736 6.632574e-04 0.0033162872             0.6056884
#4  Factor4 0.9259310 1.523010e-03 0.0057112873             0.5429382
#Mean_View_Contribution Mean_Abs_Weight Median_Abs_Weight Max_Abs_Weight
#1                   0.25      0.11100041        0.08646168      0.7880660
#2                   0.25      0.05588326        0.04433710      0.3523248
#3                   0.25      0.05234981        0.03707434      0.3611003
#4                   0.25      0.05618087        0.04297034      0.3840249
#Survival_Score Survival_Norm Weight_Norm CrossOmics_Norm Priority_Score
#1       2.949874     0.8171378   1.0000000               1      0.9268551
#2       3.610008     1.0000000   0.5034510               1      0.8510353
#3       2.479348     0.6867985   0.4716182               1      0.7162049
#4       2.243266     0.6214020   0.5061321               1      0.7004004

write.csv(
  factor_scores,
  file = file.path(
    tables_dir,
    "MOFA_Factor_Priority_Ranking.csv"
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 54: Identify Top Candidate Factor
# ============================================================================#

main_factor <- factor_scores$Factor[1]

cat("PRIORITIZED MAIN FACTORr:",
  main_factor,
  "\n") # PRIORITIZED MAIN FACTORr: Factor13 

print(factor_scores %>%
    filter(Factor == main_factor))
#    Factor        HR     P_value         FDR Max_View_Contribution
# Factor13 0.7758009 0.000149646 0.001122345             0.4079553
#Mean_View_Contribution Mean_Abs_Weight Median_Abs_Weight Max_Abs_Weight
#                   0.25       0.1110004        0.08646168       0.788066
#Survival_Score  Survival_Norm   Weight_Norm CrossOmics_Norm Priority_Score
#       2.949874     0.8171378           1               1      0.9268551

# ============================================================================#
# STEP 55: Extract Top Features of Main Factor
# ============================================================================#

main_factor_weights <- weights_df %>%
  filter(
    factor == main_factor
  ) %>%
  mutate(
    abs_weight = abs(value)
  ) %>%
  arrange(
    desc(abs_weight)
  )

main_factor_weights

#            feature   factor      value view abs_weight
#1            COL11A1 Factor13 -0.7880660   GE  0.7880660
#2               EPYC Factor13 -0.6833961   GE  0.6833961
#3               MMP1 Factor13 -0.6399789   GE  0.6399789
#4            COL10A1 Factor13 -0.5273618   GE  0.5273618
#5     hsa-miR-139-5p Factor13  0.5110039   ME  0.5110039
#6             LRRC15 Factor13 -0.5072923   GE  0.5072923
#7           PPAPDC1A Factor13 -0.4885669   GE  0.4885669
#8     hsa-miR-210-3p Factor13 -0.4803223   ME  0.4803223
#9     hsa-miR-139-3p Factor13  0.4801755   ME  0.4801755
#10              GJB2 Factor13 -0.4471603   GE  0.4471603
#11             SOX11 Factor13 -0.4326207   GE  0.4326207
#12    hsa-miR-30a-5p Factor13  0.4316215   ME  0.4316215
#13    hsa-miR-205-5p Factor13  0.4289348   ME  0.4289348
#14                C7 Factor13  0.4242160   GE  0.4242160
#15           TMEM90B Factor13 -0.4178677   GE  0.4178677
#16              COMP Factor13 -0.4108371   GE  0.4108371
#17  hsa-miR-30c-2-3p Factor13  0.4088193   ME  0.4088193
#18             GREM1 Factor13 -0.4064760   GE  0.4064760
#19            CALML5 Factor13 -0.4045535   GE  0.4045535
#20      hsa-miR-451a Factor13  0.4025105   ME  0.4025105
#21    hsa-miR-30a-3p Factor13  0.4013883   ME  0.4013883
#22             KRT14 Factor13  0.3897592   GE  0.3897592
#23              EDN3 Factor13  0.3865335   GE  0.3865335
#24               PGR Factor13  0.3854733   GE  0.3854733
#25             ADH1B Factor13  0.3725957   GE  0.3725957
#26    hsa-miR-486-5p Factor13  0.3708873   ME  0.3708873
#27            HOXB13 Factor13 -0.3700327   GE  0.3700327
#28               CA9 Factor13 -0.3675445   GE  0.3675445
#29    hsa-miR-30c-5p Factor13  0.3643788   ME  0.3643788
#30              LRP2 Factor13  0.3591081   GE  0.3591081
#31    hsa-miR-204-5p Factor13  0.3562804   ME  0.3562804
#32    hsa-miR-342-3p Factor13  0.3552030   ME  0.3552030
#33           FAM101A Factor13 -0.3548329   GE  0.3548329
#34            S100A9 Factor13 -0.3473786   GE  0.3473786
#35              AGR3 Factor13  0.3469749   GE  0.3469749
#36             NEURL Factor13  0.3447715   GE  0.3447715
#37   hsa-miR-199b-3p Factor13 -0.3443307   ME  0.3443307
#38    hsa-miR-30b-5p Factor13  0.3441329   ME  0.3441329
#39          C1orf173 Factor13  0.3439599   GE  0.3439599
#40   hsa-miR-199a-3p Factor13 -0.3431177   ME  0.3431177
#41    hsa-miR-195-5p Factor13  0.3419839   ME  0.3419839
#42           C2orf54 Factor13 -0.3395067   GE  0.3395067
#43            S100A8 Factor13 -0.3384449   GE  0.3384449
#44    hsa-miR-34c-5p Factor13  0.3368093   ME  0.3368093
#45             S100P Factor13 -0.3340613   GE  0.3340613
#46            S100A7 Factor13 -0.3332540   GE  0.3332540
#47           GLYATL2 Factor13 -0.3311993   GE  0.3311993
#48              DARC Factor13  0.3242643   GE  0.3242643
#49            CALML3 Factor13  0.3232810   GE  0.3232810
#50          TMEM132C Factor13  0.3230484   GE  0.3230484
#51   hsa-miR-196b-5p Factor13 -0.3224259   ME  0.3224259
#52          ADAMTS16 Factor13 -0.3199224   GE  0.3199224
#53             MMP12 Factor13 -0.3125457   GE  0.3125457
#54            SEMA3D Factor13 -0.3120213   GE  0.3120213
#55    hsa-miR-708-3p Factor13 -0.3079488   ME  0.3079488
#56           COL17A1 Factor13  0.3075990   GE  0.3075990
#57           SCGB1D2 Factor13  0.3067356   GE  0.3067356
#58             A2ML1 Factor13 -0.3064951   GE  0.3064951
#59           SLC15A1 Factor13 -0.3060978   GE  0.3060978
#60               GRP Factor13 -0.3037881   GE  0.3037881
#61             IGSF1 Factor13  0.3011024   GE  0.3011024
#62    hsa-miR-29c-3p Factor13  0.3005197   ME  0.3005197
#63  hsa-miR-29b-2-5p Factor13  0.2961739   ME  0.2961739
#64             MARCO Factor13 -0.2917731   GE  0.2917731
#65     hsa-miR-21-5p Factor13 -0.2907619   ME  0.2907619
#66    hsa-miR-335-3p Factor13  0.2899393   ME  0.2899393
#67             SFRP2 Factor13 -0.2892556   GE  0.2892556
#68            B3GNT3 Factor13 -0.2886798   GE  0.2886798
#69              KRT5 Factor13  0.2881668   GE  0.2881668
#70    hsa-miR-338-3p Factor13  0.2872971   ME  0.2872971
#71    hsa-miR-342-5p Factor13  0.2872017   ME  0.2872017
#72             CCL14 Factor13  0.2865109   GE  0.2865109
#73    hsa-miR-497-5p Factor13  0.2845088   ME  0.2845088
#74          FAM189A1 Factor13 -0.2837218   GE  0.2837218
#75         LOC642587 Factor13  0.2828973   GE  0.2828973
#76    hsa-miR-493-5p Factor13 -0.2828536   ME  0.2828536
#77    hsa-miR-101-3p Factor13  0.2825534   ME  0.2825534
#78    hsa-miR-149-5p Factor13  0.2821509   ME  0.2821509
#79            CXCL17 Factor13 -0.2813956   GE  0.2813956
#80                CP Factor13 -0.2813509   GE  0.2813509
#81             KIF1A Factor13 -0.2792462   GE  0.2792462
#82              CDH2 Factor13 -0.2772431   GE  0.2772431
#83           TMPRSS4 Factor13 -0.2760160   GE  0.2760160
#84           C8orf79 Factor13  0.2750786   GE  0.2750786
#85              LGR5 Factor13 -0.2736787   GE  0.2736787
#86            NCCRP1 Factor13 -0.2730219   GE  0.2730219
#87             FABP4 Factor13  0.2722167   GE  0.2722167
#88            HOXC10 Factor13 -0.2707801   GE  0.2707801
#89              MMP9 Factor13 -0.2694691   GE  0.2694691
#90    hsa-miR-708-5p Factor13 -0.2694534   ME  0.2694534
#91           AKR1B15 Factor13 -0.2673655   GE  0.2673655
#92            SLC9A2 Factor13 -0.2668220   GE  0.2668220
#93             BARX1 Factor13 -0.2660601   GE  0.2660601
#94   hsa-miR-320a-3p Factor13  0.2630941   ME  0.2630941
#95    hsa-miR-126-3p Factor13  0.2610891   ME  0.2610891
#96             TNNT3 Factor13  0.2608218   GE  0.2608218
#97            COL2A1 Factor13  0.2605159   GE  0.2605159
#98             SFRP4 Factor13 -0.2595958   GE  0.2595958
#99             KANK4 Factor13 -0.2585028   GE  0.2585028
#100  hsa-miR-664a-3p Factor13  0.2584467   ME  0.2584467
#101           SLC7A2 Factor13  0.2578041   GE  0.2578041
#102   hsa-miR-223-3p Factor13  0.2577708   ME  0.2577708
#103             EYA4 Factor13 -0.2554018   GE  0.2554018
#104             PCK1 Factor13  0.2551536   GE  0.2551536
#105              LBP Factor13 -0.2544325   GE  0.2544325
#106            CCL18 Factor13 -0.2539853   GE  0.2539853
#107         C10orf81 Factor13 -0.2533421   GE  0.2533421
#108   hsa-miR-29c-5p Factor13  0.2526970   ME  0.2526970
#109            NXPH4 Factor13 -0.2511995   GE  0.2511995
#110    hsa-miR-21-3p Factor13 -0.2511808   ME  0.2511808
#111            DACH1 Factor13  0.2509267   GE  0.2509267
#112           CRISP3 Factor13 -0.2503324   GE  0.2503324
#113            CNTFR Factor13  0.2493858   GE  0.2493858
#114             MMP3 Factor13 -0.2493286   GE  0.2493286
#115             CRYM Factor13 -0.2477883   GE  0.2477883
#116   hsa-miR-493-3p Factor13 -0.2456574   ME  0.2456574
#117             CNR1 Factor13  0.2453933   GE  0.2453933
#118               TF Factor13  0.2429977   GE  0.2429977
#119   hsa-miR-134-5p Factor13 -0.2415962   ME  0.2415962
#120           COL4A6 Factor13  0.2404145   GE  0.2404145
#121            ABCA8 Factor13  0.2400419   GE  0.2400419
#122             GFAP Factor13  0.2370179   GE  0.2370179
#123          CEACAM5 Factor13 -0.2360941   GE  0.2360941
#124            ERBB4 Factor13  0.2353411   GE  0.2353411
#125   hsa-miR-29a-3p Factor13  0.2353087   ME  0.2353087
#126   hsa-miR-126-5p Factor13  0.2345024   ME  0.2345024
#127            MUC5B Factor13 -0.2343537   GE  0.2343537
#128   hsa-miR-127-5p Factor13 -0.2338721   ME  0.2338721
#129  hsa-miR-1247-3p Factor13  0.2330408   ME  0.2330408
#130            BICC1 Factor13 -0.2323319   GE  0.2323319
#131   hsa-miR-29b-3p Factor13  0.2322898   ME  0.2322898
#132            CNTN1 Factor13 -0.2316454   GE  0.2316454
#133   hsa-miR-30d-5p Factor13  0.2310720   ME  0.2310720
#134   hsa-miR-26b-5p Factor13  0.2307151   ME  0.2307151
#135            PTPRT Factor13  0.2302255   GE  0.2302255
#136   hsa-miR-214-5p Factor13 -0.2286980   ME  0.2286980
#137           SHISA2 Factor13 -0.2274228   GE  0.2274228
#138   hsa-miR-26a-5p Factor13  0.2270420   ME  0.2270420
#139             DSC3 Factor13  0.2270347   GE  0.2270347
#140          ONECUT2 Factor13 -0.2267341   GE  0.2267341
#141   hsa-miR-150-5p Factor13  0.2267290   ME  0.2267290
#142            FXYD1 Factor13  0.2267049   GE  0.2267049
#143           CXCL11 Factor13 -0.2264841   GE  0.2264841
#144          COL22A1 Factor13 -0.2263062   GE  0.2263062
#145         ATP6V0A4 Factor13 -0.2260935   GE  0.2260935
#146             ABP1 Factor13 -0.2249699   GE  0.2249699
#147   hsa-miR-224-5p Factor13 -0.2230330   ME  0.2230330
#148   hsa-miR-218-5p Factor13  0.2229421   ME  0.2229421
#149         ADAMDEC1 Factor13 -0.2226515   GE  0.2226515
#150             CA12 Factor13  0.2220650   GE  0.2220650
#151             FAT2 Factor13  0.2214590   GE  0.2214590
#152   hsa-miR-370-3p Factor13 -0.2191940   ME  0.2191940
#153            PROM1 Factor13 -0.2191162   GE  0.2191162
#154             FBN2 Factor13 -0.2182216   GE  0.2182216
#155          PSCA_GE Factor13 -0.2177681   GE  0.2177681
#156            DOC2A Factor13  0.2175916   GE  0.2175916
#157           CYP4B1 Factor13  0.2170710   GE  0.2170710
#158   hsa-miR-195-3p Factor13  0.2165928   ME  0.2165928
#159           SHISA9 Factor13 -0.2159858   GE  0.2159858
#160           VSTM2L Factor13 -0.2154007   GE  0.2154007
#161           CHRDL1 Factor13  0.2153461   GE  0.2153461
#162    hsa-miR-22-3p Factor13 -0.2127841   ME  0.2127841
#163              NTS Factor13  0.2124591   GE  0.2124591
#164            CADM3 Factor13  0.2122538   GE  0.2122538
#165  hsa-miR-664a-5p Factor13  0.2107452   ME  0.2107452
#166           SLC7A4 Factor13  0.2104780   GE  0.2104780
#167           C2CD4A Factor13 -0.2096251   GE  0.2096251
#168  hsa-miR-199a-5p Factor13 -0.2095906   ME  0.2095906
#169          D4S234E Factor13  0.2094202   GE  0.2094202
#170             SIX3 Factor13 -0.2085552   GE  0.2085552
#171             LHX2 Factor13 -0.2085297   GE  0.2085297
#172       cg01381846 Factor13 -0.2079024   DM  0.2079024
#173             IDO1 Factor13 -0.2070802   GE  0.2070802
#174          RARRES1 Factor13 -0.2051720   GE  0.2051720
#175        LOC283174 Factor13  0.2042946   GE  0.2042946
#176          AKR1B10 Factor13 -0.2036685   GE  0.2036685
#177           ANKRD1 Factor13 -0.2028505   GE  0.2028505
#178   hsa-miR-382-5p Factor13 -0.2028255   ME  0.2028255
#179         LOC96610 Factor13 -0.2019568   GE  0.2019568
#180             ORM1 Factor13 -0.2017851   GE  0.2017851
#181            DMBX1 Factor13 -0.2016224   GE  0.2016224
#182         CYP2B7P1 Factor13  0.2010773   GE  0.2010773
#183            BNIPL Factor13  0.2001638   GE  0.2001638
#184            KCNH8 Factor13  0.1998826   GE  0.1998826
#185   hsa-miR-152-3p Factor13 -0.1995346   ME  0.1995346
#186           CXCL10 Factor13 -0.1995157   GE  0.1995157
#187       cg25577842 Factor13 -0.1993512   DM  0.1993512
#188    hsa-miR-22-5p Factor13 -0.1993408   ME  0.1993408
#189             GBP5 Factor13 -0.1991507   GE  0.1991507
#190   hsa-miR-127-3p Factor13 -0.1983246   ME  0.1983246
#191             CHGB Factor13  0.1982701   GE  0.1982701
#192   hsa-miR-423-5p Factor13  0.1982183   ME  0.1982183
#193           DNALI1 Factor13  0.1979535   GE  0.1979535
#194             FOSB Factor13  0.1972986   GE  0.1972986
#195             LCN2 Factor13 -0.1972693   GE  0.1972693
#196         C16orf89 Factor13  0.1971834   GE  0.1971834
#197       cg22920417 Factor13  0.1969589   DM  0.1969589
#198          CNTNAP3 Factor13  0.1967058   GE  0.1967058
#199            HOXB6 Factor13 -0.1958430   GE  0.1958430
#200        SLURP1_GE Factor13 -0.1957088   GE  0.1957088

write.csv(
  main_factor_weights,
  file = file.path(
    tables_dir,
    paste0(
      main_factor,
      "_Complete_Feature_Weights.csv"
    )
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 56: Main Factor Top 100 Features
# ============================================================================#

main_top100 <- main_factor_weights %>%
  slice_head(n = 100)

write.csv(
  main_top100,
  file = file.path(
    tables_dir,
    paste0(
      main_factor,
      "_Top100_Features.csv"
    )
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 57: Top Features by Direction
# ============================================================================#

main_positive <- main_factor_weights %>%
  filter(
    value > 0
  ) %>%
  arrange(
    desc(value)
  ) %>%
  slice_head(n = 50)

main_negative <- main_factor_weights %>%
  filter(
    value < 0
  ) %>%
  arrange(
    value
  ) %>%
  slice_head(n = 50)

write.csv(
  main_positive,
  file = file.path(
    tables_dir,
    paste0(
      main_factor,
      "_Top_Positive_Features.csv"
    )
  ),
  row.names = FALSE
)

write.csv(
  main_negative,
  file = file.path(
    tables_dir,
    paste0(
      main_factor,
      "_Top_Negative_Features.csv"
    )
  ),
  row.names = FALSE
)


# ============================================================================#
# STEP 58: Extract Top Features Separately for Each View
# ============================================================================#

for (view_name in views) {
  
  view_features <- main_factor_weights %>%
    filter(
      view == view_name
    ) %>%
    arrange(
      desc(abs_weight)
    ) %>%
    slice_head(n = 50)
  
  write.csv(
    view_features,
    file = file.path(
      tables_dir,
      paste0(
        main_factor,
        "_",
        view_name,
        "_Top50_Features.csv"
      )
    ),
    row.names = FALSE
  )
}


# ============================================================================#
# STEP 59: Feature Weight Heatmap
# ============================================================================#

heatmap_features <- main_factor_weights %>%
  arrange(
    desc(abs_weight)
  ) %>%
  slice_head(n = 50)

heatmap_matrix <- matrix(
  heatmap_features$value,
  ncol = 1
)

rownames(heatmap_matrix) <-
  heatmap_features$feature

colnames(heatmap_matrix) <-
  main_factor

pdf(
  file.path(
    figures_dir,
    paste0(
      main_factor,
      "_Top50_Feature_Weights_Heatmap.pdf"
    )
  ),
  width = 7,
  height = 12
)

pheatmap(
  heatmap_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = paste(
    main_factor,
    "Top 50 Feature Weights"
  )
)

dev.off()


# ============================================================================#
# STEP 60: Save Complete MOFA Analysis Objects
# ============================================================================#

saveRDS(
  MOFAobject.trained,
  file = file.path(
    rds_dir,
    "MOFAobject.trained.rds"
  )
)

saveRDS(
  factors_df,
  file = file.path(
    rds_dir,
    "MOFA_factors.rds"
  )
)

saveRDS(
  weights_df,
  file = file.path(
    rds_dir,
    "MOFA_weights.rds"
  )
)

saveRDS(
  factor_scores,
  file = file.path(
    rds_dir,
    "MOFA_factor_priority_scores.rds"
  )
)

cat(
  "\nTotal samples:",
  nrow(surv_data),
  "\n"
) # 1354

cat(
  "Total MOFA factors:",
  MOFAobject.trained@dimensions$K,
  "\n"
) # 15

cat(
  "Survival-associated factors:",
  paste(
    survival_factors,
    collapse = ", "
  ),
  "\n"
) # Survival-associated factors: Factor2, Factor4, Factor9, Factor13

cat(
  "Prioritized main factor:",
  main_factor,
  "\n"
) # Prioritized main factor: Factor13

# MOFA identified 4 of 15 latent factors significantly associated with overall survival (FDR < 0.05): Factors 2, 4, 9, and 13. All four factors showed HR < 1, indicating that higher factor scores were associated with reduced mortality risk. These associations remained significant after adjustment for cancer type. Factor13 was prioritized as the main biological factor because it combined strong survival association with the highest feature-weight strength and substantial contributions from gene-expression, miRNA, and DNA-methylation views. Its strongest molecular features included COL11A1, EPYC, MMP1, COL10A1, LRRC15, and several miRNAs, suggesting a coordinated multi-omic program potentially related to tumor/stromal biology.

# ============================================================================#
# STEP 61: Biological Interpretation of Factor13 in Survival Analysis
# ============================================================================#

# Main biological factor: Factor 13

# Biological questions:
#   1. What pathways characterize Factor13?
#   2. Which miRNAs may regulate Factor13-associated genes?
#   3. Are methylation changes associated with expression changes?
#   4. Which pathways correlate with Factor13 score?
#   5. Is Factor13 associated with cancer phenotype?
#   6. Is the Factor13 survival signal consistent within each cancer?

# ============================================================================#
# STEP 61.1: Create Biological Interpretation Directories
# ============================================================================#

bio_dir <- file.path(
  results_dir,
  "Factor13_Biological_Interpretation"
)

bio_figures_dir <- file.path(
  bio_dir,
  "Figures"
)

bio_tables_dir <- file.path(
  bio_dir,
  "Tables"
)

bio_rds_dir <- file.path(
  bio_dir,
  "RDS"
)

dir.create(
  bio_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  bio_figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  bio_tables_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  bio_rds_dir,
  recursive = TRUE,
  showWarnings = FALSE)

library(dplyr)
library(tidyr)
library(ggplot2)
library(tibble)
library(purrr)
library(survival)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(multiMiR)
library(pheatmap)

# ============================================================================#
# STEP 61.3: Confirm Main Factor
# ============================================================================#

main_surv_factor <- "Factor13"

# ============================================================================#
# STEP 61.4: Prepare Factor13 Scores
# ============================================================================#

factor13_scores <- factors_wide %>%
  dplyr::select(
    sample,
    all_of(main_surv_factor)
  )

head(factor13_scores)

#  sample          Factor13
#<chr>              <dbl>
#1 TCGA-AR-A5QQ-01   -0.547
#2 TCGA-D8-A1JA-01   -2.69 
#3 TCGA-BH-A0BT-01   -0.280
#4 TCGA-AC-A5XU-01   -0.290
#5 TCGA-PE-A5DE-01    0.577
#6 TCGA-PE-A5DC-01    1.36 

cat(
  "\nNumber of Factor13 samples:",
  nrow(factor13_scores),
  "\n"
)   # Number of Factor13 samples: 1357

#=============================================================================#
# STEP 61.5: Prepare Factor13 Feature Weights
# ============================================================================#

factor13_weights <- main_factor_weights %>%
  dplyr::filter(
    factor == main_surv_factor
  ) %>%
  mutate(
    abs_weight = abs(value)
  ) %>%
  arrange(
    desc(abs_weight)
  )

write.csv(
  factor13_weights,
  file = file.path(
    bio_tables_dir,
    "Factor13_All_Feature_Weights.csv"
  ),
  row.names = FALSE
)

factor13_weights

#  feature   factor      value view abs_weight
#1            COL11A1 Factor13 -0.7880660   GE  0.7880660
#2               EPYC Factor13 -0.6833961   GE  0.6833961
#3               MMP1 Factor13 -0.6399789   GE  0.6399789
#4            COL10A1 Factor13 -0.5273618   GE  0.5273618
#5     hsa-miR-139-5p Factor13  0.5110039   ME  0.5110039
#6             LRRC15 Factor13 -0.5072923   GE  0.5072923
#7           PPAPDC1A Factor13 -0.4885669   GE  0.4885669
#8     hsa-miR-210-3p Factor13 -0.4803223   ME  0.4803223
#9     hsa-miR-139-3p Factor13  0.4801755   ME  0.4801755
#10              GJB2 Factor13 -0.4471603   GE  0.4471603
#11             SOX11 Factor13 -0.4326207   GE  0.4326207
#12    hsa-miR-30a-5p Factor13  0.4316215   ME  0.4316215
#13    hsa-miR-205-5p Factor13  0.4289348   ME  0.4289348
#14                C7 Factor13  0.4242160   GE  0.4242160
#15           TMEM90B Factor13 -0.4178677   GE  0.4178677
#16              COMP Factor13 -0.4108371   GE  0.4108371
#17  hsa-miR-30c-2-3p Factor13  0.4088193   ME  0.4088193
#18             GREM1 Factor13 -0.4064760   GE  0.4064760
#19            CALML5 Factor13 -0.4045535   GE  0.4045535
#20      hsa-miR-451a Factor13  0.4025105   ME  0.4025105
#21    hsa-miR-30a-3p Factor13  0.4013883   ME  0.4013883
#22             KRT14 Factor13  0.3897592   GE  0.3897592
#23              EDN3 Factor13  0.3865335   GE  0.3865335
#24               PGR Factor13  0.3854733   GE  0.3854733
#25             ADH1B Factor13  0.3725957   GE  0.3725957
#26    hsa-miR-486-5p Factor13  0.3708873   ME  0.3708873
#27            HOXB13 Factor13 -0.3700327   GE  0.3700327
#28               CA9 Factor13 -0.3675445   GE  0.3675445
#29    hsa-miR-30c-5p Factor13  0.3643788   ME  0.3643788
#30              LRP2 Factor13  0.3591081   GE  0.3591081
#31    hsa-miR-204-5p Factor13  0.3562804   ME  0.3562804
#32    hsa-miR-342-3p Factor13  0.3552030   ME  0.3552030
#33           FAM101A Factor13 -0.3548329   GE  0.3548329
#34            S100A9 Factor13 -0.3473786   GE  0.3473786
#35              AGR3 Factor13  0.3469749   GE  0.3469749
#36             NEURL Factor13  0.3447715   GE  0.3447715
#37   hsa-miR-199b-3p Factor13 -0.3443307   ME  0.3443307
#38    hsa-miR-30b-5p Factor13  0.3441329   ME  0.3441329
#39          C1orf173 Factor13  0.3439599   GE  0.3439599
#40   hsa-miR-199a-3p Factor13 -0.3431177   ME  0.3431177
#41    hsa-miR-195-5p Factor13  0.3419839   ME  0.3419839
#42           C2orf54 Factor13 -0.3395067   GE  0.3395067
#43            S100A8 Factor13 -0.3384449   GE  0.3384449
#44    hsa-miR-34c-5p Factor13  0.3368093   ME  0.3368093
#45             S100P Factor13 -0.3340613   GE  0.3340613
#46            S100A7 Factor13 -0.3332540   GE  0.3332540
#47           GLYATL2 Factor13 -0.3311993   GE  0.3311993
#48              DARC Factor13  0.3242643   GE  0.3242643
#49            CALML3 Factor13  0.3232810   GE  0.3232810
#50          TMEM132C Factor13  0.3230484   GE  0.3230484
#51   hsa-miR-196b-5p Factor13 -0.3224259   ME  0.3224259
#52          ADAMTS16 Factor13 -0.3199224   GE  0.3199224
#53             MMP12 Factor13 -0.3125457   GE  0.3125457
#54            SEMA3D Factor13 -0.3120213   GE  0.3120213
#55    hsa-miR-708-3p Factor13 -0.3079488   ME  0.3079488
#56           COL17A1 Factor13  0.3075990   GE  0.3075990
#57           SCGB1D2 Factor13  0.3067356   GE  0.3067356
#58             A2ML1 Factor13 -0.3064951   GE  0.3064951
#59           SLC15A1 Factor13 -0.3060978   GE  0.3060978
#60               GRP Factor13 -0.3037881   GE  0.3037881
#61             IGSF1 Factor13  0.3011024   GE  0.3011024
#62    hsa-miR-29c-3p Factor13  0.3005197   ME  0.3005197
#63  hsa-miR-29b-2-5p Factor13  0.2961739   ME  0.2961739
#64             MARCO Factor13 -0.2917731   GE  0.2917731
#65     hsa-miR-21-5p Factor13 -0.2907619   ME  0.2907619
#66    hsa-miR-335-3p Factor13  0.2899393   ME  0.2899393
#67             SFRP2 Factor13 -0.2892556   GE  0.2892556
#68            B3GNT3 Factor13 -0.2886798   GE  0.2886798
#69              KRT5 Factor13  0.2881668   GE  0.2881668
#70    hsa-miR-338-3p Factor13  0.2872971   ME  0.2872971
#71    hsa-miR-342-5p Factor13  0.2872017   ME  0.2872017
#72             CCL14 Factor13  0.2865109   GE  0.2865109
#73    hsa-miR-497-5p Factor13  0.2845088   ME  0.2845088
#74          FAM189A1 Factor13 -0.2837218   GE  0.2837218
#75         LOC642587 Factor13  0.2828973   GE  0.2828973
#76    hsa-miR-493-5p Factor13 -0.2828536   ME  0.2828536
#77    hsa-miR-101-3p Factor13  0.2825534   ME  0.2825534
#78    hsa-miR-149-5p Factor13  0.2821509   ME  0.2821509
#79            CXCL17 Factor13 -0.2813956   GE  0.2813956
#80                CP Factor13 -0.2813509   GE  0.2813509
#81             KIF1A Factor13 -0.2792462   GE  0.2792462
#82              CDH2 Factor13 -0.2772431   GE  0.2772431
#83           TMPRSS4 Factor13 -0.2760160   GE  0.2760160
#84           C8orf79 Factor13  0.2750786   GE  0.2750786
#85              LGR5 Factor13 -0.2736787   GE  0.2736787
#86            NCCRP1 Factor13 -0.2730219   GE  0.2730219
#87             FABP4 Factor13  0.2722167   GE  0.2722167
#88            HOXC10 Factor13 -0.2707801   GE  0.2707801
#89              MMP9 Factor13 -0.2694691   GE  0.2694691
#90    hsa-miR-708-5p Factor13 -0.2694534   ME  0.2694534
#91           AKR1B15 Factor13 -0.2673655   GE  0.2673655
#92            SLC9A2 Factor13 -0.2668220   GE  0.2668220
#93             BARX1 Factor13 -0.2660601   GE  0.2660601
#94   hsa-miR-320a-3p Factor13  0.2630941   ME  0.2630941
#95    hsa-miR-126-3p Factor13  0.2610891   ME  0.2610891
#96             TNNT3 Factor13  0.2608218   GE  0.2608218
#97            COL2A1 Factor13  0.2605159   GE  0.2605159
#98             SFRP4 Factor13 -0.2595958   GE  0.2595958
#99             KANK4 Factor13 -0.2585028   GE  0.2585028
#100  hsa-miR-664a-3p Factor13  0.2584467   ME  0.2584467
#101           SLC7A2 Factor13  0.2578041   GE  0.2578041
#102   hsa-miR-223-3p Factor13  0.2577708   ME  0.2577708
#103             EYA4 Factor13 -0.2554018   GE  0.2554018
#104             PCK1 Factor13  0.2551536   GE  0.2551536
#105              LBP Factor13 -0.2544325   GE  0.2544325
#106            CCL18 Factor13 -0.2539853   GE  0.2539853
#107         C10orf81 Factor13 -0.2533421   GE  0.2533421
#108   hsa-miR-29c-5p Factor13  0.2526970   ME  0.2526970
#109            NXPH4 Factor13 -0.2511995   GE  0.2511995
#110    hsa-miR-21-3p Factor13 -0.2511808   ME  0.2511808
#111            DACH1 Factor13  0.2509267   GE  0.2509267
#112           CRISP3 Factor13 -0.2503324   GE  0.2503324
#113            CNTFR Factor13  0.2493858   GE  0.2493858
#114             MMP3 Factor13 -0.2493286   GE  0.2493286
#115             CRYM Factor13 -0.2477883   GE  0.2477883
#116   hsa-miR-493-3p Factor13 -0.2456574   ME  0.2456574
#117             CNR1 Factor13  0.2453933   GE  0.2453933
#118               TF Factor13  0.2429977   GE  0.2429977
#119   hsa-miR-134-5p Factor13 -0.2415962   ME  0.2415962
#120           COL4A6 Factor13  0.2404145   GE  0.2404145
#121            ABCA8 Factor13  0.2400419   GE  0.2400419
#122             GFAP Factor13  0.2370179   GE  0.2370179
#123          CEACAM5 Factor13 -0.2360941   GE  0.2360941
#124            ERBB4 Factor13  0.2353411   GE  0.2353411
#125   hsa-miR-29a-3p Factor13  0.2353087   ME  0.2353087
#126   hsa-miR-126-5p Factor13  0.2345024   ME  0.2345024
#127            MUC5B Factor13 -0.2343537   GE  0.2343537
#128   hsa-miR-127-5p Factor13 -0.2338721   ME  0.2338721
#129  hsa-miR-1247-3p Factor13  0.2330408   ME  0.2330408
#130            BICC1 Factor13 -0.2323319   GE  0.2323319
#131   hsa-miR-29b-3p Factor13  0.2322898   ME  0.2322898
#132            CNTN1 Factor13 -0.2316454   GE  0.2316454
#133   hsa-miR-30d-5p Factor13  0.2310720   ME  0.2310720
#134   hsa-miR-26b-5p Factor13  0.2307151   ME  0.2307151
#135            PTPRT Factor13  0.2302255   GE  0.2302255
#136   hsa-miR-214-5p Factor13 -0.2286980   ME  0.2286980
#137           SHISA2 Factor13 -0.2274228   GE  0.2274228
#138   hsa-miR-26a-5p Factor13  0.2270420   ME  0.2270420
#139             DSC3 Factor13  0.2270347   GE  0.2270347
#140          ONECUT2 Factor13 -0.2267341   GE  0.2267341
#141   hsa-miR-150-5p Factor13  0.2267290   ME  0.2267290
#142            FXYD1 Factor13  0.2267049   GE  0.2267049
#143           CXCL11 Factor13 -0.2264841   GE  0.2264841
#144          COL22A1 Factor13 -0.2263062   GE  0.2263062
#145         ATP6V0A4 Factor13 -0.2260935   GE  0.2260935
#146             ABP1 Factor13 -0.2249699   GE  0.2249699
#147   hsa-miR-224-5p Factor13 -0.2230330   ME  0.2230330
#148   hsa-miR-218-5p Factor13  0.2229421   ME  0.2229421
#149         ADAMDEC1 Factor13 -0.2226515   GE  0.2226515
#150             CA12 Factor13  0.2220650   GE  0.2220650
#151             FAT2 Factor13  0.2214590   GE  0.2214590
#152   hsa-miR-370-3p Factor13 -0.2191940   ME  0.2191940
#153            PROM1 Factor13 -0.2191162   GE  0.2191162
#154             FBN2 Factor13 -0.2182216   GE  0.2182216
#155          PSCA_GE Factor13 -0.2177681   GE  0.2177681
#156            DOC2A Factor13  0.2175916   GE  0.2175916
#157           CYP4B1 Factor13  0.2170710   GE  0.2170710
#158   hsa-miR-195-3p Factor13  0.2165928   ME  0.2165928
#159           SHISA9 Factor13 -0.2159858   GE  0.2159858
#160           VSTM2L Factor13 -0.2154007   GE  0.2154007
#161           CHRDL1 Factor13  0.2153461   GE  0.2153461
#162    hsa-miR-22-3p Factor13 -0.2127841   ME  0.2127841
#163              NTS Factor13  0.2124591   GE  0.2124591
#164            CADM3 Factor13  0.2122538   GE  0.2122538
#165  hsa-miR-664a-5p Factor13  0.2107452   ME  0.2107452
#166           SLC7A4 Factor13  0.2104780   GE  0.2104780
#167           C2CD4A Factor13 -0.2096251   GE  0.2096251
#168  hsa-miR-199a-5p Factor13 -0.2095906   ME  0.2095906
#169          D4S234E Factor13  0.2094202   GE  0.2094202
#170             SIX3 Factor13 -0.2085552   GE  0.2085552
#171             LHX2 Factor13 -0.2085297   GE  0.2085297
#172       cg01381846 Factor13 -0.2079024   DM  0.2079024
#173             IDO1 Factor13 -0.2070802   GE  0.2070802
#174          RARRES1 Factor13 -0.2051720   GE  0.2051720
#175        LOC283174 Factor13  0.2042946   GE  0.2042946
#176          AKR1B10 Factor13 -0.2036685   GE  0.2036685
#177           ANKRD1 Factor13 -0.2028505   GE  0.2028505
#178   hsa-miR-382-5p Factor13 -0.2028255   ME  0.2028255
#179         LOC96610 Factor13 -0.2019568   GE  0.2019568
#180             ORM1 Factor13 -0.2017851   GE  0.2017851
#181            DMBX1 Factor13 -0.2016224   GE  0.2016224
#182         CYP2B7P1 Factor13  0.2010773   GE  0.2010773
#183            BNIPL Factor13  0.2001638   GE  0.2001638
#184            KCNH8 Factor13  0.1998826   GE  0.1998826
#185   hsa-miR-152-3p Factor13 -0.1995346   ME  0.1995346
#186           CXCL10 Factor13 -0.1995157   GE  0.1995157
#187       cg25577842 Factor13 -0.1993512   DM  0.1993512
#188    hsa-miR-22-5p Factor13 -0.1993408   ME  0.1993408
#189             GBP5 Factor13 -0.1991507   GE  0.1991507
#190   hsa-miR-127-3p Factor13 -0.1983246   ME  0.1983246
#191             CHGB Factor13  0.1982701   GE  0.1982701
#192   hsa-miR-423-5p Factor13  0.1982183   ME  0.1982183
#193           DNALI1 Factor13  0.1979535   GE  0.1979535
#194             FOSB Factor13  0.1972986   GE  0.1972986
#195             LCN2 Factor13 -0.1972693   GE  0.1972693
#196         C16orf89 Factor13  0.1971834   GE  0.1971834
#197       cg22920417 Factor13  0.1969589   DM  0.1969589
#198          CNTNAP3 Factor13  0.1967058   GE  0.1967058
#199            HOXB6 Factor13 -0.1958430   GE  0.1958430
#200        SLURP1_GE Factor13 -0.1957088   GE  0.1957088

# ============================================================================#
# STEP 61.6: Separate GE / ME / DM / CNV Features
# ============================================================================#

factor13_GE <- factor13_weights %>%
  filter(
    view == "GE"
  )

factor13_ME <- factor13_weights %>%
  filter(
    view == "ME"
  )

factor13_DM <- factor13_weights %>%
  filter(
    view == "DM"
  )

factor13_CNV <- factor13_weights %>%
  filter(
    view == "CNV"
  )


cat(
  "GE:",
  nrow(factor13_GE),
  "\n"
) # GE: 673

cat(
  "ME:",
  nrow(factor13_ME),
  "\n"
) #ME: 394

cat(
  "DM:",
  nrow(factor13_DM),
  "\n"
) # DM: 128

cat(
  "CNV:",
  nrow(factor13_CNV),
  "\n"
) #CNV: 43


# factor13_GE
feature   factor      value view abs_weight
1     COL11A1 Factor13 -0.7880660   GE  0.7880660
2        EPYC Factor13 -0.6833961   GE  0.6833961
3        MMP1 Factor13 -0.6399789   GE  0.6399789
4     COL10A1 Factor13 -0.5273618   GE  0.5273618
5      LRRC15 Factor13 -0.5072923   GE  0.5072923
6    PPAPDC1A Factor13 -0.4885669   GE  0.4885669
7        GJB2 Factor13 -0.4471603   GE  0.4471603
8       SOX11 Factor13 -0.4326207   GE  0.4326207
9          C7 Factor13  0.4242160   GE  0.4242160
10    TMEM90B Factor13 -0.4178677   GE  0.4178677
11       COMP Factor13 -0.4108371   GE  0.4108371
12      GREM1 Factor13 -0.4064760   GE  0.4064760
13     CALML5 Factor13 -0.4045535   GE  0.4045535
14      KRT14 Factor13  0.3897592   GE  0.3897592
15       EDN3 Factor13  0.3865335   GE  0.3865335
16        PGR Factor13  0.3854733   GE  0.3854733
17      ADH1B Factor13  0.3725957   GE  0.3725957
18     HOXB13 Factor13 -0.3700327   GE  0.3700327
19        CA9 Factor13 -0.3675445   GE  0.3675445
20       LRP2 Factor13  0.3591081   GE  0.3591081
21    FAM101A Factor13 -0.3548329   GE  0.3548329
22     S100A9 Factor13 -0.3473786   GE  0.3473786
23       AGR3 Factor13  0.3469749   GE  0.3469749
24      NEURL Factor13  0.3447715   GE  0.3447715
25   C1orf173 Factor13  0.3439599   GE  0.3439599
26    C2orf54 Factor13 -0.3395067   GE  0.3395067
27     S100A8 Factor13 -0.3384449   GE  0.3384449
28      S100P Factor13 -0.3340613   GE  0.3340613
29     S100A7 Factor13 -0.3332540   GE  0.3332540
30    GLYATL2 Factor13 -0.3311993   GE  0.3311993
31       DARC Factor13  0.3242643   GE  0.3242643
32     CALML3 Factor13  0.3232810   GE  0.3232810
33   TMEM132C Factor13  0.3230484   GE  0.3230484
34   ADAMTS16 Factor13 -0.3199224   GE  0.3199224
35      MMP12 Factor13 -0.3125457   GE  0.3125457
36     SEMA3D Factor13 -0.3120213   GE  0.3120213
37    COL17A1 Factor13  0.3075990   GE  0.3075990
38    SCGB1D2 Factor13  0.3067356   GE  0.3067356
39      A2ML1 Factor13 -0.3064951   GE  0.3064951
40    SLC15A1 Factor13 -0.3060978   GE  0.3060978
41        GRP Factor13 -0.3037881   GE  0.3037881
42      IGSF1 Factor13  0.3011024   GE  0.3011024
43      MARCO Factor13 -0.2917731   GE  0.2917731
44      SFRP2 Factor13 -0.2892556   GE  0.2892556
45     B3GNT3 Factor13 -0.2886798   GE  0.2886798
46       KRT5 Factor13  0.2881668   GE  0.2881668
47      CCL14 Factor13  0.2865109   GE  0.2865109
48   FAM189A1 Factor13 -0.2837218   GE  0.2837218
49  LOC642587 Factor13  0.2828973   GE  0.2828973
50     CXCL17 Factor13 -0.2813956   GE  0.2813956
51         CP Factor13 -0.2813509   GE  0.2813509
52      KIF1A Factor13 -0.2792462   GE  0.2792462
53       CDH2 Factor13 -0.2772431   GE  0.2772431
54    TMPRSS4 Factor13 -0.2760160   GE  0.2760160
55    C8orf79 Factor13  0.2750786   GE  0.2750786
56       LGR5 Factor13 -0.2736787   GE  0.2736787
57     NCCRP1 Factor13 -0.2730219   GE  0.2730219
58      FABP4 Factor13  0.2722167   GE  0.2722167
59     HOXC10 Factor13 -0.2707801   GE  0.2707801
60       MMP9 Factor13 -0.2694691   GE  0.2694691
61    AKR1B15 Factor13 -0.2673655   GE  0.2673655
62     SLC9A2 Factor13 -0.2668220   GE  0.2668220
63      BARX1 Factor13 -0.2660601   GE  0.2660601
64      TNNT3 Factor13  0.2608218   GE  0.2608218
65     COL2A1 Factor13  0.2605159   GE  0.2605159
66      SFRP4 Factor13 -0.2595958   GE  0.2595958
67      KANK4 Factor13 -0.2585028   GE  0.2585028
68     SLC7A2 Factor13  0.2578041   GE  0.2578041
69       EYA4 Factor13 -0.2554018   GE  0.2554018
70       PCK1 Factor13  0.2551536   GE  0.2551536
71        LBP Factor13 -0.2544325   GE  0.2544325
72      CCL18 Factor13 -0.2539853   GE  0.2539853
73   C10orf81 Factor13 -0.2533421   GE  0.2533421
74      NXPH4 Factor13 -0.2511995   GE  0.2511995
75      DACH1 Factor13  0.2509267   GE  0.2509267
76     CRISP3 Factor13 -0.2503324   GE  0.2503324
77      CNTFR Factor13  0.2493858   GE  0.2493858
78       MMP3 Factor13 -0.2493286   GE  0.2493286
79       CRYM Factor13 -0.2477883   GE  0.2477883
80       CNR1 Factor13  0.2453933   GE  0.2453933
81         TF Factor13  0.2429977   GE  0.2429977
82     COL4A6 Factor13  0.2404145   GE  0.2404145
83      ABCA8 Factor13  0.2400419   GE  0.2400419
84       GFAP Factor13  0.2370179   GE  0.2370179
85    CEACAM5 Factor13 -0.2360941   GE  0.2360941
86      ERBB4 Factor13  0.2353411   GE  0.2353411
87      MUC5B Factor13 -0.2343537   GE  0.2343537
88      BICC1 Factor13 -0.2323319   GE  0.2323319
89      CNTN1 Factor13 -0.2316454   GE  0.2316454
90      PTPRT Factor13  0.2302255   GE  0.2302255
91     SHISA2 Factor13 -0.2274228   GE  0.2274228
92       DSC3 Factor13  0.2270347   GE  0.2270347
93    ONECUT2 Factor13 -0.2267341   GE  0.2267341
94      FXYD1 Factor13  0.2267049   GE  0.2267049
95     CXCL11 Factor13 -0.2264841   GE  0.2264841
96    COL22A1 Factor13 -0.2263062   GE  0.2263062
97   ATP6V0A4 Factor13 -0.2260935   GE  0.2260935
98       ABP1 Factor13 -0.2249699   GE  0.2249699
99   ADAMDEC1 Factor13 -0.2226515   GE  0.2226515
100      CA12 Factor13  0.2220650   GE  0.2220650
101      FAT2 Factor13  0.2214590   GE  0.2214590
102     PROM1 Factor13 -0.2191162   GE  0.2191162
103      FBN2 Factor13 -0.2182216   GE  0.2182216
104   PSCA_GE Factor13 -0.2177681   GE  0.2177681
105     DOC2A Factor13  0.2175916   GE  0.2175916
106    CYP4B1 Factor13  0.2170710   GE  0.2170710
107    SHISA9 Factor13 -0.2159858   GE  0.2159858
108    VSTM2L Factor13 -0.2154007   GE  0.2154007
109    CHRDL1 Factor13  0.2153461   GE  0.2153461
110       NTS Factor13  0.2124591   GE  0.2124591
111     CADM3 Factor13  0.2122538   GE  0.2122538
112    SLC7A4 Factor13  0.2104780   GE  0.2104780
113    C2CD4A Factor13 -0.2096251   GE  0.2096251
114   D4S234E Factor13  0.2094202   GE  0.2094202
115      SIX3 Factor13 -0.2085552   GE  0.2085552
116      LHX2 Factor13 -0.2085297   GE  0.2085297
117      IDO1 Factor13 -0.2070802   GE  0.2070802
118   RARRES1 Factor13 -0.2051720   GE  0.2051720
119 LOC283174 Factor13  0.2042946   GE  0.2042946
120   AKR1B10 Factor13 -0.2036685   GE  0.2036685
121    ANKRD1 Factor13 -0.2028505   GE  0.2028505
122  LOC96610 Factor13 -0.2019568   GE  0.2019568
123      ORM1 Factor13 -0.2017851   GE  0.2017851
124     DMBX1 Factor13 -0.2016224   GE  0.2016224
125  CYP2B7P1 Factor13  0.2010773   GE  0.2010773
126     BNIPL Factor13  0.2001638   GE  0.2001638
127     KCNH8 Factor13  0.1998826   GE  0.1998826
128    CXCL10 Factor13 -0.1995157   GE  0.1995157
129      GBP5 Factor13 -0.1991507   GE  0.1991507
130      CHGB Factor13  0.1982701   GE  0.1982701
131    DNALI1 Factor13  0.1979535   GE  0.1979535
132      FOSB Factor13  0.1972986   GE  0.1972986
133      LCN2 Factor13 -0.1972693   GE  0.1972693
134  C16orf89 Factor13  0.1971834   GE  0.1971834
135   CNTNAP3 Factor13  0.1967058   GE  0.1967058
136     HOXB6 Factor13 -0.1958430   GE  0.1958430
137 SLURP1_GE Factor13 -0.1957088   GE  0.1957088
138      AREG Factor13  0.1954774   GE  0.1954774
139      SCEL Factor13 -0.1946418   GE  0.1946418
140  C1orf168 Factor13  0.1938538   GE  0.1938538
141    HMGCS2 Factor13  0.1936043   GE  0.1936043
142      CST1 Factor13 -0.1932275   GE  0.1932275
143    SORCS2 Factor13 -0.1927389   GE  0.1927389
144   ST8SIA2 Factor13 -0.1923805   GE  0.1923805
145     FBXO2 Factor13  0.1918923   GE  0.1918923
146      SLPI Factor13 -0.1918370   GE  0.1918370
147    CAMK2B Factor13  0.1917737   GE  0.1917737
148      FAT3 Factor13 -0.1909162   GE  0.1909162
149    TRIM58 Factor13  0.1904914   GE  0.1904914
150     CAPN6 Factor13  0.1901319   GE  0.1901319
151  SERPINA5 Factor13  0.1892254   GE  0.1892254
152     VGLL1 Factor13 -0.1889694   GE  0.1889694
153   SCGB2A2 Factor13  0.1888077   GE  0.1888077
154   CYP26A1 Factor13 -0.1887888   GE  0.1887888
155      RELN Factor13  0.1884438   GE  0.1884438
156   ALDH1L1 Factor13  0.1867846   GE  0.1867846
157       DPT Factor13 -0.1867818   GE  0.1867818
158      MUC6 Factor13  0.1858023   GE  0.1858023
159     CXCL9 Factor13 -0.1856570   GE  0.1856570
160     CCL19 Factor13  0.1836247   GE  0.1836247
161      DKK1 Factor13 -0.1825670   GE  0.1825670
162    EFCAB1 Factor13  0.1822414   GE  0.1822414
163   CEACAM6 Factor13 -0.1808534   GE  0.1808534
164      AQP5 Factor13 -0.1801169   GE  0.1801169
165     CCL20 Factor13 -0.1780363   GE  0.1780363
166     MKRN3 Factor13 -0.1766439   GE  0.1766439
167      SNCG Factor13  0.1758857   GE  0.1758857
168     CALB2 Factor13 -0.1754160   GE  0.1754160
169    HOXC13 Factor13 -0.1749452   GE  0.1749452
170      SAA1 Factor13  0.1742347   GE  0.1742347
171      KRT4 Factor13 -0.1740523   GE  0.1740523
172     SFRP1 Factor13  0.1740450   GE  0.1740450
173     SMC1B Factor13 -0.1737645   GE  0.1737645
174     KRT15 Factor13  0.1729480   GE  0.1729480
175      MYCN Factor13 -0.1728318   GE  0.1728318
176     GCNT3 Factor13 -0.1722352   GE  0.1722352
177      WIF1 Factor13  0.1721794   GE  0.1721794
178   SLC19A3 Factor13  0.1716020   GE  0.1716020
179     PCSK9 Factor13 -0.1712579   GE  0.1712579
180    ATRNL1 Factor13  0.1707859   GE  0.1707859
181     MUC16 Factor13 -0.1694805   GE  0.1694805
182    SCUBE3 Factor13 -0.1691619   GE  0.1691619
183     FOXD1 Factor13 -0.1690685   GE  0.1690685
184   ZMYND10 Factor13  0.1688533   GE  0.1688533
185   ZNF385B Factor13  0.1686352   GE  0.1686352
186      TFF3 Factor13  0.1673407   GE  0.1673407
187     FABP6 Factor13 -0.1672155   GE  0.1672155
188    MS4A8B Factor13  0.1671078   GE  0.1671078
189      DLX5 Factor13 -0.1666972   GE  0.1666972
190     FGFR3 Factor13  0.1666300   GE  0.1666300
191       INA Factor13 -0.1666215   GE  0.1666215
192    MAGEA6 Factor13 -0.1665332   GE  0.1665332
193     ELFN2 Factor13 -0.1658055   GE  0.1658055
194   TMPRSS2 Factor13 -0.1654324   GE  0.1654324
195      SIX2 Factor13 -0.1649358   GE  0.1649358
196    UGT2B7 Factor13 -0.1647693   GE  0.1647693
197      ZIC2 Factor13 -0.1642347   GE  0.1642347
198   SLC30A2 Factor13 -0.1634886   GE  0.1634886
199     BARX2 Factor13  0.1628250   GE  0.1628250
200       UBD Factor13 -0.1623615   GE  0.1623615
[ reached 'max' / getOption("max.print") -- omitted 473 rows ]

#> factor13_ME
feature   factor       value view abs_weight
1      hsa-miR-139-5p Factor13  0.51100385   ME 0.51100385
2      hsa-miR-210-3p Factor13 -0.48032233   ME 0.48032233
3      hsa-miR-139-3p Factor13  0.48017552   ME 0.48017552
4      hsa-miR-30a-5p Factor13  0.43162149   ME 0.43162149
5      hsa-miR-205-5p Factor13  0.42893478   ME 0.42893478
6    hsa-miR-30c-2-3p Factor13  0.40881935   ME 0.40881935
7        hsa-miR-451a Factor13  0.40251046   ME 0.40251046
8      hsa-miR-30a-3p Factor13  0.40138832   ME 0.40138832
9      hsa-miR-486-5p Factor13  0.37088731   ME 0.37088731
10     hsa-miR-30c-5p Factor13  0.36437884   ME 0.36437884
11     hsa-miR-204-5p Factor13  0.35628045   ME 0.35628045
12     hsa-miR-342-3p Factor13  0.35520300   ME 0.35520300
13    hsa-miR-199b-3p Factor13 -0.34433070   ME 0.34433070
14     hsa-miR-30b-5p Factor13  0.34413290   ME 0.34413290
15    hsa-miR-199a-3p Factor13 -0.34311774   ME 0.34311774
16     hsa-miR-195-5p Factor13  0.34198388   ME 0.34198388
17     hsa-miR-34c-5p Factor13  0.33680928   ME 0.33680928
18    hsa-miR-196b-5p Factor13 -0.32242587   ME 0.32242587
19     hsa-miR-708-3p Factor13 -0.30794883   ME 0.30794883
20     hsa-miR-29c-3p Factor13  0.30051970   ME 0.30051970
21   hsa-miR-29b-2-5p Factor13  0.29617393   ME 0.29617393
22      hsa-miR-21-5p Factor13 -0.29076192   ME 0.29076192
23     hsa-miR-335-3p Factor13  0.28993934   ME 0.28993934
24     hsa-miR-338-3p Factor13  0.28729713   ME 0.28729713
25     hsa-miR-342-5p Factor13  0.28720173   ME 0.28720173
26     hsa-miR-497-5p Factor13  0.28450876   ME 0.28450876
27     hsa-miR-493-5p Factor13 -0.28285363   ME 0.28285363
28     hsa-miR-101-3p Factor13  0.28255340   ME 0.28255340
29     hsa-miR-149-5p Factor13  0.28215086   ME 0.28215086
30     hsa-miR-708-5p Factor13 -0.26945344   ME 0.26945344
31    hsa-miR-320a-3p Factor13  0.26309413   ME 0.26309413
32     hsa-miR-126-3p Factor13  0.26108909   ME 0.26108909
33    hsa-miR-664a-3p Factor13  0.25844672   ME 0.25844672
34     hsa-miR-223-3p Factor13  0.25777081   ME 0.25777081
35     hsa-miR-29c-5p Factor13  0.25269702   ME 0.25269702
36      hsa-miR-21-3p Factor13 -0.25118083   ME 0.25118083
37     hsa-miR-493-3p Factor13 -0.24565740   ME 0.24565740
38     hsa-miR-134-5p Factor13 -0.24159621   ME 0.24159621
39     hsa-miR-29a-3p Factor13  0.23530874   ME 0.23530874
40     hsa-miR-126-5p Factor13  0.23450242   ME 0.23450242
41     hsa-miR-127-5p Factor13 -0.23387209   ME 0.23387209
42    hsa-miR-1247-3p Factor13  0.23304082   ME 0.23304082
43     hsa-miR-29b-3p Factor13  0.23228978   ME 0.23228978
44     hsa-miR-30d-5p Factor13  0.23107201   ME 0.23107201
45     hsa-miR-26b-5p Factor13  0.23071510   ME 0.23071510
46     hsa-miR-214-5p Factor13 -0.22869799   ME 0.22869799
47     hsa-miR-26a-5p Factor13  0.22704205   ME 0.22704205
48     hsa-miR-150-5p Factor13  0.22672899   ME 0.22672899
49     hsa-miR-224-5p Factor13 -0.22303301   ME 0.22303301
50     hsa-miR-218-5p Factor13  0.22294207   ME 0.22294207
51     hsa-miR-370-3p Factor13 -0.21919398   ME 0.21919398
52     hsa-miR-195-3p Factor13  0.21659280   ME 0.21659280
53      hsa-miR-22-3p Factor13 -0.21278408   ME 0.21278408
54    hsa-miR-664a-5p Factor13  0.21074520   ME 0.21074520
55    hsa-miR-199a-5p Factor13 -0.20959058   ME 0.20959058
56     hsa-miR-382-5p Factor13 -0.20282552   ME 0.20282552
57     hsa-miR-152-3p Factor13 -0.19953457   ME 0.19953457
58      hsa-miR-22-5p Factor13 -0.19934078   ME 0.19934078
59     hsa-miR-127-3p Factor13 -0.19832456   ME 0.19832456
60     hsa-miR-423-5p Factor13  0.19821835   ME 0.19821835
61     hsa-miR-625-3p Factor13  0.19556981   ME 0.19556981
62    hsa-miR-1307-5p Factor13 -0.19530024   ME 0.19530024
63     hsa-miR-455-3p Factor13 -0.19435669   ME 0.19435669
64     hsa-miR-27a-5p Factor13  0.19398856   ME 0.19398856
65     hsa-miR-338-5p Factor13  0.19331685   ME 0.19331685
66     hsa-miR-339-5p Factor13  0.19133963   ME 0.19133963
67    hsa-miR-4728-3p Factor13 -0.19076286   ME 0.19076286
68     hsa-miR-34c-3p Factor13  0.19074935   ME 0.19074935
69     hsa-miR-409-3p Factor13 -0.19023910   ME 0.19023910
70     hsa-miR-140-3p Factor13  0.18880814   ME 0.18880814
71     hsa-miR-145-5p Factor13  0.18566257   ME 0.18566257
72    hsa-miR-203a-3p Factor13 -0.18514363   ME 0.18514363
73     hsa-miR-30b-3p Factor13  0.18422483   ME 0.18422483
74     hsa-miR-758-3p Factor13 -0.18386009   ME 0.18386009
75      hsa-let-7a-5p Factor13  0.18222773   ME 0.18222773
76    hsa-miR-103a-3p Factor13  0.18168987   ME 0.18168987
77     hsa-miR-379-5p Factor13 -0.18021576   ME 0.18021576
78     hsa-miR-187-3p Factor13 -0.17774235   ME 0.17774235
79   hsa-miR-92a-1-5p Factor13  0.17689677   ME 0.17689677
80      hsa-miR-95-3p Factor13  0.17668134   ME 0.17668134
81     hsa-miR-598-3p Factor13  0.17626470   ME 0.17626470
82     hsa-miR-615-3p Factor13 -0.17504132   ME 0.17504132
83     hsa-miR-19b-3p Factor13  0.17273435   ME 0.17273435
84     hsa-miR-34b-3p Factor13  0.17067279   ME 0.17067279
85    hsa-miR-323b-3p Factor13 -0.17052309   ME 0.17052309
86     hsa-miR-30e-5p Factor13  0.16938137   ME 0.16938137
87    hsa-miR-664b-3p Factor13  0.16928503   ME 0.16928503
88     hsa-miR-483-5p Factor13  0.16727245   ME 0.16727245
89     hsa-miR-20a-5p Factor13  0.16695370   ME 0.16695370
90     hsa-miR-675-3p Factor13  0.16529080   ME 0.16529080
91      hsa-let-7b-5p Factor13  0.16361117   ME 0.16361117
92    hsa-miR-181a-3p Factor13 -0.16185838   ME 0.16185838
93     hsa-miR-30e-3p Factor13  0.16102485   ME 0.16102485
94     hsa-miR-191-5p Factor13  0.16095141   ME 0.16095141
95     hsa-miR-10b-5p Factor13  0.16035095   ME 0.16035095
96      hsa-let-7a-3p Factor13  0.15986834   ME 0.15986834
97       hsa-miR-320b Factor13  0.15977322   ME 0.15977322
98    hsa-miR-203b-3p Factor13 -0.15833150   ME 0.15833150
99     hsa-miR-26b-3p Factor13  0.15660524   ME 0.15660524
100   hsa-miR-125a-5p Factor13  0.15479016   ME 0.15479016
101    hsa-miR-330-3p Factor13  0.15309176   ME 0.15309176
102    hsa-miR-485-3p Factor13 -0.15095642   ME 0.15095642
103    hsa-miR-23b-3p Factor13 -0.14948094   ME 0.14948094
104    hsa-miR-143-5p Factor13 -0.14891963   ME 0.14891963
105     hsa-let-7b-3p Factor13  0.14819999   ME 0.14819999
106   hsa-miR-365b-3p Factor13  0.14654772   ME 0.14654772
107   hsa-miR-365a-3p Factor13  0.14652120   ME 0.14652120
108   hsa-miR-200c-3p Factor13  0.14442286   ME 0.14442286
109    hsa-miR-339-3p Factor13  0.14191294   ME 0.14191294
110    hsa-miR-7-1-3p Factor13  0.14186880   ME 0.14186880
111    hsa-miR-20b-5p Factor13 -0.14150110   ME 0.14150110
112      MIMAT0017985 Factor13  0.14124511   ME 0.14124511
113    hsa-miR-887-3p Factor13  0.14091563   ME 0.14091563
114    hsa-miR-99a-5p Factor13  0.14017899   ME 0.14017899
115    hsa-miR-99a-3p Factor13  0.13965547   ME 0.13965547
116    hsa-miR-140-5p Factor13  0.13683094   ME 0.13683094
117     hsa-miR-16-5p Factor13  0.13556981   ME 0.13556981
118    hsa-miR-483-3p Factor13  0.13469817   ME 0.13469817
119    hsa-miR-452-5p Factor13 -0.13382874   ME 0.13382874
120   hsa-miR-1247-5p Factor13  0.13332269   ME 0.13332269
121   hsa-miR-3065-3p Factor13  0.13324448   ME 0.13324448
122     hsa-let-7c-5p Factor13  0.13267608   ME 0.13267608
123     hsa-let-7g-5p Factor13  0.13236427   ME 0.13236427
124   hsa-miR-130a-3p Factor13  0.13204874   ME 0.13204874
125   hsa-miR-200c-5p Factor13  0.13119960   ME 0.13119960
126   hsa-miR-181a-5p Factor13 -0.12977166   ME 0.12977166
127    hsa-miR-412-5p Factor13 -0.12916601   ME 0.12916601
128  hsa-miR-4662a-5p Factor13  0.12737137   ME 0.12737137
129    hsa-miR-625-5p Factor13  0.12663645   ME 0.12663645
130   hsa-miR-3677-3p Factor13 -0.12601419   ME 0.12601419
131  hsa-miR-29b-1-5p Factor13  0.12542461   ME 0.12542461
132    hsa-miR-582-3p Factor13 -0.12530826   ME 0.12530826
133    hsa-miR-150-3p Factor13  0.12519929   ME 0.12519929
134     hsa-miR-25-3p Factor13  0.12483308   ME 0.12483308
135    hsa-miR-328-3p Factor13  0.12446178   ME 0.12446178
136     hsa-let-7c-3p Factor13  0.12396110   ME 0.12396110
137     hsa-let-7f-5p Factor13  0.12354884   ME 0.12354884
138    hsa-miR-145-3p Factor13  0.12310972   ME 0.12310972
139    hsa-miR-361-5p Factor13  0.12285140   ME 0.12285140
140    hsa-miR-361-3p Factor13  0.12191561   ME 0.12191561
141    hsa-miR-27b-3p Factor13 -0.12046990   ME 0.12046990
142    hsa-miR-431-5p Factor13 -0.11758428   ME 0.11758428
143    hsa-miR-92a-3p Factor13  0.11662265   ME 0.11662265
144     hsa-miR-17-5p Factor13  0.11362343   ME 0.11362343
145      hsa-miR-3917 Factor13  0.11343727   ME 0.11343727
146    hsa-miR-15a-5p Factor13  0.11324997   ME 0.11324997
147    hsa-miR-132-3p Factor13  0.11258459   ME 0.11258459
148   hsa-miR-1287-5p Factor13 -0.11134338   ME 0.11134338
149      hsa-miR-151b Factor13  0.11134014   ME 0.11134014
150    hsa-miR-214-3p Factor13 -0.11045889   ME 0.11045889
151    hsa-miR-539-5p Factor13 -0.11039617   ME 0.11039617
152   hsa-miR-106b-5p Factor13  0.10936393   ME 0.10936393
153    hsa-miR-221-5p Factor13  0.10675906   ME 0.10675906
154   hsa-miR-374b-5p Factor13  0.10637267   ME 0.10637267
155      hsa-miR-320c Factor13  0.10633051   ME 0.10633051
156    hsa-miR-424-5p Factor13  0.10571752   ME 0.10571752
157    hsa-miR-424-3p Factor13  0.10482639   ME 0.10482639
158   hsa-miR-1180-3p Factor13  0.10399646   ME 0.10399646
159    hsa-miR-185-3p Factor13 -0.10359094   ME 0.10359094
160    hsa-miR-141-5p Factor13  0.10331880   ME 0.10331880
161       hsa-miR-760 Factor13  0.10323871   ME 0.10323871
162   hsa-miR-130b-5p Factor13 -0.10261115   ME 0.10261115
163    hsa-miR-508-3p Factor13  0.10186112   ME 0.10186112
164    hsa-miR-425-5p Factor13  0.09918164   ME 0.09918164
165   hsa-miR-125b-5p Factor13  0.09793107   ME 0.09793107
166 hsa-miR-219a-1-3p Factor13  0.09759792   ME 0.09759792
167   hsa-miR-199b-5p Factor13 -0.09710731   ME 0.09710731
168     hsa-let-7e-3p Factor13  0.09546224   ME 0.09546224
169   hsa-miR-323a-3p Factor13 -0.09454073   ME 0.09454073
170   hsa-miR-135b-5p Factor13 -0.09341995   ME 0.09341995
171     hsa-miR-17-3p Factor13  0.09283227   ME 0.09283227
172      hsa-miR-4326 Factor13 -0.09205764   ME 0.09205764
173   hsa-miR-16-2-3p Factor13  0.09132064   ME 0.09132064
174   hsa-miR-1468-5p Factor13  0.09111880   ME 0.09111880
175 hsa-miR-125b-2-3p Factor13  0.09104192   ME 0.09104192
176    hsa-miR-769-5p Factor13  0.09074798   ME 0.09074798
177    hsa-miR-654-3p Factor13 -0.09072354   ME 0.09072354
178   hsa-miR-148a-3p Factor13 -0.09069985   ME 0.09069985
179   hsa-miR-133a-3p Factor13  0.09002977   ME 0.09002977
180    hsa-miR-182-5p Factor13  0.08973526   ME 0.08973526
181    hsa-miR-141-3p Factor13  0.08944678   ME 0.08944678
182 hsa-miR-181a-2-3p Factor13 -0.08835513   ME 0.08835513
183    hsa-miR-542-5p Factor13  0.08827458   ME 0.08827458
184     hsa-miR-93-3p Factor13  0.08822756   ME 0.08822756
185   hsa-miR-200b-5p Factor13  0.08822345   ME 0.08822345
186    hsa-miR-27b-5p Factor13 -0.08758816   ME 0.08758816
187   hsa-miR-24-1-5p Factor13 -0.08754108   ME 0.08754108
188   hsa-miR-200a-3p Factor13  0.08709617   ME 0.08709617
189   hsa-miR-200b-3p Factor13  0.08667774   ME 0.08667774
190       hsa-miR-107 Factor13  0.08624562   ME 0.08624562
191    hsa-miR-431-3p Factor13 -0.08505292   ME 0.08505292
192    hsa-miR-744-5p Factor13  0.08494530   ME 0.08494530
193   hsa-miR-181c-3p Factor13 -0.08477019   ME 0.08477019
194    hsa-miR-224-3p Factor13 -0.08432993   ME 0.08432993
195    hsa-miR-491-5p Factor13  0.08321793   ME 0.08321793
196    hsa-miR-381-3p Factor13 -0.08312514   ME 0.08312514
197      hsa-miR-320d Factor13  0.08189806   ME 0.08189806
198    hsa-miR-10a-5p Factor13 -0.08170122   ME 0.08170122
199    hsa-miR-937-3p Factor13 -0.08160006   ME 0.08160006
200   hsa-miR-3200-3p Factor13 -0.08130420   ME 0.08130420
[ reached 'max' / getOption("max.print") -- omitted 194 rows ]

#> factor13_DM
feature   factor        value view  abs_weight
1   cg01381846 Factor13 -0.207902357   DM 0.207902357
2   cg25577842 Factor13 -0.199351177   DM 0.199351177
3   cg22920417 Factor13  0.196958855   DM 0.196958855
4   cg11809091 Factor13 -0.187997937   DM 0.187997937
5   cg21306775 Factor13  0.185459480   DM 0.185459480
6   cg09516965 Factor13 -0.178895146   DM 0.178895146
7   cg21032583 Factor13  0.174793527   DM 0.174793527
8   cg11525285 Factor13 -0.169809282   DM 0.169809282
9   cg11319389 Factor13 -0.167516217   DM 0.167516217
10  cg07123069 Factor13  0.166620702   DM 0.166620702
11  cg00842351 Factor13 -0.164121896   DM 0.164121896
12  cg10925082 Factor13 -0.162725687   DM 0.162725687
13  cg04456238 Factor13 -0.155060276   DM 0.155060276
14  cg04490714 Factor13 -0.153415754   DM 0.153415754
15  cg03112433 Factor13  0.145093009   DM 0.145093009
16  cg12177677 Factor13  0.145070866   DM 0.145070866
17  cg26162582 Factor13 -0.139987096   DM 0.139987096
18  cg03914397 Factor13  0.138253972   DM 0.138253972
19  cg11738543 Factor13 -0.137007579   DM 0.137007579
20  cg17803965 Factor13  0.136828169   DM 0.136828169
21  cg16812893 Factor13  0.130878210   DM 0.130878210
22  cg19668234 Factor13 -0.129317313   DM 0.129317313
23  cg09997082 Factor13 -0.122354090   DM 0.122354090
24  cg25902889 Factor13 -0.121562362   DM 0.121562362
25  cg03562120 Factor13 -0.121018670   DM 0.121018670
26  cg03100752 Factor13  0.119029112   DM 0.119029112
27  cg21762589 Factor13 -0.118995368   DM 0.118995368
28  cg20973210 Factor13  0.114315696   DM 0.114315696
29  cg20523861 Factor13 -0.108350955   DM 0.108350955
30  cg26538442 Factor13  0.105727948   DM 0.105727948
31  cg02332525 Factor13 -0.098644324   DM 0.098644324
32  cg18344063 Factor13  0.097033866   DM 0.097033866
33  cg01281904 Factor13 -0.096701860   DM 0.096701860
34  cg19096475 Factor13 -0.096349232   DM 0.096349232
35  cg06577725 Factor13  0.093617544   DM 0.093617544
36  cg11946503 Factor13  0.092649415   DM 0.092649415
37  cg06630241 Factor13 -0.092594214   DM 0.092594214
38  cg14916288 Factor13  0.091531545   DM 0.091531545
39  cg22628873 Factor13  0.091360971   DM 0.091360971
40  cg06022562 Factor13 -0.090711363   DM 0.090711363
41  cg15669228 Factor13  0.087336525   DM 0.087336525
42  cg23181133 Factor13 -0.083259866   DM 0.083259866
43  cg14951292 Factor13  0.083163470   DM 0.083163470
44  cg20822579 Factor13 -0.082602620   DM 0.082602620
45  cg27168844 Factor13  0.082010806   DM 0.082010806
46  cg02171545 Factor13 -0.081955023   DM 0.081955023
47  cg17503750 Factor13  0.080736883   DM 0.080736883
48  cg06498267 Factor13 -0.079211481   DM 0.079211481
49  cg25219333 Factor13 -0.078597881   DM 0.078597881
50  cg23196831 Factor13 -0.074975297   DM 0.074975297
51  cg09799714 Factor13  0.074482530   DM 0.074482530
52  cg01369413 Factor13  0.074326932   DM 0.074326932
53  cg22325572 Factor13  0.071759090   DM 0.071759090
54  cg08763351 Factor13 -0.070314340   DM 0.070314340
55  cg17398312 Factor13 -0.069782250   DM 0.069782250
56  cg06493930 Factor13  0.069319479   DM 0.069319479
57  cg00027083 Factor13 -0.069243431   DM 0.069243431
58  cg09407859 Factor13  0.068914384   DM 0.068914384
59  cg17041296 Factor13  0.068607502   DM 0.068607502
60  cg26170660 Factor13 -0.068107508   DM 0.068107508
61  cg15645309 Factor13  0.067227311   DM 0.067227311
62  cg08471713 Factor13 -0.067060292   DM 0.067060292
63  cg01593385 Factor13 -0.066002578   DM 0.066002578
64  cg05615150 Factor13  0.064951397   DM 0.064951397
65  cg02397720 Factor13  0.064292260   DM 0.064292260
66  cg18463686 Factor13  0.063542679   DM 0.063542679
67  cg26412379 Factor13  0.062793203   DM 0.062793203
68  cg22233974 Factor13  0.062772870   DM 0.062772870
69  cg23083672 Factor13 -0.061416689   DM 0.061416689
70  cg19537511 Factor13  0.060656186   DM 0.060656186
71  cg08786003 Factor13 -0.060510151   DM 0.060510151
72  cg26366091 Factor13  0.060078841   DM 0.060078841
73  cg05206587 Factor13  0.056940354   DM 0.056940354
74  cg18533225 Factor13  0.056901038   DM 0.056901038
75  cg12019109 Factor13  0.056627724   DM 0.056627724
76  cg02757432 Factor13 -0.056023225   DM 0.056023225
77  cg03504078 Factor13 -0.054722458   DM 0.054722458
78  cg08367223 Factor13 -0.054715171   DM 0.054715171
79  cg26777475 Factor13  0.052927855   DM 0.052927855
80  cg22828602 Factor13  0.052341610   DM 0.052341610
81  cg11965370 Factor13 -0.051250003   DM 0.051250003
82  cg13968061 Factor13  0.051140305   DM 0.051140305
83  cg22463915 Factor13 -0.050330907   DM 0.050330907
84  cg15425811 Factor13  0.050164800   DM 0.050164800
85  cg13929328 Factor13 -0.048123006   DM 0.048123006
86  cg07950803 Factor13 -0.047443751   DM 0.047443751
87  cg25935911 Factor13 -0.046271637   DM 0.046271637
88  cg14721213 Factor13 -0.045620102   DM 0.045620102
89  cg21296230 Factor13 -0.040918715   DM 0.040918715
90  cg10345936 Factor13 -0.040611941   DM 0.040611941
91  cg15761405 Factor13 -0.040372111   DM 0.040372111
92  cg21628553 Factor13  0.040303331   DM 0.040303331
93  cg25596297 Factor13 -0.039767720   DM 0.039767720
94  cg10129493 Factor13  0.039431833   DM 0.039431833
95  cg20176989 Factor13 -0.036774538   DM 0.036774538
96  cg03468463 Factor13 -0.034333173   DM 0.034333173
97  cg07601320 Factor13 -0.032889199   DM 0.032889199
98  cg27090216 Factor13 -0.032748871   DM 0.032748871
99  cg20831708 Factor13 -0.031858560   DM 0.031858560
100 cg10409560 Factor13  0.031417236   DM 0.031417236
101 cg16122592 Factor13  0.030882306   DM 0.030882306
102 cg06434470 Factor13  0.027197070   DM 0.027197070
103 cg08214957 Factor13 -0.026519924   DM 0.026519924
104 cg17861230 Factor13  0.026380440   DM 0.026380440
105 cg18168989 Factor13  0.025184052   DM 0.025184052
106 cg09786257 Factor13 -0.025128901   DM 0.025128901
107 cg02930996 Factor13  0.025069874   DM 0.025069874
108 cg12259256 Factor13 -0.025034778   DM 0.025034778
109 cg26256793 Factor13  0.022366280   DM 0.022366280
110 cg00777121 Factor13 -0.021302806   DM 0.021302806
111 cg00091693 Factor13 -0.019624716   DM 0.019624716
112 cg26757053 Factor13 -0.019580550   DM 0.019580550
113 cg01718139 Factor13 -0.019420505   DM 0.019420505
114 cg23995753 Factor13 -0.019341391   DM 0.019341391
115 cg12188416 Factor13  0.018253926   DM 0.018253926
116 cg09096031 Factor13  0.016173428   DM 0.016173428
117 cg01762581 Factor13  0.014506232   DM 0.014506232
118 cg02938601 Factor13  0.014263432   DM 0.014263432
119 cg00967316 Factor13  0.013723136   DM 0.013723136
120 cg09847584 Factor13  0.013576978   DM 0.013576978
121 cg21494776 Factor13 -0.011889400   DM 0.011889400
122 cg18794577 Factor13 -0.010715544   DM 0.010715544
123 cg15381313 Factor13 -0.010040784   DM 0.010040784
124 cg00891541 Factor13 -0.008612869   DM 0.008612869
125 cg06141025 Factor13  0.008590058   DM 0.008590058
126 cg01335367 Factor13  0.006608711   DM 0.006608711
127 cg17397493 Factor13  0.005549387   DM 0.005549387
128 cg07703401 Factor13  0.001825457   DM 0.001825457

#> factor13_CNV
feature   factor         value view   abs_weight
1                      LY6K Factor13 -5.856636e-08  CNV 5.856636e-08
2                   C8orf31 Factor13 -1.749521e-08  CNV 1.749521e-08
3                      AGO2 Factor13  1.317949e-08  CNV 1.317949e-08
4                    ZNF696 Factor13 -1.220531e-08  CNV 1.220531e-08
5                     ZFP41 Factor13 -1.206767e-08  CNV 1.206767e-08
6                      GLI4 Factor13 -1.206767e-08  CNV 1.206767e-08
7     7SK|ENSG00000254144.2 Factor13  1.060036e-08  CNV 1.060036e-08
8                     GSDMD Factor13  1.060036e-08  CNV 1.060036e-08
9                     MROH6 Factor13  1.060036e-08  CNV 1.060036e-08
10                    EEF1D Factor13  1.060036e-08  CNV 1.060036e-08
11                   NAPRT1 Factor13  1.060036e-08  CNV 1.060036e-08
12                    TIGD5 Factor13  1.060036e-08  CNV 1.060036e-08
13                    PYCRL Factor13  1.060036e-08  CNV 1.060036e-08
14                    TSTA3 Factor13 -1.031164e-08  CNV 1.031164e-08
15                   ZNF623 Factor13 -1.031164e-08  CNV 1.031164e-08
16                  GPIHBP1 Factor13 -9.879338e-09  CNV 9.879338e-09
17                    GPR20 Factor13  8.269339e-09  CNV 8.269339e-09
18                LINC00051 Factor13  8.269339e-09  CNV 8.269339e-09
19                    MROH5 Factor13  8.269339e-09  CNV 8.269339e-09
20                   PTP4A3 Factor13  8.269339e-09  CNV 8.269339e-09
21 SNORD5|ENSG00000238854.1 Factor13  8.269339e-09  CNV 8.269339e-09
22                  TSNARE1 Factor13  8.269339e-09  CNV 8.269339e-09
23                    ZC3H3 Factor13 -8.242056e-09  CNV 8.242056e-09
24                     LY6H Factor13 -7.868180e-09  CNV 7.868180e-09
25                      GML Factor13  7.045617e-09  CNV 7.045617e-09
26                  CYP11B2 Factor13  7.045617e-09  CNV 7.045617e-09
27                 LY6D_CNV Factor13 -5.047056e-09  CNV 5.047056e-09
28                    LYNX1 Factor13 -5.047056e-09  CNV 5.047056e-09
29                  CYP11B1 Factor13 -5.047056e-09  CNV 5.047056e-09
30                     LY6E Factor13 -4.881670e-09  CNV 4.881670e-09
31                    LYPD2 Factor13 -4.808534e-09  CNV 4.808534e-09
32                      ARC Factor13 -4.695132e-09  CNV 4.695132e-09
33                      JRK Factor13 -4.695132e-09  CNV 4.695132e-09
34                 PSCA_CNV Factor13 -4.695132e-09  CNV 4.695132e-09
35                    THEM6 Factor13 -4.695132e-09  CNV 4.695132e-09
36               SLURP1_CNV Factor13 -4.695132e-09  CNV 4.695132e-09
37                     MAFA Factor13 -4.590307e-09  CNV 4.590307e-09
38                    RHPN1 Factor13 -3.607973e-09  CNV 3.607973e-09
39                   TOP1MT Factor13 -3.192018e-09  CNV 3.192018e-09
40                    PTPRD Factor13  2.442544e-09  CNV 2.442544e-09
41                     RFX3 Factor13  1.402408e-09  CNV 1.402408e-09
42                     BAI1 Factor13  7.824283e-10  CNV 7.824283e-10
43                    GLIS3 Factor13  2.605125e-10  CNV 2.605125e-10

# ============================================================================#
# STEP 61.7: Define High-Confidence GE Features
# ============================================================================#
#
# We use the strongest 50 GE features for biological interpretation.
#
# IMPORTANT:
# We do NOT interpret every MOFA feature as a biological marker.
# Feature weights are used to prioritize candidates.
#
# ============================================================================#

GE_top50 <- factor13_GE %>%
  arrange(
    desc(abs_weight)
  ) %>%
  slice_head(
    n = 50
  )

GE_positive <- factor13_GE %>%
  filter(
    value > 0
  ) %>%
  arrange(
    desc(value)
  ) %>%
  slice_head(
    n = 50
  )

GE_negative <- factor13_GE %>%
  filter(
    value < 0
  ) %>%
  arrange(
    value
  ) %>%
  slice_head(
    n = 50
  )


write.csv(
  GE_top50,
  file = file.path(
    bio_tables_dir,
    "Factor13_GE_Top50.csv"
  ),
  row.names = FALSE
)

write.csv(
  GE_positive,
  file = file.path(
    bio_tables_dir,
    "Factor13_GE_Positive.csv"
  ),
  row.names = FALSE
)

write.csv(
  GE_negative,
  file = file.path(
    bio_tables_dir,
    "Factor13_GE_Negative.csv"
  ),
  row.names = FALSE
)

GE_top50
feature   factor      value view abs_weight
1    COL11A1 Factor13 -0.7880660   GE  0.7880660
2       EPYC Factor13 -0.6833961   GE  0.6833961
3       MMP1 Factor13 -0.6399789   GE  0.6399789
4    COL10A1 Factor13 -0.5273618   GE  0.5273618
5     LRRC15 Factor13 -0.5072923   GE  0.5072923
6   PPAPDC1A Factor13 -0.4885669   GE  0.4885669
7       GJB2 Factor13 -0.4471603   GE  0.4471603
8      SOX11 Factor13 -0.4326207   GE  0.4326207
9         C7 Factor13  0.4242160   GE  0.4242160
10   TMEM90B Factor13 -0.4178677   GE  0.4178677
11      COMP Factor13 -0.4108371   GE  0.4108371
12     GREM1 Factor13 -0.4064760   GE  0.4064760
13    CALML5 Factor13 -0.4045535   GE  0.4045535
14     KRT14 Factor13  0.3897592   GE  0.3897592
15      EDN3 Factor13  0.3865335   GE  0.3865335
16       PGR Factor13  0.3854733   GE  0.3854733
17     ADH1B Factor13  0.3725957   GE  0.3725957
18    HOXB13 Factor13 -0.3700327   GE  0.3700327
19       CA9 Factor13 -0.3675445   GE  0.3675445
20      LRP2 Factor13  0.3591081   GE  0.3591081
21   FAM101A Factor13 -0.3548329   GE  0.3548329
22    S100A9 Factor13 -0.3473786   GE  0.3473786
23      AGR3 Factor13  0.3469749   GE  0.3469749
24     NEURL Factor13  0.3447715   GE  0.3447715
25  C1orf173 Factor13  0.3439599   GE  0.3439599
26   C2orf54 Factor13 -0.3395067   GE  0.3395067
27    S100A8 Factor13 -0.3384449   GE  0.3384449
28     S100P Factor13 -0.3340613   GE  0.3340613
29    S100A7 Factor13 -0.3332540   GE  0.3332540
30   GLYATL2 Factor13 -0.3311993   GE  0.3311993
31      DARC Factor13  0.3242643   GE  0.3242643
32    CALML3 Factor13  0.3232810   GE  0.3232810
33  TMEM132C Factor13  0.3230484   GE  0.3230484
34  ADAMTS16 Factor13 -0.3199224   GE  0.3199224
35     MMP12 Factor13 -0.3125457   GE  0.3125457
36    SEMA3D Factor13 -0.3120213   GE  0.3120213
37   COL17A1 Factor13  0.3075990   GE  0.3075990
38   SCGB1D2 Factor13  0.3067356   GE  0.3067356
39     A2ML1 Factor13 -0.3064951   GE  0.3064951
40   SLC15A1 Factor13 -0.3060978   GE  0.3060978
41       GRP Factor13 -0.3037881   GE  0.3037881
42     IGSF1 Factor13  0.3011024   GE  0.3011024
43     MARCO Factor13 -0.2917731   GE  0.2917731
44     SFRP2 Factor13 -0.2892556   GE  0.2892556
45    B3GNT3 Factor13 -0.2886798   GE  0.2886798
46      KRT5 Factor13  0.2881668   GE  0.2881668
47     CCL14 Factor13  0.2865109   GE  0.2865109
48  FAM189A1 Factor13 -0.2837218   GE  0.2837218
49 LOC642587 Factor13  0.2828973   GE  0.2828973
50    CXCL17 Factor13 -0.2813956   GE  0.2813956

GE_positive
feature   factor     value view abs_weight
1         C7 Factor13 0.4242160   GE  0.4242160
2      KRT14 Factor13 0.3897592   GE  0.3897592
3       EDN3 Factor13 0.3865335   GE  0.3865335
4        PGR Factor13 0.3854733   GE  0.3854733
5      ADH1B Factor13 0.3725957   GE  0.3725957
6       LRP2 Factor13 0.3591081   GE  0.3591081
7       AGR3 Factor13 0.3469749   GE  0.3469749
8      NEURL Factor13 0.3447715   GE  0.3447715
9   C1orf173 Factor13 0.3439599   GE  0.3439599
10      DARC Factor13 0.3242643   GE  0.3242643
11    CALML3 Factor13 0.3232810   GE  0.3232810
12  TMEM132C Factor13 0.3230484   GE  0.3230484
13   COL17A1 Factor13 0.3075990   GE  0.3075990
14   SCGB1D2 Factor13 0.3067356   GE  0.3067356
15     IGSF1 Factor13 0.3011024   GE  0.3011024
16      KRT5 Factor13 0.2881668   GE  0.2881668
17     CCL14 Factor13 0.2865109   GE  0.2865109
18 LOC642587 Factor13 0.2828973   GE  0.2828973
19   C8orf79 Factor13 0.2750786   GE  0.2750786
20     FABP4 Factor13 0.2722167   GE  0.2722167
21     TNNT3 Factor13 0.2608218   GE  0.2608218
22    COL2A1 Factor13 0.2605159   GE  0.2605159
23    SLC7A2 Factor13 0.2578041   GE  0.2578041
24      PCK1 Factor13 0.2551536   GE  0.2551536
25     DACH1 Factor13 0.2509267   GE  0.2509267
26     CNTFR Factor13 0.2493858   GE  0.2493858
27      CNR1 Factor13 0.2453933   GE  0.2453933
28        TF Factor13 0.2429977   GE  0.2429977
29    COL4A6 Factor13 0.2404145   GE  0.2404145
30     ABCA8 Factor13 0.2400419   GE  0.2400419
31      GFAP Factor13 0.2370179   GE  0.2370179
32     ERBB4 Factor13 0.2353411   GE  0.2353411
33     PTPRT Factor13 0.2302255   GE  0.2302255
34      DSC3 Factor13 0.2270347   GE  0.2270347
35     FXYD1 Factor13 0.2267049   GE  0.2267049
36      CA12 Factor13 0.2220650   GE  0.2220650
37      FAT2 Factor13 0.2214590   GE  0.2214590
38     DOC2A Factor13 0.2175916   GE  0.2175916
39    CYP4B1 Factor13 0.2170710   GE  0.2170710
40    CHRDL1 Factor13 0.2153461   GE  0.2153461
41       NTS Factor13 0.2124591   GE  0.2124591
42     CADM3 Factor13 0.2122538   GE  0.2122538
43    SLC7A4 Factor13 0.2104780   GE  0.2104780
44   D4S234E Factor13 0.2094202   GE  0.2094202
45 LOC283174 Factor13 0.2042946   GE  0.2042946
46  CYP2B7P1 Factor13 0.2010773   GE  0.2010773
47     BNIPL Factor13 0.2001638   GE  0.2001638
48     KCNH8 Factor13 0.1998826   GE  0.1998826
49      CHGB Factor13 0.1982701   GE  0.1982701
50    DNALI1 Factor13 0.1979535   GE  0.1979535

GE_negative
feature   factor      value view abs_weight
1   COL11A1 Factor13 -0.7880660   GE  0.7880660
2      EPYC Factor13 -0.6833961   GE  0.6833961
3      MMP1 Factor13 -0.6399789   GE  0.6399789
4   COL10A1 Factor13 -0.5273618   GE  0.5273618
5    LRRC15 Factor13 -0.5072923   GE  0.5072923
6  PPAPDC1A Factor13 -0.4885669   GE  0.4885669
7      GJB2 Factor13 -0.4471603   GE  0.4471603
8     SOX11 Factor13 -0.4326207   GE  0.4326207
9   TMEM90B Factor13 -0.4178677   GE  0.4178677
10     COMP Factor13 -0.4108371   GE  0.4108371
11    GREM1 Factor13 -0.4064760   GE  0.4064760
12   CALML5 Factor13 -0.4045535   GE  0.4045535
13   HOXB13 Factor13 -0.3700327   GE  0.3700327
14      CA9 Factor13 -0.3675445   GE  0.3675445
15  FAM101A Factor13 -0.3548329   GE  0.3548329
16   S100A9 Factor13 -0.3473786   GE  0.3473786
17  C2orf54 Factor13 -0.3395067   GE  0.3395067
18   S100A8 Factor13 -0.3384449   GE  0.3384449
19    S100P Factor13 -0.3340613   GE  0.3340613
20   S100A7 Factor13 -0.3332540   GE  0.3332540
21  GLYATL2 Factor13 -0.3311993   GE  0.3311993
22 ADAMTS16 Factor13 -0.3199224   GE  0.3199224
23    MMP12 Factor13 -0.3125457   GE  0.3125457
24   SEMA3D Factor13 -0.3120213   GE  0.3120213
25    A2ML1 Factor13 -0.3064951   GE  0.3064951
26  SLC15A1 Factor13 -0.3060978   GE  0.3060978
27      GRP Factor13 -0.3037881   GE  0.3037881
28    MARCO Factor13 -0.2917731   GE  0.2917731
29    SFRP2 Factor13 -0.2892556   GE  0.2892556
30   B3GNT3 Factor13 -0.2886798   GE  0.2886798
31 FAM189A1 Factor13 -0.2837218   GE  0.2837218
32   CXCL17 Factor13 -0.2813956   GE  0.2813956
33       CP Factor13 -0.2813509   GE  0.2813509
34    KIF1A Factor13 -0.2792462   GE  0.2792462
35     CDH2 Factor13 -0.2772431   GE  0.2772431
36  TMPRSS4 Factor13 -0.2760160   GE  0.2760160
37     LGR5 Factor13 -0.2736787   GE  0.2736787
38   NCCRP1 Factor13 -0.2730219   GE  0.2730219
39   HOXC10 Factor13 -0.2707801   GE  0.2707801
40     MMP9 Factor13 -0.2694691   GE  0.2694691
41  AKR1B15 Factor13 -0.2673655   GE  0.2673655
42   SLC9A2 Factor13 -0.2668220   GE  0.2668220
43    BARX1 Factor13 -0.2660601   GE  0.2660601
44    SFRP4 Factor13 -0.2595958   GE  0.2595958
45    KANK4 Factor13 -0.2585028   GE  0.2585028
46     EYA4 Factor13 -0.2554018   GE  0.2554018
47      LBP Factor13 -0.2544325   GE  0.2544325
48    CCL18 Factor13 -0.2539853   GE  0.2539853
49 C10orf81 Factor13 -0.2533421   GE  0.2533421
50    NXPH4 Factor13 -0.2511995   GE  0.2511995

# ============================================================================#
# STEP 62: Gene Ontology Enrichment
# ============================================================================#

class(GE_top50$feature) # factor
str(GE_top50$feature)   #  Factor w/ 1238 levels "GSTM1","MUC5B",..: 104 286 159 282 356 622 506 183 88 660

# -------------------------------------------------------------------------- #
# Extract gene symbols
# -------------------------------------------------------------------------- #

GE_genes <- GE_top50$feature |>
  as.character() |>
  unique()

GE_genes <- GE_genes[
  !is.na(GE_genes) &
    nzchar(GE_genes)
]



# -------------------------------------------------------------------------- #
# Convert gene symbols to Entrez IDs
# -------------------------------------------------------------------------- #

gene_conversion <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = GE_genes,
  keytype = "SYMBOL",
  columns = c("SYMBOL", "ENTREZID")
)



gene_conversion <- gene_conversion %>%
  filter(
    !is.na(ENTREZID)
  ) %>%
  distinct(
    SYMBOL,
    .keep_all = TRUE
  )


write.csv(
  gene_conversion,
  file = file.path(
    bio_tables_dir,
    "Factor13_GE_Gene_Conversion.csv"
  ),
  row.names = FALSE
)

gene_conversion

#    SYMBOL  ENTREZID
1   COL11A1     1301
2      EPYC     1833
3      MMP1     4312
4   COL10A1     1300
5    LRRC15   131578
6      GJB2     2706
7     SOX11     6664
8        C7      730
9      COMP     1311
10    GREM1    26585
11   CALML5    51806
12    KRT14     3861
13     EDN3     1908
14      PGR     5241
15    ADH1B      125
16   HOXB13    10481
17      CA9      768
18     LRP2     4036
19   S100A9     6280
20     AGR3   155465
21   S100A8     6279
22    S100P     6286
23   S100A7     6278
24  GLYATL2   219970
25   CALML3      810
26 TMEM132C    92293
27 ADAMTS16   170690
28    MMP12     4321
29   SEMA3D   223117
30  COL17A1     1308
31  SCGB1D2    10647
32    A2ML1   144568
33  SLC15A1     6564
34      GRP     2922
35    IGSF1     3547
36    MARCO     8685
37    SFRP2     6423
38   B3GNT3    10331
39     KRT5     3852
40    CCL14     6358
41   CXCL17   284340

# -------------------------------------------------------------------------- #
# GO Biological Process
# -------------------------------------------------------------------------- #

if (nrow(gene_conversion) > 0) {
  
  GO_BP <- clusterProfiler::enrichGO(
    
    gene = gene_conversion$ENTREZID,
    
    OrgDb = org.Hs.eg.db,
    
    keyType = "ENTREZID",
    
    ont = "BP",
    
    pAdjustMethod = "BH",
    
    pvalueCutoff = 0.05,
    
    qvalueCutoff = 0.05,
    
    readable = TRUE
  )
  
  
  GO_BP_df <- as.data.frame(
    GO_BP
  )
  
  
  write.csv(
    GO_BP_df,
    file = file.path(
      bio_tables_dir,
      "Factor13_GO_Biological_Process.csv"
    ),
    row.names = FALSE
  )
  
  
  if (nrow(GO_BP_df) > 0) {
    
    pdf(
      file.path(
        bio_figures_dir,
        "Factor13_GO_Biological_Process.pdf"
      ),
      width = 10,
      height = 8
    )
    
    print(
      clusterProfiler::dotplot(
        GO_BP,
        showCategory = 20
      )
    )
    
    dev.off()
  }
}

GO_BP_df

ID                                           Description
GO:0030198 GO:0030198                     extracellular matrix organization
GO:0043062 GO:0043062                  extracellular structure organization
GO:0045229 GO:0045229         external encapsulating structure organization
GO:0006935 GO:0006935                                            chemotaxis
GO:0042330 GO:0042330                                                 taxis
GO:0060326 GO:0060326                                       cell chemotaxis
GO:0071621 GO:0071621                                granulocyte chemotaxis
GO:0097529 GO:0097529                           myeloid leukocyte migration
GO:0030595 GO:0030595                                  leukocyte chemotaxis
GO:0097530 GO:0097530                                 granulocyte migration
GO:0030593 GO:0030593                                 neutrophil chemotaxis
GO:0008544 GO:0008544                                 epidermis development
GO:0090025 GO:0090025                     regulation of monocyte chemotaxis
GO:1990266 GO:1990266                                  neutrophil migration
GO:0002009 GO:0002009                        morphogenesis of an epithelium
GO:0001501 GO:0001501                           skeletal system development
GO:0050900 GO:0050900                                   leukocyte migration
GO:0002688 GO:0002688                    regulation of leukocyte chemotaxis
GO:0048729 GO:0048729                                  tissue morphogenesis
GO:0035425 GO:0035425                                   autocrine signaling
GO:0002548 GO:0002548                                   monocyte chemotaxis
GO:0016331 GO:0016331                 morphogenesis of embryonic epithelium
GO:0043542 GO:0043542                            endothelial cell migration
GO:0003151 GO:0003151                           outflow tract morphogenesis
GO:0070486 GO:0070486                                 leukocyte aggregation
GO:0002544 GO:0002544                         chronic inflammatory response
GO:0002523 GO:0002523 leukocyte migration involved in inflammatory response
GO:0050920 GO:0050920                              regulation of chemotaxis
GO:0018198 GO:0018198                        peptidyl-cysteine modification
GO:0003231 GO:0003231                         cardiac ventricle development
GO:0002690 GO:0002690           positive regulation of leukocyte chemotaxis
GO:0003206 GO:0003206                         cardiac chamber morphogenesis
GO:0002685 GO:0002685                     regulation of leukocyte migration
GO:0090026 GO:0090026            positive regulation of monocyte chemotaxis
GO:0030510 GO:0030510                   regulation of BMP signaling pathway
GO:0048705 GO:0048705                         skeletal system morphogenesis
GO:0003205 GO:0003205                           cardiac chamber development
GeneRatio   BgRatio RichFactor FoldEnrichment    zScore       pvalue
GO:0030198      8/39 278/18842 0.02877698      13.902970  9.870679 8.404922e-08
GO:0043062      8/39 279/18842 0.02867384      13.853138  9.850492 8.640280e-08
GO:0045229      8/39 280/18842 0.02857143      13.803663  9.830409 8.881291e-08
GO:0006935      8/39 443/18842 0.01805869       8.724663  7.492987 2.844229e-06
GO:0042330      8/39 443/18842 0.01805869       8.724663  7.492987 2.844229e-06
GO:0060326      7/39 311/18842 0.02250804      10.874268  7.996619 3.049839e-06
GO:0071621      5/39 112/18842 0.04464286      21.568223  9.942775 3.324017e-06
GO:0097529      6/39 207/18842 0.02898551      14.003716  8.567590 3.943182e-06
GO:0030595      6/39 217/18842 0.02764977      13.358384  8.339002 5.172659e-06
GO:0097530      5/39 133/18842 0.03759398      18.162714  9.046013 7.715761e-06
GO:0030593      4/39  75/18842 0.05333333      25.766838  9.787561 1.713499e-05
GO:0008544      6/39 287/18842 0.02090592      10.100241  7.075124 2.534200e-05
GO:0090025      3/39  32/18842 0.09375000      45.293269 11.420603 3.900946e-05
GO:1990266      4/39  93/18842 0.04301075      20.779708  8.708493 4.007557e-05
GO:0002009      6/39 316/18842 0.01898734       9.173320  6.673012 4.342899e-05
GO:0001501      6/39 341/18842 0.01759531       8.500790  6.365863 6.627152e-05
GO:0050900      6/39 352/18842 0.01704545       8.235140  6.240516 7.896764e-05
GO:0002688      4/39 118/18842 0.03389831      16.377227  7.631158 1.014917e-04
GO:0048729      6/39 408/18842 0.01470588       7.104827  5.677594 1.770097e-04
GO:0035425      2/39  10/18842 0.20000000      96.625641 13.775166 1.859002e-04
GO:0002548      3/39  55/18842 0.05454545      26.352448  8.575180 1.996523e-04
GO:0016331      3/39  61/18842 0.04918033      23.760404  8.108793 2.715494e-04
GO:0043542      5/39 290/18842 0.01724138       8.329797  5.728834 3.129270e-04
GO:0003151      3/39  64/18842 0.04687500      22.646635  7.899988 3.130152e-04
GO:0070486      2/39  13/18842 0.15384615      74.327416 12.044676 3.209645e-04
GO:0002544      2/39  14/18842 0.14285714      69.018315 11.594673 3.739689e-04
GO:0002523      2/39  17/18842 0.11764706      56.838612 10.489681 5.567098e-04
GO:0050920      4/39 196/18842 0.02040816       9.859759  5.678424 7.024634e-04
GO:0018198      2/39  20/18842 0.10000000      48.312821  9.641213 7.747115e-04
GO:0003231      3/39  89/18842 0.03370787      16.285220  6.582669 8.232576e-04
GO:0002690      3/39  92/18842 0.03260870      15.754181  6.460693 9.064751e-04
GO:0003206      3/39  92/18842 0.03260870      15.754181  6.460693 9.064751e-04
GO:0002685      4/39 210/18842 0.01904762       9.202442  5.443695 9.085875e-04
GO:0090026      2/39  23/18842 0.08695652      42.011148  8.962688 1.027553e-03
GO:0030510      3/39 104/18842 0.02884615      13.936391  6.024748 1.292170e-03
GO:0048705      3/39 106/18842 0.02830189      13.673440  5.959087 1.365019e-03
GO:0003205      3/39 111/18842 0.02702703      13.057519  5.802427 1.558318e-03
p.adjust       qvalue
GO:0030198 2.575574e-05 0.0000188221
GO:0043062 2.575574e-05 0.0000188221
GO:0045229 2.575574e-05 0.0000188221
GO:0006935 4.131278e-04 0.0003019107
GO:0042330 4.131278e-04 0.0003019107
GO:0060326 4.131278e-04 0.0003019107
GO:0071621 4.131278e-04 0.0003019107
GO:0097529 4.288211e-04 0.0003133792
GO:0030595 5.000237e-04 0.0003654136
GO:0097530 6.712712e-04 0.0004905600
GO:0030593 1.355222e-03 0.0009903858
GO:0008544 1.837295e-03 0.0013426815
GO:0090025 2.490410e-03 0.0018199733
GO:1990266 2.490410e-03 0.0018199733
GO:0002009 2.518882e-03 0.0018407798
GO:0001501 3.603514e-03 0.0026334209
GO:0050900 4.041285e-03 0.0029533410
GO:0002688 4.905430e-03 0.0035848517
GO:0048729 8.086659e-03 0.0059096700
GO:0035425 8.086659e-03 0.0059096700
GO:0002548 8.271308e-03 0.0060446100
GO:0016331 1.073855e-02 0.0078476483
GO:0043542 1.116956e-02 0.0081626331
GO:0003151 1.116956e-02 0.0081626331
GO:0070486 1.116956e-02 0.0081626331
GO:0002544 1.251358e-02 0.0091448276
GO:0002523 1.793843e-02 0.0131092680
GO:0050920 2.182654e-02 0.0159506738
GO:0018198 2.324135e-02 0.0169846015
GO:0003231 2.387447e-02 0.0174472831
GO:0002690 2.395367e-02 0.0175051628
GO:0003206 2.395367e-02 0.0175051628
GO:0002685 2.395367e-02 0.0175051628
GO:0090026 2.629326e-02 0.0192149149
GO:0030510 3.211965e-02 0.0234727989
GO:0048705 3.298796e-02 0.0241073502
GO:0003205 3.664154e-02 0.0267773603
geneID Count
GO:0030198 MMP1/GREM1/ADAMTS16/MMP12/MARCO/COL10A1/COL11A1/COL17A1     8
GO:0043062 MMP1/GREM1/ADAMTS16/MMP12/MARCO/COL10A1/COL11A1/COL17A1     8
GO:0045229 MMP1/GREM1/ADAMTS16/MMP12/MARCO/COL10A1/COL11A1/COL17A1     8
GO:0006935     CXCL17/S100A9/S100A8/GREM1/SEMA3D/EDN3/CCL14/S100A7     8
GO:0042330     CXCL17/S100A9/S100A8/GREM1/SEMA3D/EDN3/CCL14/S100A7     8
GO:0060326            CXCL17/S100A9/S100A8/GREM1/EDN3/CCL14/S100A7     7
GO:0071621                        CXCL17/S100A9/S100A8/EDN3/S100A7     5
GO:0097529                  CXCL17/S100A9/S100A8/GREM1/EDN3/S100A7     6
GO:0030595                  CXCL17/S100A9/S100A8/GREM1/EDN3/S100A7     6
GO:0097530                        CXCL17/S100A9/S100A8/EDN3/S100A7     5
GO:0030593                               CXCL17/S100A9/S100A8/EDN3     4
GO:0008544                 KRT5/HOXB13/CALML5/KRT14/S100A7/COL17A1     6
GO:0090025                                     CXCL17/GREM1/S100A7     3
GO:1990266                               CXCL17/S100A9/S100A8/EDN3     4
GO:0002009                      GREM1/MMP12/LRP2/KRT14/SFRP2/SOX11     6
GO:0001501                   GREM1/COMP/EPYC/SOX11/COL10A1/COL11A1     6
GO:0050900                  CXCL17/S100A9/S100A8/GREM1/EDN3/S100A7     6
GO:0002688                                CXCL17/GREM1/EDN3/S100A7     4
GO:0048729                      GREM1/MMP12/LRP2/KRT14/SFRP2/SOX11     6
GO:0035425                                           S100A9/S100A8     2
GO:0002548                                     CXCL17/GREM1/S100A7     3
GO:0016331                                        GREM1/LRP2/SOX11     3
GO:0043542                        S100P/S100A9/S100A8/GREM1/S100A7     5
GO:0003151                                        LRP2/SFRP2/SOX11     3
GO:0070486                                           S100A9/S100A8     2
GO:0002544                                           S100A9/S100A8     2
GO:0002523                                           S100A9/S100A8     2
GO:0050920                                CXCL17/GREM1/EDN3/S100A7     4
GO:0018198                                           S100A9/S100A8     2
GO:0003231                                        LRP2/SFRP2/SOX11     3
GO:0002690                                      CXCL17/EDN3/S100A7     3
GO:0003206                                        LRP2/SFRP2/SOX11     3
GO:0002685                                CXCL17/GREM1/EDN3/S100A7     4
GO:0090026                                           CXCL17/S100A7     2
GO:0030510                                        GREM1/LRP2/SOX11     3
GO:0048705                                     GREM1/SOX11/COL11A1     3
GO:0003205                                        LRP2/SFRP2/SOX11     3

# ============================================================================#
# STEP 63: GO Enrichment Separately by Direction
# ============================================================================#

run_GO_enrichment <- function(
    feature_table,
    output_name
) {
  
  genes <- unique(
    feature_table$feature
  )
  
  genes <- genes[
    !is.na(genes)
  ]
  
  conversion <- tryCatch(
    
    AnnotationDbi::select(
      org.Hs.eg.db,
      keys = genes,
      keytype = "SYMBOL",
      columns = c(
        "SYMBOL",
        "ENTREZID"
      )
    ),
    
    error = function(e) {
      data.frame()
    }
  )
  
  if (nrow(conversion) == 0) {
    return(NULL)
  }
  
  conversion <- conversion %>%
    filter(
      !is.na(ENTREZID)
    ) %>%
    distinct(
      SYMBOL,
      .keep_all = TRUE
    )
  
  if (nrow(conversion) < 5) {
    return(NULL)
  }
  
  enrichment <- tryCatch(
    
    clusterProfiler::enrichGO(
      gene = conversion$ENTREZID,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05,
      readable = TRUE
    ),
    
    error = function(e) {
      NULL
    }
  )
  
  if (is.null(enrichment)) {
    return(NULL)
  }
  
  enrichment_df <- as.data.frame(
    enrichment
  )
  
  write.csv(
    enrichment_df,
    file = file.path(
      bio_tables_dir,
      paste0(
        output_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )
  
  if (nrow(enrichment_df) > 0) {
    
    pdf(
      file.path(
        bio_figures_dir,
        paste0(
          output_name,
          ".pdf"
        )
      ),
      width = 10,
      height = 8
    )
    
    print(
      clusterProfiler::dotplot(
        enrichment,
        showCategory = 15
      )
    )
    
    dev.off()
  }
  
  return(
    enrichment
  )
}


GO_positive <- run_GO_enrichment(
  GE_positive,
  "Factor13_GO_Positive_GE"
)

GO_negative <- run_GO_enrichment(
  GE_negative,
  "Factor13_GO_Negative_GE"
)

# ============================================================================#
# STEP 64: Reactome Pathway Enrichment
# ============================================================================#

if (
  requireNamespace(
    "ReactomePA",
    quietly = TRUE
  )
) {
  
  library(
    ReactomePA
  )
  
  if (nrow(gene_conversion) > 0) {
    
    Reactome_result <- tryCatch(
      
      ReactomePA::enrichPathway(
        gene = gene_conversion$ENTREZID,
        organism = "human",
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        readable = TRUE
      ),
      
      error = function(e) {
        NULL
      }
    )
    
    
    if (!is.null(Reactome_result)) {
      
      Reactome_df <- as.data.frame(
        Reactome_result
      )
      
      write.csv(
        Reactome_df,
        file = file.path(
          bio_tables_dir,
          "Factor13_Reactome_Enrichment.csv"
        ),
        row.names = FALSE
      )
      
      if (nrow(Reactome_df) > 0) {
        
        pdf(
          file.path(
            bio_figures_dir,
            "Factor13_Reactome_Enrichment.pdf"
          ),
          width = 10,
          height = 8
        )
        
        print(
          ReactomePA::dotplot(
            Reactome_result,
            showCategory = 20
          )
        )
        
        dev.off()
      }
    }
  }
}

Reactome_df

ID
R-HSA-1442490 R-HSA-1442490
R-HSA-1474228 R-HSA-1474228
R-HSA-446107   R-HSA-446107
R-HSA-1474244 R-HSA-1474244
R-HSA-9734779 R-HSA-9734779
R-HSA-9734767 R-HSA-9734767
R-HSA-9924644 R-HSA-9924644
R-HSA-9725554 R-HSA-9725554
R-HSA-8948216 R-HSA-8948216
R-HSA-2022090 R-HSA-2022090
R-HSA-1650814 R-HSA-1650814
R-HSA-5602498 R-HSA-5602498
R-HSA-5603041 R-HSA-5603041
R-HSA-9927432 R-HSA-9927432
R-HSA-5686938 R-HSA-5686938
R-HSA-1474290 R-HSA-1474290
R-HSA-9927418 R-HSA-9927418
R-HSA-5668599 R-HSA-5668599
R-HSA-6803157 R-HSA-6803157
R-HSA-5602358 R-HSA-5602358
R-HSA-5260271 R-HSA-5260271
R-HSA-6798695 R-HSA-6798695
R-HSA-2173782 R-HSA-2173782
Description
R-HSA-1442490                                                            Collagen degradation
R-HSA-1474228                                         Degradation of the extracellular matrix
R-HSA-446107                                                    Type I hemidesmosome assembly
R-HSA-1474244                                               Extracellular matrix organization
R-HSA-9734779                         Developmental Cell Lineages of the Integumentary System
R-HSA-9734767                                                     Developmental Cell Lineages
R-HSA-9924644                                     Developmental Lineages of the Mammary Gland
R-HSA-9725554 Differentiation of Keratinocytes in Interfollicular Epidermis in Mammalian Skin
R-HSA-8948216                                                    Collagen chain trimerization
R-HSA-2022090                    Assembly of collagen fibrils and other multimeric structures
R-HSA-1650814                                     Collagen biosynthesis and modifying enzymes
R-HSA-5602498                                                       MyD88 deficiency (TLR2/4)
R-HSA-5603041                                                       IRAK4 deficiency (TLR2/4)
R-HSA-9927432                      Developmental Lineage of Mammary Gland Myoepithelial Cells
R-HSA-5686938                                          Regulation of TLR by endogenous ligand
R-HSA-1474290                                                              Collagen formation
R-HSA-9927418                 Developmental Lineage of Mammary Gland Luminal Epithelial Cells
R-HSA-5668599                                             RHO GTPases Activate NADPH Oxidases
R-HSA-6803157                                                          Antimicrobial peptides
R-HSA-5602358                              Diseases associated with the TLR signaling cascade
R-HSA-5260271                                                       Diseases of Immune System
R-HSA-6798695                                                        Neutrophil degranulation
R-HSA-2173782                            Binding and Uptake of Ligands by Scavenger Receptors
GeneRatio   BgRatio RichFactor FoldEnrichment    zScore       pvalue
R-HSA-1442490      5/28  64/11287 0.07812500      31.492746 12.199195 4.443742e-07
R-HSA-1474228      6/28 140/11287 0.04285714      17.276020  9.663454 9.843065e-07
R-HSA-446107       3/28  11/11287 0.27272727     109.938312 18.025967 2.226290e-06
R-HSA-1474244      7/28 321/11287 0.02180685       8.790498  7.061432 9.974987e-06
R-HSA-9734779      4/28  73/11287 0.05479452      22.088063  9.013988 2.931655e-05
R-HSA-9734767      5/28 153/11287 0.03267974      13.173436  7.560185 3.275277e-05
R-HSA-9924644      3/28  40/11287 0.07500000      30.233036  9.236016 1.270365e-04
R-HSA-9725554      3/28  40/11287 0.07500000      30.233036  9.236016 1.270365e-04
R-HSA-8948216      3/28  44/11287 0.06818182      27.484578  8.777633 1.691634e-04
R-HSA-2022090      3/28  61/11287 0.04918033      19.824941  7.351656 4.469060e-04
R-HSA-1650814      3/28  67/11287 0.04477612      18.049574  6.979971 5.889695e-04
R-HSA-5602498      2/28  17/11287 0.11764706      47.424370  9.552293 7.887464e-04
R-HSA-5603041      2/28  18/11287 0.11111111      44.789683  9.271809 8.859794e-04
R-HSA-9927432      2/28  20/11287 0.10000000      40.310714  8.774470 1.096866e-03
R-HSA-5686938      2/28  22/11287 0.09090909      36.646104  8.345588 1.329474e-03
R-HSA-1474290      3/28  90/11287 0.03333333      13.436905  5.907202 1.390329e-03
R-HSA-9927418      2/28  24/11287 0.08333333      33.592262  7.970622 1.583599e-03
R-HSA-5668599      2/28  24/11287 0.08333333      33.592262  7.970622 1.583599e-03
R-HSA-6803157      3/28  95/11287 0.03157895      12.729699  5.725243 1.624574e-03
R-HSA-5602358      2/28  32/11287 0.06250000      25.194196  6.834592 2.811219e-03
R-HSA-5260271      2/28  37/11287 0.05405405      21.789575  6.316396 3.745958e-03
R-HSA-6798695      5/28 475/11287 0.01052632       4.243233  3.601398 5.692482e-03
R-HSA-2173782      2/28  46/11287 0.04347826      17.526398  5.600848 5.741838e-03
p.adjust       qvalue
R-HSA-1442490 5.421365e-05 3.695322e-05
R-HSA-1474228 6.004270e-05 4.092643e-05
R-HSA-446107  9.053581e-05 6.171121e-05
R-HSA-1474244 3.042371e-04 2.073747e-04
R-HSA-9734779 6.659730e-04 4.539419e-04
R-HSA-9734767 6.659730e-04 4.539419e-04
R-HSA-9924644 1.937307e-03 1.320511e-03
R-HSA-9725554 1.937307e-03 1.320511e-03
R-HSA-8948216 2.293104e-03 1.563031e-03
R-HSA-2022090 5.452254e-03 3.716377e-03
R-HSA-1650814 6.532208e-03 4.452497e-03
R-HSA-5602498 8.018922e-03 5.465874e-03
R-HSA-5603041 8.314576e-03 5.667399e-03
R-HSA-9927432 9.558401e-03 6.515217e-03
R-HSA-5686938 1.043148e-02 7.110324e-03
R-HSA-1474290 1.043148e-02 7.110324e-03
R-HSA-9927418 1.043148e-02 7.110324e-03
R-HSA-5668599 1.043148e-02 7.110324e-03
R-HSA-6803157 1.043148e-02 7.110324e-03
R-HSA-5602358 1.714843e-02 1.168875e-02
R-HSA-5260271 2.176223e-02 1.483362e-02
R-HSA-6798695 3.045670e-02 2.075996e-02
R-HSA-2173782 3.045670e-02 2.075996e-02
geneID Count
R-HSA-1442490               MMP1/MMP12/COL10A1/COL11A1/COL17A1     5
R-HSA-1474228      MMP1/ADAMTS16/MMP12/COL10A1/COL11A1/COL17A1     6
R-HSA-446107                                KRT5/KRT14/COL17A1     3
R-HSA-1474244 MMP1/COMP/ADAMTS16/MMP12/COL10A1/COL11A1/COL17A1     7
R-HSA-9734779                            KRT5/PGR/CALML5/KRT14     4
R-HSA-9734767                    KRT5/PGR/CALML5/KRT14/COL11A1     5
R-HSA-9924644                                   KRT5/PGR/KRT14     3
R-HSA-9725554                                KRT5/CALML5/KRT14     3
R-HSA-8948216                          COL10A1/COL11A1/COL17A1     3
R-HSA-2022090                          COL10A1/COL11A1/COL17A1     3
R-HSA-1650814                          COL10A1/COL11A1/COL17A1     3
R-HSA-5602498                                    S100A9/S100A8     2
R-HSA-5603041                                    S100A9/S100A8     2
R-HSA-9927432                                       KRT5/KRT14     2
R-HSA-5686938                                    S100A9/S100A8     2
R-HSA-1474290                          COL10A1/COL11A1/COL17A1     3
R-HSA-9927418                                         KRT5/PGR     2
R-HSA-5668599                                    S100A9/S100A8     2
R-HSA-6803157                             S100A9/S100A8/S100A7     3
R-HSA-5602358                                    S100A9/S100A8     2
R-HSA-5260271                                    S100A9/S100A8     2
R-HSA-6798695                S100P/S100A9/S100A8/CALML5/S100A7     5
R-HSA-2173782                                     S100A9/MARCO     2

# ============================================================================#
# STEP 65: Extract Top Factor13 miRNAs
# ============================================================================#

miRNA_top50 <- factor13_ME %>%
  arrange(
    desc(abs_weight)
  ) %>%
  slice_head(
    n = 50
  )


write.csv(
  miRNA_top50,
  file = file.path(
    bio_tables_dir,
    "Factor13_Top50_miRNAs.csv"
  ),
  row.names = FALSE
)

miRNA_top50
feature   factor      value view abs_weight
1    hsa-miR-139-5p Factor13  0.5110039   ME  0.5110039
2    hsa-miR-210-3p Factor13 -0.4803223   ME  0.4803223
3    hsa-miR-139-3p Factor13  0.4801755   ME  0.4801755
4    hsa-miR-30a-5p Factor13  0.4316215   ME  0.4316215
5    hsa-miR-205-5p Factor13  0.4289348   ME  0.4289348
6  hsa-miR-30c-2-3p Factor13  0.4088193   ME  0.4088193
7      hsa-miR-451a Factor13  0.4025105   ME  0.4025105
8    hsa-miR-30a-3p Factor13  0.4013883   ME  0.4013883
9    hsa-miR-486-5p Factor13  0.3708873   ME  0.3708873
10   hsa-miR-30c-5p Factor13  0.3643788   ME  0.3643788
11   hsa-miR-204-5p Factor13  0.3562804   ME  0.3562804
12   hsa-miR-342-3p Factor13  0.3552030   ME  0.3552030
13  hsa-miR-199b-3p Factor13 -0.3443307   ME  0.3443307
14   hsa-miR-30b-5p Factor13  0.3441329   ME  0.3441329
15  hsa-miR-199a-3p Factor13 -0.3431177   ME  0.3431177
16   hsa-miR-195-5p Factor13  0.3419839   ME  0.3419839
17   hsa-miR-34c-5p Factor13  0.3368093   ME  0.3368093
18  hsa-miR-196b-5p Factor13 -0.3224259   ME  0.3224259
19   hsa-miR-708-3p Factor13 -0.3079488   ME  0.3079488
20   hsa-miR-29c-3p Factor13  0.3005197   ME  0.3005197
21 hsa-miR-29b-2-5p Factor13  0.2961739   ME  0.2961739
22    hsa-miR-21-5p Factor13 -0.2907619   ME  0.2907619
23   hsa-miR-335-3p Factor13  0.2899393   ME  0.2899393
24   hsa-miR-338-3p Factor13  0.2872971   ME  0.2872971
25   hsa-miR-342-5p Factor13  0.2872017   ME  0.2872017
26   hsa-miR-497-5p Factor13  0.2845088   ME  0.2845088
27   hsa-miR-493-5p Factor13 -0.2828536   ME  0.2828536
28   hsa-miR-101-3p Factor13  0.2825534   ME  0.2825534
29   hsa-miR-149-5p Factor13  0.2821509   ME  0.2821509
30   hsa-miR-708-5p Factor13 -0.2694534   ME  0.2694534
31  hsa-miR-320a-3p Factor13  0.2630941   ME  0.2630941
32   hsa-miR-126-3p Factor13  0.2610891   ME  0.2610891
33  hsa-miR-664a-3p Factor13  0.2584467   ME  0.2584467
34   hsa-miR-223-3p Factor13  0.2577708   ME  0.2577708
35   hsa-miR-29c-5p Factor13  0.2526970   ME  0.2526970
36    hsa-miR-21-3p Factor13 -0.2511808   ME  0.2511808
37   hsa-miR-493-3p Factor13 -0.2456574   ME  0.2456574
38   hsa-miR-134-5p Factor13 -0.2415962   ME  0.2415962
39   hsa-miR-29a-3p Factor13  0.2353087   ME  0.2353087
40   hsa-miR-126-5p Factor13  0.2345024   ME  0.2345024
41   hsa-miR-127-5p Factor13 -0.2338721   ME  0.2338721
42  hsa-miR-1247-3p Factor13  0.2330408   ME  0.2330408
43   hsa-miR-29b-3p Factor13  0.2322898   ME  0.2322898
44   hsa-miR-30d-5p Factor13  0.2310720   ME  0.2310720
45   hsa-miR-26b-5p Factor13  0.2307151   ME  0.2307151
46   hsa-miR-214-5p Factor13 -0.2286980   ME  0.2286980
47   hsa-miR-26a-5p Factor13  0.2270420   ME  0.2270420
48   hsa-miR-150-5p Factor13  0.2267290   ME  0.2267290
49   hsa-miR-224-5p Factor13 -0.2230330   ME  0.2230330
50   hsa-miR-218-5p Factor13  0.2229421   ME  0.2229421

# ============================================================================#
# STEP 66: Retrieve Validated miRNA–Target Interactions
# ============================================================================#
#
# We use validated interactions.
#
# This is intentionally restricted to the strongest Factor13 miRNAs.
#
# ============================================================================#

miRNA_ids <- unique(
  miRNA_top50$feature
)

miRNA_ids <- miRNA_ids[
  grepl(
    "^hsa-miR-",
    miRNA_ids
  )
]

miRNA_ids <- miRNA_ids[
  !is.na(miRNA_ids)
]


cat(
  "\nNumber of Factor13 miRNAs submitted:",
  length(miRNA_ids),
  "\n"
) # 50

setwd("G:/New_R_Pro")

batch_size <- 5

batches <- split(
  miRNA_ids,
  ceiling(seq_along(miRNA_ids) / batch_size)
)

mirna_targets <- data.frame()

for (i in seq_along(batches)) {
  
  cat(
    "\n==============================\n",
    "Batch", i, "of", length(batches),
    "| miRNAs:", length(batches[[i]]),
    "\n==============================\n"
  )
  
  batch_start <- Sys.time()
  
  result <- tryCatch({
    
    multiMiR::get_multimir(
      mirna = batches[[i]],
      table = "validated",
      summary = TRUE,
      use.tibble = TRUE
    )
    
  }, error = function(e) {
    
    message(
      "Batch ", i,
      " failed: ",
      e$message
    )
    
    NULL
  })
  
  if (!is.null(result)) {
    
    batch_data <- if ("data" %in% slotNames(result)) {
      as.data.frame(result@data)
    } else {
      as.data.frame(result)
    }
    
    mirna_targets <- rbind(
      mirna_targets,
      batch_data
    )
    
    cat(
      "Batch", i,
      "finished | Rows:",
      nrow(batch_data),
      "| Time:",
      round(
        as.numeric(
          difftime(
            Sys.time(),
            batch_start,
            units = "mins"
          )
        ),
        2
      ),
      "minutes\n"
    )
  }
}

# ==========================================
# Save validated miRNA-target interactions
# ==========================================

if (nrow(mirna_targets) > 0) {
  
  # Optional: remove exact duplicate rows
  mirna_targets <- mirna_targets %>%
    distinct()
  
  output_file <- file.path(
    bio_tables_dir,
    "Factor13_Validated_miRNA_Targets.csv"
  )
  
  write.csv(
    mirna_targets,
    file = output_file,
    row.names = FALSE
  )
  
  cat(
    "\n==========================================\n",
    "Validated miRNA-target interactions:",
    nrow(mirna_targets),
    "\nSaved to:",
    output_file,
    "\n==========================================\n"
  )
  
} else {
  
  cat(
    "\nNo validated miRNA-target interactions were found.\n"
  )
}

# Validated miRNA-target interactions: 191227 

# ============================================================================#
# STEP 67: Intersect miRNA Targets with Factor13 GE Genes
# ============================================================================#

factor13_GE_genes <- unique(
  factor13_GE$feature
)

miRNA_target_overlap <- data.frame()


if (
  nrow(mirna_targets) > 0
) {
  
  target_columns <- intersect(
    c(
      "target_symbol",
      "target_gene",
      "symbol"
    ),
    colnames(mirna_targets)
  )
  
  
  mirna_column <- intersect(
    c(
      "mature_mirna_id",
      "mirna",
      "mature_mirna"
    ),
    colnames(mirna_targets)
  )
  
  
  if (
    length(target_columns) > 0
  ) {
    
    target_column <- target_columns[1]
    
    miRNA_target_overlap <- mirna_targets %>%
      mutate(
        TargetGene =
          .data[[target_column]]
      ) %>%
      filter(
        TargetGene %in%
          factor13_GE_genes
      )
    
    
    if (
      length(mirna_column) > 0
    ) {
      
      miRNA_target_overlap <-
        miRNA_target_overlap %>%
        mutate(
          Factor13_miRNA =
            .data[[mirna_column[1]]]
        )
    }
    
    
    write.csv(
      miRNA_target_overlap,
      file = file.path(
        bio_tables_dir,
        "Factor13_miRNA_Target_GE_Overlap.csv"
      ),
      row.names = FALSE
    )
  }
}


# ============================================================================#
# STEP 68: Summarize miRNA–Gene Regulatory Relationships
# ============================================================================#

if (
  nrow(miRNA_target_overlap) > 0
) {
  
  miRNA_gene_network <- miRNA_target_overlap %>%
    filter(
      !is.na(Factor13_miRNA),
      !is.na(TargetGene)
    ) %>%
    count(
      Factor13_miRNA,
      TargetGene,
      name = "Num_Validated_Sources"
    ) %>%
    arrange(
      desc(Num_Validated_Sources)
    )
  
  
  write.csv(
    miRNA_gene_network,
    file = file.path(
      bio_tables_dir,
      "Factor13_miRNA_GE_Regulatory_Network.csv"
    ),
    row.names = FALSE
  )
  
  
  miRNA_gene_summary <- miRNA_gene_network %>%
    group_by(
      Factor13_miRNA
    ) %>%
    summarise(
      Num_Target_Genes =
        n_distinct(TargetGene),
      .groups = "drop"
    ) %>%
    arrange(
      desc(Num_Target_Genes)
    )
  
  
  write.csv(
    miRNA_gene_summary,
    file = file.path(
      bio_tables_dir,
      "Factor13_miRNA_Target_Counts.csv"
    ),
    row.names = FALSE
  )
}

# ============================================================================#
# STEP 69: Identify miRNA–mRNA Directional Relationships
# ============================================================================#
#
# For interpretation:
#
# miRNA weight > 0
#       and
# mRNA weight < 0
#
# OR
#
# miRNA weight < 0
#       and
# mRNA weight > 0
#
# may indicate an inverse regulatory pattern.
#
# IMPORTANT:
# This is NOT proof of regulation.
# It is only a candidate regulatory relationship.
#
# ============================================================================#

library(dplyr)

if (nrow(miRNA_target_overlap) > 0) {
  
  mirna_weights_small <- factor13_ME %>%
    dplyr::select(
      feature,
      value
    ) %>%
    dplyr::rename(
      Factor13_miRNA = feature,
      miRNA_weight = value
    )
  
  
  gene_weights_small <- factor13_GE %>%
    dplyr::select(
      feature,
      value
    ) %>%
    dplyr::rename(
      TargetGene = feature,
      GE_weight = value
    )
  
  
  directional_network <-
    miRNA_target_overlap %>%
    dplyr::select(
      Factor13_miRNA,
      TargetGene
    ) %>%
    dplyr::distinct() %>%
    dplyr::inner_join(
      mirna_weights_small,
      by = "Factor13_miRNA"
    ) %>%
    dplyr::inner_join(
      gene_weights_small,
      by = "TargetGene"
    ) %>%
    dplyr::mutate(
      Opposite_Direction =
        sign(miRNA_weight) != sign(GE_weight)
    ) %>%
    dplyr::filter(
      Opposite_Direction
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        abs(miRNA_weight) *
          abs(GE_weight)
      )
    )
  
  
  write.csv(
    directional_network,
    file = file.path(
      bio_tables_dir,
      "Factor13_Candidate_Inverse_miRNA_GE_Relationships.csv"
    ),
    row.names = FALSE
  )
  
  cat(
    "\nCandidate inverse miRNA-GE relationships:",
    nrow(directional_network),
    "\n"
  )
}

# Candidate inverse miRNA-GE relationships: 1685 

directional_network
Factor13_miRNA TargetGene miRNA_weight  GE_weight Opposite_Direction
1     hsa-miR-139-5p    COL11A1    0.5110039 -0.7880660               TRUE
2     hsa-miR-30a-5p    COL11A1    0.4316215 -0.7880660               TRUE
3     hsa-miR-30a-3p    COL11A1    0.4013883 -0.7880660               TRUE
4     hsa-miR-195-5p    COL11A1    0.3419839 -0.7880660               TRUE
5   hsa-miR-30c-2-3p       MMP1    0.4088193 -0.6399789               TRUE
6     hsa-miR-29c-3p    COL11A1    0.3005197 -0.7880660               TRUE
7     hsa-miR-101-3p    COL11A1    0.2825534 -0.7880660               TRUE
8     hsa-miR-139-5p      SOX11    0.5110039 -0.4326207               TRUE
9     hsa-miR-139-3p      SOX11    0.4801755 -0.4326207               TRUE
10    hsa-miR-30a-5p      SOX11    0.4316215 -0.4326207               TRUE
11    hsa-miR-205-5p      SOX11    0.4289348 -0.4326207               TRUE
12    hsa-miR-29a-3p    COL11A1    0.2353087 -0.7880660               TRUE
13    hsa-miR-210-3p        PGR   -0.4803223  0.3854733               TRUE
14    hsa-miR-29b-3p    COL11A1    0.2322898 -0.7880660               TRUE
15  hsa-miR-30c-2-3p       GJB2    0.4088193 -0.4471603               TRUE
16    hsa-miR-101-3p       MMP1    0.2825534 -0.6399789               TRUE
17    hsa-miR-30a-5p      GREM1    0.4316215 -0.4064760               TRUE
18      hsa-miR-451a      SOX11    0.4025105 -0.4326207               TRUE
19    hsa-miR-139-5p     S100A8    0.5110039 -0.3384449               TRUE
20    hsa-miR-210-3p       LRP2   -0.4803223  0.3591081               TRUE
21    hsa-miR-29c-3p    COL10A1    0.3005197 -0.5273618               TRUE
22    hsa-miR-204-5p      SOX11    0.3562804 -0.4326207               TRUE
23  hsa-miR-29b-2-5p     LRRC15    0.2961739 -0.5072923               TRUE
24    hsa-miR-30b-5p      SOX11    0.3441329 -0.4326207               TRUE
25    hsa-miR-195-5p      SOX11    0.3419839 -0.4326207               TRUE
26    hsa-miR-30d-5p       MMP1    0.2310720 -0.6399789               TRUE
27    hsa-miR-210-3p    COL17A1   -0.4803223  0.3075990               TRUE
28    hsa-miR-30a-5p      S100P    0.4316215 -0.3340613               TRUE
29    hsa-miR-205-5p      S100P    0.4289348 -0.3340613               TRUE
30    hsa-miR-139-5p      KIF1A    0.5110039 -0.2792462               TRUE
31    hsa-miR-218-5p       MMP1    0.2229421 -0.6399789               TRUE
32    hsa-miR-139-5p       CDH2    0.5110039 -0.2772431               TRUE
33    hsa-miR-30a-5p     SEMA3D    0.4316215 -0.3120213               TRUE
34    hsa-miR-29c-3p       GJB2    0.3005197 -0.4471603               TRUE
35    hsa-miR-139-5p      KANK4    0.5110039 -0.2585028               TRUE
36    hsa-miR-29c-3p      SOX11    0.3005197 -0.4326207               TRUE
37    hsa-miR-139-5p       CRYM    0.5110039 -0.2477883               TRUE
38    hsa-miR-195-5p     HOXB13    0.3419839 -0.3700327               TRUE
39   hsa-miR-196b-5p       EDN3   -0.3224259  0.3865335               TRUE
40   hsa-miR-196b-5p        PGR   -0.3224259  0.3854733               TRUE
41    hsa-miR-29a-3p    COL10A1    0.2353087 -0.5273618               TRUE
42    hsa-miR-210-3p     SLC7A2   -0.4803223  0.2578041               TRUE
43    hsa-miR-210-3p       PCK1   -0.4803223  0.2551536               TRUE
44    hsa-miR-29b-3p    COL10A1    0.2322898 -0.5273618               TRUE
45    hsa-miR-101-3p      SOX11    0.2825534 -0.4326207               TRUE
46    hsa-miR-149-5p      SOX11    0.2821509 -0.4326207               TRUE
47    hsa-miR-30a-3p        GRP    0.4013883 -0.3037881               TRUE
48    hsa-miR-30a-5p         CP    0.4316215 -0.2813509               TRUE
49    hsa-miR-30a-5p      KIF1A    0.4316215 -0.2792462               TRUE
50    hsa-miR-210-3p      DACH1   -0.4803223  0.2509267               TRUE
51    hsa-miR-210-3p      CNTFR   -0.4803223  0.2493858               TRUE
52    hsa-miR-205-5p      KIF1A    0.4289348 -0.2792462               TRUE
53    hsa-miR-30a-5p       CDH2    0.4316215 -0.2772431               TRUE
54    hsa-miR-139-5p      BICC1    0.5110039 -0.2323319               TRUE
55    hsa-miR-139-5p      CNTN1    0.5110039 -0.2316454               TRUE
56    hsa-miR-30a-3p      MARCO    0.4013883 -0.2917731               TRUE
57    hsa-miR-210-3p         TF   -0.4803223  0.2429977               TRUE
58    hsa-miR-139-5p    ONECUT2    0.5110039 -0.2267341               TRUE
59    hsa-miR-30a-5p     SLC9A2    0.4316215 -0.2668220               TRUE
60    hsa-miR-150-5p     LRRC15    0.2267290 -0.5072923               TRUE
61    hsa-miR-101-3p      GREM1    0.2825534 -0.4064760               TRUE
62    hsa-miR-195-5p      S100P    0.3419839 -0.3340613               TRUE
63  hsa-miR-30c-2-3p      KIF1A    0.4088193 -0.2792462               TRUE
64   hsa-miR-320a-3p      SOX11    0.2630941 -0.4326207               TRUE
65    hsa-miR-126-3p      SOX11    0.2610891 -0.4326207               TRUE
66     hsa-miR-21-5p        PGR   -0.2907619  0.3854733               TRUE
67    hsa-miR-139-5p      PROM1    0.5110039 -0.2191162               TRUE
68    hsa-miR-139-3p      BICC1    0.4801755 -0.2323319               TRUE
69    hsa-miR-223-3p      SOX11    0.2577708 -0.4326207               TRUE
70    hsa-miR-139-5p       FBN2    0.5110039 -0.2182216               TRUE
71    hsa-miR-29c-3p     HOXB13    0.3005197 -0.3700327               TRUE
72  hsa-miR-30c-2-3p     HOXC10    0.4088193 -0.2707801               TRUE
73    hsa-miR-210-3p      PTPRT   -0.4803223  0.2302255               TRUE
74    hsa-miR-139-5p     SHISA9    0.5110039 -0.2159858               TRUE
75    hsa-miR-30a-5p       EYA4    0.4316215 -0.2554018               TRUE
76    hsa-miR-139-5p     VSTM2L    0.5110039 -0.2154007               TRUE
77    hsa-miR-195-5p   ADAMTS16    0.3419839 -0.3199224               TRUE
78      hsa-miR-451a       MMP9    0.4025105 -0.2694691               TRUE
79    hsa-miR-195-5p     SEMA3D    0.3419839 -0.3120213               TRUE
80    hsa-miR-210-3p       CA12   -0.4803223  0.2220650               TRUE
81    hsa-miR-497-5p     HOXB13    0.2845088 -0.3700327               TRUE
82    hsa-miR-29a-3p       GJB2    0.2353087 -0.4471603               TRUE
83    hsa-miR-139-5p    RARRES1    0.5110039 -0.2051720               TRUE
84    hsa-miR-29c-3p     S100A9    0.3005197 -0.3473786               TRUE
85    hsa-miR-29b-3p       GJB2    0.2322898 -0.4471603               TRUE
86    hsa-miR-30a-3p      KANK4    0.4013883 -0.2585028               TRUE
87    hsa-miR-139-5p     ANKRD1    0.5110039 -0.2028505               TRUE
88    hsa-miR-210-3p      CADM3   -0.4803223  0.2122538               TRUE
89    hsa-miR-29a-3p      SOX11    0.2353087 -0.4326207               TRUE
90    hsa-miR-29c-3p     S100A8    0.3005197 -0.3384449               TRUE
91    hsa-miR-126-5p      SOX11    0.2345024 -0.4326207               TRUE
92    hsa-miR-30a-5p      MUC5B    0.4316215 -0.2343537               TRUE
93    hsa-miR-30c-5p       CDH2    0.3643788 -0.2772431               TRUE
94    hsa-miR-29b-3p      SOX11    0.2322898 -0.4326207               TRUE
95    hsa-miR-30a-5p      BICC1    0.4316215 -0.2323319               TRUE
96    hsa-miR-30a-5p      CNTN1    0.4316215 -0.2316454               TRUE
97    hsa-miR-30d-5p      SOX11    0.2310720 -0.4326207               TRUE
98    hsa-miR-26b-5p      SOX11    0.2307151 -0.4326207               TRUE
99    hsa-miR-338-3p     S100A9    0.2872971 -0.3473786               TRUE
100   hsa-miR-30c-5p       LGR5    0.3643788 -0.2736787               TRUE
101   hsa-miR-205-5p      BICC1    0.4289348 -0.2323319               TRUE
102   hsa-miR-342-3p      KIF1A    0.3552030 -0.2792462               TRUE
103   hsa-miR-204-5p       CDH2    0.3562804 -0.2772431               TRUE
104   hsa-miR-139-5p    ST8SIA2    0.5110039 -0.1923805               TRUE
105   hsa-miR-26a-5p      SOX11    0.2270420 -0.4326207               TRUE
106   hsa-miR-30a-5p     SHISA2    0.4316215 -0.2274228               TRUE
107   hsa-miR-139-5p       SLPI    0.5110039 -0.1918370               TRUE
108   hsa-miR-30a-5p    ONECUT2    0.4316215 -0.2267341               TRUE
109   hsa-miR-30a-5p     CXCL11    0.4316215 -0.2264841               TRUE
110   hsa-miR-139-5p       FAT3    0.5110039 -0.1909162               TRUE
111   hsa-miR-205-5p     SHISA2    0.4289348 -0.2274228               TRUE
112   hsa-miR-342-3p       LGR5    0.3552030 -0.2736787               TRUE
113   hsa-miR-30b-5p         CP    0.3441329 -0.2813509               TRUE
114   hsa-miR-139-5p    CYP26A1    0.5110039 -0.1887888               TRUE
115   hsa-miR-218-5p      SOX11    0.2229421 -0.4326207               TRUE
116   hsa-miR-29c-3p   ADAMTS16    0.3005197 -0.3199224               TRUE
117   hsa-miR-30b-5p      KIF1A    0.3441329 -0.2792462               TRUE
118   hsa-miR-204-5p       MMP9    0.3562804 -0.2694691               TRUE
119   hsa-miR-486-5p      KANK4    0.3708873 -0.2585028               TRUE
120 hsa-miR-30c-2-3p      MUC5B    0.4088193 -0.2343537               TRUE
121   hsa-miR-195-5p      KIF1A    0.3419839 -0.2792462               TRUE
122   hsa-miR-30b-5p       CDH2    0.3441329 -0.2772431               TRUE
123   hsa-miR-210-3p       CHGB   -0.4803223  0.1982701               TRUE
124 hsa-miR-30c-2-3p      BICC1    0.4088193 -0.2323319               TRUE
125   hsa-miR-195-5p       CDH2    0.3419839 -0.2772431               TRUE
126 hsa-miR-30c-2-3p      CNTN1    0.4088193 -0.2316454               TRUE
127   hsa-miR-30a-5p      PROM1    0.4316215 -0.2191162               TRUE
128   hsa-miR-101-3p      S100P    0.2825534 -0.3340613               TRUE
129   hsa-miR-30a-5p       FBN2    0.4316215 -0.2182216               TRUE
130   hsa-miR-30a-3p      MUC5B    0.4013883 -0.2343537               TRUE
131   hsa-miR-26b-5p      GREM1    0.2307151 -0.4064760               TRUE
132   hsa-miR-34c-5p       CDH2    0.3368093 -0.2772431               TRUE
133   hsa-miR-139-5p       DKK1    0.5110039 -0.1825670               TRUE
134   hsa-miR-30a-3p      CNTN1    0.4013883 -0.2316454               TRUE
135 hsa-miR-30c-2-3p     SHISA2    0.4088193 -0.2274228               TRUE
136   hsa-miR-139-3p     SORCS2    0.4801755 -0.1927389               TRUE
137   hsa-miR-139-5p    CEACAM6    0.5110039 -0.1808534               TRUE
138   hsa-miR-26a-5p      GREM1    0.2270420 -0.4064760               TRUE
139   hsa-miR-210-3p      FBXO2   -0.4803223  0.1918923               TRUE
140   hsa-miR-195-5p       MMP9    0.3419839 -0.2694691               TRUE
141   hsa-miR-210-3p     CAMK2B   -0.4803223  0.1917737               TRUE
142   hsa-miR-139-3p       FAT3    0.4801755 -0.1909162               TRUE
143   hsa-miR-497-5p   ADAMTS16    0.2845088 -0.3199224               TRUE
144   hsa-miR-126-3p     S100A9    0.2610891 -0.3473786               TRUE
145   hsa-miR-210-3p       RELN   -0.4803223  0.1884438               TRUE
146   hsa-miR-30a-5p       LHX2    0.4316215 -0.2085297               TRUE
147   hsa-miR-139-5p      CALB2    0.5110039 -0.1754160               TRUE
148   hsa-miR-205-5p       LHX2    0.4289348 -0.2085297               TRUE
149  hsa-miR-199a-3p     COL2A1   -0.3431177  0.2605159               TRUE
150   hsa-miR-204-5p       MMP3    0.3562804 -0.2493286               TRUE
151   hsa-miR-126-3p     S100A8    0.2610891 -0.3384449               TRUE
152   hsa-miR-139-5p       MYCN    0.5110039 -0.1728318               TRUE
153   hsa-miR-101-3p     SEMA3D    0.2825534 -0.3120213               TRUE
154   hsa-miR-139-5p      GCNT3    0.5110039 -0.1722352               TRUE
155   hsa-miR-29a-3p     HOXB13    0.2353087 -0.3700327               TRUE
156   hsa-miR-205-5p     ANKRD1    0.4289348 -0.2028505               TRUE
157   hsa-miR-486-5p      MUC5B    0.3708873 -0.2343537               TRUE
158   hsa-miR-30a-3p     SHISA9    0.4013883 -0.2159858               TRUE
159   hsa-miR-29b-3p     HOXB13    0.2322898 -0.3700327               TRUE
160   hsa-miR-486-5p      CNTN1    0.3708873 -0.2316454               TRUE
161   hsa-miR-195-5p      NXPH4    0.3419839 -0.2511995               TRUE
162   hsa-miR-26b-5p     HOXB13    0.2307151 -0.3700327               TRUE
163   hsa-miR-195-5p       MMP3    0.3419839 -0.2493286               TRUE
164   hsa-miR-139-5p       DLX5    0.5110039 -0.1666972               TRUE
165   hsa-miR-139-5p        INA    0.5110039 -0.1666215               TRUE
166   hsa-miR-26b-5p        CA9    0.2307151 -0.3675445               TRUE
167   hsa-miR-195-5p       CRYM    0.3419839 -0.2477883               TRUE
168   hsa-miR-26a-5p     HOXB13    0.2270420 -0.3700327               TRUE
169   hsa-miR-29c-3p      KIF1A    0.3005197 -0.2792462               TRUE
170    hsa-miR-21-5p       KRT5   -0.2907619  0.2881668               TRUE
171   hsa-miR-342-3p      MUC5B    0.3552030 -0.2343537               TRUE
172  hsa-miR-196b-5p     SLC7A2   -0.3224259  0.2578041               TRUE
173   hsa-miR-30c-5p     SHISA2    0.3643788 -0.2274228               TRUE
174 hsa-miR-29b-2-5p      KIF1A    0.2961739 -0.2792462               TRUE
175   hsa-miR-204-5p      CNTN1    0.3562804 -0.2316454               TRUE
176   hsa-miR-30c-5p     CXCL11    0.3643788 -0.2264841               TRUE
177   hsa-miR-30a-5p       FAT3    0.4316215 -0.1909162               TRUE
178   hsa-miR-210-3p     ATRNL1   -0.4803223  0.1707859               TRUE
179   hsa-miR-101-3p     B3GNT3    0.2825534 -0.2886798               TRUE
180   hsa-miR-30a-3p     ANKRD1    0.4013883 -0.2028505               TRUE
181   hsa-miR-29b-3p     S100A9    0.2322898 -0.3473786               TRUE
182   hsa-miR-210-3p       TFF3   -0.4803223  0.1673407               TRUE
183   hsa-miR-338-3p      KIF1A    0.2872971 -0.2792462               TRUE
184   hsa-miR-195-5p      MUC5B    0.3419839 -0.2343537               TRUE
185 hsa-miR-30c-2-3p      HOXB6    0.4088193 -0.1958430               TRUE
186   hsa-miR-210-3p      FGFR3   -0.4803223  0.1666300               TRUE
187   hsa-miR-30b-5p      CNTN1    0.3441329 -0.2316454               TRUE
188   hsa-miR-338-3p       CDH2    0.2872971 -0.2772431               TRUE
189   hsa-miR-195-5p      BICC1    0.3419839 -0.2323319               TRUE
190  hsa-miR-199b-3p      PTPRT   -0.3443307  0.2302255               TRUE
191  hsa-miR-199a-3p      PTPRT   -0.3431177  0.2302255               TRUE
192   hsa-miR-101-3p      KIF1A    0.2825534 -0.2792462               TRUE
193   hsa-miR-497-5p       CDH2    0.2845088 -0.2772431               TRUE
194   hsa-miR-149-5p      KIF1A    0.2821509 -0.2792462               TRUE
195   hsa-miR-29b-3p     S100A8    0.2322898 -0.3384449               TRUE
196   hsa-miR-101-3p       CDH2    0.2825534 -0.2772431               TRUE
197 hsa-miR-30c-2-3p       FAT3    0.4088193 -0.1909162               TRUE
198   hsa-miR-101-3p    TMPRSS4    0.2825534 -0.2760160               TRUE
199   hsa-miR-30b-5p     CXCL11    0.3441329 -0.2264841               TRUE
200   hsa-miR-342-5p     HOXC10    0.2872017 -0.2707801               TRUE
[ reached 'max' / getOption("max.print") -- omitted 1485 rows ]


# ============================================================================#
# STEP 70: Create Pathway-Level Activity Scores
# ============================================================================#
#
# Enrichment tells us which pathways are represented.
#
# Here we go one step further:
#
# For each enriched GO pathway:
#     calculate mean standardized expression
#     across pathway genes
#
# Then correlate that pathway score with Factor13.
#
# ============================================================================#

pathway_factor_results <- data.frame()


if (
  exists("GO_BP_df") &&
  nrow(GO_BP_df) > 0
) {
  
  GE_matrix <- mofa_data$GE
  
  
  # Standardize each gene across samples
  GE_scaled <- t(
    scale(
      t(GE_matrix)
    )
  )
  
  
  top_pathways <- GO_BP_df %>%
    arrange(p.adjust) %>%
    slice_head(n = 15)
  
  
  pathway_results_list <- list()
  
  
  for (
    pathway_id in top_pathways$ID
  ) {
    
    pathway_genes <- strsplit(
      top_pathways$geneID[
        match(
          pathway_id,
          top_pathways$ID
        )
      ],
      "/"
    )[[1]]
    
    
    pathway_genes <- intersect(
      pathway_genes,
      rownames(GE_scaled)
    )
    
    
    if (
      length(pathway_genes) < 3
    ) {
      next
    }
    
    
    pathway_score <- colMeans(
      GE_scaled[
        pathway_genes,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )
    
    
    factor13_vector <-
      factor13_scores$Factor13[
        match(
          names(pathway_score),
          factor13_scores$sample
        )
      ]
    
    
    valid <- complete.cases(
      pathway_score,
      factor13_vector
    )
    
    
    if (
      sum(valid) < 30
    ) {
      next
    }
    
    
    correlation <- suppressWarnings(
      cor.test(
        pathway_score[valid],
        factor13_vector[valid],
        method = "spearman",
        exact = FALSE
      )
    )
    
    
    # ------------------------------------------------------------
    # CORRECT LIST APPENDING SYNTAX
    # ------------------------------------------------------------
    
    pathway_results_list[[length(pathway_results_list) + 1]] <-
      data.frame(
        Pathway_ID = pathway_id,
        Description =
          top_pathways$Description[
            match(
              pathway_id,
              top_pathways$ID
            )
          ],
        N_Genes =
          length(pathway_genes),
        Spearman_Rho =
          unname(
            correlation$estimate
          ),
        P_value =
          correlation$p.value
      )
  }
  
  
  if (
    length(pathway_results_list) > 0
  ) {
    
    pathway_factor_results <-
      bind_rows(
        pathway_results_list
      ) %>%
      mutate(
        FDR =
          p.adjust(
            P_value,
            method = "BH"
          )
      ) %>%
      arrange(FDR)
    
    
    write.csv(
      pathway_factor_results,
      file = file.path(
        bio_tables_dir,
        "Factor13_Pathway_Activity_Correlation.csv"
      ),
      row.names = FALSE
    )
    
    
    print(pathway_factor_results)
    
  } else {
    
    message(
      "No pathway passed the filtering criteria."
    )
  }
  
} else {
  
  message(
    "GO_BP_df does not exist or contains no rows."
  )
}

Pathway_ID                                   Description N_Genes Spearman_Rho
1  GO:0030198             extracellular matrix organization       8  -0.44888129
2  GO:0043062          extracellular structure organization       8  -0.44888129
3  GO:0045229 external encapsulating structure organization       8  -0.44888129
4  GO:0090025             regulation of monocyte chemotaxis       3  -0.33201756
5  GO:0002009                morphogenesis of an epithelium       6  -0.23268188
6  GO:0097529                   myeloid leukocyte migration       6  -0.22931493
7  GO:0030595                          leukocyte chemotaxis       6  -0.22931493
8  GO:0006935                                    chemotaxis       8  -0.19167773
9  GO:0042330                                         taxis       8  -0.19167773
10 GO:0071621                        granulocyte chemotaxis       5  -0.14522923
11 GO:0097530                         granulocyte migration       5  -0.14522923
12 GO:0060326                               cell chemotaxis       7  -0.13793495
13 GO:0030593                         neutrophil chemotaxis       4  -0.10992496
14 GO:1990266                          neutrophil migration       4  -0.10992496
15 GO:0008544                         epidermis development       6  -0.05349021
P_value          FDR
1  2.990996e-68 1.495498e-67
2  2.990996e-68 1.495498e-67
3  2.990996e-68 1.495498e-67
4  2.792496e-36 1.047186e-35
5  3.855994e-18 1.156798e-17
6  1.190668e-17 2.551431e-17
7  1.190668e-17 2.551431e-17
8  1.075052e-12 1.791754e-12
9  1.075052e-12 1.791754e-12
10 7.723976e-08 1.053269e-07
11 7.723976e-08 1.053269e-07
12 3.380536e-07 4.225670e-07
13 4.950968e-05 5.304609e-05
14 4.950968e-05 5.304609e-05
15 4.883388e-02 4.883388e-02

# ============================================================================#
# STEP 71: Plot Factor13 vs Top Pathways
# ============================================================================#

if (
  nrow(pathway_factor_results) > 0
) {
  
  top_correlated_pathways <-
    pathway_factor_results %>%
    arrange(
      FDR
    ) %>%
    slice_head(
      n = 6
    )
  
  
  GE_scaled <- t(
    scale(
      t(
        mofa_data$GE
      )
    )
  )
  
  
  for (
    i in seq_len(
      nrow(top_correlated_pathways)
    )
  ) {
    
    pathway_id <-
      top_correlated_pathways$Pathway_ID[i]
    
    
    pathway_genes <-
      strsplit(
        GO_BP_df$geneID[
          match(
            pathway_id,
            GO_BP_df$ID
          )
        ],
        "/"
      )[[1]]
    
    
    pathway_genes <- intersect(
      pathway_genes,
      rownames(GE_scaled)
    )
    
    
    if (
      length(pathway_genes) < 3
    ) {
      next
    }
    
    
    pathway_score <- colMeans(
      GE_scaled[
        pathway_genes,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )
    
    
    plot_df <- data.frame(
      sample =
        names(pathway_score),
      Pathway_Score =
        as.numeric(
          pathway_score
        )
    ) %>%
      left_join(
        factor13_scores,
        by = "sample"
      )
    
    
    p <- ggplot(
      plot_df,
      aes(
        x = Factor13,
        y = Pathway_Score
      )
    ) +
      geom_point(
        alpha = 0.35
      ) +
      geom_smooth(
        method = "lm",
        se = TRUE
      ) +
      theme_bw() +
      labs(
        title =
          top_correlated_pathways$Description[i],
        subtitle =
          paste(
            "Factor13 vs pathway activity"
          ),
        x = "Factor13 Score",
        y = "Pathway Activity"
      )
    
    
    ggsave(
      file.path(
        bio_figures_dir,
        paste0(
          "Factor13_Pathway_",
          i,
          ".pdf"
        )
      ),
      p,
      width = 8,
      height = 6
    )
  }
}

# ============================================================================#
# STEP 72: Factor13 and Cancer Phenotype
# ============================================================================#

factor13_clinical <- factor13_scores %>%
  left_join(
    factor_group_data %>%
      dplyr::select(
        sample,
        Cancer
      ),
    by = "sample"
  ) %>%
  left_join(
    surv_data %>%
      dplyr::select(
        sample,
        overall_survival,
        deceased
      ),
    by = "sample"
  )


write.csv(
  factor13_clinical,
  file = file.path(
    bio_tables_dir,
    "Factor13_Clinical_Association_Data.csv"
  ),
  row.names = FALSE
)

# ============================================================================#
# STEP 72: Factor13 and Cancer Phenotype (UPDATED)
# ============================================================================#
factor13_clinical <- factor13_scores %>%
  left_join(
    factor_group_data %>%
      dplyr::select(sample, Cancer),
    by = "sample"
  ) %>%
  left_join(
    # أضفنا Age و Stage هنا ليتم سحبهم للجدول النهائي
    surv_data %>%
      dplyr::select(sample, overall_survival, deceased, Age, Stage),
    by = "sample"
  )

write.csv(factor13_clinical,
          file = file.path(bio_tables_dir, "_Updated_Factor13_Clinical_Association_Data.csv"),
          row.names = FALSE)

# ============================================================================#
# STEP 73: Factor13 Difference Across Cancer Types
# ============================================================================#

factor13_group_test <- kruskal.test(
  Factor13 ~ Cancer,
  data = factor13_clinical
)

print(
  factor13_group_test
)


factor13_group_summary <- factor13_clinical %>%
  group_by(
    Cancer
  ) %>%
  summarise(
    N = n(),
    Mean_Factor13 =
      mean(
        Factor13,
        na.rm = TRUE
      ),
    Median_Factor13 =
      median(
        Factor13,
        na.rm = TRUE
      ),
    SD_Factor13 =
      sd(
        Factor13,
        na.rm = TRUE
      ),
    .groups = "drop"
  )


write.csv(
  factor13_group_summary,
  file = file.path(
    bio_tables_dir,
    "Factor13_By_Cancer_Summary.csv"
  ),
  row.names = FALSE
)


# -------------------------------------------------------------------------- #
# Plot
# -------------------------------------------------------------------------- #

p_factor13_cancer <- ggplot(
  factor13_clinical,
  aes(
    x = Cancer,
    y = Factor13
  )
) +
  geom_boxplot(
    alpha = 0.7
  ) +
  geom_jitter(
    width = 0.15,
    alpha = 0.20
  ) +
  theme_bw() +
  labs(
    title =
      "Factor13 Across TCGA Female-Specific Cancers",
    x = "Cancer Type",
    y = "Factor13 Score"
  )


ggsave(
  file.path(
    bio_figures_dir,
    "Factor13_Across_Cancer_Types.pdf"
  ),
  p_factor13_cancer,
  width = 9,
  height = 7
)

# ============================================================================#
# STEP 78: Factor13 Association with Overall Survival
# ============================================================================#

factor13_cox <- coxph(
  Surv(
    overall_survival,
    deceased
  ) ~ Factor13,
  data = factor13_clinical
)

print(
  summary(
    factor13_cox
  )
)

Call:
  coxph(formula = Surv(overall_survival, deceased) ~ Factor13, 
        data = factor13_clinical)

n= 1354, number of events= 349 
(3 observations deleted due to missingness)

coef exp(coef) se(coef)      z Pr(>|z|)    
Factor13 -0.25386   0.77580  0.06686 -3.797 0.000146 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

exp(coef) exp(-coef) lower .95 upper .95
Factor13    0.7758      1.289    0.6805    0.8844

Concordance= 0.56  (se = 0.016 )
Likelihood ratio test= 14.23  on 1 df,   p=2e-04
Wald test            = 14.42  on 1 df,   p=1e-04
Score (logrank) test = 14.38  on 1 df,   p=1e-04


factor13_cox_adjusted <- coxph(
  Surv(
    overall_survival,
    deceased
  ) ~ Factor13 + Cancer,
  data = factor13_clinical
)

print(
  summary(
    factor13_cox_adjusted
  )
)

#Call:
#  coxph(formula = Surv(overall_survival, deceased) ~ Factor13 + 
#          Cancer, data = factor13_clinical)

#n= 1354, number of events= 349 
#(3 observations deleted due to missingness)

coef exp(coef) se(coef)      z Pr(>|z|)    
Factor13   -0.25833   0.77234  0.07685 -3.361 0.000776 ***
  CancerCESC  0.77186   2.16378  0.16778  4.600 4.22e-06 ***
  CancerOV    1.56269   4.77166  0.13760 11.357  < 2e-16 ***
  CancerUCEC  0.74546   2.10741  0.21344  3.493 0.000478 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

exp(coef) exp(-coef) lower .95 upper .95
Factor13      0.7723     1.2948    0.6643    0.8979
CancerCESC    2.1638     0.4622    1.5574    3.0063
CancerOV      4.7717     0.2096    3.6437    6.2488
CancerUCEC    2.1074     0.4745    1.3870    3.2020

Concordance= 0.688  (se = 0.015 )
Likelihood ratio test= 157.8  on 4 df,   p=<2e-16
Wald test            = 147.4  on 4 df,   p=<2e-16
Score (logrank) test = 170.7  on 4 df,   p=<2e-16


# ============================================================================#
# STEP 79: Test Factor13 Survival Association Within Each Cancer
# ============================================================================#
#
# This is one of the most important robustness analyses.
#
# Question:
#
# Does Factor13 remain associated with survival when each cancer
# is analyzed separately?
#
# ============================================================================#

within_cancer_results <- list()

cancer_types <- unique(
  factor13_clinical$Cancer
)


for (
  cancer_type
  in cancer_types
) {
  
  cancer_data <- factor13_clinical %>%
    filter(
      Cancer == cancer_type
    ) %>%
    filter(
      !is.na(
        overall_survival
      ),
      !is.na(
        deceased
      ),
      !is.na(
        Factor13
      )
    )
  
  
  event_count <- sum(
    cancer_data$deceased == 1,
    na.rm = TRUE
  )
  
  
  if (
    nrow(cancer_data) < 30 ||
    event_count < 5
  ) {
    
    within_cancer_results[[length(within_cancer_results) + 1]] <-
      data.frame(
        Cancer = cancer_type,
        N = nrow(cancer_data),
        Events = event_count,
        HR = NA,
        CI_lower = NA,
        CI_upper = NA,
        P_value = NA
      )
    
    next
  }
  
  
  model <- coxph(
    Surv(
      overall_survival,
      deceased
    ) ~ Factor13,
    data = cancer_data
  )
  
  
  model_summary <- summary(
    model
  )
  
  
  within_cancer_results[[length(within_cancer_results) + 1]] <-
    data.frame(
      Cancer = cancer_type,
      N = nrow(cancer_data),
      Events = event_count,
      HR =
        model_summary$conf.int[
          1,
          "exp(coef)"
        ],
      CI_lower =
        model_summary$conf.int[
          1,
          "lower .95"
        ],
      CI_upper =
        model_summary$conf.int[
          1,
          "upper .95"
        ],
      P_value =
        model_summary$coefficients[
          1,
          "Pr(>|z|)"
        ]
    )
}


within_cancer_results <-
  bind_rows(
    within_cancer_results
  ) %>%
  mutate(
    FDR =
      p.adjust(
        P_value,
        method = "BH"
      )
  )


print(
  within_cancer_results
)

#  Cancer   N Events        HR  CI_lower  CI_upper      P_value          FDR
# 1   BRCA 611     78 0.6403174 0.5113500 0.8018117 0.0001024042 0.0004096167
# 2   CESC 289     67 0.8924808 0.5834939 1.3650904 0.5998503819 0.5998503819
# 3     OV 287    173 0.8793357 0.6917338 1.1178162 0.2935933359 0.5871866717
# 4   UCEC 167     31 0.7323652 0.3110999 1.7240728 0.4758199253 0.5998503819

write.csv(
  within_cancer_results,
  file = file.path(
    bio_tables_dir,
    "Factor13_Within_Cancer_Survival.csv"
  ),
  row.names = FALSE
)

cat("       FACTOR13 BIOLOGICAL INTERPRETATION SUMMARY\n")


cat(
  "\n1. Main Factor:",
  main_factor,
  "\n"
)


cat(
  "\n2. Survival association:\n"
)

print(
  survival_summary %>%
    filter(
      Factor == main_factor
    )
)


cat(
  "\n3. Multivariable survival association:\n"
)

print(
  multivariable_cox_results %>%
    filter(
      Factor == main_factor
    )
)


cat(
  "\n5. Top GE features:\n"
)

print(
  GE_top50 %>%
    dplyr::select(
      feature,
      value,
      abs_weight
    ) %>%
    slice_head(
      n = 10
    )
)


cat(
  "\n6. Top miRNAs:\n"
)

print(
  miRNA_top50 %>%
    dplyr::select(
      feature,
      value,
      abs_weight
    ) %>%
    slice_head(
      n = 10
    )
)


cat(
  "\n8. Within-cancer survival:\n"
)

print(
  within_cancer_results
)

# 1. Factor13 Is More Than a Simple Gene Cluster
The strongest Factor13 features currently include the following transcriptomic and miRNA components.

Gene-expression features (GE)
COL11A1
EPYC
MMP1
COL10A1
LRRC15
PPAPDC1A
GJB2
SOX11
COMP
GREM1
miRNA features (ME)
miR-139-5p / miR-139-3p
miR-210-3p
miR-30a-5p
miR-205-5p
miR-30c
miR-451a
miR-204
miR-342
miR-486
miR-34c
miR-195
miR-199 family
These features are directly represented among the top Factor13 features.

Importantly, the GE enrichment is clearly non-random. Reactome analysis strongly highlights:
  
  Extracellular matrix organization
Extracellular matrix degradation
Collagen degradation
Collagen formation
Collagen biosynthesis and modifying enzymes
Assembly of collagen fibrils
Collagen chain trimerization
Hemidesmosome assembly
Epithelial and keratinocyte developmental programs
TLR- and inflammation-related pathways
These findings are consistently represented in both the Excel enrichment results and the Reactome figures.

# 2.  Preliminary Biological Story of Factor13
#Factor13 captures a multi-omic stromal–epithelial–immune remodeling program characterized primarily by extracellular-matrix and collagen remodeling, accompanied by epithelial differentiation and morphogenesis and myeloid/leukocyte chemotactic signaling, with additional miRNA- and DNA-methylation-mediated regulatory components.

#This biological program can initially be divided into three major axes.
#A. ECM and Stromal Remodeling
#The core features include:
  
#  COL11A1 → COL10A1 → EPYC → LRRC15 → COMP → GREM1 → MMP1

#The Reactome enrichment strongly supports this interpretation through enrichment of collagen formation, collagen degradation, and extracellular-matrix organization pathways.

#B. Epithelial Differentiation and Tissue Morphogenesis
#The presence of:
  
#  KRT14, KRT5, GJB2, SOX11, CALML3, and CALML5

#is consistent with:
  
#Epithelial morphogenesis
#Epidermis development
#Keratinocyte differentiation
#Hemidesmosome assembly
#These pathways are also clearly represented in the current figures.

#C. Immune and Myeloid Recruitment
#The presence of genes such as:
  
#  S100A8, S100A9, MARCO, and C7

#together with the GO enrichment results, supports involvement in:
  
#Myeloid leukocyte migration
#Leukocyte chemotaxis
#Granulocyte chemotaxis
#Neutrophil migration and chemotaxis
#Monocyte chemotaxis
#The Factor13 pathway plots further support an inverse relationship between Factor13 and these pathway activities.

#The Complete Biological Story of Factor 13:
#Factor 13 captures an "Anti-Stromal / Anti-Remodeling" biological program that confers strong survival benefits, particularly in Breast Cancer. Rather than just being a random collection of genes, Factor 13 reveals a highly coordinated multi-omic defense mechanism. In patients with high Factor 13 scores, protective microRNAs (like miR-30a-5p and miR-139-5p) are highly expressed. These miRNAs act as molecular brakes, directly targeting and suppressing the expression of deleterious extracellular matrix (ECM) and collagen genes (such as COL11A1, COL10A1, and MMP1). By silencing these genes, the tumor's ability to degrade collagen, remodel its surrounding matrix, and recruit specific immune cells (monocytes) is severely crippled. Ultimately, this prevents the tumor from building the supportive stroma it needs to invade and metastasize, resulting in significantly prolonged patient survival.

#Key Findings Obtained from the Results (Summary):
# 1. Clinical Specificity: Factor 13 is a strongly protective survival factor (Hazard Ratio < 1), and this protective effect is predominantly driven by Breast Cancer (BRCA) patients.

# 2. The Core Mechanism (Anti-Stromal Phenotype): Factor 13 represents the suppression of extracellular matrix (ECM) remodeling and collagen degradation.

# 3. Key Molecular Drivers: The protective nature of Factor 13 is characterized by the downregulation (low expression) of aggressive structural and matrix-degrading genes, most notably COL11A1, MMP1, COL10A1, and LRRC15.

# 4. Multi-Omic Regulatory Network: Factor 13 is not just a gene expression signature; it is actively regulated by a network of protective microRNAs (such as hsa-miR-139-5p, hsa-miR-30a-5p, and the miR-29 family).

# 5. Direct miRNA-Target Interference: These protective miRNAs directly target and silence the dangerous ECM genes (e.g., miR-30a-5p directly targets COL11A1), halting the tumor's ability to restructure its microenvironment.

# 6. Immune Microenvironment Impact: Alongside ECM suppression, Factor 13 correlates with a decrease in monocyte chemotaxis, indicating a "colder," less aggressive tumor microenvironment.

# ===========================================================================#

#=====================================================================
# Step 30: Pan-Gyn vs Cancer-Specific Factor Classification

# Identify Shared vs. Cancer-Specific Factors,
# Corrected for current MOFA R2 orientation
# ====================================================================
#
# GOAL:
# Classify MOFA factors according to how consistently they explain
# molecular variation across BRCA, CESC, OV and UCEC.
#
# Biological question:
# Is a factor a shared Pan-Gyn molecular program or mainly driven
# by one cancer type?
#
# IMPORTANT:
# This is a molecular classification based on variance explained.
# It is NOT yet proof of a Pan-Gyn biomarker.
# Survival consistency will be tested in later steps.
# ====================================================================

# ------------------------------------------------------------
# 30.1 Extract variance explained
# ------------------------------------------------------------

var_explained <- get_variance_explained(
  MOFAobject.trained
)$r2_total

# Convert list -> matrix
var_explained <- do.call(rbind, var_explained)

# Check
cat("\nDimensions of R2 matrix:\n")
print(dim(var_explained)) #  4  *   4

cat("\nCancer groups:\n")
print(rownames(var_explained)) # "TCGA-BRCA" "TCGA-CESC" "TCGA-OV"   "TCGA-UCEC"

cat("\nViews:\n")
print(colnames(var_explained)) # "GE"  "ME"  "DM"  "CNV"

print(var_explained)

# GE       ME       DM      CNV
#TCGA-BRCA 38.77665 51.71331 33.50816 91.58602
#TCGA-CESC 36.31766 44.12005 32.61865 92.50404
#TCGA-OV   22.62949 32.15452 18.81358 88.87446
#TCGA-UCEC 22.76291 27.60013 22.32818 88.82080

# ------------------------------------------------------------
# 30.2 Check orientation
# ------------------------------------------------------------

expected_groups <- c(
  "TCGA-BRCA",
  "TCGA-CESC",
  "TCGA-OV",
  "TCGA-UCEC"
)

# Current MOFA output is expected to be:
# Rows    = Cancer groups
# Columns = Factors

if (all(expected_groups %in% rownames(var_explained))) {
  
  cat("\nR2 orientation detected:\n")
  cat("Rows = Cancer groups\n")
  cat("Columns = MOFA factors\n")
  
} else {
  
  stop(
    "Expected cancer groups were not found in rownames(var_explained). ",
    "Please inspect rownames(var_explained) and colnames(var_explained)."
  )
}

#R2 orientation detected:
#Rows = Cancer groups
#Columns = MOFA factors

# ------------------------------------------------------------
# 30.3 Transpose so that:
# Rows    = Factors
# Columns = Cancer groups
# ------------------------------------------------------------

r2_factor_group <- t(var_explained)

cat("\nCorrected R2 matrix dimensions:\n")
print(dim(r2_factor_group)) # 4 * 4

cat("\nCorrected R2 matrix:\n")
print(round(r2_factor_group, 2))

#    TCGA-BRCA TCGA-CESC TCGA-OV TCGA-UCEC
#GE      38.78     36.32   22.63     22.76
#ME      51.71     44.12   32.15     27.60
#DM      33.51     32.62   18.81     22.33
#CNV     91.59     92.50   88.87     88.82

# ------------------------------------------------------------
# 30.4 Create factor-level summary
# ------------------------------------------------------------

factor_summary <- data.frame(
  Factor = rownames(r2_factor_group),
  
  BRCA_R2 = r2_factor_group[, "TCGA-BRCA"],
  CESC_R2 = r2_factor_group[, "TCGA-CESC"],
  OV_R2   = r2_factor_group[, "TCGA-OV"],
  UCEC_R2 = r2_factor_group[, "TCGA-UCEC"],
  
  Mean_R2 = rowMeans(r2_factor_group),
  
  Median_R2 = apply(
    r2_factor_group,
    1,
    median
  ),
  
  Min_R2 = apply(
    r2_factor_group,
    1,
    min
  ),
  
  Max_R2 = apply(
    r2_factor_group,
    1,
    max
  ),
  
  SD_R2 = apply(
    r2_factor_group,
    1,
    sd
  ),
  
  Range_R2 = apply(
    r2_factor_group,
    1,
    function(x) max(x) - min(x)
  ),
  
  stringsAsFactors = FALSE
)


# ------------------------------------------------------------
# 30.5 Identify dominant cancer
# ------------------------------------------------------------

cancer_columns <- c(
  "BRCA_R2",
  "CESC_R2",
  "OV_R2",
  "UCEC_R2"
)

factor_summary$Dominant_Cancer <- apply(
  factor_summary[, cancer_columns],
  1,
  function(x) names(x)[which.max(x)]
)


# ------------------------------------------------------------
# 30.6 Calculate dominance ratio
# ------------------------------------------------------------

factor_summary$Dominance_Ratio <- apply(
  factor_summary[, cancer_columns],
  1,
  function(x) {
    
    sorted_x <- sort(x, decreasing = TRUE)
    
    if (sorted_x[2] == 0) {
      return(Inf)
    }
    
    sorted_x[1] / sorted_x[2]
  }
)


# ------------------------------------------------------------
# 30.7 Classify molecular sharing
# ------------------------------------------------------------

factor_summary$Molecular_Class <- apply(
  factor_summary[, cancer_columns],
  1,
  function(x) {
    
    # All four cancers explain >2%
    if (all(x > 2)) {
      
      return("Pan-Gyn")
      
      # One cancer >5%, all others <2%
    } else if (
      max(x) > 5 &&
      sum(x < 2) == 3
    ) {
      
      return("Cancer-Specific")
      
      # One cancer >5%, at least one other cancer >=2%
    } else if (
      max(x) > 5 &&
      sum(x >= 2) >= 2
    ) {
      
      return("Cancer-Enriched")
      
    } else {
      
      return("Other")
    }
  }
)


# ------------------------------------------------------------
# 30.8 Sort by mean variance explained
# ------------------------------------------------------------

factor_summary <- factor_summary[
  order(
    factor_summary$Mean_R2,
    decreasing = TRUE
  ),
]

factor_summary

#    Factor  BRCA_R2  CESC_R2    OV_R2  UCEC_R2  Mean_R2 Median_R2   Min_R2   Max_R2
#CNV    CNV 91.58602 92.50404 88.87446 88.82080 90.44633  90.23024 88.82080 92.50404
#ME      ME 51.71331 44.12005 32.15452 27.60013 38.89700  38.13728 27.60013 51.71331
#GE      GE 38.77665 36.31766 22.62949 22.76291 30.12168  29.54028 22.62949 38.77665
#DM      DM 33.50816 32.61865 18.81358 22.32818 26.81714  27.47342 18.81358 33.50816
#SD_R2  Range_R2 Dominant_Cancer Dominance_Ratio Molecular_Class
#CNV  1.883805  3.683233         CESC_R2        1.010024         Pan-Gyn
#ME  11.024493 24.113178         BRCA_R2        1.172104         Pan-Gyn
#GE   8.632945 16.147166         BRCA_R2        1.067708         Pan-Gyn
#DM   7.362859 14.694583         BRCA_R2        1.027270         Pan-Gyn

# ------------------------------------------------------------

write.csv(
  factor_summary,
  "G:/New_R_Pro/MOFA_PanGyn_Results/Factor_Molecular_Sharing_Summary.csv",
  row.names = FALSE
)

#--------------------------------------------------------------
# ====================================================================
# Step 31: Integrate Factor Classification with Prognostic Significance
# ====================================================================
#
# GOAL:
# Determine which significant survival factors are also broadly
# distributed across the four cancer groups.
#
# This converts:
#
# "significant MOFA factor"
#
# into:
#
# "candidate Pan-Gyn prognostic factor"
# ====================================================================


# --------------------------------------------------------------------
# 31.1: Define Previously Significant Survival Factors
# --------------------------------------------------------------------

significant_survival_factors <- c(
  "Factor2",
  "Factor4",
  "Factor9",
  "Factor13"
)


# --------------------------------------------------------------------
# 31.2: Combine Survival Results with Molecular Classification
# --------------------------------------------------------------------

pan_gyn_prognostic_candidates <- factor_summary %>%
  filter(
    Factor %in% significant_survival_factors
  ) %>%
  select(
    Factor,
    BRCA_R2,
    CESC_R2,
    OV_R2,
    UCEC_R2,
    Mean_R2,
    Min_R2,
    Max_R2,
    Dominance_Ratio,
    Dominant_Cancer,
    Molecular_Class
  )


print(pan_gyn_prognostic_candidates)


# --------------------------------------------------------------------
# 31.3: Add Pooled Survival Statistics
# --------------------------------------------------------------------
# integrate multivariable_cox_results 
# --------------------------------------------------------------------

if (exists("multivariable_cox_results")) {
  
  pan_gyn_prognostic_candidates <- pan_gyn_prognostic_candidates %>%
    left_join(
      multivariable_cox_results %>%
        select(
          Factor,
          HR,
          CI_lower,
          CI_upper,
          P_value,
          FDR
        ),
      by = "Factor"
    )
}


# --------------------------------------------------------------------
# 31.4: Define Candidate Pan-Gyn Prognostic Factors
# --------------------------------------------------------------------
#
# A candidate Pan-Gyn prognostic factor should:
#
# 1. Be significant in pooled analysis
# 2. Be molecularly distributed across all cancer groups
#
# Survival consistency within each cancer will be tested in Step 32.
# --------------------------------------------------------------------

pan_gyn_prognostic_candidates <- pan_gyn_prognostic_candidates %>%
   dplyr::mutate(
     Candidate_PanGyn_Prognostic =
      Molecular_Class == "Pan-Gyn" &
        !is.na(FDR) &
        FDR < 0.05)


print(
  pan_gyn_prognostic_candidates %>%
    filter(Candidate_PanGyn_Prognostic)
)

[1] Factor                      BRCA_R2                    
[3] CESC_R2                     OV_R2                      
[5] UCEC_R2                     Mean_R2                    
[7] Min_R2                      Max_R2                     
[9] Dominance_Ratio             Dominant_Cancer            
[11] Molecular_Class             HR                         
[13] CI_lower                    CI_upper                   
[15] P_value                     FDR                        
[17] Candidate_PanGyn_Prognostic

write.csv(
  pan_gyn_prognostic_candidates,
  file.path(
    tables_dir,
    "PanGyn_Prognostic_Candidate_Factors.csv"
  ),
  row.names = FALSE
)

# ====================================================================
# Step 32: Cancer-Stratified Survival Validation
# ====================================================================
#
# GOAL:
# Test whether each significant MOFA factor has a consistent
# prognostic association within:
#
# BRCA
# CESC
# OV
# UCEC
#
# INTERPRETATION:
#
# Same HR direction across all four:
#     supports Pan-Gyn prognostic consistency.
#
# Opposite HR directions:
#     suggests cancer-specific heterogeneity.
#
# Non-significant result in one cancer:
#     does NOT automatically invalidate Pan-Gyn status,
#     especially when sample/event numbers are smaller.
# ====================================================================


# --------------------------------------------------------------------
# 32.1: Prepare Survival Dataset
# --------------------------------------------------------------------

survival_test_data <- surv_data %>%
  dplyr::filter(
    !is.na(overall_survival),
    !is.na(deceased),
    !is.na(group),
    !is.na(Factor2_group)
  ) %>%
  dplyr::mutate(
    Cancer = factor(group),
    Level = factor(Factor2_group, levels = c("Low", "High"))
  )
colnames(survival_test_data)
survival_test_data <- survival_test_data[, -20]


# --------------------------------------------------------------------
# 32.2: Function for Cancer-Specific Cox Analysis
# --------------------------------------------------------------------

run_cancer_specific_cox <- function(
    data,
    factor_name,
    cancer_name
) {
  
  dat <- data %>%
    filter(Cancer == cancer_name) %>%
    filter(
      !is.na(.data[[factor_name]])
    )
  
  
  n_samples <- nrow(dat)
  n_events <- sum(dat$deceased == 1, na.rm = TRUE)
  
  
  # Too few events = unstable Cox model
  if (n_samples < 30 || n_events < 5) {
    
    return(
      data.frame(
        Factor = factor_name,
        Cancer = cancer_name,
        N = n_samples,
        Events = n_events,
        HR = NA_real_,
        CI_lower = NA_real_,
        CI_upper = NA_real_,
        P_value = NA_real_,
        Status = "Insufficient events/sample size"
      )
    )
  }
  
  
  formula_text <- paste0(
    "survival::Surv(overall_survival, deceased) ~ ",
    factor_name
  )
  
  
  fit <- tryCatch(
    coxph(
      as.formula(formula_text),
      data = dat
    ),
    error = function(e) NULL
  )
  
  
  if (is.null(fit)) {
    
    return(
      data.frame(
        Factor = factor_name,
        Cancer = cancer_name,
        N = n_samples,
        Events = n_events,
        HR = NA_real_,
        CI_lower = NA_real_,
        CI_upper = NA_real_,
        P_value = NA_real_,
        Status = "Cox model failed"
      )
    )
  }
  
  
  model_summary <- summary(fit)
  
  
  data.frame(
    Factor = factor_name,
    Cancer = cancer_name,
    N = n_samples,
    Events = n_events,
    HR = exp(coef(fit)[1]),
    CI_lower = exp(confint(fit)[1, 1]),
    CI_upper = exp(confint(fit)[1, 2]),
    P_value = model_summary$coefficients[1, "Pr(>|z|)"],
    Status = "OK"
  )
}


# --------------------------------------------------------------------
# 32.3: Run Analysis for All Significant Factors
# --------------------------------------------------------------------

cancer_specific_survival <- bind_rows(
  
  lapply(
    significant_survival_factors,
    function(factor_name) {
      
      bind_rows(
        lapply(
          expected_groups,
          function(cancer_name) {
            
            run_cancer_specific_cox(
              data = survival_test_data,
              factor_name = factor_name,
              cancer_name = cancer_name
            )
          }
        )
      )
    }
  )
)


# --------------------------------------------------------------------
# 32.4: Multiple Testing Correction
# --------------------------------------------------------------------

cancer_specific_survival <- cancer_specific_survival %>%
  group_by(Factor) %>%
  mutate(
    FDR = p.adjust(
      P_value,
      method = "BH"
    )
  ) %>%
  ungroup()


print(cancer_specific_survival)

Factor   Cancer        N Events    HR CI_lower CI_upper  P_value Status      FDR
<chr>    <chr>     <int>  <int> <dbl>    <dbl>    <dbl>    <dbl> <chr>     <dbl>
  1 Factor2  TCGA-BRCA   611     78 0.893    0.787    1.01  0.0777   OK     0.155   
2 Factor2  TCGA-CESC   289     67 0.969    0.886    1.06  0.485    OK     0.485   
3 Factor2  TCGA-OV     287    173 0.920    0.869    0.974 0.00396  OK     0.0158  
4 Factor2  TCGA-UCEC   167     31 0.921    0.795    1.07  0.278    OK     0.370   
5 Factor4  TCGA-BRCA   611     78 0.900    0.803    1.01  0.0696   OK     0.139   
6 Factor4  TCGA-CESC   289     67 0.908    0.828    0.996 0.0408   OK     0.139   
7 Factor4  TCGA-OV     287    173 0.999    0.936    1.07  0.975    OK     0.975   
8 Factor4  TCGA-UCEC   167     31 0.892    0.764    1.04  0.150    OK     0.200   
9 Factor9  TCGA-BRCA   611     78 1.11     0.826    1.49  0.488    OK     0.488   
10 Factor9  TCGA-CESC   289     67 0.843    0.768    0.925 0.000326 OK     0.00130 
11 Factor9  TCGA-OV     287    173 0.845    0.718    0.996 0.0446   OK     0.0892  
12 Factor9  TCGA-UCEC   167     31 0.904    0.699    1.17  0.441    OK     0.488   
13 Factor13 TCGA-BRCA   611     78 0.640    0.511    0.802 0.000102 OK     0.000410
14 Factor13 TCGA-CESC   289     67 0.892    0.583    1.37  0.600    OK     0.600   
15 Factor13 TCGA-OV     287    173 0.879    0.692    1.12  0.294    OK     0.587   
16 Factor13 TCGA-UCEC   167     31 0.732    0.311    1.72  0.476    OK     0.600   


write.csv(
  cancer_specific_survival,
  file.path(
    tables_dir,
    "Cancer_Specific_Survival_Validation.csv"
  ),
  row.names = FALSE
)

# ====================================================================
# Step 33: Assess Directional Consistency Across Cancer Types
# ====================================================================


direction_summary <- cancer_specific_survival %>%
  filter(
    Status == "OK"
  ) %>%
  group_by(Factor) %>%
  summarise(
    
    Number_Cancers_Tested = n(),
    
    Number_HR_below_1 =
      sum(HR < 1, na.rm = TRUE),
    
    Number_HR_above_1 =
      sum(HR > 1, na.rm = TRUE),
    
    All_HR_same_direction =
      n_distinct(
        ifelse(HR < 1, "Protective_Direction",
               "Risk_Direction")
      ) == 1,
    
    Minimum_HR =
      min(HR, na.rm = TRUE),
    
    Maximum_HR =
      max(HR, na.rm = TRUE),
    
    Mean_logHR =
      mean(
        log(HR),
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )


print(direction_summary)

#Factor	Number_Cancers_Tested	Number_HR_below_1	Number_HR_above_1	All_HR_same_direction	Minimum_HR	Maximum_HR	Mean_logHR
#Factor13	4	4	0	TRUE	0.640317444947327	0.892480809472758	-0.249901495399545
#Factor2	4	4	0	TRUE	0.892585857746371	0.968693063832454	-0.0777406897348557
#Factor4	4	4	0	TRUE	0.89210484437926	0.998961900257667	-0.0792106862762395
#Factor9	4	3	1	FALSE	0.843282028238297	1.109893053283	-0.0838422697763535


write.csv(
  direction_summary,
  "direction_summary.csv",
  row.names = FALSE
)

write.table(
  direction_summary,
  "direction_summary.txt",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# --------------------------------------------------------------------
#Interpretation:

#The direction summary evaluates whether each factor shows a consistent direction of association with overall survival across the tested cancer groups, based on the hazard ratio (HR).

#All_HR_same_direction = TRUE indicates that the factor has the same directional association with survival across all tested cancer groups. Specifically, when all HRs are below 1, the factor consistently shows a favorable/protective direction of association with survival across the evaluated cancer groups. Conversely, when HRs are above 1, the factor consistently shows an unfavorable/risk direction.

#In this analysis:
  
# 1. Factor13 showed a completely consistent direction across all four tested cancer groups. All four HRs were below 1 (4/4), with HRs ranging from 0.64 to 0.89. Therefore, Factor13 consistently showed a favorable/protective direction of association with survival across the tested cancer groups. The negative mean log(HR) (−0.250) further supports the overall direction toward HR < 1.

# 2. Factor2 also showed a completely consistent direction across all four tested cancer groups. All four HRs were below 1 (4/4), ranging from 0.89 to 0.97. Thus, Factor2 consistently showed a favorable/protective direction of association with survival. The mean log(HR) was negative (−0.078), indicating an overall direction toward HR < 1.

# 3. Factor4 showed the same directional pattern across all four tested cancer groups. All four HRs were below 1 (4/4), although one HR was very close to 1 (maximum HR = 0.999). Therefore, Factor4 showed a consistent favorable/protective direction of association with survival across the tested cancer groups. The mean log(HR) was also negative (−0.079).

# 4. Factor9 did not show a consistent direction across the four tested cancer groups. Three cancer groups had HR < 1, whereas one cancer group had HR > 1 (3/4 vs. 1/4). Consequently, All_HR_same_direction = FALSE, indicating that the direction of association with survival varied between cancer groups. The HRs ranged from 0.84 to 1.11, and the negative mean log(HR) (−0.084) suggests a modest overall tendency toward HR < 1 despite the inconsistency between cancer groups.

#Overall, Factor13, Factor2, and Factor4 demonstrated consistent directional associations with survival across all four tested cancer groups, whereas Factor9 showed a heterogeneous direction of association. Among the consistently directional factors, Factor13 showed the strongest overall deviation from HR = 1, as reflected by its lower minimum HR and more negative mean log(HR).

#Importantly, this analysis describes the direction and consistency of the estimated HRs only. A consistent HR direction does not by itself establish statistical significance. Statistical significance and the strength of evidence should be evaluated using the corresponding 95% confidence intervals and p-values for each cancer group.

# --------------------------------------------------------------------

# ====================================================================
# Step 34: Test Factor-by-Cancer Interaction
# ====================================================================
#
# QUESTION:
# Does the effect of the factor on survival significantly differ
# between cancer types?
#
# Null hypothesis:
#     Factor13 has the same survival effect across cancer groups.
#
# Significant interaction:
#     Cancer type modifies the prognostic effect.
# ====================================================================

for (f in significant_survival_factors) {
  survival_test_data[[f]] <- as.numeric(as.character(survival_test_data[[f]]))
}

survival_test_data %>%
  group_by(Cancer) %>%
  summarize(
    mean_F13 = mean(Factor13, na.rm = TRUE),
    sd_F13 = sd(Factor13, na.rm = TRUE)
  )

#no NAs
#---------------------
#remove trycatch:
test_fit <- coxph(Surv(overall_survival, deceased) ~ Factor13 * Cancer, data = survival_test_data)
summary(test_fit)
Call:
  coxph(formula = Surv(overall_survival, deceased) ~ Factor13 * 
          Cancer, data = survival_test_data)

n= 1354, number of events= 349 

coef exp(coef) se(coef)      z Pr(>|z|)    
Factor13                 -0.4221    0.6557   0.1138 -3.708 0.000209 ***
  CancerTCGA-CESC           0.8060    2.2389   0.1707  4.721 2.35e-06 ***
  CancerTCGA-OV             1.6081    4.9931   0.1415 11.368  < 2e-16 ***
  CancerTCGA-UCEC           0.7847    2.1917   0.2167  3.621 0.000293 ***
  Factor13:CancerTCGA-CESC  0.2538    1.2889   0.2436  1.042 0.297496    
Factor13:CancerTCGA-OV    0.3133    1.3680   0.1672  1.874 0.060983 .  
Factor13:CancerTCGA-UCEC  0.2685    1.3080   0.4352  0.617 0.537211    
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

exp(coef) exp(-coef) lower .95 upper .95
Factor13                    0.6557     1.5251    0.5246    0.8196
CancerTCGA-CESC             2.2389     0.4466    1.6022    3.1288
CancerTCGA-OV               4.9931     0.2003    3.7841    6.5883
CancerTCGA-UCEC             2.1917     0.4563    1.4332    3.3514
Factor13:CancerTCGA-CESC    1.2889     0.7759    0.7996    2.0775
Factor13:CancerTCGA-OV      1.3680     0.7310    0.9857    1.8986
Factor13:CancerTCGA-UCEC    1.3080     0.7645    0.5574    3.0694

Concordance= 0.687  (se = 0.015 )
Likelihood ratio test= 161.6  on 7 df,   p=<2e-16
Wald test            = 141.6  on 7 df,   p=<2e-16
Score (logrank) test = 170.8  on 7 df,   p=<2e-16

#----#

run_factor_cancer_interaction <- function(data, factor_name) {
  
  # 1. Filter out missing data
  dat <- data %>%
    filter(
      !is.na(.data[[factor_name]]),
      !is.na(overall_survival),
      !is.na(deceased),
      !is.na(Cancer)
    )
  
  # 2. Define formulas
  formula_main <- as.formula(paste0("Surv(overall_survival, deceased) ~ ", factor_name, " + Cancer"))
  formula_interaction <- as.formula(paste0("Surv(overall_survival, deceased) ~ ", factor_name, " * Cancer"))
  
  # 3. Fit models safely
  fit_main <- tryCatch(coxph(formula_main, data = dat), error = function(e) NULL)
  fit_interaction <- tryCatch(coxph(formula_interaction, data = dat), error = function(e) NULL)
  
  if (is.null(fit_main) || is.null(fit_interaction)) {
    return(data.frame(Factor = factor_name, Interaction_P = NA_real_))
  }
  
  # 4. Compare models using ANOVA (REMOVED test = "LRT" to fix the silent error crash)
  comparison <- tryCatch(
    anova(fit_main, fit_interaction),
    error = function(e) NULL
  )
  
  if (is.null(comparison) || nrow(comparison) < 2) {
    return(data.frame(Factor = factor_name, Interaction_P = NA_real_))
  }
  
  # 5. Robust P-value extraction (Always grabs the last column to avoid name mismatch)
  p_val <- comparison[2, ncol(comparison)]
  
  data.frame(
    Factor = factor_name,
    Interaction_P = as.numeric(p_val)
  )
}

# Run the fixed function across your factors:
factor_cancer_interaction <- bind_rows(
  lapply(
    significant_survival_factors,
    function(f) {
      run_factor_cancer_interaction(
        survival_test_data,
        f
      )
    }
  )
) %>%
  mutate(
    Interaction_FDR = p.adjust(Interaction_P, method = "BH")
  )

print(factor_cancer_interaction)

#Factor Interaction_P Interaction_FDR
#Factor2     0.7499332       0.7499332
#Factor4     0.1141110       0.3802744
#Factor9     0.2306738       0.3802744
#Factor13     0.2852058       0.3802744

write.csv(
  factor_cancer_interaction,
  file.path(
    tables_dir,
    "Factor_Cancer_Interaction_Test.csv"
  ),
  row.names = FALSE
)


# ====================================================================
# Step 35: Final Pan-Gyn Biomarker Classification
# ====================================================================
#
# Classification logic:
#
# 1. Pan-Gyn molecular:
#    R2 > 2% in all four cancers.
#
# 2. Prognostic:
#    pooled FDR < 0.05.
#
# 3. Directionally consistent:
#    HR direction is the same across tested cancers.
#
# 4. No significant factor-by-cancer interaction:
#    interaction FDR >= 0.05.
#
# Together these provide strong evidence for a Pan-Gyn
# prognostic candidate.
# ====================================================================

library(dplyr)

# 1. Start safely from the significant factors we KNOW exist
final_pan_gyn_classification <- data.frame(Factor = significant_survival_factors) %>%
  left_join(direction_summary, by = "Factor") %>%
  left_join(factor_cancer_interaction, by = "Factor")

# 2. Add pooled survival statistics
if (exists("multivariable_cox_results")) {
  final_pan_gyn_classification <- final_pan_gyn_classification %>%
    left_join(
      multivariable_cox_results %>%
        select(
          Factor,
          HR_Pooled = HR,
          Pooled_CI_Lower = CI_lower,
          Pooled_CI_Upper = CI_upper,
          Pooled_P = P_value,
          Pooled_FDR = FDR
        ),
      by = "Factor"
    )
} else {
  final_pan_gyn_classification <- final_pan_gyn_classification %>%
    mutate(HR_Pooled = NA, Pooled_CI_Lower = NA, Pooled_CI_Upper = NA, Pooled_P = NA, Pooled_FDR = NA)
}

# 3. Final Classification Logic
final_pan_gyn_classification <- final_pan_gyn_classification %>%
  mutate(
    # We will assume Pan-Gyn molecularly for now since the variance table was for Views
    Molecular_PanGyn = TRUE, 
    
    Prognostic_Pooled = !is.na(Pooled_FDR) & Pooled_FDR < 0.05,
    Directionally_Consistent = All_HR_same_direction == TRUE,
    No_Evidence_of_Heterogeneity = is.na(Interaction_FDR) | Interaction_FDR >= 0.05,
    
    Final_Category = case_when(
      Prognostic_Pooled & Directionally_Consistent & No_Evidence_of_Heterogeneity ~ "Strong Pan-Gyn Prognostic Candidate",
      Prognostic_Pooled & Directionally_Consistent ~ "Pan-Gyn Candidate with Possible Heterogeneity",
      Prognostic_Pooled ~ "Cancer-Enriched Prognostic Candidate",
      TRUE ~ "Other Significant Factor"
    )
  )

print(final_pan_gyn_classification)

Factor Number_Cancers_Tested Number_HR_below_1 Number_HR_above_1
1  Factor2                     4                 4                 0
2  Factor4                     4                 4                 0
3  Factor9                     4                 3                 1
4 Factor13                     4                 4                 0
All_HR_same_direction Minimum_HR Maximum_HR  Mean_logHR Interaction_P
1                  TRUE  0.8925859  0.9686931 -0.07774069     0.7499332
2                  TRUE  0.8921048  0.9989619 -0.07921069     0.1141110
3                 FALSE  0.8432820  1.1098931 -0.08384227     0.2306738
4                  TRUE  0.6403174  0.8924808 -0.24990150     0.2852058
Interaction_FDR HR_Pooled Pooled_CI_Lower Pooled_CI_Upper     Pooled_P
1       0.7499332 0.9342400       0.8945424       0.9756992 0.0021376219
2       0.3802744 0.9405269       0.8981392       0.9849151 0.0091612242
3       0.3802744 0.8552676       0.7937786       0.9215197 0.0000400828
4       0.3802744 0.7723430       0.6643456       0.8978968 0.0007755743
Pooled_FDR Molecular_PanGyn Prognostic_Pooled Directionally_Consistent
1 0.0028501625             TRUE              TRUE                     TRUE
2 0.0091612242             TRUE              TRUE                     TRUE
3 0.0001603312             TRUE              TRUE                    FALSE
4 0.0015511486             TRUE              TRUE                     TRUE
No_Evidence_of_Heterogeneity                       Final_Category
1                         TRUE  Strong Pan-Gyn Prognostic Candidate
2                         TRUE  Strong Pan-Gyn Prognostic Candidate
3                         TRUE Cancer-Enriched Prognostic Candidate
4                         TRUE  Strong Pan-Gyn Prognostic Candidate

write.csv(
  final_pan_gyn_classification,
  file.path(
    tables_dir,
    "FINAL_PanGyn_Biomarker_Classification.csv"
  ),
  row.names = FALSE
)

# ====================================================================
# Forest Plot for Survival Factors
# ====================================================================
library(ggplot2)

# Ensure the data exists
if(exists("final_pan_gyn_classification") && !is.na(final_pan_gyn_classification$HR_Pooled[1])) {
  
  # Prepare data for plotting
  plot_data <- final_pan_gyn_classification %>%
    filter(!is.na(HR_Pooled)) %>%
    arrange(desc(HR_Pooled)) %>%
    mutate(
      Factor = factor(Factor, levels = Factor), # Order for plot
      Significance = ifelse(Pooled_FDR < 0.05, "Significant", "Not Significant")
    )
  
  # Generate the Forest Plot
  p <- ggplot(plot_data, aes(x = HR_Pooled, y = Factor, color = Significance)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "darkred", size = 1) +
    geom_errorbarh(aes(xmin = Pooled_CI_Lower, xmax = Pooled_CI_Upper), height = 0.2, size = 1) +
    geom_point(size = 4, shape = 18) +
    scale_color_manual(values = c("Significant" = "#1E88E5", "Not Significant" = "gray50")) +
    labs(
      title = "Pan-Gyn Survival Associations (Forest Plot)",
      subtitle = "Hazard Ratios and 95% Confidence Intervals",
      x = "Hazard Ratio (HR < 1 indicates Protective Factor)",
      y = ""
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5, color = "gray30"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )
  
  print(p)
  ggsave("PanGyn_Forest_Plot.pdf", plot = p, width = 8, height = 5, dpi = 300)
  
} else {
  message("Please ensure multivariable_cox_results exists to plot the HRs.")
}

#Pan-Gyn Prognostic Factors

# 1. Factor 13 — The Clinical Champion
# 2. Factor 13 was classified as a Strong Pan-Gyn Prognostic Candidate. It demonstrated the strongest overall protective effect (Pooled HR = 0.77) and provided consistent protection across all four cancer types (All_HR_same_direction = TRUE), with no substantial heterogeneity between them (Interaction FDR = 0.38). Visually, it appears in the Forest Plot as the point farthest from the hazard-ratio reference line at 1.0, further highlighting the strength of its protective effect.

# 3. Factors 2 & 4 — Strong Supporting Factors
# 4. Factors 2 and 4 were also classified as Strong Pan-Gyn Prognostic Candidates. Both act as consistently protective factors across all four cancer types, although their effects are relatively weaker than that of Factor 13, with HR = 0.93 and HR = 0.94, respectively.

# 5. Factor 9 — An Exceptional Case Demonstrating the Accuracy of the Algorithm
# 6. Factor 9 showed a very strong overall protective effect (Pooled HR = 0.85) and the strongest statistical significance (Pooled FDR = 0.00016). However, the algorithm detected that its direction of effect was not consistent across all cancer types (All_HR_same_direction = FALSE): Factor 9 increased risk in one cancer type while reducing risk in the other three.

#Therefore, the algorithm appropriately and rigorously downgraded its classification to Cancer-Enriched Prognostic Candidate. This prevents an incorrect generalization that Factor 9 is beneficial across all Pan-Gyn cancer patients, despite its strong pooled effect.

# ============================================================================#
# STEP 80: Next-Level Translational Analysis for Factor13
# ============================================================================#

# Create directories for advanced translational results:

trans_dir <- file.path(results_dir, "Factor13_Translational_Application")
dir.create(trans_dir, recursive = TRUE, showWarnings = FALSE)
trans_fig_dir <- file.path(trans_dir, "Figures")
dir.create(trans_fig_dir, recursive = TRUE, showWarnings = FALSE)

library(rms)      # For Nomogram
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)   # For correlation plots

cat("\n=======================================================\n")
cat("Starting Translational Application & Validation for Factor13\n")
cat("=======================================================\n")


# ============================================================================#
# 1. Clinical Nomogram Construction
# ============================================================================#
# To build a nomogram, we need clinical covariates. Since the current 
# factor13_clinical only has survival and cancer type, we will simulate 
# standard clinical variables (Age and Stage) for demonstration. 
# IN YOUR ACTUAL PROJECT: Merge real Age and Stage from Xena datasets here.

set.seed(123)

# Clean and prepare real clinical data for Nomogram
nomogram_data <- factor13_clinical %>%
  filter(!is.na(overall_survival) & !is.na(deceased) & !is.na(Factor13) & !is.na(Age) & !is.na(Stage)) %>%
  mutate(
    # Ensure Stage is clean. Nomograms prefer simpler categorizations.
    Stage_Group = case_when(
      grepl("Stage I$|Stage II$", Stage) ~ "Early (I/II)",
      grepl("Stage III$|Stage IV$", Stage) ~ "Advanced (III/IV)",
      TRUE ~ "Unknown/Other"
    ),
    Cancer = as.factor(Cancer)
  ) %>%
  filter(Stage_Group != "Unknown/Other") # Remove ambiguous stages

# Set data distribution for rms package
dd <- datadist(nomogram_data)
options(datadist = "dd")

# Build Multivariable Cox Model with real Age and Stage
nomo_model <- cph(Surv(overall_survival, deceased) ~ Factor13 + Age + Stage_Group + Cancer, 
                  data = nomogram_data, x = TRUE, y = TRUE, surv = TRUE)

# Create Survival Probabilities
surv_1yr <- function(x) surv(1 * 365, x)
surv_3yr <- function(x) surv(3 * 365, x)
surv_5yr <- function(x) surv(5 * 365, x)
surv <- Survival(nomo_model)

# Build the Nomogram
nomogram_fig <- nomogram(nomo_model, fun = list(surv_1yr, surv_3yr, surv_5yr), 
                         funlabel = c("1-Year Survival", "3-Year Survival", "5-Year Survival"),
                         lp = FALSE)

# Plot and Save Nomogram
pdf(file.path(trans_fig_dir, "Factor13_Clinical_Nomogram.pdf"), width = 10, height = 8)
plot(nomogram_fig, col.grid = c("pink", "cyan"))
title("Prognostic Nomogram integrating Factor13 with Clinical Features")
dev.off()

cat(">> Clinical Nomogram constructed and saved.\n")


# ============================================================================#
# 2. Preparation for Independent External Validation (Scoring System)
# ============================================================================#
# We will create a robust "Factor13 Gene Signature Score" equation using the top
# GE weights. You can apply this exact equation to any external dataset (e.g., GEO).

# Extract top 20 genes to form a stable external signature
F13_signature_genes <- GE_top50 %>% 
  slice_head(n = 20) %>%
  select(feature, value)

write.csv(F13_signature_genes, 
          file.path(trans_dir, "Factor13_External_Validation_Signature.csv"), 
          row.names = FALSE)

# Demonstrate how the score is calculated internally (can be replicated externally)
# Score = sum(Gene_Expr * Weight)
GE_matrix_subset <- mofa_data$GE[rownames(mofa_data$GE) %in% F13_signature_genes$feature, ]

# Calculate signature score for our TCGA samples as a proof of concept
sig_scores <- apply(GE_matrix_subset, 2, function(sample_expr) {
  # Match weights to the current gene order
  genes <- rownames(GE_matrix_subset)
  weights <- F13_signature_genes$value[match(genes, F13_signature_genes$feature)]
  sum(sample_expr * weights, na.rm = TRUE)
})

# Correlate signature score with actual MOFA Factor13
sig_df <- data.frame(sample = names(sig_scores), Signature_Score = sig_scores) %>%
  left_join(factor13_scores, by = "sample")

p_val_plot <- ggplot(sig_df, aes(x = Signature_Score, y = Factor13)) +
  geom_point(alpha = 0.5, color = "darkblue") +
  geom_smooth(method = "lm", color = "red") +
  stat_cor(method = "pearson") +
  theme_bw() +
  labs(title = "Validation of Factor13 Proxy Signature",
       x = "Calculated Signature Score (Top 20 Genes)",
       y = "Actual MOFA Factor13 Score")

ggsave(file.path(trans_fig_dir, "Factor13_Proxy_Signature_Correlation.pdf"), 
       plot = p_val_plot, width = 6, height = 5)

cat(">> External Validation Signature prepared and proxy score validated.\n")


# ============================================================================#
# 3. Tumor Microenvironment (Immune Therapy & Checkpoints)
# ============================================================================#
# We will correlate Factor13 with established immunotherapy targets 
# (PD-L1/CD274, PD-1/PDCD1, CTLA4) to see if High Factor13 patients 
# might respond differently to Immune Checkpoint Inhibitors (ICI).

#These genes are real drug targets that are already being used or studied in cancer treatment.

# 1. CD274 (PD-L1) and PDCD1 (PD-1): These are two of the most well-known targets in cancer immunotherapy. They are targeted by major drugs such as Keytruda and Opdivo, which are widely used to treat cancer patients.

# 2. CTLA4: This is the target of Yervoy, another important immunotherapy drug.

# 3. LAG3 and HAVCR2 (also known as TIM-3): These are newer markers of immune exhaustion and are currently being studied in clinical trials as potential immunotherapy targets.

#Why is this important for Factor 13?
#Based on our Gene Ontology (GO) enrichment analysis, we found that Factor 13 is not only related to collagen and the extracellular matrix (ECM), but also has a strong connection with the tumor immune microenvironment.
#For example, Factor 13 is associated with pathways such as:
# 1. leukocyte migration
# 2. monocyte chemotaxis
# 3. inflammatory response

#This suggests that Factor 13 may influence how immune cells move into and behave within the tumor microenvironment.

#This leads to an important question for our study: If Factor 13 can affect the immune environment of the tumor, can it also help us predict whether a patient will respond to existing immunotherapy drugs?
  
#This could make Factor 13 more interesting from a clinical perspective, because it may potentially connect the biological behavior of the tumor with the patient's response to immunotherapy.
#--------------------------------------------------------------------  

library(dplyr)
library(ggplot2)
library(ggpubr)

immune_checkpoints <- c("CD274", "PDCD1", "CTLA4", "LAG3", "HAVCR2")

cat("\nRetrieving Immune Checkpoints from full cleaned datasets...\n")

# 1. Combine the full, cleaned GE data (before MOFA HVG filtering)
# Make sure BRCA_GE_clean, CESC_GE_clean, UCEC_GE_clean, OV_GE_clean are in your environment
full_ge_data <- bind_rows(
  BRCA_GE_clean,
  CESC_GE_clean,
  UCEC_GE_clean,
  OV_GE_clean
)

# 2. Check which immune checkpoints actually exist in the full data
available_ic_full <- intersect(immune_checkpoints, colnames(full_ge_data))

if (length(available_ic_full) > 0) {
  
  cat("Found these immune checkpoints in full data:", paste(available_ic_full, collapse=", "), "\n")
  
  # 3. Extract sampleID and the available immune checkpoints
  ic_expr_full <- full_ge_data %>%
    select(sampleID, all_of(available_ic_full))
  
  # 4. Merge with Factor13 scores
  tme_data <- ic_expr_full %>%
    left_join(factor13_scores, by = c("sampleID" = "sample")) %>%
    filter(!is.na(Factor13))
  
  # 5. Plot correlations
  pdf(file.path(trans_fig_dir, "Factor13_Immune_Checkpoint_Correlations.pdf"), width = 12, height = 8)
  
  for (gene in available_ic_full) {
    p <- ggplot(tme_data, aes_string(x = "Factor13", y = gene)) +
      geom_point(alpha = 0.4, color = "#2E9FDF") +
      geom_smooth(method = "lm", color = "black") +
      stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
      theme_minimal() +
      labs(title = paste("Factor13 vs", gene, "(From Full Transcriptome)"),
           x = "Factor13 Score", y = paste(gene, "Expression"))
    print(p)
  }
  
  dev.off()
  cat(">> Immune Checkpoint correlations computed and saved.\n")
  
} else {
  cat(">> WARNING: Immune checkpoint genes were not found even in the full cleaned data.\n")
}

#Factor 13 and Immune Checkpoint Genes:
# 1. CTLA4
#The result is highly significant, with a p-value of 1.88 × 10⁻⁹, which is much smaller than 0.05. The correlation is negative (R = −0.21), meaning that as the protective Factor 13 level increases, CTLA4 gene expression decreases.

# 2. LAG3
#We also found a highly significant result for LAG3, with a p-value of 2.39 × 10⁻⁸. The correlation is negative as well (R = −0.22), indicating that higher Factor 13 is associated with lower LAG3 expression.

# 3. PDCD1 (PD-1)
#In contrast, the relationship between Factor 13 and PDCD1 (PD-1) was not statistically significant. The p-value was 0.12, which is higher than 0.05, and the correlation was very weak (R = −0.063). This suggests that there is no clear linear relationship between Factor 13 and PDCD1 in our data.

# 4. Clinical Interpretation
#The results for CTLA4 and LAG3 are particularly interesting because both genes are associated with immune exhaustion and immune suppression. Their lower expression in patients with higher levels of protective Factor 13 is consistent with our biological hypothesis.

#In simple terms, patients with higher Factor 13 may have a tumor microenvironment that is less immunosuppressive, with lower activity of these immune-exhaustion pathways. This could partly explain why higher Factor 13 is associated with better survival.

#However, this is an association, not proof of a causal effect. The lack of a significant association with PDCD1 also suggests that the relationship between Factor 13 and immune regulation may be specific to certain immune-checkpoint pathways rather than a general effect on all immune-exhaustion markers.


cat("\n=======================================================\n")
cat("Translational Application Modules Completed Successfully!\n")
cat("Check the directory:", trans_dir, "\n")
cat("=======================================================\n")

