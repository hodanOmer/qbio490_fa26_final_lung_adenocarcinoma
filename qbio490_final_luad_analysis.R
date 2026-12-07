# 1. Install and load packages

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

cran_packages <- c(
  "ggplot2",
  "gridExtra",
  "data.table",
  "jsonlite"
)

And add:

bioc_packages <- c(
  "TCGAbiolinks",
  "SummarizedExperiment",
  "DESeq2",
  "limma",
  "minfi",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  "maftools"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(DESeq2)
  library(limma)
  library(minfi)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  library(maftools)
  library(ggplot2)
  library(gridExtra)
  library(data.table)
  library(jsonlite)
})

# 2. Create output folder

PROJECT_DIR <- normalizePath(getwd())

OUTPUT_DIR <- file.path(PROJECT_DIR, "outputs")
CACHE_DIR <- file.path(PROJECT_DIR, "cache")
GDC_DIR <- file.path(PROJECT_DIR, "GDCdata")

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(GDC_DIR, showWarnings = FALSE, recursive = TRUE)

message("Project directory: ", PROJECT_DIR)
message("Output directory: ", OUTPUT_DIR)
message("Cache directory: ", CACHE_DIR)

# 3. Download clinical data

clinical <- GDCquery_clinic(
  project = "TCGA-LUAD",
  type = "clinical"
)

# Save a readable copy of the clinical data

clinical_export <- clinical

list_columns <- vapply(clinical_export, is.list, logical(1))

clinical_export[list_columns] <- lapply(
  clinical_export[list_columns],
  function(column) {
    vapply(
      column,
      function(x) paste(unlist(x), collapse = "; "),
      character(1)
    )
  }
)

write.csv(
  clinical_export,
  file.path(OUTPUT_DIR, "clinical_TCGA_LUAD.csv"),
  row.names = FALSE
)

# 4. Download and prepare RNA-seq data

rna_cache <- file.path(CACHE_DIR, "luad_rna_STAR_prepared.rds")

query_rna <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = "Primary Tumor"
)

if (file.exists(rna_cache)) {
  
  message("Using cached RNA-seq data")
  rna_se <- readRDS(rna_cache)
  
} else {
  
  message("RNA cache not found. Downloading GDC data...")
  
  GDCdownload(
    query_rna,
    method = "api",
    files.per.chunk = 20,
    directory = GDC_DIR
  )
  
  rna_se <- GDCprepare(
    query_rna,
    directory = GDC_DIR
  )
  
  saveRDS(rna_se, rna_cache)
}

# 5. Download and prepare methylation data


meth_cache <- file.path(CACHE_DIR, "luad_methylation450_prepared.rds")

query_meth <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "DNA Methylation",
  data.type = "Methylation Beta Value",
  workflow.type = "SeSAMe Methylation Beta Estimation",
  platform = "Illumina Human Methylation 450",
  sample.type = "Primary Tumor"
)

if (file.exists(meth_cache)) {
  
  message("Using cached methylation data")
  meth_se <- readRDS(meth_cache)
  
} else {
  
  message("Methylation cache not found. Downloading GDC data...")
  
  GDCdownload(
    query_meth,
    method = "api",
    files.per.chunk = 20,
    directory = GDC_DIR
  )
  
  meth_se <- GDCprepare(
    query_meth,
    directory = GDC_DIR
  )
  
  saveRDS(meth_se, meth_cache)
}

# 6. Download and prepare mutation data

maf_cache <- "cache/luad_maf_prepared.rds"

if (file.exists(maf_cache)) {
  
  message("Using cached MAF data")
  maf_data <- readRDS(maf_cache)
  
} else {
  
  message("MAF cache not found. Querying GDC:")
  
  query_maf <- GDCquery(
    project = "TCGA-LUAD",
    data.category = "Simple Nucleotide Variation",
    data.type = "Masked Somatic Mutation",
    workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking",
    access = "open"
  )
  
  GDCdownload(
    query_maf,
    method = "api",
    directory = "GDCdata"
  )
  
  maf_data <- GDCprepare(
    query_maf,
    directory = "GDCdata"
  )
  
  saveRDS(maf_data, maf_cache)
}

# 7. Classify patients by nodal status

id_candidates <- c(
  "submitter_id",
  "case_submitter_id",
  "bcr_patient_barcode"
)

n_candidates <- c(
  "ajcc_pathologic_n",
  "pathologic_n",
  "pathologic_N"
)

id_col <- id_candidates[id_candidates %in% names(clinical)][1]
n_col <- n_candidates[n_candidates %in% names(clinical)][1]

if (is.na(id_col)) {
  stop("Could not find a patient ID column in clinical data")
}

if (is.na(n_col)) {
  stop("Could not find a pathologic N-stage column in clinical data")
}

clinical_nodal <- data.frame(
  patient_id = as.character(clinical[[id_col]]),
  pathologic_n = as.character(clinical[[n_col]])
)

# Standardize pathologic nodal-stage labels
n_clean <- toupper(gsub("\\s+", "", clinical_nodal$pathologic_n))
n_clean <- sub("^PN", "N", n_clean)

clinical_nodal$nodal_group <- ifelse(
  n_clean == "N0",
  "N0",
  ifelse(
    grepl("^N[123]([ABC]|MI)?$", n_clean),
    "Nplus",
    NA
  )
)

# Resolve nodal status to one classification per patient

clinical_by_patient <- do.call(
  rbind,
  lapply(
    split(clinical_nodal, clinical_nodal$patient_id),
    function(x) {
      
      groups <- unique(na.omit(x$nodal_group))
      
      group <- if (length(groups) == 1) {
        groups
      } else {
        NA_character_
      }
      
      data.frame(
        patient_id = x$patient_id[1],
        nodal_group = group
      )
    }
  )
)

rownames(clinical_by_patient) <- NULL

table(
  clinical_by_patient$nodal_group,
  useNA = "ifany"
)


# 8. Match RNA and methylation from the same primary-tumor vial

# Extract exact TCGA sample-vial barcodes from the GDC query metadata.
# This avoids matching assays only by the 12-character patient ID.

extract_primary_vials <- function(query) {
  
  results <- TCGAbiolinks::getResults(query)
  
  if (!"sample.submitter_id" %in% names(results)) {
    stop("GDC query results do not contain sample.submitter_id")
  }
  
  sample_ids <- as.character(results$sample.submitter_id)
  
  # Some GDC records may contain multiple IDs separated by semicolons.
  sample_ids <- unlist(
    strsplit(sample_ids, ";", fixed = TRUE)
  )
  
  sample_ids <- toupper(trimws(sample_ids))
  
  # Keep primary-tumor sample barcodes such as TCGA-XX-XXXX-01A.
  sample_ids <- sample_ids[
    grepl(
      "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]",
      sample_ids
    )
  ]
  
  unique(substr(sample_ids, 1, 16))
}

rna_vials <- extract_primary_vials(query_rna)
meth_vials <- extract_primary_vials(query_meth)

# Require the exact same tumor vial to exist in both assays.
common_vials <- sort(
  intersect(rna_vials, meth_vials)
)

matched_samples <- data.frame(
  sample_vial = common_vials,
  stringsAsFactors = FALSE
)

matched_samples$patient_id <- substr(
  matched_samples$sample_vial,
  1,
  12
)

# If multiple shared primary-tumor vials exist for one patient,
# retain the lexicographically first vial consistently.
matched_samples <- matched_samples[
  order(
    matched_samples$patient_id,
    matched_samples$sample_vial
  ),
]

matched_samples <- matched_samples[
  !duplicated(matched_samples$patient_id),
]

# Add the patient's nodal classification.
matched_samples <- merge(
  matched_samples,
  clinical_by_patient,
  by = "patient_id"
)

matched_samples <- matched_samples[
  !is.na(matched_samples$nodal_group),
]

matched_samples <- matched_samples[
  order(matched_samples$patient_id),
]

write.csv(
  matched_samples,
  file.path(
    OUTPUT_DIR,
    "matched_primary_tumor_cohort.csv"
  ),
  row.names = FALSE
)

cat("\nExact-vial matched cohort:\n")
print(table(matched_samples$nodal_group))
cat("Total:", nrow(matched_samples), "\n")

# 9. Identify conflicting nodal assignments from all GDC diagnosis records

gdc_filter <- list(
  op = "in",
  content = list(
    field = "project.project_id",
    value = list("TCGA-LUAD")
  )
)

filter_json <- jsonlite::toJSON(
  gdc_filter,
  auto_unbox = TRUE
)

clinical_url <- paste0(
  "https://api.gdc.cancer.gov/cases?",
  "filters=",
  URLencode(filter_json, reserved = TRUE),
  "&expand=diagnoses",
  "&size=1000"
)

gdc_cases <- jsonlite::fromJSON(
  clinical_url,
  simplifyVector = FALSE
)

case_hits <- gdc_cases$data$hits

diagnosis_records <- do.call(
  rbind,
  lapply(case_hits, function(case) {
    
    patient_id <- case$submitter_id
    
    if (is.null(case$diagnoses) ||
        length(case$diagnoses) == 0) {
      return(NULL)
    }
    
    do.call(
      rbind,
      lapply(case$diagnoses, function(dx) {
        
        n_stage <- dx$ajcc_pathologic_n
        
        if (is.null(n_stage)) {
          n_stage <- NA_character_
        }
        
        data.frame(
          patient_id = patient_id,
          pathologic_n = as.character(n_stage),
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

# Standardize nodal stage

diagnosis_records$n_clean <- toupper(
  gsub("\\s+", "", diagnosis_records$pathologic_n)
)

diagnosis_records$n_clean <- sub(
  "^PN",
  "N",
  diagnosis_records$n_clean
)

diagnosis_records$nodal_group <- ifelse(
  diagnosis_records$n_clean == "N0",
  "N0",
  ifelse(
    grepl(
      "^N[123]([ABC]|MI)?$",
      diagnosis_records$n_clean
    ),
    "Nplus",
    NA
  )
)

diagnosis_records <- diagnosis_records[
  !is.na(diagnosis_records$nodal_group),
]

# Find patients that have both an N0 and an N+ diagnosis

nodal_groups_by_patient <- split(
  diagnosis_records$nodal_group,
  diagnosis_records$patient_id
)

conflicting_patients <- names(
  nodal_groups_by_patient[
    vapply(
      nodal_groups_by_patient,
      function(x) {
        length(unique(x)) > 1
      },
      logical(1)
    )
  ]
)

cat("\nConflicting N0/N+ patients:\n")
print(conflicting_patients)

cat(
  "Number of conflicting patients:",
  length(conflicting_patients),
  "\n"
)

# Remove conflicting patients from exact-vial matched cohort

matched_samples <- matched_samples[
  !matched_samples$patient_id %in% conflicting_patients,
]

write.csv(
  matched_samples,
  file.path(
    OUTPUT_DIR,
    "matched_primary_tumor_cohort.csv"
  ),
  row.names = FALSE
)

cat("\nFinal matched cohort:\n")
print(table(matched_samples$nodal_group))
cat("Total:", nrow(matched_samples), "\n")

# 10. Create folders for figures and tables

FIGURE_DIR <- file.path(OUTPUT_DIR, "figures")
TABLE_DIR <- file.path(OUTPUT_DIR, "tables")

dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# 11. Prepare matched RNA-seq data using the original file-selection rule

rna_counts_all <- assay(rna_se, "unstranded")

rna_barcodes_all <- colnames(rna_counts_all)
rna_vials_all <- substr(rna_barcodes_all, 1, 16)

rna_query_results <- TCGAbiolinks::getResults(query_rna)

rna_query_results$sample_vial <- substr(
  as.character(rna_query_results$sample.submitter_id),
  1,
  16
)

# Find the aliquot barcode associated with a specific GDC RNA file
get_rna_aliquot <- function(file_id, sample_vial) {
  
  url <- paste0(
    "https://api.gdc.cancer.gov/files/",
    file_id,
    "?expand=cases.samples.portions.analytes.aliquots"
  )
  
  record <- jsonlite::fromJSON(
    url,
    simplifyVector = FALSE
  )
  
  aliquots <- unlist(
    lapply(
      record$data$cases,
      function(case) {
        unlist(
          lapply(
            case$samples,
            function(sample) {
              unlist(
                lapply(
                  sample$portions,
                  function(portion) {
                    unlist(
                      lapply(
                        portion$analytes,
                        function(analyte) {
                          vapply(
                            analyte$aliquots,
                            function(a) {
                              if (is.null(a$submitter_id)) {
                                NA_character_
                              } else {
                                a$submitter_id
                              }
                            },
                            character(1)
                          )
                        }
                      )
                    )
                  }
                )
              )
            }
          )
        )
      }
    )
  )
  
  aliquots <- unique(na.omit(aliquots))
  
  # Keep aliquots belonging to this exact tumor vial
  aliquots <- aliquots[
    substr(aliquots, 1, 16) == sample_vial
  ]
  
  # Keep only aliquots actually present in the prepared RNA object
  aliquots <- intersect(
    aliquots,
    rna_barcodes_all
  )
  
  if (length(aliquots) != 1) {
    stop(
      "Could not uniquely identify RNA aliquot for ",
      sample_vial,
      " using file ",
      file_id,
      ". Candidates: ",
      paste(aliquots, collapse = ", ")
    )
  }
  
  aliquots
}

selected_rna_indices <- integer(
  nrow(matched_samples)
)

for (i in seq_len(nrow(matched_samples))) {
  
  vial <- matched_samples$sample_vial
  
  vial <- vial[i]
  
  candidate_indices <- which(
    rna_vials_all == vial
  )
  
  if (length(candidate_indices) == 0) {
    
    stop(
      "RNA vial not found: ",
      vial
    )
    
  } else if (length(candidate_indices) == 1) {
    
    selected_rna_indices[i] <- candidate_indices
    
  } else {
    
    # Original pipeline sorted files by file_name and file_id,
    # then retained the first file for each tumor vial.
    file_records <- rna_query_results[
      rna_query_results$sample_vial == vial,
    ]
    
    file_records <- file_records[
      order(
        file_records$file_name,
        file_records$file_id
      ),
    ]
    
    selected_file_id <- file_records$file_id[1]
    
    selected_barcode <- get_rna_aliquot(
      selected_file_id,
      vial
    )
    
    selected_rna_indices[i] <- match(
      selected_barcode,
      rna_barcodes_all
    )
    
    message(
      "Duplicate RNA vial ",
      vial,
      " -> selected ",
      selected_barcode
    )
  }
}

if (anyNA(selected_rna_indices)) {
  stop("Some RNA samples could not be matched")
}

rna_counts <- rna_counts_all[
  ,
  selected_rna_indices,
  drop = FALSE
]

colnames(rna_counts) <- matched_samples$sample_vial

stopifnot(
  ncol(rna_counts) == 442
)

stopifnot(
  identical(
    colnames(rna_counts),
    matched_samples$sample_vial
  )
)

cat(
  "Matched RNA samples:",
  ncol(rna_counts),
  "\n"
)

# 12. Filter RNA genes and run DESeq2

# Keep genes with at least 10 counts in at least 145 tumors
rna_keep <- rowSums(rna_counts >= 10) >= 145

rna_counts_filtered <- rna_counts[
  rna_keep,
  ,
  drop = FALSE
]

cat(
  "RNA genes after count filtering:",
  nrow(rna_counts_filtered),
  "\n"
)

# Define N0 as the reference group
rna_group <- factor(
  matched_samples$nodal_group,
  levels = c("N0", "Nplus")
)

rna_coldata <- data.frame(
  nodal_group = rna_group,
  row.names = matched_samples$sample_vial
)

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = round(rna_counts_filtered),
  colData = rna_coldata,
  design = ~ nodal_group
)

# Run DESeq2 using the same settings as the original analysis
dds <- DESeq(
  dds,
  quiet = TRUE,
  parallel = FALSE,
  minReplicatesForReplace = Inf
)

# Compare N+ versus N0
rna_results_raw <- results(
  dds,
  contrast = c(
    "nodal_group",
    "Nplus",
    "N0"
  ),
  alpha = 0.05
)

rna_results <- as.data.frame(rna_results_raw)

rna_results$gene_id <- rownames(rna_results)

rna_results$gene_id_clean <- sub(
  "\\.[0-9]+$",
  "",
  rna_results$gene_id
)

rna_results$rna_log2fc <- rna_results$log2FoldChange
rna_results$rna_pvalue <- rna_results$pvalue
rna_results$rna_fdr <- rna_results$padj

write.csv(
  rna_results,
  file.path(
    TABLE_DIR,
    "rna_differential_expression.csv"
  ),
  row.names = FALSE
)

# Check against the original analysis
cat(
  "RNA genes modeled:",
  nrow(rna_results),
  "\n"
)

cat(
  "RNA genes with BH q:",
  sum(!is.na(rna_results$rna_fdr)),
  "\n"
)

cat(
  "RNA genes q < 0.05:",
  sum(
    rna_results$rna_fdr < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "RNA genes q < 0.05 and |log2FC| >= 1:",
  sum(
    rna_results$rna_fdr < 0.05 &
      abs(rna_results$rna_log2fc) >= 1,
    na.rm = TRUE
  ),
  "\n"
)


# 13. RNA PCA: first figure

FIGURE_DIR <- file.path(OUTPUT_DIR, "figures")
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# DESeq2 normalized counts
rna_normalized <- DESeq2::counts(
  dds,
  normalized = TRUE
)

log_rna <- log2(rna_normalized + 1)

# Select the 1,000 most variable genes
top_rna <- head(
  order(
    apply(log_rna, 1, var),
    decreasing = TRUE
  ),
  1000
)

rna_pca <- prcomp(
  t(log_rna[top_rna, , drop = FALSE]),
  center = TRUE,
  scale. = FALSE
)

pca_variance <- 100 *
  rna_pca$sdev^2 /
  sum(rna_pca$sdev^2)

pca_data <- data.frame(
  PC1 = rna_pca$x[, 1],
  PC2 = rna_pca$x[, 2],
  nodal_group = factor(
    matched_samples$nodal_group,
    levels = c("N0", "Nplus"),
    labels = c("N0", "N+")
  ),
  sample_vial = matched_samples$sample_vial
)

cat(
  "PC1:",
  round(pca_variance[1], 1),
  "%\n"
)

cat(
  "PC2:",
  round(pca_variance[2], 1),
  "%\n"
)

pca_plot <- ggplot2::ggplot(
  pca_data,
  ggplot2::aes(
    PC1,
    PC2,
    shape = nodal_group
  )
) +
  ggplot2::geom_point(
    colour = "black",
    alpha = 0.65,
    size = 2
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom"
  ) +
  ggplot2::labs(
    title = "RNA quality overview",
    shape = "Nodal status",
    subtitle =
      "PCA of log2(DESeq2-normalized counts + 1); top 1,000 variable genes",
    x = sprintf(
      "PC1 (%.1f%%)",
      pca_variance[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      pca_variance[2]
    )
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "01_rna_pca.png"
  ),
  pca_plot,
  width = 8,
  height = 5,
  dpi = 300,
  bg = "white"
)

write.csv(
  pca_data,
  file.path(
    TABLE_DIR,
    "rna_pca_scores.csv"
  ),
  row.names = FALSE
)

# 14. RNA volcano plot

rna_results$fdr_score <- -log10(
  pmax(
    rna_results$rna_fdr,
    .Machine$double.xmin
  )
)

rna_results$passes_cutoffs <-
  is.finite(rna_results$rna_fdr) &
  rna_results$rna_fdr < 0.05 &
  abs(rna_results$rna_log2fc) >= 1

rna_volcano <- ggplot2::ggplot(
  rna_results,
  ggplot2::aes(
    rna_log2fc,
    fdr_score
  )
) +
  ggplot2::geom_vline(
    xintercept = c(-1, 1),
    linetype = 2,
    colour = "grey60"
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(0.05),
    linetype = 2,
    colour = "grey60"
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      colour = passes_cutoffs
    ),
    size = 1.2,
    alpha = 0.55,
    na.rm = TRUE
  ) +
  ggplot2::scale_colour_manual(
    values = c(
      "FALSE" = "grey65",
      "TRUE" = "#8A2634"
    ),
    guide = "none"
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom"
  ) +
  ggplot2::labs(
    title =
      "Differential RNA expression by nodal status",
    x =
      "RNA log2 fold change (N+ / N0)",
    y =
      "\u2212log10(RNA BH FDR)"
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "03_rna_volcano.png"
  ),
  rna_volcano,
  width = 8,
  height = 5,
  dpi = 300,
  bg = "white"
)

# 15. Prepare promoter methylation and test N+ versus N0

# 15. Prepare promoter methylation using the original file-selection rule

meth_beta_full <- SummarizedExperiment::assay(
  meth_se,
  1
)

meth_barcodes_all <- colnames(meth_beta_full)
meth_vials_all <- substr(meth_barcodes_all, 1, 16)

meth_query_results <- TCGAbiolinks::getResults(query_meth)

meth_query_results$sample_vial <- substr(
  as.character(meth_query_results$sample.submitter_id),
  1,
  16
)

get_meth_aliquot <- function(file_id, sample_vial) {
  
  url <- paste0(
    "https://api.gdc.cancer.gov/files/",
    file_id,
    "?expand=cases.samples.portions.analytes.aliquots"
  )
  
  record <- jsonlite::fromJSON(
    url,
    simplifyVector = FALSE
  )
  
  aliquots <- unlist(
    lapply(
      record$data$cases,
      function(case) {
        unlist(
          lapply(
            case$samples,
            function(sample) {
              unlist(
                lapply(
                  sample$portions,
                  function(portion) {
                    unlist(
                      lapply(
                        portion$analytes,
                        function(analyte) {
                          vapply(
                            analyte$aliquots,
                            function(a) {
                              if (is.null(a$submitter_id)) {
                                NA_character_
                              } else {
                                a$submitter_id
                              }
                            },
                            character(1)
                          )
                        }
                      )
                    )
                  }
                )
              )
            }
          )
        )
      }
    )
  )
  
  aliquots <- unique(na.omit(aliquots))
  
  aliquots <- aliquots[
    substr(aliquots, 1, 16) == sample_vial
  ]
  
  aliquots <- intersect(
    aliquots,
    meth_barcodes_all
  )
  
  if (length(aliquots) != 1) {
    stop(
      "Could not uniquely identify methylation aliquot for ",
      sample_vial,
      ". Candidates: ",
      paste(aliquots, collapse = ", ")
    )
  }
  
  aliquots
}

selected_meth_indices <- integer(
  nrow(matched_samples)
)

for (i in seq_len(nrow(matched_samples))) {
  
  vial <- matched_samples$sample_vial[i]
  
  candidate_indices <- which(
    meth_vials_all == vial
  )
  
  if (length(candidate_indices) == 0) {
    
    stop(
      "Methylation vial not found: ",
      vial
    )
    
  } else if (length(candidate_indices) == 1) {
    
    selected_meth_indices[i] <- candidate_indices
    
  } else {
    
    file_records <- meth_query_results[
      meth_query_results$sample_vial == vial,
    ]
    
    file_records <- file_records[
      order(
        file_records$file_name,
        file_records$file_id
      ),
    ]
    
    selected_file_id <- file_records$file_id[1]
    
    selected_barcode <- get_meth_aliquot(
      selected_file_id,
      vial
    )
    
    selected_meth_indices[i] <- match(
      selected_barcode,
      meth_barcodes_all
    )
    
    message(
      "Duplicate methylation vial ",
      vial,
      " -> selected ",
      selected_barcode
    )
  }
}

if (anyNA(selected_meth_indices)) {
  stop("Some methylation samples could not be matched")
}

meth_beta_all <- meth_beta_full[
  ,
  selected_meth_indices,
  drop = FALSE
]

colnames(meth_beta_all) <- matched_samples$sample_vial

cat(
  "Matched methylation samples:",
  ncol(meth_beta_all),
  "\n"
)



# Build RNA gene ID / gene-symbol mapping

rna_annotation <- as.data.frame(
  SummarizedExperiment::rowData(rna_se)
)

rna_gene_ids <- sub(
  "\\.[0-9]+$",
  "",
  rownames(rna_se)
)

if ("gene_name" %in% names(rna_annotation)) {
  
  rna_gene_symbols <- as.character(
    rna_annotation$gene_name
  )
  
} else if ("gene_symbol" %in% names(rna_annotation)) {
  
  rna_gene_symbols <- as.character(
    rna_annotation$gene_symbol
  )
  
} else {
  
  stop("Could not find RNA gene symbols in rowData(rna_se)")
}

genes <- data.frame(
  gene_id = rna_gene_ids,
  gene_symbol = rna_gene_symbols,
  stringsAsFactors = FALSE
)

genes <- unique(genes)


# Load Illumina 450K probe annotation

annotation_env <- new.env(
  parent = emptyenv()
)

utils::data(
  list = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  package = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  envir = annotation_env
)

annotation_object <- get(
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  envir = annotation_env
)

meth_annotation <- as.data.frame(
  minfi::getAnnotation(
    annotation_object
  )
)

meth_annotation$cpg <- rownames(
  meth_annotation
)


# Keep probes assigned unambiguously to one gene

split_genes <- strsplit(
  ifelse(
    is.na(meth_annotation$UCSC_RefGene_Name),
    "",
    meth_annotation$UCSC_RefGene_Name
  ),
  ";",
  fixed = TRUE
)

probe_gene_symbol <- vapply(
  split_genes,
  function(x) {
    
    x <- unique(
      trimws(
        x[nzchar(x)]
      )
    )
    
    if (length(x) == 1) {
      x
    } else {
      NA_character_
    }
  },
  character(1)
)


# Keep TSS200 and TSS1500 promoter probes

refgene_group <- ifelse(
  is.na(meth_annotation$UCSC_RefGene_Group),
  "",
  meth_annotation$UCSC_RefGene_Group
)

is_promoter <- grepl(
  "(^|;)(TSS200|TSS1500)(;|$)",
  refgene_group
)

# Keep only eligible autosomal promoter CpGs

probe_keep <-
  !is.na(probe_gene_symbol) &
  is_promoter &
  grepl(
    "^cg[0-9]+$",
    meth_annotation$cpg
  ) &
  meth_annotation$chr %in% paste0("chr", 1:22)


# Remove probes with annotated SNPs at the CpG or SBE site

if (!all(c("CpG_rs", "SBE_rs") %in% names(meth_annotation))) {
  stop("Required SNP annotation columns are missing")
}

has_snp <- function(x) {
  
  x <- trimws(
    as.character(x)
  )
  
  !is.na(x) &
    nzchar(x) &
    x != "NA"
}




# Exclude RNA symbols that map to multiple Ensembl genes

gene_symbol_counts <- table(
  genes$gene_symbol
)

unique_gene_symbols <- names(
  gene_symbol_counts[
    gene_symbol_counts == 1
  ]
)

gene_mapping <- genes[
  !is.na(genes$gene_symbol) &
    nzchar(genes$gene_symbol) &
    genes$gene_symbol %in% unique_gene_symbols,
  ,
  drop = FALSE
]


# Map promoter CpGs to Ensembl genes

promoter_map <- data.frame(
  cpg = meth_annotation$cpg[probe_keep],
  gene_symbol = probe_gene_symbol[probe_keep],
  stringsAsFactors = FALSE
)

promoter_map <- merge(
  promoter_map,
  gene_mapping,
  by = "gene_symbol",
  all = FALSE
)


# Keep probes present and finite in every one of the 442 tumors

promoter_map <- promoter_map[
  promoter_map$cpg %in% rownames(meth_beta_all),
  ,
  drop = FALSE
]

promoter_beta <- meth_beta_all[
  promoter_map$cpg,
  ,
  drop = FALSE
]

complete_probes <- rowSums(
  is.finite(promoter_beta)
) == ncol(promoter_beta)

promoter_map <- promoter_map[
  complete_probes,
  ,
  drop = FALSE
]

promoter_beta <- promoter_beta[
  complete_probes,
  ,
  drop = FALSE
]


# Require at least two promoter CpGs per gene

probe_counts <- table(
  promoter_map$gene_id
)

genes_keep <- sort(
  names(
    probe_counts[
      probe_counts >= 2
    ]
  )
)

promoter_map <- promoter_map[
  promoter_map$gene_id %in% genes_keep,
  ,
  drop = FALSE
]

promoter_map <- promoter_map[
  order(
    promoter_map$gene_id,
    promoter_map$cpg
  ),
  ,
  drop = FALSE
]

promoter_beta <- meth_beta_all[
  promoter_map$cpg,
  ,
  drop = FALSE
]

probe_counts <- table(
  promoter_map$gene_id
)


# Average promoter beta values for each gene

beta_sums <- rowsum(
  promoter_beta,
  group = promoter_map$gene_id,
  reorder = TRUE
)

beta <- beta_sums[
  genes_keep,
  ,
  drop = FALSE
]

beta <- beta /
  as.numeric(
    probe_counts[genes_keep]
  )

colnames(beta) <- matched_samples$sample_vial


cat(
  "Retained promoter CpGs:",
  nrow(promoter_map),
  "\n"
)

cat(
  "Gene-level promoters:",
  nrow(beta),
  "\n"
)


# Convert beta values to M values for statistical testing

beta_clip <- 1e-6

m_values <- log2(
  pmin(
    pmax(beta, beta_clip),
    1 - beta_clip
  ) /
    (
      1 -
        pmin(
          pmax(beta, beta_clip),
          1 - beta_clip
        )
    )
)

# Remove essentially constant promoters
variable_promoters <- apply(
  m_values,
  1,
  var
) > 1e-12

beta <- beta[
  variable_promoters,
  ,
  drop = FALSE
]

m_values <- m_values[
  variable_promoters,
  ,
  drop = FALSE
]


# Nodal-status design matrix

meth_group <- factor(
  matched_samples$nodal_group,
  levels = c(
    "N0",
    "Nplus"
  )
)

meth_design <- model.matrix(
  ~ meth_group
)

nodal_column <- match(
  "meth_groupNplus",
  colnames(meth_design)
)


# limma on M values

meth_fit <- limma::lmFit(
  m_values,
  meth_design
)

meth_fit <- limma::eBayes(
  meth_fit
)

# Separate beta-scale fit for delta-beta
beta_fit <- limma::lmFit(
  beta,
  meth_design
)


methylation_results <- data.frame(
  gene_id = rownames(beta),
  
  n_promoter_probes =
    as.integer(
      probe_counts[
        rownames(beta)
      ]
    ),
  
  meth_m_effect =
    meth_fit$coefficients[
      ,
      nodal_column
    ],
  
  meth_p =
    meth_fit$p.value[
      ,
      nodal_column
    ],
  
  meth_fdr =
    p.adjust(
      meth_fit$p.value[
        ,
        nodal_column
      ],
      method = "BH"
    ),
  
  delta_beta =
    beta_fit$coefficients[
      ,
      nodal_column
    ],
  
  stringsAsFactors = FALSE
)


write.csv(
  promoter_map,
  file.path(
    TABLE_DIR,
    "retained_promoter_cpg_map.csv"
  ),
  row.names = FALSE
)

write.csv(
  methylation_results,
  file.path(
    TABLE_DIR,
    "methylation_results.csv"
  ),
  row.names = FALSE
)


# Check against original analysis

cat(
  "Methylation q < 0.05:",
  sum(
    methylation_results$meth_fdr < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Minimum methylation q:",
  min(
    methylation_results$meth_fdr,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Median |delta beta|:",
  median(
    abs(
      methylation_results$delta_beta
    ),
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Delta beta range:",
  range(
    methylation_results$delta_beta,
    na.rm = TRUE
  ),
  "\n"
)


# Methylation volcano plot

methylation_results$fdr_score <-
  -log10(
    pmax(
      methylation_results$meth_fdr,
      .Machine$double.xmin
    )
  )

meth_volcano <- ggplot2::ggplot(
  methylation_results,
  ggplot2::aes(
    meth_m_effect,
    fdr_score
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    colour = "grey85"
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(0.05),
    linetype = 2,
    colour = "grey60"
  ) +
  ggplot2::geom_point(
    colour = "grey45",
    size = 1.2,
    alpha = 0.55,
    na.rm = TRUE
  ) +
  ggplot2::theme_bw(
    base_size = 13
  ) +
  ggplot2::theme(
    text =
      ggplot2::element_text(
        colour = "black"
      ),
    axis.text =
      ggplot2::element_text(
        colour = "black"
      ),
    plot.title =
      ggplot2::element_text(
        face = "bold"
      ),
    panel.grid.minor =
      ggplot2::element_blank()
  ) +
  ggplot2::labs(
    title =
      "Differential promoter methylation by nodal status",
    x =
      "Promoter M-value coefficient (N+ minus N0)",
    y =
      "\u2212log10(Methylation BH FDR)"
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "02_promoter_methylation_volcano.png"
  ),
  meth_volcano,
  width = 8,
  height = 5,
  dpi = 300,
  bg = "white"
)


# 16. Integrate methylation and RNA results

rna_for_merge <- data.frame(
  gene_id = rna_results$gene_id_clean,
  rna_log2fc = rna_results$rna_log2fc,
  rna_fdr = rna_results$rna_fdr,
  stringsAsFactors = FALSE
)

integration_results <- merge(
  methylation_results,
  rna_for_merge,
  by = "gene_id"
)

integration_results$jointly_fdr_evaluable <-
  is.finite(integration_results$meth_fdr) &
  is.finite(integration_results$rna_fdr) &
  is.finite(integration_results$delta_beta) &
  is.finite(integration_results$rna_log2fc)

integration_results$pass_both_assay_fdr <-
  integration_results$jointly_fdr_evaluable &
  integration_results$meth_fdr < 0.05 &
  integration_results$rna_fdr < 0.05

integration_results$pass_joint_rule <-
  integration_results$pass_both_assay_fdr &
  abs(integration_results$delta_beta) >= 0.10 &
  abs(integration_results$rna_log2fc) >= 1

integration_results$pattern <- "No joint-rule pass"

integration_results$pattern[
  integration_results$pass_joint_rule &
    integration_results$delta_beta > 0 &
    integration_results$rna_log2fc < 0
] <- "Inverse hyper/down"

integration_results$pattern[
  integration_results$pass_joint_rule &
    integration_results$delta_beta < 0 &
    integration_results$rna_log2fc > 0
] <- "Inverse hypo/up"

integration_results$pattern[
  integration_results$pass_joint_rule &
    integration_results$delta_beta > 0 &
    integration_results$rna_log2fc > 0
] <- "Concordant hyper/up"

integration_results$pattern[
  integration_results$pass_joint_rule &
    integration_results$delta_beta < 0 &
    integration_results$rna_log2fc < 0
] <- "Concordant hypo/down"

integration_results$inverse_candidate <-
  grepl("^Inverse", integration_results$pattern) &
  integration_results$pass_joint_rule

cat(
  "Genes present in both assays:",
  nrow(integration_results),
  "\n"
)

cat(
  "Jointly FDR evaluable:",
  sum(integration_results$jointly_fdr_evaluable),
  "\n"
)

cat(
  "Inverse joint candidates:",
  sum(integration_results$inverse_candidate),
  "\n"
)

write.csv(
  integration_results,
  file.path(TABLE_DIR, "integrated_methylation_RNA_results.csv"),
  row.names = FALSE
)



# 18. Integrated methylation-RNA effect plot

integration_plot <- ggplot2::ggplot(
  integration_results,
  ggplot2::aes(
    delta_beta,
    rna_log2fc
  )
) +
  ggplot2::geom_vline(
    xintercept = c(-0.10, 0.10),
    linetype = 2,
    colour = "grey60"
  ) +
  ggplot2::geom_hline(
    yintercept = c(-1, 1),
    linetype = 2,
    colour = "grey60"
  ) +
  ggplot2::geom_hline(
    yintercept = 0,
    colour = "grey85"
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    colour = "grey85"
  ) +
  ggplot2::geom_point(
    colour = "grey55",
    size = 1.2,
    alpha = 0.65,
    na.rm = TRUE
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  ) +
  ggplot2::labs(
    title = "Nodal-group methylation and RNA effects",
    subtitle = "Inverse candidates: 0",
    x = "Promoter beta coefficient (N+ minus N0)",
    y = "RNA log2 fold change (N+ / N0)"
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "04_methylation_RNA_effects.png"
  ),
  integration_plot,
  width = 9,
  height = 5.5,
  dpi = 300,
  bg = "white"
)


# 19. Correlation summary figure

correlation_summary <- data.frame(
  direction = c(
    "Negative association",
    "Positive association",
    "Not detected or untestable"
  ),
  n = c(
    sum(
      significant_cor &
        correlation_results$partial_r < 0,
      na.rm = TRUE
    ),
    sum(
      significant_cor &
        correlation_results$partial_r > 0,
      na.rm = TRUE
    ),
    sum(!significant_cor)
  )
)

correlation_plot <- ggplot2::ggplot(
  correlation_summary,
  ggplot2::aes(
    direction,
    n
  )
) +
  ggplot2::geom_col(
    fill = "grey55",
    width = 0.6
  ) +
  ggplot2::coord_flip() +
  ggplot2::geom_text(
    ggplot2::aes(label = n),
    hjust = -0.2,
    colour = "black"
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0, 0.15)
    )
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  ) +
  ggplot2::labs(
    title = "Matched-patient methylation-RNA associations",
    x = NULL,
    y = "Genes",
    subtitle =
      "Partial Pearson tests control for nodal group; BH FDR"
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "05_correlation_summary.png"
  ),
  correlation_plot,
  width = 9,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

partial_r[good_cor] <- xy[good_cor] /
  sqrt(
    xx[good_cor] *
      yy[good_cor]
  )

partial_r[good_cor] <- pmin(
  1,
  pmax(
    -1,
    partial_r[good_cor]
  )
)

cor_stat <- partial_r[good_cor] *
  sqrt(
    cor_df /
      pmax(
        1 - partial_r[good_cor]^2,
        1e-15
      )
  )

partial_p[good_cor] <- 2 *
  pt(
    -abs(cor_stat),
    df = cor_df
  )

partial_fdr <- p.adjust(
  partial_p,
  method = "BH",
  n = length(partial_p)
)

correlation_results <- data.frame(
  gene_id = common_genes,
  partial_r = partial_r,
  partial_p = partial_p,
  partial_fdr = partial_fdr,
  stringsAsFactors = FALSE
)

write.csv(
  correlation_results,
  file.path(
    TABLE_DIR,
    "methylation_RNA_partial_correlations.csv"
  ),
  row.names = FALSE
)

significant_cor <-
  is.finite(correlation_results$partial_fdr) &
  correlation_results$partial_fdr < 0.05

cat(
  "Significant negative correlations:",
  sum(
    significant_cor &
      correlation_results$partial_r < 0,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Significant positive correlations:",
  sum(
    significant_cor &
      correlation_results$partial_r > 0,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Correlation degrees of freedom:",
  cor_df,
  "\n"
)

# 18. Integrated methylation-RNA effect plot

integration_plot <- ggplot2::ggplot(
  integration_results,
  ggplot2::aes(
    delta_beta,
    rna_log2fc
  )
) +
  ggplot2::geom_vline(
    xintercept = c(-0.10, 0.10),
    linetype = 2,
    colour = "grey60"
  ) +
  ggplot2::geom_hline(
    yintercept = c(-1, 1),
    linetype = 2,
    colour = "grey60"
  ) +
  ggplot2::geom_hline(
    yintercept = 0,
    colour = "grey85"
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    colour = "grey85"
  ) +
  ggplot2::geom_point(
    colour = "grey55",
    size = 1.2,
    alpha = 0.65,
    na.rm = TRUE
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  ) +
  ggplot2::labs(
    title = "Nodal-group methylation and RNA effects",
    subtitle = "Inverse candidates: 0",
    x = "Promoter beta coefficient (N+ minus N0)",
    y = "RNA log2 fold change (N+ / N0)"
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "04_methylation_RNA_effects.png"
  ),
  integration_plot,
  width = 9,
  height = 5.5,
  dpi = 300,
  bg = "white"
)

# 19. Correlation summary figure

correlation_summary <- data.frame(
  direction = c(
    "Negative association",
    "Positive association",
    "Not detected or untestable"
  ),
  n = c(
    sum(
      significant_cor &
        correlation_results$partial_r < 0,
      na.rm = TRUE
    ),
    sum(
      significant_cor &
        correlation_results$partial_r > 0,
      na.rm = TRUE
    ),
    sum(!significant_cor)
  )
)

correlation_plot <- ggplot2::ggplot(
  correlation_summary,
  ggplot2::aes(
    direction,
    n
  )
) +
  ggplot2::geom_col(
    fill = "grey55",
    width = 0.6
  ) +
  ggplot2::coord_flip() +
  ggplot2::geom_text(
    ggplot2::aes(label = n),
    hjust = -0.2,
    colour = "black"
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0, 0.15)
    )
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  ) +
  ggplot2::labs(
    title = "Matched-patient methylation-RNA associations",
    x = NULL,
    y = "Genes",
    subtitle =
      "Partial Pearson tests control for nodal group; BH FDR"
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "05_correlation_summary.png"
  ),
  correlation_plot,
  width = 9,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

# 20. Somatic mutation analysis

maf_cache <- file.path(
  CACHE_DIR,
  "luad_maf_prepared.rds"
)

if (!file.exists(maf_cache)) {
  stop("Cached MAF data was not found")
}

maf_data <- readRDS(maf_cache)

cat(
  "MAF rows:",
  nrow(maf_data),
  "\n"
)

# Identify patient IDs
maf_data$patient_id <- substr(
  maf_data$Tumor_Sample_Barcode,
  1,
  12
)

# Keep patients from the matched 442-patient cohort
maf_matched <- maf_data[
  maf_data$patient_id %in%
    matched_samples$patient_id,
  ,
  drop = FALSE
]

# Add nodal group
maf_matched$nodal_group <- matched_samples$nodal_group[
  match(
    maf_matched$patient_id,
    matched_samples$patient_id
  )
]

# Focus on protein-altering mutations
non_silent <- c(
  "Missense_Mutation",
  "Nonsense_Mutation",
  "Frame_Shift_Del",
  "Frame_Shift_Ins",
  "Splice_Site",
  "Translation_Start_Site",
  "Nonstop_Mutation",
  "In_Frame_Del",
  "In_Frame_Ins"
)

maf_nonsilent <- maf_matched[
  maf_matched$Variant_Classification %in%
    non_silent,
  ,
  drop = FALSE
]

# Count each gene only once per patient
mutation_patients <- unique(
  maf_nonsilent[
    ,
    c(
      "Hugo_Symbol",
      "patient_id",
      "nodal_group"
    )
  ]
)

# Find the 15 most commonly mutated genes
gene_totals <- sort(
  table(
    mutation_patients$Hugo_Symbol
  ),
  decreasing = TRUE
)

top_mutated_genes <- names(
  head(
    gene_totals,
    15
  )
)

mutation_top <- mutation_patients[
  mutation_patients$Hugo_Symbol %in%
    top_mutated_genes,
  ,
  drop = FALSE
]

# Count mutated patients within each nodal group
mutation_counts <- as.data.frame(
  table(
    mutation_top$Hugo_Symbol,
    mutation_top$nodal_group
  )
)

names(mutation_counts) <- c(
  "gene",
  "nodal_group",
  "mutated_patients"
)

# Group sizes
mutation_counts$group_total <- ifelse(
  mutation_counts$nodal_group == "N0",
  297,
  145
)

mutation_counts$percent_mutated <-
  100 *
  mutation_counts$mutated_patients /
  mutation_counts$group_total

mutation_counts$gene <- factor(
  mutation_counts$gene,
  levels = rev(top_mutated_genes)
)

write.csv(
  mutation_counts,
  file.path(
    TABLE_DIR,
    "maf_top_mutated_genes_by_nodal_status.csv"
  ),
  row.names = FALSE
)

maf_plot <- ggplot2::ggplot(
  mutation_counts,
  ggplot2::aes(
    gene,
    percent_mutated,
    fill = nodal_group
  )
) +
  ggplot2::geom_col(
    position = "dodge"
  ) +
  ggplot2::coord_flip() +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = "black"),
    axis.text = ggplot2::element_text(colour = "black"),
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom"
  ) +
  ggplot2::labs(
    title = "Common somatic mutations by nodal status",
    subtitle = "Top 15 genes by number of patients with a nonsilent mutation",
    x = NULL,
    y = "Patients with mutation (%)",
    fill = "Nodal status"
  )

ggplot2::ggsave(
  file.path(
    FIGURE_DIR,
    "06_maf_top_mutated_genes.png"
  ),
  maf_plot,
  width = 9,
  height = 6,
  dpi = 300,
  bg = "white"
)

cat(
  "Matched MAF patients:",
  length(unique(maf_matched$patient_id)),
  "\n"
)

cat(
  "Top mutated genes:\n"
)

print(
  head(
    gene_totals,
    15
  )
)

# 21. Final output check

required_files <- c(
  file.path(OUTPUT_DIR, "clinical_TCGA_LUAD.csv"),
  file.path(OUTPUT_DIR, "matched_primary_tumor_cohort.csv"),
  
  file.path(TABLE_DIR, "rna_differential_expression.csv"),
  file.path(TABLE_DIR, "rna_pca_scores.csv"),
  file.path(TABLE_DIR, "methylation_results.csv"),
  file.path(TABLE_DIR, "retained_promoter_cpg_map.csv"),
  file.path(TABLE_DIR, "integrated_methylation_RNA_results.csv"),
  file.path(TABLE_DIR, "methylation_RNA_partial_correlations.csv"),
  file.path(TABLE_DIR, "maf_top_mutated_genes_by_nodal_status.csv"),
  
  file.path(FIGURE_DIR, "01_rna_pca.png"),
  file.path(FIGURE_DIR, "02_promoter_methylation_volcano.png"),
  file.path(FIGURE_DIR, "03_rna_volcano.png"),
  file.path(FIGURE_DIR, "04_methylation_RNA_effects.png"),
  file.path(FIGURE_DIR, "05_correlation_summary.png"),
  file.path(FIGURE_DIR, "06_maf_top_mutated_genes.png")
)

output_check <- data.frame(
  file = required_files,
  exists = file.exists(required_files)
)

print(output_check)

if (!all(output_check$exists)) {
  stop("One or more required output files are missing")
}

cat("\nALL REQUIRED OUTPUT FILES EXIST.\n")

# Save key analysis results: quick summary

summary_lines <- c(
  "TCGA-LUAD multi-omics analysis",
  "",
  paste("Matched cohort:", nrow(matched_samples)),
  paste("N0:", sum(matched_samples$nodal_group == "N0")),
  paste("N+:", sum(matched_samples$nodal_group == "Nplus")),
  "",
  paste("RNA genes modeled:", nrow(rna_results)),
  paste(
    "RNA q < 0.05:",
    sum(rna_results$rna_fdr < 0.05, na.rm = TRUE)
  ),
  paste(
    "RNA q < 0.05 and |log2FC| >= 1:",
    sum(
      rna_results$rna_fdr < 0.05 &
        abs(rna_results$rna_log2fc) >= 1,
      na.rm = TRUE
    )
  ),
  "",
  paste(
    "Methylation promoters:",
    nrow(methylation_results)
  ),
  paste(
    "Methylation q < 0.05:",
    sum(methylation_results$meth_fdr < 0.05, na.rm = TRUE)
  ),
  "",
  paste(
    "Genes in integrated analysis:",
    nrow(integration_results)
  ),
  paste(
    "Inverse joint candidates:",
    sum(integration_results$inverse_candidate)
  ),
  "",
  paste(
    "Significant negative methylation-RNA correlations:",
    sum(
      significant_cor &
        correlation_results$partial_r < 0,
      na.rm = TRUE
    )
  ),
  paste(
    "Significant positive methylation-RNA correlations:",
    sum(
      significant_cor &
        correlation_results$partial_r > 0,
      na.rm = TRUE
    )
  ),
  "",
  paste(
    "Matched patients with MAF data:",
    length(unique(maf_matched$patient_id))
  )
)

writeLines(
  summary_lines,
  file.path(
    OUTPUT_DIR,
    "analysis_summary.txt"
  )
)

cat(
  paste(summary_lines, collapse = "\n")
)