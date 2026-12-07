options(repos=c(CRAN="https://cloud.r-project.org"), timeout=1800)
lib <- Sys.getenv("R_LIBS_USER")
if (!nzchar(lib)) stop("R_LIBS_USER is not set; run through job.sh")
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(lib, .libPaths()))
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", lib=lib)
cran <- c("jsonlite", "data.table", "ggplot2", "gridExtra", "R.utils", "digest")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) install.packages(missing, lib=lib,
    Ncpus=as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2")))
bio <- c("DESeq2", "limma", "minfi", "IlluminaHumanMethylation450kanno.ilmn12.hg19")
missing <- bio[!vapply(bio, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) BiocManager::install(missing, ask=FALSE, update=FALSE, lib=lib,
    Ncpus=as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2")))
all <- c(cran,bio)
stopifnot(all(vapply(all, requireNamespace, logical(1), quietly=TRUE)))
dir.create("metadata", showWarnings=FALSE)
writeLines(capture.output(sessionInfo()), "metadata/install_sessionInfo.txt")
message("Required packages installed in ", lib)
