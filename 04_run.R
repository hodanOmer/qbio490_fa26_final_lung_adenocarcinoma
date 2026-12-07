options(timeout=1800)
set.seed(490)
needed <- c("jsonlite","data.table","limma","DESeq2","ggplot2","gridExtra","digest",
            "minfi","IlluminaHumanMethylation450kanno.ilmn12.hg19")
for (pkg in needed) if (!requireNamespace(pkg,quietly=TRUE)) stop("Missing package: ",pkg)
cfg <- jsonlite::fromJSON("config.json")
data.table::setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","2")))
source("scripts/statistics.R")
source("scripts/02_prepare.R")
source("scripts/03_plots.R")
if (dir.exists("results") && length(list.files("results",recursive=TRUE))) {
    dir.create("previous_runs",showWarnings=FALSE)
    archive <- file.path("previous_runs",paste0("results_",format(Sys.time(),"%Y%m%d_%H%M%S")))
    check(!dir.exists(archive) && file.rename("results",archive),
          "Could not preserve earlier outputs; move them manually before retrying")
    if (file.exists("work/analysis_objects.rds"))
        check(file.rename("work/analysis_objects.rds",file.path(archive,"analysis_objects.rds")),
              "Could not preserve the earlier fitted objects")
}
dir.create("results/qc",recursive=TRUE,showWarnings=FALSE)
dir.create("work",showWarnings=FALSE)
frozen <- jsonlite::fromJSON("metadata/selection_snapshot.json",simplifyVector=FALSE)
check(identical(frozen$config_sha256,digest::digest(file="config.json",algo="sha256")),
      "Config changed after cohort freezing; use a new project directory")
write_tsv(data.frame(file=list.files("scripts",full.names=TRUE),
                    md5=unname(tools::md5sum(list.files("scripts",full.names=TRUE)))),
          "results/source_checksums.tsv")
writeLines(capture.output(sessionInfo()),"results/sessionInfo.txt")
writeLines(jsonlite::toJSON(cfg,auto_unbox=TRUE,pretty=TRUE),"results/config_used.json")
message("Preparing matched assays...")
inputs <- prepare_step4(cfg)
saveRDS(inputs,"work/prepared_inputs.rds",compress=FALSE)
message("Fitting methylation, RNA and matched-patient association models...")
a <- fit_step4(inputs$beta,inputs$counts,inputs$meta,inputs$genes,inputs$probe_counts,cfg)
write_tsv(a$methylation,"results/methylation_all_tested_genes.tsv")
write_tsv(a$rna,"results/rna_all_tested_genes.tsv")
write_tsv(a$integration,"results/integration_all_genes.tsv")
write_tsv(a$integration[a$integration$jointly_fdr_evaluable,,drop=FALSE],
          "results/integration_jointly_fdr_evaluable.tsv")
write_tsv(a$integration[a$integration$inverse_candidate,,drop=FALSE],
          "results/inverse_candidates.tsv")
write_tsv(a$integration[a$integration$concordant_candidate,,drop=FALSE],
          "results/concordant_candidates.tsv")
write_tsv(a$correlation,"results/correlation_all_tested_genes.tsv")
write_tsv(a$rna_filter,"results/qc/rna_gene_filter.tsv")
write_tsv(data.frame(gene_id=a$constant_promoters),"results/qc/constant_promoters.tsv")
write_tsv(data.frame(gene_id=rownames(a$dds),SummarizedExperiment::assays(a$dds)[["cooks"]]),
          "results/qc/rna_cooks_distances.tsv")
saveRDS(a,"work/analysis_objects.rds",compress=FALSE)
plot_step4(a,cfg)
x <- a$integration
c <- a$correlation
sig <- is.finite(c$partial_fdr) & c$partial_fdr<cfg$fdr
report <- c(
    "TCGA-LUAD step 4: actual results from the current run",
    paste("GDC snapshot:",frozen$date_utc),
    paste("Methylation workflow:",frozen$methylation_workflow),
    paste("Matched patients:",nrow(a$meta),"N0:",sum(a$meta$nodal_group=="N0"),
          "N+:",sum(a$meta$nodal_group=="Nplus")),
    paste("Group-comparison covariates:",if(length(cfg$covariates))
          paste(cfg$covariates,collapse=", ") else "none (unadjusted)"),
    paste("Promoter genes in the methylation BH family:",nrow(a$methylation)),
    paste("RNA genes fitted:",nrow(a$rna)),
    paste("RNA genes with nonmissing DESeq2 FDR:",sum(is.finite(a$rna$rna_fdr))),
    paste("Genes in both assay result tables:",nrow(x)),
    paste("Genes evaluable for both assay FDR cutoffs:",sum(x$jointly_fdr_evaluable)),
    paste("Inverse joint-rule candidates:",sum(x$inverse_candidate)),
    paste("Concordant joint-rule candidates:",sum(x$concordant_candidate)),
    paste("Genes in the separate coupling BH family:",nrow(c)),
    paste("Significant negative partial associations:",sum(sig & c$partial_r<0,na.rm=TRUE)),
    paste("Significant positive partial associations:",sum(sig & c$partial_r>0,na.rm=TRUE)),
    "",
    "Promoter beta = arithmetic mean over a fixed complete set of eligible TSS200/TSS1500 probes.",
    "Methylation testing uses log2(beta/(1-beta)) of that gene summary, with declared clipping.",
    "Gene-level results are a NEW testing unit, not a relabeling of the prior CpG analysis.",
    paste("RNA inference uses raw unstranded counts, DESeq2, alpha=",cfg$fdr,
          "and default independent filtering."),
    "Cook's-distance exclusions/NA FDRs remain in the exports; observed counts are not replaced.",
    "Coupling uses log2(DESeq2-normalized count+1) and promoter beta on matched patients.",
    "The partial Pearson/OLS test controls nodal group and the configured covariates.",
    "Normalized counts alone do NOT remove clinical or batch effects.",
    "Each test family is corrected before intersection; intersections have no calibrated joint FDR.",
    "Pooled correlations and opposite group effects are not proof of patient-level conditional coupling.",
    "A coupling association without nodal group effects does not establish the original nodal hypothesis.",
    "Null discoveries are reported honestly; nonsignificance is not proof of zero association.",
    "Profile selection is exploratory in the same cohort; inspect QC and influence before interpretation.",
    "This is observational bulk-tumor analysis and cannot establish methylation-mediated causation.",
    "GDC beta tables are already processed; this workflow does not redo IDAT-level detection/normalization QC.",
    "Do not expect historical counts 448/299/149 or 334263 CpGs to recur in this fresh paired gene-level analysis.")
writeLines(report,"results/REPORT.txt")
writeLines(capture.output(sessionInfo()),"results/sessionInfo.txt")
message(paste(report[1:15],collapse="\n"))
message("COMPLETE. Read results/REPORT.txt and inspect results/figures/.")
