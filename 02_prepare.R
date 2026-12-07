read_star <- function(path) {
    x <- as.data.frame(data.table::fread(path,skip="gene_id",showProgress=FALSE))
    check(all(c("gene_id","gene_name","unstranded") %in% names(x)),
          paste("STAR header not recognized:",path))
    x <- x[grepl("^ENSG[0-9]+",x$gene_id),,drop=FALSE]
    x$gene_id <- sub("\\.[0-9]+$","",x$gene_id)
    check(!anyDuplicated(x$gene_id),"Duplicate Ensembl gene IDs after version removal")
    check(is.numeric(x$unstranded),"STAR unstranded counts are not numeric")
    x
}

read_beta <- function(path) {
    first <- unlist(data.table::fread(file=path,sep="\t",header=FALSE,nrows=1L,
        colClasses="character",showProgress=FALSE),use.names=FALSE)
    canonical <- tolower(gsub("[^A-Za-z0-9]","",first))
    pi <- which(canonical %in% c("compositeelementref","compositeelement","probeid","ilmnid","idref"))
    bi <- which(canonical %in% c("betavalue","betavalues","beta"))
    has_header <- length(pi)==1L && length(bi)==1L
    if (!has_header) {
        # GDC SeSAMe beta files place the probe and beta value on every row.
        probe_id <- "^(cg[0-9]+|ch[.][^[:space:]]+|rs[0-9]+)$"
        check(length(first)==2L && isTRUE(grepl(probe_id,first[1L])),
              paste("Unknown methylation format in",path,"First row:",paste(first,collapse=", ")))
        pi <- 1L
        bi <- 2L
    }
    x <- as.data.frame(data.table::fread(file=path,sep="\t",header=has_header,select=c(pi,bi),
        na.strings=c("NA","N/A","NaN","nan",""),showProgress=FALSE))
    names(x) <- c("cpg","beta")
    x$cpg <- as.character(x$cpg)
    check(!anyDuplicated(x$cpg),paste("Duplicate CpG IDs in",path))
    check(is.numeric(x$beta),paste("Beta values not numeric in",path))
    check(!any(is.infinite(x$beta)) && all(x$beta[is.finite(x$beta)]>=0 &
          x$beta[is.finite(x$beta)]<=1),paste("Invalid beta range in",path))
    setNames(x$beta,x$cpg)
}

read_450k_annotation <- function() {
    pkg <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
    annotation <- new.env(parent=emptyenv())
    utils::data(list=pkg,package=pkg,envir=annotation)
    as.data.frame(minfi::getAnnotation(get(pkg,envir=annotation,inherits=FALSE)))
}

promoter_annotation <- function(genes,cfg) {
    a <- read_450k_annotation()
    check(all(c("UCSC_RefGene_Name","UCSC_RefGene_Group","chr") %in% names(a)),
          "450k annotation columns changed")
    a$cpg <- rownames(a)
    split_genes <- strsplit(ifelse(is.na(a$UCSC_RefGene_Name),"",a$UCSC_RefGene_Name),";",fixed=TRUE)
    gene_symbol <- vapply(split_genes,function(x) {
        x <- unique(trimws(x[nzchar(x)]))
        if (length(x)==1) x else NA_character_
    },character(1))
    group <- ifelse(is.na(a$UCSC_RefGene_Group),"",a$UCSC_RefGene_Group)
    promoter <- grepl("(^|;)(TSS200|TSS1500)(;|$)",group)
    keep <- !is.na(gene_symbol) & promoter & grepl("^cg[0-9]+$",a$cpg)
    if (isTRUE(cfg$autosomes_only)) keep <- keep & a$chr %in% paste0("chr",1:22)
    if (isTRUE(cfg$drop_cpg_sbe_snps)) {
        check(all(c("CpG_rs","SBE_rs") %in% names(a)),"SNP annotation columns changed")
        has_snp <- function(x) !is.na(x) & nzchar(trimws(as.character(x))) & x!="NA"
        keep <- keep & !has_snp(a$CpG_rs) & !has_snp(a$SBE_rs)
    }
    if (nzchar(cfg$blacklist_tsv)) {
        bad <- read_tsv(cfg$blacklist_tsv)
        check("cpg" %in% names(bad),"Blacklist needs a cpg column")
        keep <- keep & !a$cpg %in% bad$cpg
    }
    # RNA symbols that refer to multiple Ensembl genes are excluded, not merged.
    mapping <- unique(genes[,c("gene_id","gene_symbol")])
    count <- table(mapping$gene_symbol)
    mapping <- mapping[!is.na(mapping$gene_symbol) & nzchar(mapping$gene_symbol) &
                       mapping$gene_symbol %in% names(count[count==1]),,drop=FALSE]
    selected <- data.frame(cpg=a$cpg[keep],gene_symbol=gene_symbol[keep])
    selected <- merge(selected,mapping,by="gene_symbol",all=FALSE)
    check(!anyDuplicated(selected$cpg),"Ambiguous probe-to-gene mapping remains")
    write_tsv(data.frame(cpg=a$cpg,eligible_annotation=keep,gene_symbol=gene_symbol),
              "results/qc/annotation_eligibility.tsv")
    selected
}

prepare_step4 <- function(cfg) {
    check(file.exists("metadata/download_complete.json"),"Download/checksum stage is incomplete")
    meta <- read_tsv("metadata/cohort.tsv")
    files <- read_tsv("metadata/selected_files.tsv")
    covariates <- as.character(unlist(cfg$covariates,use.names=FALSE))
    check(all(covariates %in% names(meta)),"Configured covariates are absent from cohort.tsv")
    if (length(covariates)) {
        valid <- complete.cases(meta[,covariates,drop=FALSE])
        write_tsv(meta[!valid,,drop=FALSE],"results/qc/covariate_exclusions.tsv")
        meta <- meta[valid,,drop=FALSE]
    }
    meta <- meta[order(meta$patient_id),,drop=FALSE]
    check(!anyDuplicated(meta$patient_id) && !anyDuplicated(meta$sample_key),
          "Analysis cohort is not one paired primary sample per patient")
    check(all(table(factor(meta$nodal_group,levels=c("N0","Nplus")))>=cfg$min_group_n),
          "Insufficient patients after covariate filtering")
    rownames(meta) <- meta$sample_key
    paths <- function(assay) {
        x <- files[files$assay==assay,,drop=FALSE]
        check(!anyDuplicated(x$sample_key),paste("Duplicate",assay,"sample keys"))
        j <- match(meta$sample_key,x$sample_key)
        check(!anyNA(j),paste("Missing",assay,"sample manifest record"))
        check(all(file.exists(x$local_path[j])),paste("Missing",assay,"files"))
        x$local_path[j]
    }
    rna_paths <- paths("rna"); methyl_paths <- paths("methylation")
    first <- read_star(rna_paths[1])
    genes <- data.frame(gene_id=first$gene_id,gene_symbol=first$gene_name)
    counts <- matrix(NA_real_,nrow(first),nrow(meta),
                     dimnames=list(first$gene_id,meta$sample_key))
    for (i in seq_along(rna_paths)) {
        x <- if (i==1) first else read_star(rna_paths[i])
        j <- match(genes$gene_id,x$gene_id)
        check(!anyNA(j) && nrow(x)==nrow(genes),"RNA files have inconsistent gene universes")
        check(identical(as.character(x$gene_name[j]),as.character(genes$gene_symbol)),
              "RNA gene-symbol annotation differs between files")
        counts[,i] <- x$unstranded[j]
    }
    anno <- promoter_annotation(genes,cfg)
    good <- anno$cpg
    # First pass fixes ONE complete-probe set for every retained patient.
    for (i in seq_along(methyl_paths)) {
        b <- read_beta(methyl_paths[i])
        good <- intersect(good,names(b)[is.finite(b)])
        if (i%%25==0) message("Probe completeness pass: ",i,"/",length(methyl_paths))
    }
    anno <- anno[anno$cpg %in% good,,drop=FALSE]
    n_probes <- table(anno$gene_id)
    genes_keep <- sort(names(n_probes[n_probes>=cfg$min_promoter_probes]))
    anno <- anno[anno$gene_id %in% genes_keep,,drop=FALSE]
    check(length(genes_keep)>=10,"Too few genes after promoter filtering")
    anno <- anno[order(anno$gene_id,anno$cpg),,drop=FALSE]
    n_probes <- table(anno$gene_id)
    beta <- matrix(NA_real_,length(genes_keep),nrow(meta),
                    dimnames=list(genes_keep,meta$sample_key))
    for (i in seq_along(methyl_paths)) {
        b <- read_beta(methyl_paths[i])[anno$cpg]
        sums <- rowsum(matrix(as.numeric(b),ncol=1),group=anno$gene_id,reorder=TRUE)
        beta[,i] <- sums[genes_keep,1]/as.numeric(n_probes[genes_keep])
        if (i%%25==0) message("Promoter summarization: ",i,"/",length(methyl_paths))
    }
    check(all(is.finite(beta)),"Nonfinite promoter summaries after completeness filtering")
    write_tsv(meta,"results/qc/analysis_cohort.tsv")
    write_tsv(anno,"results/qc/retained_promoter_cpg_map.tsv")
    write_tsv(data.frame(gene_id=names(n_probes),n_promoter_probes=as.integer(n_probes)),
              "results/qc/promoter_probe_counts.tsv")
    write_tsv(data.frame(sample_key=meta$sample_key,library_size=colSums(counts)),
              "results/qc/rna_library_sizes.tsv")
    list(beta=beta,counts=counts,meta=meta,genes=genes,
         probe_counts=n_probes,config=cfg,
         manifest_md5=unname(tools::md5sum("metadata/selected_files.tsv")))
}
