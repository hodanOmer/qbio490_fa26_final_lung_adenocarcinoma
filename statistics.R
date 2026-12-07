check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call.=FALSE)
write_tsv <- function(x, path) {
    dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
    data.table::fwrite(x, path, sep="\t", na="NA", quote=FALSE)
}
read_tsv <- function(path) as.data.frame(data.table::fread(path, na.strings=c("", "NA")))
beta_to_m <- function(x, eps) log2(pmin(pmax(x,eps),1-eps)/(1-pmin(pmax(x,eps),1-eps)))
bh <- function(p) p.adjust(p, method="BH", n=length(p))

design_matrix <- function(meta, covariates=character()) {
    covariates <- as.character(unlist(covariates, use.names=FALSE))
    check(all(covariates %in% names(meta)), "A configured covariate is absent")
    check(!any(covariates %in% c("nodal_group","pathologic_stage","stage")),
          "Do not duplicate N status or routinely adjust for overall stage")
    meta$nodal_group <- factor(meta$nodal_group, levels=c("N0","Nplus"))
    check(!anyNA(meta$nodal_group), "Missing or invalid nodal classification")
    for (name in covariates) {
        if (!is.numeric(meta[[name]]) || name %in% c("sex","smoking","batch"))
            meta[[name]] <- factor(meta[[name]])
        check(!anyNA(meta[[name]]), paste("Missing covariate after filtering:",name))
    }
    form <- reformulate(c(covariates,"nodal_group"))
    z <- model.matrix(form, meta)
    check(nrow(z)==nrow(meta), "A model row was silently dropped")
    check(qr(z)$rank == ncol(z), "Model design is rank deficient")
    check(nrow(z)-ncol(z) >= 3, "Too few residual degrees of freedom")
    list(meta=meta, formula=form, matrix=z,
         index=match("nodal_groupNplus",colnames(z)))
}

# Row-wise partial Pearson correlations and ordinary least-squares slopes.
# Z includes an intercept, nodal group and the configured clinical covariates.
# Testing is done for ALL common eligible genes, never only DE candidates.
coupling_tests <- function(beta, log_rna, z, covariate_adjusted=TRUE) {
    check(identical(dim(beta),dim(log_rna)), "Coupling matrices have different dimensions")
    check(identical(dimnames(beta),dimnames(log_rna)), "Coupling IDs are misaligned")
    q <- qr(z)
    x <- qr.resid(q,t(beta)); y <- qr.resid(q,t(log_rna))
    xx <- colSums(x*x); yy <- colSums(y*y); xy <- colSums(x*y)
    df <- nrow(z)-q$rank-1
    check(df >= 2, "Too few degrees of freedom for coupling regression")
    good <- xx>1e-12 & yy>1e-12
    r <- p <- slope <- lo <- hi <- rep(NA_real_,nrow(beta))
    r[good] <- pmin(1,pmax(-1,xy[good]/sqrt(xx[good]*yy[good])))
    statistic <- r[good]*sqrt(df/pmax(1-r[good]^2,1e-15))
    p[good] <- 2*pt(-abs(statistic),df=df)
    slope[good] <- xy[good]/xx[good]
    sse <- pmax(0,yy[good]-xy[good]^2/xx[good])
    se <- sqrt(sse/df/xx[good])
    lo[good] <- slope[good]-qt(.975,df)*se
    hi[good] <- slope[good]+qt(.975,df)*se
    data.frame(gene_id=rownames(beta), r=r, p=p, fdr=bh(p),
        slope_per_0.10_beta=.1*slope, ci_low=.1*lo, ci_high=.1*hi,
        n=ncol(beta), df=df, adjusted_for_nodal_status=covariate_adjusted)
}

classify_group_pattern <- function(x,cfg) {
    good <- is.finite(x$meth_fdr) & is.finite(x$rna_fdr) &
            is.finite(x$delta_beta) & is.finite(x$rna_log2fc)
    x$jointly_fdr_evaluable <- good
    x$pass_both_assay_fdr <- good & x$meth_fdr<cfg$fdr & x$rna_fdr<cfg$fdr
    x$pass_joint_rule <- x$pass_both_assay_fdr &
        abs(x$delta_beta)>=cfg$delta_beta_cutoff &
        abs(x$rna_log2fc)>=cfg$rna_log2fc_cutoff
    x$pattern <- ifelse(good,"No joint-rule pass","Assay FDR unavailable")
    pass <- which(x$pass_joint_rule)
    for (j in pass) x$pattern[j] <- if (x$delta_beta[j]>0) {
        if (x$rna_log2fc[j]<0) "Inverse hyper/down" else "Concordant hyper/up"
    } else {
        if (x$rna_log2fc[j]>0) "Inverse hypo/up" else "Concordant hypo/down"
    }
    x$inverse_candidate <- x$pass_joint_rule & grepl("^Inverse",x$pattern)
    x$concordant_candidate <- x$pass_joint_rule & grepl("^Concordant",x$pattern)
    x
}

fit_step4 <- function(beta, counts, meta, genes, probe_counts, cfg) {
    check(identical(colnames(beta),meta$sample_key), "Methylation/sample order mismatch")
    check(identical(colnames(counts),meta$sample_key), "RNA/sample order mismatch")
    check(all(is.finite(beta)) && all(beta>=0 & beta<=1), "Invalid promoter beta values")
    check(all(is.finite(counts)) && all(counts>=0) && all(counts==round(counts)) &&
          max(counts)<=.Machine$integer.max, "RNA must be nonnegative raw integer counts")
    dm <- design_matrix(meta,cfg$covariates)
    check(!is.na(dm$index), "N+ versus N0 coefficient is absent")
    z <- dm$matrix; meta <- dm$meta
    check(all(table(meta$nodal_group)>=cfg$min_group_n), "Insufficient patients in a group")
    storage.mode(counts) <- "integer"
    check(all(colSums(counts)>0), "An RNA sample has an empty library")
    minimum_samples <- if (identical(cfg$rna_min_samples,"smaller_group"))
        min(table(meta$nodal_group)) else as.integer(cfg$rna_min_samples)
    keep_rna <- rowSums(counts>=cfg$rna_min_count)>=minimum_samples
    check(sum(keep_rna)>=10, "Too few genes pass the predefined RNA count filter")
    m <- beta_to_m(beta,cfg$beta_clip)
    variable <- apply(m,1,var)>1e-12
    beta <- beta[variable,,drop=FALSE]; m <- m[variable,,drop=FALSE]
    check(nrow(m)>=10, "Too few variable promoter summaries for limma")
    mf <- limma::eBayes(limma::lmFit(m,z))
    bf <- limma::lmFit(beta,z)
    methylation <- data.frame(gene_id=rownames(beta),
        n_promoter_probes=as.integer(probe_counts[rownames(beta)]),
        meth_m_effect=mf$coefficients[,dm$index],
        meth_p=mf$p.value[,dm$index],
        meth_fdr=bh(mf$p.value[,dm$index]),
        delta_beta=bf$coefficients[,dm$index])
    dds <- DESeq2::DESeqDataSetFromMatrix(countData=counts[keep_rna,,drop=FALSE],
        colData=meta,design=dm$formula)
    # Keep observed counts unchanged; extreme Cook's-distance cases may get NA p-values.
    dds <- DESeq2::DESeq(dds,quiet=TRUE,parallel=FALSE,minReplicatesForReplace=Inf)
    rr <- as.data.frame(DESeq2::results(dds,
        contrast=c("nodal_group","Nplus","N0"),alpha=cfg$fdr))
    rna <- data.frame(gene_id=rownames(rr),baseMean=rr$baseMean,
        rna_log2fc=rr$log2FoldChange,rna_lfc_se=rr$lfcSE,
        rna_p=rr$pvalue,rna_fdr=rr$padj)
    normalized <- DESeq2::counts(dds,normalized=TRUE)
    log_rna <- log2(normalized+1)
    common <- sort(intersect(rownames(beta),rownames(log_rna)))
    check(length(common)>=2,"Too few common genes for integration")
    b <- beta[common,,drop=FALSE]; y <- log_rna[common,,drop=FALSE]
    adjusted <- coupling_tests(b,y,z,TRUE)
    pooled <- coupling_tests(b,y,matrix(1,nrow(z),1),FALSE)
    names(pooled)[names(pooled) %in% c("r","p","fdr")] <- c("pooled_r","pooled_p","pooled_fdr")
    correlation <- merge(adjusted,pooled[,c("gene_id","pooled_r","pooled_p","pooled_fdr")],by="gene_id")
    names(correlation)[names(correlation) %in% c("r","p","fdr")] <- c("partial_r","partial_p","partial_fdr")
    merged <- merge(methylation,rna,by="gene_id",all=FALSE)
    merged <- merge(merged,genes[,c("gene_id","gene_symbol")],by="gene_id",all.x=TRUE)
    merged <- classify_group_pattern(merged,cfg)
    merged <- merge(merged,correlation,by="gene_id",all.x=TRUE)
    list(methylation=methylation,rna=rna,integration=merged,correlation=correlation,
         beta=beta,log_rna=log_rna,dds=dds,meta=meta,design=z,
         rna_filter=data.frame(gene_id=rownames(counts),pass=keep_rna),
         constant_promoters=names(variable)[!variable])
}
