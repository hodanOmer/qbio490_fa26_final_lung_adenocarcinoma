save_plot <- function(p,name,width=8,height=5) {
    ggplot2::ggsave(file.path("results/figures",paste0(name,".png")),p,
                    width=width,height=height,dpi=300,bg="white")
    ggplot2::ggsave(file.path("results/figures",paste0(name,".pdf")),p,
                    width=width,height=height,bg="white")
}
plot_step4 <- function(a,cfg) {
    if (capabilities("cairo")) options(bitmapType="cairo")
    dir.create("results/figures",recursive=TRUE,showWarnings=FALSE)
    ggplot2::theme_set(ggplot2::theme_bw(base_size=13)+ggplot2::theme(
        text=ggplot2::element_text(colour="black"),
        axis.text=ggplot2::element_text(colour="black"),
        plot.title=ggplot2::element_text(face="bold"),
        panel.grid.minor=ggplot2::element_blank(),legend.position="bottom"))
    n <- as.data.frame(table(a$meta$nodal_group));names(n)<-c("group","n")
    n$group <- factor(n$group,levels=c("N0","Nplus"),labels=c("N0","N+"))
    p <- ggplot2::ggplot(n,ggplot2::aes(group,n))+
        ggplot2::geom_col(fill="grey55",width=.6)+
        ggplot2::geom_text(ggplot2::aes(label=n),vjust=-.4,colour="black")+
        ggplot2::scale_y_continuous(expand=ggplot2::expansion(mult=c(0,.12)))+
        ggplot2::labs(title="Matched primary-tumor cohort",x=NULL,y="Patients")
    save_plot(p,"01_cohort_counts",6,4)
    y <- a$log_rna
    top <- head(order(apply(y,1,var),decreasing=TRUE),1000)
    pc <- prcomp(t(y[top,,drop=FALSE]),center=TRUE,scale.=FALSE)
    fraction <- 100*pc$sdev^2/sum(pc$sdev^2)
    points <- data.frame(pc$x[,1:2,drop=FALSE],group=a$meta$nodal_group,
                         sample_key=a$meta$sample_key)
    p <- ggplot2::ggplot(points,ggplot2::aes(PC1,PC2,shape=group))+
        ggplot2::geom_point(colour="black",alpha=.65,size=2)+
        ggplot2::labs(title="RNA quality overview",shape="Nodal status",
             subtitle="PCA of log2(DESeq2-normalized counts + 1); top 1,000 variable genes",
             x=sprintf("PC1 (%.1f%%)",fraction[1]),y=sprintf("PC2 (%.1f%%)",fraction[2]))
    save_plot(p,"02_rna_pca",8,5)
    write_tsv(points,"results/qc/rna_pca_scores.tsv")
    x <- a$integration
    x$status <- ifelse(x$inverse_candidate,"Inverse candidate",
                ifelse(x$concordant_candidate,"Concordant candidate",
                ifelse(x$jointly_fdr_evaluable,"Other","Assay FDR unavailable")))
    p <- ggplot2::ggplot(x,ggplot2::aes(delta_beta,rna_log2fc))+
        ggplot2::geom_vline(xintercept=c(-cfg$delta_beta_cutoff,cfg$delta_beta_cutoff),
                            linetype=2,colour="grey60")+
        ggplot2::geom_hline(yintercept=c(-cfg$rna_log2fc_cutoff,cfg$rna_log2fc_cutoff),
                            linetype=2,colour="grey60")+
        ggplot2::geom_hline(yintercept=0,colour="grey85")+
        ggplot2::geom_vline(xintercept=0,colour="grey85")+
        ggplot2::geom_point(ggplot2::aes(colour=status),size=1.2,alpha=.65,na.rm=TRUE)+
        ggplot2::scale_colour_manual(values=c("Other"="grey75",
            "Assay FDR unavailable"="grey90","Inverse candidate"="#8A2634",
            "Concordant candidate"="#315D7B"),drop=FALSE)+
        ggplot2::labs(title="Nodal-group methylation and RNA effects",colour=NULL,
            subtitle=sprintf("Inverse candidates: %d; concordant candidates: %d",
                      sum(x$inverse_candidate),sum(x$concordant_candidate)),
            x="Promoter beta coefficient (N+ minus N0)",
            y="RNA log2 fold change (N+ / N0)")
    save_plot(p,"03_methylation_RNA_effects",9,5.5)
    categories <- c("Inverse hyper/down","Inverse hypo/up",
                     "Concordant hyper/up","Concordant hypo/down")
    counts <- data.frame(category=categories,
        n=vapply(categories,function(z)sum(x$pattern==z),integer(1)))
    counts$category <- factor(counts$category,levels=rev(categories))
    p <- ggplot2::ggplot(counts,ggplot2::aes(category,n))+
        ggplot2::geom_col(fill="grey55",width=.6)+ggplot2::coord_flip()+
        ggplot2::geom_text(ggplot2::aes(label=n),hjust=-.2,colour="black")+
        ggplot2::scale_y_continuous(limits=c(0,max(1,counts$n)*1.2))+
        ggplot2::labs(title="Actual joint-rule discovery counts",x=NULL,y="Genes",
            subtitle="Both assay FDRs and both magnitude cutoffs; all directions retained")
    save_plot(p,"04_discovery_counts",9,4.5)
    c <- a$correlation
    significant <- is.finite(c$partial_fdr) & c$partial_fdr<cfg$fdr
    cs <- data.frame(direction=c("Negative association","Positive association",
                                  "Not detected or untestable"),
        n=c(sum(significant & c$partial_r<0,na.rm=TRUE),
            sum(significant & c$partial_r>0,na.rm=TRUE),sum(!significant)))
    p <- ggplot2::ggplot(cs,ggplot2::aes(direction,n))+
        ggplot2::geom_col(fill="grey55",width=.6)+ggplot2::coord_flip()+
        ggplot2::geom_text(ggplot2::aes(label=n),hjust=-.2,colour="black")+
        ggplot2::scale_y_continuous(expand=ggplot2::expansion(mult=c(0,.15)))+
        ggplot2::labs(title="Matched-patient methylation–RNA associations",x=NULL,y="Genes",
            subtitle="Partial Pearson tests control nodal group and configured covariates; BH FDR")
    save_plot(p,"05_correlation_summary",9,4.5)

    methylation <- a$methylation
    methylation$fdr_score <- -log10(pmax(methylation$meth_fdr,.Machine$double.xmin))
    p <- ggplot2::ggplot(methylation,ggplot2::aes(meth_m_effect,fdr_score))+
        ggplot2::geom_vline(xintercept=0,colour="grey85")+
        ggplot2::geom_hline(yintercept=-log10(cfg$fdr),linetype=2,colour="grey60")+
        ggplot2::geom_point(colour="grey45",size=1.2,alpha=.55,na.rm=TRUE)+
        ggplot2::labs(title="Differential promoter methylation by nodal status",
            x="Promoter M-value coefficient (N+ minus N0)",y="−log10(Methylation BH FDR)")
    save_plot(p,"06_promoter_methylation_volcano",8,5)

    rna <- a$rna
    rna$fdr_score <- -log10(pmax(rna$rna_fdr,.Machine$double.xmin))
    rna$passes_cutoffs <- is.finite(rna$rna_fdr) & rna$rna_fdr < cfg$fdr &
        abs(rna$rna_log2fc) >= cfg$rna_log2fc_cutoff
    p <- ggplot2::ggplot(rna,ggplot2::aes(rna_log2fc,fdr_score))+
        ggplot2::geom_vline(xintercept=c(-cfg$rna_log2fc_cutoff,cfg$rna_log2fc_cutoff),
                            linetype=2,colour="grey60")+
        ggplot2::geom_hline(yintercept=-log10(cfg$fdr),linetype=2,colour="grey60")+
        ggplot2::geom_point(ggplot2::aes(colour=passes_cutoffs),size=1.2,alpha=.55,na.rm=TRUE)+
        ggplot2::scale_colour_manual(values=c("FALSE"="grey65","TRUE"="#8A2634"),guide="none")+
        ggplot2::labs(title="Differential RNA expression by nodal status",
            x="RNA log2 fold change (N+ / N0)",y="−log10(RNA BH FDR)")
    save_plot(p,"07_rna_volcano",8,5)

    # Deterministic exploratory examples. No gene is forced when all tests are negative.
    joint <- x[x$pass_joint_rule,,drop=FALSE]
    if (nrow(joint)) {
        joint <- joint[order(pmax(joint$meth_fdr,joint$rna_fdr),joint$gene_id),]
        selected <- head(joint$gene_id,as.integer(cfg$top_profiles))
        reason <- "Joint group-effect candidate; same-cohort exploratory selection"
    } else {
        valid <- which(significant)
        valid <- valid[order(c$partial_fdr[valid],c$gene_id[valid])]
        selected <- head(c$gene_id[valid],min(1L,as.integer(cfg$top_profiles)))
        reason <- "Coupling example only; zero joint group-effect discoveries"
    }
    write_tsv(data.frame(gene_id=selected,selection_reason=rep(reason,length(selected))),
              "results/profile_selection.tsv")
    for (gene in selected) {
        row <- x[x$gene_id==gene,,drop=FALSE]
        cr <- c[c$gene_id==gene,,drop=FALSE]
        dat <- data.frame(sample_key=a$meta$sample_key,
            nodal_group=factor(a$meta$nodal_group,levels=c("N0","Nplus"),labels=c("N0","N+")),
            beta=as.numeric(a$beta[gene,]),log_rna=as.numeric(a$log_rna[gene,]))
        q <- qr(a$design)
        dat$beta_residual <- qr.resid(q,dat$beta)
        dat$rna_residual <- qr.resid(q,dat$log_rna)
        symbol <- row$gene_symbol[1]
        title <- paste(symbol,gene)
        jitter <- ggplot2::position_jitter(width=.12,height=0,seed=490)
        p1 <- ggplot2::ggplot(dat,ggplot2::aes(nodal_group,beta))+
            ggplot2::geom_boxplot(outlier.shape=NA,fill="grey92")+
            ggplot2::geom_point(position=jitter,alpha=.45,size=1,colour="black")+
            ggplot2::labs(title="Promoter methylation",x=NULL,y="Mean promoter beta")
        p2 <- ggplot2::ggplot(dat,ggplot2::aes(nodal_group,log_rna))+
            ggplot2::geom_boxplot(outlier.shape=NA,fill="grey92")+
            ggplot2::geom_point(position=jitter,alpha=.45,size=1,colour="black")+
            ggplot2::labs(title="RNA expression",x=NULL,y="log2(normalized count + 1)")
        p3 <- ggplot2::ggplot(dat,ggplot2::aes(beta,log_rna,shape=nodal_group))+
            ggplot2::geom_point(alpha=.55,colour="black")+
            ggplot2::labs(title=sprintf("Pooled r = %.2f",cr$pooled_r),shape="Nodal status",
                          x="Promoter beta",y="log2(normalized count + 1)")
        p4 <- ggplot2::ggplot(dat,ggplot2::aes(beta_residual,rna_residual,shape=nodal_group))+
            ggplot2::geom_point(alpha=.55,colour="black")+
            ggplot2::geom_smooth(ggplot2::aes(group=1),method="lm",formula=y~x,
                                se=FALSE,colour="black",linewidth=.5)+
            ggplot2::labs(title=sprintf("Partial r = %.2f; FDR = %.3g",cr$partial_r,cr$partial_fdr),
                          shape="Nodal status",x="Methylation residual",y="RNA residual")
        grob <- gridExtra::arrangeGrob(p1,p2,p3,p4,ncol=2,
            top=grid::textGrob(title,gp=grid::gpar(col="black",fontsize=15)))
        save_plot(grob,paste0("profile_",gene),11,8)
        write_tsv(dat,file.path("results/profiles",paste0(gene,"_patient_values.tsv")))
        # Flag influence on the conditional association; never remove samples automatically.
        fit <- lm(dat$log_rna~dat$beta+a$design[,-1,drop=FALSE])
        write_tsv(data.frame(sample_key=dat$sample_key,cooks_distance=cooks.distance(fit)),
                  file.path("results/profiles",paste0(gene,"_influence.tsv")))
    }
}
