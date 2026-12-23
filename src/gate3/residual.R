args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(limma))
x <- read.delim(args[1],check.names=FALSE)
d <- read.delim(args[2],check.names=FALSE,stringsAsFactors=FALSE)
d <- d[d$cohort==args[3],,drop=FALSE]
sets <- unique(d[,c('contrast','analysis_set','model')])
outputs <- list(); diagnostics <- list()
for(i in seq_len(nrow(sets))) {
 s <- sets[i,]; z <- d[d$contrast==s$contrast & d$analysis_set==s$analysis_set & d$model==s$model,,drop=FALSE]
 columns <- c('Intercept','Infection_Group')
 if(s$model!='Model0') columns <- c(columns,'B_Neutrophil_Myeloid','B_Tcell_Lymphoid')
 if(s$model %in% c('Model2','Model2_sens')) columns <- c(columns,'WoundScore_Core613')
 if(s$model=='Model2_sens') columns <- c(columns,'B_Epithelium','B_Stroma')
 design <- as.matrix(z[,columns,drop=FALSE]); rownames(design) <- z$sample
 stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design))
 expr <- as.matrix(x[,z$sample,drop=FALSE]); rownames(expr) <- x$gene_id
 warnings_seen <- character()
 fit <- withCallingHandlers(eBayes(lmFit(expr,design),trend=(args[3]=='gse241715'),robust=FALSE),
   warning=function(e){warnings_seen <<- c(warnings_seen,conditionMessage(e));invokeRestart('muffleWarning')})
 tt <- topTable(fit,coef='Infection_Group',number=Inf,sort.by='none',adjust.method='BH')
 outputs[[i]] <- data.frame(cohort=args[3],contrast=s$contrast,analysis_set=s$analysis_set,model=s$model,
   gene_id=rownames(tt),log2FC=tt$logFC,moderated_t=tt$t,p_value=tt$P.Value,FDR=tt$adj.P.Val,
   residual_df=fit$df.residual,total_df=fit$df.total,n_samples=nrow(design),n_parameters=ncol(design),
   method=if(args[3]=='gse241715')'limma-trend' else 'limma')
 diagnostics[[i]] <- data.frame(contrast=s$contrast,analysis_set=s$analysis_set,model=s$model,df_prior=fit$df.prior[1],
   min_s2_prior=min(fit$s2.prior),median_s2_prior=median(fit$s2.prior),max_s2_prior=max(fit$s2.prior),warnings=paste(unique(warnings_seen),collapse=';'))
}
write.table(do.call(rbind,outputs),gzfile(args[4]),sep='\t',quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,diagnostics),paste0(args[4],'.priors.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(c(capture.output(sessionInfo()),paste('limma',packageVersion('limma'))),paste0(args[4],'.session.txt'))
