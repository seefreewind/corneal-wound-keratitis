# Actual limma empirical Bayes; patient/library/pool/culture is the analysis unit.
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(limma))
x <- read.delim(args[1], check.names=FALSE, stringsAsFactors=FALSE)
meta <- read.delim(args[2], check.names=FALSE, stringsAsFactors=FALSE)
contrasts <- read.delim(args[3], check.names=FALSE, stringsAsFactors=FALSE)
expr <- as.matrix(x[,meta$sample,drop=FALSE]); rownames(expr) <- x$gene_id
stopifnot(all(is.finite(expr)),!anyDuplicated(rownames(expr)))
outputs <- list(); priors <- list()
for(i in seq_len(nrow(contrasts))) {
 c <- contrasts[i,]
 pos <- strsplit(c$positive,";",fixed=TRUE)[[1]]; neg <- strsplit(c$negative,";",fixed=TRUE)[[1]]
 use <- meta$group %in% c(pos,neg)
 if('exclude' %in% names(meta) && c$analysis_set=='trimmed27') use <- use & !tolower(as.character(meta$exclude)) %in% c('true','1')
 m <- meta[use,,drop=FALSE]
 group <- factor(ifelse(m$group %in% pos,'case','control'), levels=c('control','case'))
 design <- model.matrix(~group)
 fit <- lmFit(expr[,use,drop=FALSE],design)
 fit <- eBayes(fit,trend=(args[5]=='TRUE'),robust=FALSE)
 z <- topTable(fit,coef=2,number=Inf,sort.by='none',adjust.method='BH')
 outputs[[i]] <- data.frame(gene_id=rownames(z),contrast=c$contrast,analysis_set=c$analysis_set,
   n_case=sum(group=='case'),n_control=sum(group=='control'),
   log2FC=z$logFC,mean_log2_expression=z$AveExpr,moderated_t=z$t,p_value=z$P.Value,FDR=z$adj.P.Val,
   residual_df=fit$df.residual,total_df=fit$df.total,
   method=if(args[5]=='TRUE')'limma-trend' else 'limma',stringsAsFactors=FALSE)
 priors[[i]] <- data.frame(contrast=c$contrast,analysis_set=c$analysis_set,df_prior=fit$df.prior[1],
   min_s2_prior=min(fit$s2.prior),median_s2_prior=median(fit$s2.prior),max_s2_prior=max(fit$s2.prior))
}
write.table(do.call(rbind,outputs),gzfile(args[4]),sep='\t',row.names=FALSE,quote=FALSE)
write.table(do.call(rbind,priors),paste0(args[4],'.priors.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(c(capture.output(sessionInfo()),paste('limma',packageVersion('limma'))),paste0(args[4],'.session.txt'))
