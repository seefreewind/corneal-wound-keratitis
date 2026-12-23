library(limma)
library(parallel)
out <- 'results/gate5/'
fetch <- function(g,n) read.delim(paste0("results/gate",g,"/",n),check.names=FALSE,stringsAsFactors=FALSE)
save_tab <- function(x,n) write.table(x,paste0(out,n,'.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
tiers <- fetch(1,'cross_species_wound_program_tiers.tsv')
designs <- fetch(3,'model_design_matrices.tsv.gz')
markers <- fetch(3,'biomarker_confounding_audit.tsv')
B <- 1000L
set.seed(513059)
options(warn=1)
map <- function(ids,fn) {
  ans <- mclapply(ids,fn,mc.cores=4L,mc.set.seed=FALSE)
  stopifnot(all(vapply(ans,is.data.frame,logical(1))))
  do.call(rbind,ans)
}
for (tag in c('gse58291','gse241715')) {
  trend <- tag=='gse241715'
  contrast_name <- if(trend) 'BacterialFungal_vs_Control' else 'Combined_Infection_vs_Control'
  aset <- if(trend) 'all' else 'trimmed27'
  z <- subset(designs,cohort==tag & contrast==contrast_name & analysis_set==aset & model=='Model2')
  X <- as.matrix(z[,c('Intercept','Infection_Group','B_Neutrophil_Myeloid','B_Tcell_Lymphoid','WoundScore_Core613')])
  mat <- fetch(2,paste0(tag,'_expression.tsv.gz'))
  Y <- as.matrix(mat[,z$sample])
  rownames(Y) <- mat$gene_id
  meta <- fetch(2,paste0(tag,'_samples.tsv'))
  group <- meta$group[match(z$sample,meta$sample)]
  stopifnot(all((group!='Control')==X[,2]))
  w <- tiers[match(rownames(Y),tiers$hsapiens),]
  eligible <- !is.na(w$hsapiens)
  core <- which(w$primary_tier %in% c('Tier_1A','Tier_1B'))
  direction <- as.numeric(w$program_direction)
  up <- core[direction[core]==1]
  down <- core[direction[core]== -1]
  ranks <- apply(Y,2,rank)/nrow(Y)
  score <- function(omit=0L) {
    u <- setdiff(up,omit)
    d <- setdiff(down,omit)
    raw <- colMeans(ranks[u,,drop=FALSE])-colMeans(ranks[d,,drop=FALSE])
    (raw-mean(raw))/sqrt(mean((raw-mean(raw))^2))
  }
  stopifnot(max(abs(score()-X[,5]))<1e-8)
  fit <- function(y,x) eBayes(lmFit(y,x),trend=trend)
  ci <- function(f,idx) {
    b <- f$coefficients[idx,2]
    se <- f$stdev.unscaled[idx,2]*sqrt(f$s2.post[idx])
    h <- qt(.975,f$df.total[idx])*se
    data.frame(gene_id=rownames(Y)[idx],beta=unname(b),se=unname(se),lower=unname(b-h),upper=unname(b+h))
  }
  old <- fetch(3,paste0(tag,'_residual_models.tsv.gz'))
  old <- subset(old,contrast==contrast_name & analysis_set==aset)
  models <- list()
  for (m in 0:2) {
    f <- fit(Y,X[,1:c(2,4,5)[m+1]])
    a <- subset(old,model==paste0('Model',m))
    idx <- match(rownames(Y),a$gene_id)
    stopifnot(max(abs(f$coefficients[,2]-a$log2FC[idx]))<1e-7,max(abs(p.adjust(f$p.value[,2],'BH')-a$FDR[idx]))<1e-7)
    models[[m+1]] <- data.frame(model=m,ci(f,seq_len(nrow(Y))),FDR=p.adjust(f$p.value[,2],'BH'))
  }
  save_tab(do.call(rbind,models),paste0(tag,'_intervals'))
  count <- function(beta,q) {
    hit <- eligible & abs(beta)>=1 & q<.05
    inside <- core[hit[core]]
    same <- sum(sign(beta[inside])==direction[inside])
    data.frame(DEG=sum(hit),overlap=length(inside),same=same,overlap_pct=100*length(inside)/sum(hit),same_pct=100*same/length(inside))
  }
  baseline <- count(models[[1]]$beta,models[[1]]$FDR)
  print(baseline)
  stopifnot(baseline$same==if(trend)136 else 133)
  strata <- split(seq_len(ncol(Y)),group)
  draws <- replicate(B,unlist(lapply(strata,function(s) sample(s,length(s),replace=TRUE)),use.names=FALSE))
  save_tab(as.data.frame(t(draws)),paste0(tag,'_draws'))
  boot <- map(seq_len(B),function(i){
    j <- draws[,i]
    seen <- character()
    f <- withCallingHandlers(fit(Y[,j],X[j,1:2]),warning=function(e){seen<<-c(seen,conditionMessage(e));invokeRestart('muffleWarning')})
    data.frame(draw=i,count(f$coefficients[,2],p.adjust(f$p.value[,2],'BH')),warnings=paste(unique(seen),collapse=' | '))
  })
  save_tab(boot,paste0(tag,'_bootstrap'))
  print(sapply(boot[,5:6],quantile,c(.025,.5,.975),na.rm=TRUE))
  loo <- map(core,function(i){
    x <- X
    x[,5] <- score(i)
    stopifnot(qr(x)$rank==5)
    f <- fit(Y,x)
    data.frame(symbol=w$human_symbol[i],ci(f,i),original=models[[3]]$beta[i],baseline=models[[1]]$beta[i],panel=rownames(Y)[i] %in% markers$gene_id)
  })
  loo$delta <- loo$beta-loo$original
  save_tab(loo,paste0(tag,'_omit_self'))
  print(quantile(abs(loo$delta)))
  print(subset(loo,symbol=='S100A8'))
}
writeLines(capture.output(sessionInfo()),paste0(out,'session.txt'))
