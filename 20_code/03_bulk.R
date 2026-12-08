args <- commandArgs(trailingOnly=TRUE)
root <- if(length(args)) normalizePath(args[1]) else normalizePath(Sys.getenv('FFA_INSOMNIA_WORKSPACE', unset = getwd()))

suppressPackageStartupMessages({library(limma);library(edgeR);library(data.table);library(jsonlite)})
set.seed(20260928)
read_x <- function(name) {x<-read.delim(gzfile(file.path(root,'01_data/prepared',paste0(name,'.tsv.gz'))),check.names=FALSE,row.names=1);as.matrix(x)}
read_m <- function(acc) read.delim(file.path(root,'02_metadata',paste0(acc,'_samples.tsv')),check.names=FALSE)
write_t <- function(x,p) write.table(x,p,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
summaries <- list()

report <- function(E,meta,design,res,out,label) {
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 res$primary <- res$FDR<0.10 & abs(res$logFC)>=0.5
 res$strict <- res$FDR<0.05 & abs(res$logFC)>=0.5
 res$direction <- ifelse(res$logFC>0,'Up','Down')
 write_t(res,file.path(out,'ranked_statistics.tsv'))
 write_t(res[res$primary,],file.path(out,'DEGs.tsv'))
 write_t(meta,file.path(out,'samples_used.tsv'))
 write_t(data.frame(sample=rownames(design),design,check.names=FALSE),file.path(out,'design.tsv'))
 saveRDS(E,file.path(out,'expression_log2.rds'))
 vars<-apply(E,1,var);pc<-prcomp(t(E[order(vars,decreasing=TRUE)[seq_len(min(5000,nrow(E)))],]),scale.=FALSE)
 v<-100*pc$sdev^2/sum(pc$sdev^2); cols<-ifelse(meta$group=='Disease','#BB4455','#338899')
 pdf(file.path(out,'QC.pdf'),width=8,height=6)
 plot(pc$x[,1],pc$x[,2],col=cols,pch=19,xlab=sprintf('PC1 (%.1f%%)',v[1]),ylab=sprintf('PC2 (%.1f%%)',v[2]),main=label)
 legend('topright',legend=c('Control','Disease'),col=c('#338899','#BB4455'),pch=19,bty='n')
 boxplot(E,outline=FALSE,names=FALSE,col=cols,main=paste(label,'expression distributions'),ylab='log2 expression')
 image(cor(E),col=hcl.colors(50,'Blues'),main=paste(label,'sample correlations'),axes=FALSE)
 plot(res$logFC,-log10(pmax(res$FDR,1e-300)),col=ifelse(res$primary,'#BB4455','#AAAAAA'),pch=16,cex=.5,xlab='log2 fold change',ylab='-log10 BH FDR',main=label)
 abline(h=-log10(.1),v=c(-.5,.5),lty=2);dev.off()
 write_t(data.frame(sample=meta$sample,group=meta$group,pc$x[,1:5]),file.path(out,'PCA.tsv'))
 # Flag extremes for review; these flags never trigger automatic exclusion.
 z<-scale(pc$x[,1:3]);write_t(data.frame(sample=meta$sample,PC_extreme=apply(abs(z)>4,1,any)),file.path(out,'QC_flags.tsv'))
 list(dataset=label,n_control=sum(meta$group=='Control'),n_case=sum(meta$group=='Disease'),tested=nrow(res),primary_up=sum(res$primary & res$logFC>0),primary_down=sum(res$primary & res$logFC<0),strict=sum(res$strict))
}

array_fit <- function(E,meta,out,label,adjust=FALSE) {
 meta$group<-factor(meta$group,levels=c('Control','Disease'));E<-E[,meta$sample,drop=FALSE]
 valid<-rowSums(!is.finite(E))==0
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 write_t(data.frame(gene=rownames(E)[!valid],reason=rep('nonfinite supplied expression',sum(!valid))),file.path(out,'excluded_nonfinite_features.tsv'))
 E<-E[valid,,drop=FALSE]
 if(adjust){meta$age<-as.numeric(meta$age);meta$sex<-factor(meta$Sex);design<-model.matrix(~age+sex+group,meta)} else design<-model.matrix(~group,meta)
 rownames(design)<-meta$sample;stopifnot(qr(design)$rank==ncol(design),all(is.finite(E)))
 fit<-eBayes(lmFit(E,design),trend=TRUE,robust=TRUE)
 tt<-topTable(fit,coef='groupDisease',number=Inf,sort.by='none')
 res<-data.frame(gene=rownames(tt),logFC=tt$logFC,average_expression=tt$AveExpr,statistic=tt$t,PValue=tt$P.Value,FDR=tt$adj.P.Val)
 report(E,meta,design,res,out,label)
}

count_fit <- function(E,meta,out,label,adjust=FALSE) {
 meta$group<-factor(meta$group,levels=c('Control','Disease'));E<-E[,meta$sample,drop=FALSE]
 stopifnot(all(colSums(E)>=1e5))
 if(adjust)design<-model.matrix(~stratum+group,meta) else design<-model.matrix(~group,meta)
 rownames(design)<-meta$sample;stopifnot(qr(design)$rank==ncol(design))
 d<-DGEList(E);keep<-filterByExpr(d,design=design);d<-d[keep,,keep.lib.sizes=FALSE];d<-calcNormFactors(d)
 d<-estimateDisp(d,design,robust=TRUE);fit<-glmQLFit(d,design,robust=TRUE);test<-glmQLFTest(fit,coef=which(colnames(design)=='groupDisease'))
 tt<-topTags(test,n=Inf,sort.by='none')$table
 res<-data.frame(gene=rownames(tt),logFC=tt$logFC,average_expression=tt$logCPM,statistic=sign(tt$logFC)*sqrt(tt$F),PValue=tt$PValue,FDR=tt$FDR)
 dir.create(out,recursive=TRUE,showWarnings=FALSE);write_t(data.frame(sample=rownames(d$samples),d$samples),file.path(out,'library_normalization.tsv'))
 report(cpm(d,log=TRUE,prior.count=2),meta,design,res,out,label)
}

if(Sys.getenv('RUN_PRIMARY','1')=='1') {
E<-read_x('GSE125733_log2normalized');m<-data.frame(sample=colnames(E),group=ifelse(grepl('^HC_',colnames(E)),'Control','Disease'))
summaries$hair_discovery<-array_fit(E,m,file.path(root,'03_bulk_hair/discovery'),'FFA discovery GSE125733')
E<-read_x('GSE97356_counts');m<-read_m('GSE97356');m<-m[m$ptsd %in% c('Current','Never'),];m$sample<-m$title;m$group<-ifelse(m$ptsd=='Current','Disease','Control')
summaries$psych_discovery<-count_fit(E,m,file.path(root,'04_bulk_psych/discovery'),'PTSD discovery GSE97356')
E<-read_x('GSE186075_counts');m<-read_m('GSE186075');m<-m[m[['disease category']] %in% c('Frontal fibrosing alopecia (FFA)','Normal Control (NC)'),];m$sample<-m$geo_accession;m$group<-ifelse(m[['disease category']]=='Normal Control (NC)','Control','Disease')
m$stratum<-factor(ifelse(grepl('^AE',m$title),'AE',ifelse(as.numeric(sub('LP-','',m$title))<200,'LP0','LP2')))
summaries$hair_validation<-count_fit(E,m,file.path(root,'14_validation/hair'),'FFA validation GSE186075')
summaries$hair_validation_strata<-count_fit(E,m,file.path(root,'14_validation/hair_strata'),'FFA validation with sample-ID strata',TRUE)
E<-read_x('GSE81761_log2array');m<-read_m('GSE81761');m<-m[m$timepoint=='Baseline',];m$sample<-m$geo_accession;m$group<-ifelse(m[['case/control']]=='PTSD','Disease','Control')
summaries$psych_validation<-array_fit(E,m,file.path(root,'14_validation/psych'),'PTSD validation GSE81761 baseline',TRUE)
write_json(summaries,file.path(root,'15_statistics/bulk_summary.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(root,'21_environment/sessionInfo.txt'))
print(summaries)
}
