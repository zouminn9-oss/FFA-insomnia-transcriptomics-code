root<-normalizePath(Sys.getenv('FFA_INSOMNIA_WORKSPACE', unset = getwd()));library(limma)
out<-file.path(root,'12_virtual_drug');set.seed(20260928)
for(side in c('hair','psych')){
 path<-if(side=='hair')'14_validation/hair_strata' else '15_statistics/contingency/insomnia'
 E<-readRDS(file.path(root,path,'expression_log2.rds'));m<-read.delim(file.path(root,path,'samples_used.tsv'));stopifnot(identical(colnames(E),m$sample));m$group<-factor(m$group,levels=c('Control','Disease'))
 if(side=='hair')adj<-removeBatchEffect(E,batch=factor(m$stratum),design=model.matrix(~group,m)) else adj<-removeBatchEffect(E,covariates=model.matrix(~age+sex,m)[,-1,drop=FALSE],design=model.matrix(~group,m))
 con<-gzfile(file.path(out,paste0(side,'_covariate_adjusted_log_expression.tsv.gz')),'wt');write.table(data.frame(gene=rownames(adj),adj,check.names=FALSE),con,sep='\t',quote=FALSE,row.names=FALSE);close(con)
 write.table(m,file.path(out,paste0(side,'_signature_samples.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
}
