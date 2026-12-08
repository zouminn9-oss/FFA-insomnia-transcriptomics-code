root<-normalizePath(Sys.getenv('FFA_INSOMNIA_WORKSPACE', unset = getwd()));suppressPackageStartupMessages({library(limma);library(GSVA);library(BiocParallel);library(pracma)})
register(SerialParam());src<-file.path(root,'13_regulon/immune_sources');source(file.path(src,'xcell_xCell.R'));source(file.path(src,'mcp_MCPcounter.R'));load(file.path(src,'xcell_xCell.data.rda'))
# Frozen source dictionaries use old symbols; remap uniquely to current approved symbols.
map<-read.delim(file.path(root,'01_data/prepared/hgnc_map.tsv'));mapping<-setNames(map$symbol,map$input_symbol);canon<-function(g){v<-unname(mapping[g]);v[is.na(v)]<-g[is.na(v)];unique(v)}
xCell.data$genes<-canon(xCell.data$genes);xCell.data$signatures<-lapply(GSEABase::geneIds(xCell.data$signatures),canon)
mg<-read.delim(file.path(src,'mcp_genes.txt'),check.names=FALSE);gg<-unname(mapping[mg[['HUGO symbols']]]);mg[['HUGO symbols']][!is.na(gg)]<-gg[!is.na(gg)]
out<-file.path(root,'13_regulon/immune');dir.create(out,showWarnings=FALSE);panel<-c('CELF2','DRAM1','GVINP1','IFI44','IRF1','IRF8','TCF4');corrs<-list()
for(side in c('hair','psych')){
 path<-if(side=='hair')'14_validation/hair_strata' else '15_statistics/contingency/insomnia';E<-readRDS(file.path(root,path,'expression_log2.rds'));m<-read.delim(file.path(root,path,'samples_used.tsv'));m$group<-factor(m$group,levels=c('Control','Disease'));stopifnot(identical(colnames(E),m$sample));design<-if(side=='hair')model.matrix(~group+stratum,m) else model.matrix(~group+age+sex,m)
 scores<-list(xCell=xCellAnalysis(E,rnaseq=side=='hair',parallel.sz=1),MCPcounter=MCPcounter.estimate(E,featuresType='HUGO_symbols',genes=mg))
 for(method in names(scores)){
  S<-as.matrix(scores[[method]]);write.table(data.frame(celltype=rownames(S),S,check.names=FALSE),file.path(out,paste0(side,'_',method,'_scores.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
  fit<-eBayes(lmFit(S,design),robust=TRUE);tt<-topTable(fit,coef='groupDisease',n=Inf,sort.by='none');write.table(data.frame(celltype=rownames(tt),tt),file.path(out,paste0(side,'_',method,'_group_comparison.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
  # Within-group association removes diagnosis-driven pooled correlations; descriptive Spearman.
  for(group in levels(m$group))for(g in intersect(panel,rownames(E)))for(ct in rownames(S)){
   idx<-m$group==group;test<-suppressWarnings(cor.test(E[g,idx],S[ct,idx],method='spearman',exact=FALSE));corrs[[length(corrs)+1]]<-data.frame(side=side,method=method,group=group,gene=g,celltype=ct,rho=unname(test$estimate),PValue=test$p.value)
  }
 }
}
z<-do.call(rbind,corrs);z$FDR<-p.adjust(z$PValue,'BH');write.table(z,file.path(out,'target_immune_correlations.tsv'),sep='\t',row.names=FALSE,quote=FALSE);capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
