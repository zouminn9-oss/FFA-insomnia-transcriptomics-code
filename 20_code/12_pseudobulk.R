root<-normalizePath(Sys.getenv('FFA_INSOMNIA_WORKSPACE', unset = getwd()));
suppressPackageStartupMessages({library(edgeR);library(data.table);library(jsonlite)})
out<-file.path(root,'09_single_cell/pseudobulk');dir.create(out,showWarnings=FALSE)
x<-read.delim(gzfile(file.path(root,'09_single_cell/pseudobulk_counts.tsv.gz')),row.names=1,check.names=FALSE);m<-read.delim(file.path(root,'09_single_cell/pseudobulk_metadata.tsv'))
map<-read.delim(file.path(root,'01_data/prepared/hgnc_map.tsv'));sym<-map$symbol[match(rownames(x),map$input_symbol)];ok<-!is.na(sym);x<-rowsum(as.matrix(x[ok,]),group=sym[ok]);rows<-list();gates<-list()
for(ct in unique(m$celltype)){
 meta<-m[m$celltype==ct,];meta$group<-factor(meta$group,levels=c('Control','Disease'));tab<-table(meta$group);valid<-all(tab>=3)
 gates[[ct]]<-data.frame(celltype=ct,n_control=tab[1],n_disease=tab[2],eligible=valid)
 if(!valid)next
 E<-x[,meta$sample,drop=FALSE];design<-model.matrix(~group,meta);d<-DGEList(E);d<-d[filterByExpr(d,design=design),,keep.lib.sizes=FALSE];d<-calcNormFactors(d);d<-estimateDisp(d,design,robust=TRUE);fit<-glmQLFit(d,design,robust=TRUE);tt<-topTags(glmQLFTest(fit,coef=2),n=Inf,sort.by='none')$table
 r<-data.frame(gene=rownames(tt),celltype=ct,logFC=tt$logFC,logCPM=tt$logCPM,PValue=tt$PValue,FDR=tt$FDR);rows[[ct]]<-r
 fwrite(r,file.path(out,paste0(ct,'_DE.tsv')),sep='\t');saveRDS(cpm(d,log=TRUE,prior.count=2),file.path(out,paste0(ct,'_expression.rds')))
}
all<-rbindlist(rows);all[,FDR_all_celltypes:=p.adjust(PValue,'BH')];con<-gzfile(file.path(out,'all_celltypes_DE.tsv.gz'),'wt');write.table(all,con,sep='\t',row.names=FALSE,quote=FALSE);close(con);fwrite(rbindlist(gates),file.path(out,'donor_eligibility.tsv'),sep='\t')
shared<-read.delim(file.path(root,'05_shared_DEG/FFA_insomnia/Shared_Concordant.tsv'));z<-merge(all,shared[,c('gene','logFC_hair')],by='gene');z[,candidate_celltype_FDR:=p.adjust(PValue,'BH')];z[,direction_concordant:=logFC*logFC_hair>0];fwrite(z,file.path(out,'shared_gene_localization_DE.tsv'),sep='\t')
print(rbindlist(gates))
