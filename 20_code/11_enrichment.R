root<-normalizePath(Sys.getenv('FFA_INSOMNIA_WORKSPACE', unset = getwd()));
suppressPackageStartupMessages({library(fgsea);library(data.table)})
set.seed(20260928);out<-file.path(root,'06_enrichment');dir.create(file.path(out,'results'),showWarnings=FALSE)
shared<-read.delim(file.path(root,'05_shared_DEG/FFA_insomnia/Shared_Concordant.tsv'))
common<-read.delim(file.path(root,'05_shared_DEG/FFA_insomnia/common_gene_statistics.tsv'));universe<-common$gene
h<-read.delim(file.path(root,'14_validation/hair_strata/ranked_statistics.tsv'));p<-read.delim(file.path(root,'15_statistics/contingency/insomnia/ranked_statistics.tsv'))
write_t<-function(x,path)fwrite(x,path,sep='\t')
collections<-c('GO_Biological_Process_2026','KEGG_2026','Reactome_Pathways_2024','MSigDB_Hallmark_2020')
for(lib in collections){
 paths<-gmtPathways(file.path(out,paste0(lib,'.gmt')))
 for(direction in c('Up','Down')){
  genes<-shared$gene[if(direction=='Up')shared$logFC_hair>0 else shared$logFC_hair<0]
  ora<-rbindlist(lapply(names(paths),function(n){s<-intersect(paths[[n]],universe);k<-intersect(s,genes);if(length(s)<15||length(s)>500)return(NULL);data.table(pathway=n,size=length(s),overlap=length(k),signature_n=length(genes),universe_n=length(universe),pval=phyper(length(k)-1,length(s),length(universe)-length(s),length(genes),lower.tail=FALSE),genes=paste(k,collapse=';'))}))
  ora[,padj:=p.adjust(pval,'BH')];setorder(ora,padj);write_t(ora,file.path(out,'results',paste0(lib,'_ORA_',direction,'.tsv')))
 }
 gsea<-list()
 for(side in c('hair','psych')){
  d<-if(side=='hair')h else p;stats<-setNames(d$statistic,d$gene);stats<-stats[is.finite(stats)];stats<-sort(stats,decreasing=TRUE)
  set.seed(20260928);r<-fgseaMultilevel(paths,stats,minSize=15,maxSize=500,eps=1e-10,nproc=1)
  r[,leadingEdge:=vapply(leadingEdge,paste,collapse=';',FUN.VALUE='')];setorder(r,padj);write_t(r,file.path(out,'results',paste0(lib,'_GSEA_',side,'.tsv')));gsea[[side]]<-r
 }
 q<-merge(gsea$hair,gsea$psych,by='pathway',suffixes=c('_hair','_psych'));q[,concordant:=NES_hair*NES_psych>0];q[,shared_strict:=concordant & padj_hair<.05 & padj_psych<.05];q[,shared_discovery:=concordant & padj_hair<.1 & padj_psych<.1];write_t(q,file.path(out,'results',paste0(lib,'_shared_GSEA.tsv')))
 cat(lib,'completed; shared strict',sum(q$shared_strict),'\n')
}
