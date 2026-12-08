from pathlib import Path
import os
import shutil,json,textwrap
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from sklearn.decomposition import PCA
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'16_figures/supplement';O.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42});red='#C54B40';blue='#246A8D';grey='#ADB7BF'
def read(p):return pd.read_csv(R/p,sep='\t')
def save(fig,name):
 for ext in ['png','pdf','svg']:fig.savefig(O/f'{name}.{ext}',dpi=180,bbox_inches='tight')
 plt.close(fig)
# Preserve complete QC PDFs rather than substituting selected panels.
for label,path in [('S01_initial_hair_QC','03_bulk_hair/discovery/QC.pdf'),('S02_initial_PTSD_QC','04_bulk_psych/discovery/QC.pdf'),('S03_active_hair_QC','14_validation/hair_strata/QC.pdf'),('S04_insomnia_QC','15_statistics/contingency/insomnia/QC.pdf')]:
 if (R/path).exists():shutil.copy2(R/path,O/f'{label}.pdf')
for f in ['atlas_UMAP_reviewed.png','atlas_UMAP_reviewed.pdf','annotation_DotPlot_reviewed.png']:
 shutil.copy2(R/'09_single_cell'/f,O/('S05_'+f))
common=read('05_shared_DEG/FFA_insomnia/common_gene_statistics.tsv');fig,axs=plt.subplots(1,3,figsize=(16,5),layout='constrained')
for ax,sign,label in zip(axs,[1,-1,0],['Shared up','Shared down','Any direction']):
 h=set(common.loc[common.primary_hair & ((common.logFC_hair*sign>0) if sign else True),'gene']);p=set(common.loc[common.primary_psych & ((common.logFC_psych*sign>0) if sign else True),'gene'])
 ax.add_patch(Circle((.4,.5),.28,color=red,alpha=.4));ax.add_patch(Circle((.65,.5),.28,color=blue,alpha=.4));ax.text(.3,.5,str(len(h-p)),ha='center');ax.text(.52,.5,str(len(h&p)),ha='center');ax.text(.76,.5,str(len(p-h)),ha='center');ax.text(.3,.15,'FFA',ha='center');ax.text(.75,.15,'Insomnia',ha='center');ax.set(xlim=(0,1.05),ylim=(0,1));ax.set_title(label);ax.axis('off')
fig.suptitle('S06  Overlap within the common measured-gene universe');save(fig,'S06_signed_Venn')
fig,axs=plt.subplots(1,2,figsize=(13,6),layout='constrained');full=read('15_statistics/insomnia_full_covariates/shared_gene_sensitivity.tsv');axs[0].scatter(full.logFC_psych,full.logFC,s=12,c=np.where(full.retained,blue,red));axs[0].set(xlabel='Age/sex-adjusted insomnia log2FC',ylabel='Full-covariate insomnia log2FC',title='537 / 539 candidates retained');axs[0].axline((0,0),slope=1,c=grey,ls='--')
axs[1].scatter(common.logFC_hair,common.logFC_psych,s=3,c=np.where(common.strict_hair&common.strict_psych&(common.logFC_hair*common.logFC_psych>0),red,grey),alpha=.5,rasterized=True);axs[1].set(xlabel='FFA log2FC',ylabel='Insomnia log2FC',title='435 strict concordant genes');fig.suptitle('S07  Threshold and covariate sensitivity');save(fig,'S07_threshold_covariates')
fig,axs=plt.subplots(2,2,figsize=(15,12),layout='constrained')
for ax,lib in zip(axs.flat,['GO_Biological_Process_2026','KEGG_2026','Reactome_Pathways_2024','MSigDB_Hallmark_2020']):
 d=read(f'06_enrichment/results/{lib}_ORA_Down.tsv').sort_values('padj').head(7);ax.barh([textwrap.fill(x,40) for x in d.pathway],-np.log10(d.padj),color=blue);ax.invert_yaxis();ax.set_title(lib.replace('_',' '));ax.set_xlabel('−log10 FDR');ax.axvline(-np.log10(.05),ls=':',c='black')
fig.suptitle('S08  Shared-down enrichment, including nonsignificant terms');save(fig,'S08_shared_down_enrichment')
fig,axs=plt.subplots(2,2,figsize=(15,10),layout='constrained')
for ax,(side,method) in zip(axs.flat,[('hair','xCell'),('hair','MCPcounter'),('psych','xCell'),('psych','MCPcounter')]):
 d=read(f'13_regulon/immune/{side}_{method}_group_comparison.tsv').sort_values('adj.P.Val').head(12);ax.barh(d.celltype,d.logFC,color=np.where(d.logFC>0,red,blue));ax.invert_yaxis();ax.set_title(f'{side.capitalize()} / {method}');ax.set_xlabel('Disease − control score difference')
fig.suptitle('S09  Composition scores are method-specific, not cell fractions');save(fig,'S09_immune_scores')
fig,axs=plt.subplots(1,2,figsize=(15,7),layout='constrained');gf=R/'08_deep_learning/geneformer_results';m=pd.read_csv(gf/'sampled_cells.tsv',sep='\t');E=np.load(gf/'baseline_embeddings.npy');xy=PCA(n_components=2,random_state=20260928).fit_transform(E)
for group,c in [('Disease',red),('Control',blue)]:
 ix=m.group==group;axs[0].scatter(xy[ix,0],xy[ix,1],c=c,s=18,label=group)
axs[0].legend(frameon=False);axs[0].set(xlabel='Embedding PC1',ylabel='Embedding PC2',title='192 donor-balanced cells')
res=read('08_deep_learning/geneformer_results/donor_perturbation_results.tsv');res=res[res.group=='Disease'];stats=res.groupby(['celltype','gene','mode']).agg(delta=('control_similarity_change','mean'),n=('donor','nunique')).reset_index();stats['label']=stats.celltype.replace({'Macrophage_Monocyte':'Myeloid'})+' / '+stats.gene;pt=stats.pivot(index='label',columns='mode',values='delta');im=axs[1].imshow(pt,cmap='RdBu',aspect='auto',vmin=-.002,vmax=.002);axs[1].set_yticks(range(len(pt)),pt.index,fontsize=8);axs[1].set_xticks(range(2),pt.columns);fig.colorbar(im,ax=axs[1],label='Change in control-centroid cosine similarity',fraction=.04);axs[1].set_title('Token deletion and rank promotion\nCoverage varies; rank promotion is not dose OE')
for i,label in enumerate(pt.index):
 for j,mode in enumerate(pt.columns):
  q=stats[(stats.label==label)&(stats['mode']==mode)]
  if len(q):axs[1].text(j,i,f'n={q.iloc[0]["n"]}',ha='center',va='center',fontsize=7)
fig.suptitle('S10  Geneformer contextual perturbation pilot at192 cells');save(fig,'S10_Geneformer_embeddings')
fig,axs=plt.subplots(1,2,figsize=(14,8),layout='constrained');r=read('13_regulon/shared_TF_regulon_scores.tsv');top=r.sort_values(['both_FDR05','concordant','FDR_hair'],ascending=[False,False,True]).head(15);yy=np.arange(len(top));axs[0].scatter(top.score_difference_hair,yy,c=red,label='FFA');axs[0].scatter(top.score_difference_psych,yy,c=blue,label='Insomnia');axs[0].set_yticks(yy,top.TF);axs[0].legend(frameon=False);axs[0].set_xlabel('Signed standardized-expression score difference');axs[0].set_title('DoRothEA activity summaries')
p=read('10_virtual_KO/predicted_pathway_changes.tsv');p=p[(p.target=='IRF1')&(p.celltype=='T_NK')];pt=p.groupby(['pathway','perturbation']).mean_predicted_log_change.mean().unstack();pt=pt.loc[pt.KO.abs().nlargest(12).index];im=axs[1].imshow(pt,cmap='RdBu_r',aspect='auto');axs[1].set_yticks(range(len(pt)),[textwrap.fill(x,28) for x in pt.index]);axs[1].set_xticks(range(len(pt.columns)),pt.columns);fig.colorbar(im,ax=axs[1],label='Predicted downstream mean log-expression change',fraction=.04);axs[1].set_title('IRF1 in T/NK cells\nModel outputs, not measured pathway responses');fig.suptitle('S11  Regulatory and pathway context');save(fig,'S11_regulon_virtual_pathways')
# All compound outputs remain in tables; this plot checks fold and bootstrap uncertainty.
d=read('12_virtual_drug/DrugReflector_full_library.tsv').head(10);fig,axs=plt.subplots(1,2,figsize=(14,6),layout='constrained');lab=d.pert_iname.fillna(d.compound_id);axs[0].barh(lab,d.bootstrap_top10_frequency,color=blue);axs[0].invert_yaxis();axs[0].set_xlabel('Top10 frequency across200 donor bootstraps');axs[1].barh(lab,d.fold_aggregate_rank_sd,color=red);axs[1].invert_yaxis();axs[1].set_xlabel('SD of aggregate ranks across3 model folds');fig.suptitle('S12  Compound ranking uncertainty');save(fig,'S12_drug_uncertainty')
print('SUPPLEMENT FIGURES COMPLETE')
