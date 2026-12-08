"""Review-driven marker refinement; no disease differential statistics used."""
from pathlib import Path
import os
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));OUT=ROOT/'09_single_cell';a=sc.read_h5ad(OUT/'FFA_atlas.h5ad')
new={'Hair_shaft_IRS':['KRT25','KRT27','KRT28','KRT31','KRT35','KRT85','HOXC13','TCHH'],'Sweat_gland':['DCD','AQP5','KRT18','KRT8','SCGB2A2']}
for label,genes in new.items():sc.tl.score_genes(a,[g for g in genes if g in a.var_names],score_name='marker_'+label,random_state=20260928,use_raw=False)
cols=[c for c in a.obs if c.startswith('marker_')];scores=a.obs.groupby('cluster',observed=True)[cols].mean();scores.columns=[c[7:] for c in scores.columns]
labels=scores.idxmax(axis=1);labels[scores.max(axis=1)<.1]='Unresolved'
scores.to_csv(OUT/'cluster_marker_scores_reviewed.tsv',sep='\t');labels.rename('celltype').to_csv(OUT/'cluster_annotations_reviewed.tsv',sep='\t')
a.obs['celltype']=a.obs.cluster.astype(str).map(labels.to_dict()).astype('category');a.obs['annotation_method']='reviewed marker scores; hair shaft and sweat panels added; max score <0.1 unresolved'
a.uns.pop('celltype_colors',None)
fig,axes=plt.subplots(2,2,figsize=(16,12))
for ax,key in zip(axes.flat,['group','donor','cluster','celltype']):
    sc.pl.umap(a,color=key,ax=ax,show=False,legend_loc='on data' if key=='cluster' else 'right margin',legend_fontsize=7,title=key.replace('_',' ').title(),size=2)
fig.subplots_adjust(wspace=.5,hspace=.18);fig.savefig(OUT/'atlas_UMAP_reviewed.png',dpi=180,bbox_inches='tight');fig.savefig(OUT/'atlas_UMAP_reviewed.pdf',bbox_inches='tight');plt.close('all')
markers={
 'Hair shaft / IRS':['KRT25','KRT35','KRT85'], 'Epithelial':['KRT14','KRT15','KRT10','KRT17'],
 'Sweat':['DCD','AQP5','KRT18'], 'Sebaceous':['PPARG','FASN','AWAT2'],
 'Fibroblast':['COL1A1','DCN','LUM'], 'Vascular':['PECAM1','VWF','RGS5','ACTA2'],
 'Myeloid':['LYZ','LST1','CD1C','CD68'], 'T/NK':['CD3D','TRAC','NKG7'],
 'Mast':['TPSAB1','TPSB2','KIT'], 'Melanocyte':['PMEL','MLANA','DCT']}
markers={k:[g for g in v if g in a.var_names] for k,v in markers.items()}
dp=sc.pl.dotplot(a,markers,groupby='celltype',return_fig=True);dp.savefig(OUT/'annotation_DotPlot_reviewed.png',dpi=180)
a.obs.to_csv(OUT/'cell_metadata.tsv.gz',sep='\t');pd.crosstab([a.obs.donor,a.obs.group],a.obs.celltype).to_csv(OUT/'donor_celltype_counts.tsv',sep='\t')
X=[];meta=[]
for (donor,ct),ix in a.obs.groupby(['donor','celltype'],observed=True).indices.items():
    if len(ix)<20:continue
    X.append(np.asarray(a.layers['counts'][ix].sum(axis=0)).ravel());meta.append(dict(sample=f'{donor}__{ct}',donor=donor,celltype=ct,group=a.obs.iloc[ix[0]].group,n_cells=len(ix)))
pd.DataFrame(np.asarray(X).T,index=a.var_names,columns=[r['sample'] for r in meta]).to_csv(OUT/'pseudobulk_counts.tsv.gz',sep='\t',index_label='gene');pd.DataFrame(meta).to_csv(OUT/'pseudobulk_metadata.tsv',sep='\t',index=False)
a.write_h5ad(OUT/'FFA_atlas_reviewed.h5ad',compression='gzip')
(OUT/'annotation_review.md').write_text('''# Annotation review\n\nInitial automatic scoring assigned clusters with negative scores to the least-negative lineage, which is invalid. Inspection of cluster markers identified KRT25/KRT35/KRT85 hair shaft/inner-root-sheath programs and DCD/AQP5 sweat-gland programs missing from the first panel. Added these panels; clusters with maximum score<0.1 are unresolved. No disease-association statistics were used. Labels remain computational and broad; KRT15 alone does not establish bulge stem identity. UMAP cluster legends were originally clipped; reviewed figure uses on-map cluster labels. Initial atlas retained for audit; downstream analysis must use FFA_atlas_reviewed.h5ad and current pseudobulk tables.\n''')
print(a.obs.celltype.value_counts())
