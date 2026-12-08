"""Donor-aware FFA scalp atlas. Marker labels are computational annotations."""
import os
from pathlib import Path
import tarfile, json, importlib.metadata
import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));OUT=ROOT/'09_single_cell';seed=20260928
sc.settings.n_jobs=4;sc.settings.verbosity=1
archive=ROOT.parent/'Hair_Psych_DeepOmics/01_data/accessibility/GSE314972_processed_data.tar.gz'
raw=ROOT/'01_data/singlecell';raw.mkdir(exist_ok=True)
if not (raw/'processed_scRNAseq/FFA011/filtered_feature_bc_matrix/matrix.mtx.gz').exists():
    with tarfile.open(archive) as t:
        members=[m for m in t.getmembers() if '/filtered_feature_bc_matrix/' in m.name and not any(p.startswith('._') for p in Path(m.name).parts)]
        t.extractall(raw,members=members,filter='data')
parts=[];qc=[]
for p in sorted((raw/'processed_scRNAseq').glob('*/filtered_feature_bc_matrix')):
    donor=p.parent.name; a=sc.read_10x_mtx(p,var_names='gene_symbols',make_unique=True,cache=False)
    a.obs['donor']=donor;a.obs['group']='Disease' if donor.startswith('FFA') else 'Control'
    a.obs_names=[f'{donor}:{s}' for s in a.obs_names]
    a.var['mt']=a.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(a,qc_vars=['mt'],percent_top=None,log1p=False,inplace=True)
    n=a.n_obs
    good=(a.obs.n_genes_by_counts>=200)&(a.obs.n_genes_by_counts<=6000)&(a.obs.pct_counts_mt<20)
    qc.append(dict(donor=donor,group=a.obs.group.iloc[0],input_cells=n,qc_pass=int(good.sum()),mito10_pass=int(((a.obs.n_genes_by_counts>=200)&(a.obs.n_genes_by_counts<=6000)&(a.obs.pct_counts_mt<10)).sum()),mito25_pass=int(((a.obs.n_genes_by_counts>=200)&(a.obs.n_genes_by_counts<=6000)&(a.obs.pct_counts_mt<25)).sum())))
    a.obs.to_csv(OUT/f'{donor}_initial_qc.tsv.gz',sep='\t')
    a=a[good].copy();sc.pp.filter_genes(a,min_cells=3)
    cached_scores=OUT/f'{donor}_doublet_scores.tsv.gz'
    if cached_scores.exists():
        ds=pd.read_csv(cached_scores,sep='\t',index_col=0)
        assert list(ds.index)==list(a.obs_names)
        a.obs['doublet_score']=ds.doublet_score
        a.obs['predicted_doublet']=ds.predicted_doublet.astype(bool)
    else:sc.pp.scrublet(a,random_state=seed,expected_doublet_rate=.06,n_prin_comps=30,verbose=False)
    a.obs.to_csv(OUT/f'{donor}_doublet_scores.tsv.gz',sep='\t')
    qc[-1]['predicted_doublets']=int(a.obs.predicted_doublet.sum());a=a[~a.obs.predicted_doublet].copy();qc[-1]['retained']=a.n_obs
    parts.append(a);print(donor,qc[-1],flush=True)
pd.DataFrame(qc).to_csv(OUT/'donor_QC.tsv',sep='\t',index=False)
a=ad.concat(parts,join='outer',merge='first',fill_value=0);a.X=sparse.csr_matrix(a.X,dtype=np.float32)
sc.pp.filter_genes(a,min_cells=10);a.layers['counts']=a.X.copy()
sc.pp.normalize_total(a,target_sum=1e4);sc.pp.log1p(a)
sc.pp.highly_variable_genes(a,n_top_genes=3000,batch_key='donor',flavor='seurat')
sc.pp.pca(a,n_comps=40,zero_center=True,random_state=seed)
sc.pp.neighbors(a,n_neighbors=15,n_pcs=30,random_state=seed)
sc.tl.leiden(a,resolution=.6,key_added='cluster',random_state=seed,flavor='igraph',n_iterations=2,directed=False)
sc.tl.umap(a,random_state=seed)
markers={
 'T_NK':['CD3D','CD3E','TRAC','NKG7'],
 'Macrophage_Monocyte':['LYZ','LST1','FCER1G','C1QA','CD68'],
 'Dendritic':['CD1C','FCER1A','CLEC10A'],
 'B_Plasma':['CD79A','MS4A1','CD37','MZB1'],
 'Mast':['TPSAB1','TPSB2','KIT'],
 'Endothelial':['PECAM1','VWF','KDR','CLDN5'],
 'Fibroblast':['COL1A1','COL1A2','DCN','LUM'],
 'Pericyte_SmoothMuscle':['RGS5','ACTA2','TAGLN','MYH11'],
 'Melanocyte':['PMEL','MLANA','TYR','DCT'],
 'Sebaceous':['PPARG','FASN','PLIN2','AWAT2'],
 'Epithelial':['KRT14','KRT5','KRT1','KRT10','KRT15','KRT17','KRT19','KRT6A']}
scores={}
for key,genes in markers.items():
    genes=[g for g in genes if g in a.var_names]
    sc.tl.score_genes(a,genes,score_name='marker_'+key,random_state=seed,use_raw=False)
    scores[key]=a.obs.groupby('cluster',observed=True)['marker_'+key].mean()
scores=pd.DataFrame(scores);scores.to_csv(OUT/'cluster_marker_scores.tsv',sep='\t')
annotation=scores.idxmax(axis=1).to_dict();a.obs['celltype']=a.obs.cluster.astype(str).map(annotation).astype('category')
a.obs['annotation_method']='cluster mean matched-control marker score; provisional'
if not (OUT/'cluster_markers_descriptive.tsv.gz').exists():
    sc.tl.rank_genes_groups(a,'cluster',method='wilcoxon',use_raw=False)
    sc.get.rank_genes_groups_df(a,group=None).to_csv(OUT/'cluster_markers_descriptive.tsv.gz',sep='\t',index=False)
sc.pl.umap(a,color=['group','donor','cluster','celltype'],show=False,ncols=2);plt.savefig(OUT/'atlas_UMAP.png',dpi=180,bbox_inches='tight');plt.close('all')
sc.pl.dotplot(a,{k:[g for g in v if g in a.var_names] for k,v in markers.items()},groupby='celltype',show=False);plt.savefig(OUT/'annotation_DotPlot.png',dpi=180,bbox_inches='tight');plt.close('all')
a.obs.to_csv(OUT/'cell_metadata.tsv.gz',sep='\t')
# Outer concatenation introduces missing per-donor QC var annotations.
# Keep only shared biological identifiers and recompute mt on the joined universe.
a.var=a.var[[c for c in ['gene_ids','feature_types'] if c in a.var]].astype(object).fillna('').astype(str)
a.var['mt']=a.var_names.str.startswith('MT-')
a.write_h5ad(OUT/'FFA_atlas.h5ad',compression='gzip')
pd.crosstab([a.obs.donor,a.obs.group],a.obs.celltype).to_csv(OUT/'donor_celltype_counts.tsv',sep='\t')
X=[];meta=[]
for (donor,ct),ix in a.obs.groupby(['donor','celltype'],observed=True).indices.items():
    if len(ix)<20:continue
    X.append(np.asarray(a.layers['counts'][ix].sum(axis=0)).ravel())
    meta.append(dict(sample=f'{donor}__{ct}',donor=donor,celltype=ct,group=a.obs.iloc[ix[0]].group,n_cells=len(ix)))
pd.DataFrame(np.asarray(X).T,index=a.var_names,columns=[r['sample'] for r in meta]).to_csv(OUT/'pseudobulk_counts.tsv.gz',sep='\t',index_label='gene')
pd.DataFrame(meta).to_csv(OUT/'pseudobulk_metadata.tsv',sep='\t',index=False)
(OUT/'run_receipt.json').write_text(json.dumps(dict(seed=seed,cells=a.n_obs,genes=a.n_vars,donors=8,scanpy=importlib.metadata.version('scanpy'),batch_correction='none: donor-aware HVG only; no disease-removing integration',annotation='provisional marker labels requiring visual review'),indent=2))
print('FINISHED',a.shape,flush=True)
