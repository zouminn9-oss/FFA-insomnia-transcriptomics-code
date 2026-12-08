"""Frozen exploratory screen; outputs are compound prioritization, not efficacy."""
from pathlib import Path
import os
import sys,json,hashlib
import numpy as np,pandas as pd,torch
from scipy.stats import rankdata,spearmanr
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'12_virtual_drug'
sys.path.insert(0,str(O/'drugreflector_source'))
from drugreflector import DrugReflector
torch.set_num_threads(4);torch.manual_seed(20260928);rng=np.random.default_rng(20260928)
shared=pd.read_csv(R/'05_shared_DEG/FFA_insomnia/Shared_Concordant.tsv',sep='\t').gene
E={s:pd.read_csv(O/f'{s}_covariate_adjusted_log_expression.tsv.gz',sep='\t',index_col=0) for s in ['hair','psych']}
M={s:pd.read_csv(O/f'{s}_signature_samples.tsv',sep='\t').set_index('sample').loc[E[s].columns] for s in E}
genes=E['hair'].index
for s in E:assert M[s].group.isin(['Disease','Control']).all()
def vs(s,boot=False):
 x=E[s];m=M[s];d=x.loc[:,m.group=='Disease'].values;c=x.loc[:,m.group=='Control'].values
 if boot:d=d[:,rng.integers(0,d.shape[1],d.shape[1])];c=c[:,rng.integers(0,c.shape[1],c.shape[1])]
 den=np.sqrt(d.var(axis=1)+c.var(axis=1));den[den==0]=1
 return pd.Series((c.mean(axis=1)-d.mean(axis=1))/den,index=x.index)
def signatures(boot=False):
 h=vs('hair',boot);p=vs('psych',boot)
 sh=((h.reindex(shared)+p.reindex(shared))/2).reindex(genes,fill_value=0)
 assert sh.notna().all()
 return h.values,sh.values
h,s=signatures();rows=[h,s,-h,-s,np.zeros(len(h))];names=['hair_reversal','shared_reversal','hair_opposite','shared_opposite','zero']
for b in range(200):
 hb,sb=signatures(True);rows.extend([hb,sb]);names.extend([f'boot{b}_hair',f'boot{b}_shared'])
X=pd.DataFrame(rows,index=names,columns=genes);X.iloc[:5].to_csv(O/'input_signatures.tsv.gz',sep='\t')
m=DrugReflector([str(O/f'checkpoints/model_fold_{i}.pt') for i in range(3)])
# Model weights retain historical HGNC names. Map unambiguous aliases without duplication.
hmap=pd.read_csv(R/'01_data/prepared/hgnc_map.tsv',sep='\t').set_index('input_symbol').symbol.to_dict()
ren={};mapping_rows=[]
for old in m.model.dimensions['var_names'][0]:
 current=hmap.get(old,old)
 if old not in X.columns and current in X.columns:
  assert current not in ren
  ren[current]=old;mapping_rows.append({'approved_symbol':current,'checkpoint_symbol':old})
X=X.rename(columns=ren);assert X.columns.is_unique
pd.DataFrame(mapping_rows).to_csv(O/'checkpoint_symbol_aliases.tsv',sep='\t',index=False)
genes=X.columns;shared=pd.Index([ren.get(g,g) for g in shared])
pred=m.transform(X.copy());fold=m.model.get_predictions(m.model.format_vscores(m._X_landmarks),average=False)
assert np.isfinite(pred.X).all();assert np.allclose(pred.X,fold.mean(0))
ranks=rankdata(-pred.X,axis=1);franks=rankdata(-fold,axis=2)
agg=(ranks[0]+ranks[1])/2;br=(ranks[5::2]+ranks[6::2])/2
brank=rankdata(br,axis=1);n=len(m.compound_names)
res=pd.DataFrame({'compound_id':m.compound_names,'aggregate_rank':rankdata(agg),'mean_rank_percentile':(agg-1)/(n-1),'hair_rank':ranks[0],'shared_rank':ranks[1],'hair_opposite_rank':ranks[2],'shared_opposite_rank':ranks[3],'zero_rank':ranks[4], 'hair_direction_improvement':ranks[2]-ranks[0],'shared_direction_improvement':ranks[3]-ranks[1], 'bootstrap_rank_median':np.median(brank,0),'bootstrap_rank_low':np.quantile(brank,.025,axis=0),'bootstrap_rank_high':np.quantile(brank,.975,axis=0),'bootstrap_top10_frequency':(brank<=10).mean(0),'fold_aggregate_rank_sd':np.std((franks[:,0,:]+franks[:,1,:])/2,axis=0)})
meta=pd.read_csv(O/'GSE92742_Broad_LINCS_pert_info.txt.gz',sep='\t',low_memory=False).query("pert_type=='trt_cp'").drop_duplicates('pert_id')
res=res.merge(meta[['pert_id','pert_iname']],left_on='compound_id',right_on='pert_id',how='left').drop(columns='pert_id').sort_values('aggregate_rank')
res.to_csv(O/'DrugReflector_full_library.tsv',sep='\t',index=False);res.head(10).to_csv(O/'DrugReflector_top10.tsv',sep='\t',index=False)
pd.DataFrame(pred.X[:5],index=names[:5],columns=m.compound_names).to_csv(O/'model_scores.tsv.gz',sep='\t')
np.savez_compressed(O/'bootstrap_and_fold_ranks.npz',bootstrap=brank,fold=franks[:,:5],compounds=np.array(m.compound_names))
coverage=[]
for i,mg in enumerate(m.model.dimensions['var_names']):
 coverage.append({'fold':i,'landmark_total':len(mg),'hair_measured':len(set(mg)&set(genes)),'shared_nonzero':len(set(mg)&set(shared)),'missing_landmarks':sorted(set(mg)-set(genes))})
info={'seed':20260928,'bootstraps':200,'compounds':n,'mapped_names':int(res.pert_iname.notna().sum()),'coverage':coverage,'preprocessed_std':dict(zip(names[:5],np.std(m._X_landmarks.X[:5],axis=1).tolist())),'hair_shared_rank_rho':float(spearmanr(ranks[0],ranks[1]).statistic),'caveat':'Shared sparse signature cannot reach unit standard deviation under the author clip=2 transform. Covariate-adjustment uncertainty excluded. Scores are not efficacy probabilities.'}
(O/'inference_summary.json').write_text(json.dumps(info,indent=2));print(json.dumps(info,indent=2));print(res.head(10).to_string(index=False))
