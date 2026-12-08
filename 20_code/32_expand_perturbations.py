"""Exploratory expanded prior-constrained perturbations; see frozen ANALYSIS_PLAN.md."""
from pathlib import Path
import ast,os,json,itertools,time,zlib,hashlib
import numpy as np,pandas as pd,anndata as ad
from scipy.sparse import csr_matrix,save_npz
from scipy.stats import rankdata,false_discovery_control
from sklearn.linear_model import Ridge
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from tqdm.auto import tqdm
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'10_virtual_KO/expanded_v2';O.mkdir(exist_ok=True);(O/'transcriptomes').mkdir(exist_ok=True);(O/'models').mkdir(exist_ok=True)
start=time.time();seed=20260928
ns=dict(np=np,pd=pd,Ridge=Ridge,tqdm=tqdm)
for f,names in [('celloracle__utility__utility.py',{'intersect'}),('celloracle__trajectory__oracle_GRN.py',{'_getCoefMatrix','_do_simulation'})]:
 src=R/'08_deep_learning/celloracle_audit_sources'/f;tr=ast.parse(src.read_text());nodes=[n for n in tr.body if isinstance(n,ast.FunctionDef) and n.name in names];exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),str(src),'exec'),ns)
prior=pd.read_csv(R/'13_regulon/dorothea_interactions.tsv',sep='\t').rename(columns={'source_genesymbol':'tf','target_genesymbol':'gene'});prior=prior[prior.dorothea_level.fillna('').str.contains('[ABC]')].drop_duplicates(['tf','gene']);prior=prior[prior.tf!=prior.gene]
shared=pd.read_csv(R/'17_tables/all_shared_integrated_priority.tsv',sep='\t');sg=set(shared.gene);acts=pd.read_csv(R/'13_regulon/shared_TF_regulon_scores.tsv',sep='\t');actset=set(acts.loc[acts.both_FDR05 & acts.concordant,'TF']);sharedtf=sg&set(prior.tf);core={'CELF2','DRAM1','GVINP1','IFI44'};panel=sorted(sharedtf|actset|core)
pd.DataFrame([dict(gene=g,shared_DEG=g in sg,shared_TF=g in sharedtf,shared_activity_TF=g in actset,dual_gate_candidate=g in core) for g in panel]).to_csv(O/'target_selection.tsv',sep='\t',index=False)
elig=pd.read_csv(R/'09_single_cell/pseudobulk/donor_eligibility.tsv',sep='\t');cts=elig.loc[elig.eligible,'celltype'].tolist();doses=[0.,.5,1.,1.5,2.,3.]
config=dict(seed=seed,targets=panel,celltypes=cts,doses=doses,cells_per_donor=100,min_cells=20,alpha=10,nprop=3,matched_TFs=30,plan_sha256=hashlib.sha256((O/'ANALYSIS_PLAN.md').read_bytes()).hexdigest());(O/'config.json').write_text(json.dumps(config,indent=2))
a=ad.read_h5ad(R/'09_single_cell/FFA_atlas_reviewed.h5ad');pways={v[0]:set(v[2:]) for v in [x.rstrip().split('\t') for x in (R/'06_enrichment/MSigDB_Hallmark_2020.gmt').read_text().splitlines()]}
rows=[];nullrows=[];coverage=[];checks=[];pathrows=[];networkrows=[];generows=[]
def propagate(C,Q,ti,fold):
 U=np.zeros_like(Q);U[:,ti]=np.log1p(fold*np.expm1(Q[:,ti]))-Q[:,ti];D=U.copy();changed=U[:,ti]!=0
 for _ in range(3):
  D=(C.T@D.T).T;D[changed,ti]=U[changed,ti];D=np.maximum(Q+D,0)-Q
 return Q+D
for ct in cts:
 rng=np.random.default_rng(seed+zlib.crc32(ct.encode()));obs=a.obs[a.obs.celltype==ct];counts=obs.groupby('donor',observed=True).size();valid=set(counts[counts>=20].index);obs=obs[obs.donor.isin(valid)]
 old=R/'10_virtual_KO'/f'{ct}_sampled_cells.tsv'
 if ct in ['Epithelial','T_NK','Macrophage_Monocyte'] and old.exists():
  chosen=pd.read_csv(old,sep='\t',index_col=0).index;chosen=chosen[chosen.isin(obs.index)]
 else:chosen=np.concatenate([rng.choice(z.index,min(100,len(z)),replace=False) for _,z in obs.groupby('donor',observed=True)])
 sub=a[chosen].copy();full=sub.X.toarray().astype('float64');expressed=(full>0).mean(0)>=.02;hvg=set(sub.var_names[np.argsort(-full.var(0))[:1500]]);genes=sorted((hvg|sg|set(prior.tf)|set(panel))&set(sub.var_names[expressed]));raw=pd.DataFrame(full[:,sub.var_names.get_indexer(genes)],index=sub.obs_names,columns=genes);smooth=raw.copy()
 for d,j in sub.obs.groupby('donor',observed=True).indices.items():
  x=raw.iloc[j].values;pcs=PCA(n_components=min(20,len(j)-1),random_state=seed).fit_transform(x);nn=NearestNeighbors(n_neighbors=min(10,len(j))).fit(pcs).kneighbors(pcs,return_distance=False);smooth.iloc[j]=x[nn].mean(1)
 sub.obs.to_csv(O/f'{ct}_sampled_cells.tsv',sep='\t');pr=prior[prior.tf.isin(genes)&prior.gene.isin(genes)];tfmap=pr.groupby('gene').tf.apply(list).to_dict();gix={g:i for i,g in enumerate(genes)};allshared=np.array([g in sg for g in genes]);wp=[];pn=[];sizes=[]
 for name,gs in pways.items():
  members=[gix[g] for g in gs if g in gix]
  if len(members)>=10:
   v=np.zeros(len(genes));v[members]=1/len(members);wp.append(v);pn.append(name);sizes.append(len(members))
 W=np.array(wp);ctresponses=[]
 for donor in sorted(sub.obs.loc[sub.obs.group=='Disease','donor'].unique()):
  train=smooth.loc[sub.obs.donor!=donor];query=smooth.loc[sub.obs.donor==donor];Q=query.values;control=sub.obs.group=='Control';ref=smooth.loc[control].groupby(sub.obs.loc[control,'donor'],observed=True).mean().mean(0).values
  coef=ns['_getCoefMatrix'](train,tfmap,alpha=10,verbose=False);C=csr_matrix(coef.values);save_npz(O/'models'/f'{ct}_{donor}_coefficients.npz',C)
  degree=np.asarray((C!=0).sum(1)).ravel();active=[g for g,i in gix.items() if degree[i]>0];means=train.mean();zx=pd.Series(rankdata(means.loc[active])/len(active),index=active);zd=pd.Series(rankdata([degree[gix[g]] for g in active])/len(active),index=active)
  testtf=next(g for g in panel if g in active);ti=gix[testtf];inter=query.copy();inter[testtf]=0.;native=ns['_do_simulation'](coef,inter,query,3).values;fast=propagate(C,Q,ti,0);err=float(np.max(np.abs(native-fast)));assert err<1e-10;assert np.allclose(propagate(C,Q,ti,1),Q,atol=1e-12)
  pred=Q@coef.values+train.mean().values-train.mean().values@coef.values;supported=np.array([g in tfmap for g in genes]);mse=np.mean((pred[:,supported]-Q[:,supported])**2);base=np.mean((train.mean().values[supported]-Q[:,supported])**2)
  checks.append(dict(celltype=ct,donor=donor,n_cells=len(Q),n_genes=len(genes),active_TFs=len(active),native_max_abs_error=err,relative_MSE_improvement=1-mse/base))
  if donor==sorted(sub.obs.loc[sub.obs.group=='Disease','donor'].unique())[0]:
   rr,cc=C.nonzero();networkrows.extend(dict(celltype=ct,donor=donor,source=genes[i],target=genes[j],coefficient=float(C[i,j])) for i,j in zip(rr,cc) if genes[i] in panel)
  def metrics(g,P):
   idx=allshared.copy();idx[gix[g]]=False;D=P-Q;refdelta=ref-Q;den=np.mean(refdelta[:,idx]**2)
   return dict(relative_distance_rescue=1-np.mean((P[:,idx]-ref[idx])**2)/den,projection_to_control=np.sum(D[:,idx]*refdelta[:,idx])/np.sum(refdelta[:,idx]**2),mean_abs_downstream_change=np.mean(np.abs(D[:,idx])),active_outdegree=int(degree[gix[g]]),n_score_genes=int(idx.sum()))
  deltas=[];tg=[];fd=[]
  for g in panel:
   status='OK' if g in active else ('ABSENT_OR_LOW_EXPRESSION' if g not in genes else 'NO_ACTIVE_OUTGOING_EDGES');coverage.append(dict(celltype=ct,donor=donor,gene=g,status=status,n_cells=len(Q),n_controls=sub.obs.loc[control,'donor'].nunique(),expressing_fraction=float((query[g]>0).mean()) if g in genes else np.nan))
   if status!='OK':continue
   for fold in doses:
    P=propagate(C,Q,gix[g],fold);met=metrics(g,P);rows.append(dict(celltype=ct,donor=donor,gene=g,fold=fold,**met));md=(P-Q).mean(0);deltas.append(md.astype('float32'));tg.append(g);fd.append(fold)
    downstream=md.copy();downstream[gix[g]]=0;vals=W@downstream
    pathrows.extend(dict(celltype=ct,donor=donor,target=g,fold=fold,pathway=path,n_genes=sz,mean_predicted_log_change=float(val)) for path,sz,val in zip(pn,sizes,vals))
    if fold in [0,2]:ctresponses.append((donor,g,fold,md))
  np.savez_compressed(O/'transcriptomes'/f'{ct}_{donor}.npz',genes=np.array(genes),targets=np.array(tg),folds=np.array(fd),mean_delta=np.array(deltas),baseline_mean=Q.mean(0),control_reference=ref)
  # All non-panel active TF controls; matching uses observable expression/outdegree, never rescue.
  pool=[g for g in active if g not in panel];control_results={}
  for g in pool:
   for fold in [0.,2.]:control_results[g,fold]=metrics(g,propagate(C,Q,gix[g],fold))['relative_distance_rescue']
  for g in [g for g in panel if g in active]:
   dist=((zx-zx[g])**2+(zd-zd[g])**2).loc[pool];matches=dist.nsmallest(30)
   for match,dd in matches.items():
    for fold in [0.,2.]:nullrows.append(dict(celltype=ct,donor=donor,matched_to=g,gene=match,fold=fold,matching_distance=float(dd),relative_distance_rescue=control_results[match,fold]))
  print(ct,donor,'fit+24 targets+doses+nulls',round(time.time()-start,1),'s',flush=True)
  for name,data in [('donor_responses',rows),('matched_TF_controls',nullrows),('coverage',coverage),('model_checks',checks)]:pd.DataFrame(data).to_csv(O/f'{name}.tsv',sep='\t',index=False)
 for g in panel:
  for fold in [0.,2.]:
   arr=[x[3] for x in ctresponses if x[1]==g and x[2]==fold]
   if len(arr)<3:continue
   arr=np.array(arr);mean=arr.mean(0);consistent=np.maximum((arr>1e-10).mean(0),(arr< -1e-10).mean(0));generows.extend(dict(celltype=ct,target=g,fold=fold,gene=gn,mean_predicted_log_change=float(mean[i]),donor_sign_consistency=float(consistent[i]),n_donors=len(arr),forced_target=gn==g) for i,gn in enumerate(genes))
pd.DataFrame(pathrows).to_csv(O/'pathway_responses.tsv.gz',sep='\t',index=False);pd.DataFrame(generows).to_csv(O/'gene_responses.tsv.gz',sep='\t',index=False);pd.DataFrame(networkrows).to_csv(O/'representative_network_edges.tsv.gz',sep='\t',index=False)
df=pd.DataFrame(rows);null=pd.DataFrame(nullrows);summary=[];rng=np.random.default_rng(seed)
for (ct,g,fold),z in df.groupby(['celltype','gene','fold']):
 v=z.relative_distance_rescue.values;n=len(v);rec=dict(celltype=ct,gene=g,fold=fold,n_donors=n,mean_rescue=float(v.mean()),min_rescue=float(v.min()),max_rescue=float(v.max()),positive_donor_fraction=float((v>0).mean()),mean_abs_downstream_change=float(z.mean_abs_downstream_change.mean()))
 if fold in [0.,2.] and n>=3:
  flips=np.array([np.mean(v*np.array(signs)) for signs in itertools.product([-1,1],repeat=n)]);rec['exact_p']=float((np.abs(flips)>=abs(v.mean())-1e-14).mean());nz=null[(null.celltype==ct)&(null.matched_to==g)&(null.fold==fold)];mat=nz.pivot(index='gene',columns='donor',values='relative_distance_rescue').reindex(columns=sorted(z.donor)).dropna();vv=mat.mean(1).values
  rec.update(matched_unique_TFs=len(vv),matched_p=float((1+(vv>=v.mean()).sum())/(len(vv)+1)) if len(vv) else np.nan,null_median=float(np.median(vv)) if len(vv) else np.nan,null_low=float(np.quantile(vv,.025)) if len(vv) else np.nan,null_high=float(np.quantile(vv,.975)) if len(vv) else np.nan)
 summary.append(rec)
s=pd.DataFrame(summary)
for col in ['exact_p','matched_p']:
 ix=s[col].notna();s.loc[ix,col.replace('_p','_FDR')]=false_discovery_control(s.loc[ix,col])
s.to_csv(O/'response_summary.tsv',sep='\t',index=False)
receipt=dict(status='complete',targets=len(panel),contexts=len(cts),heldout_models=len(checks),donor_dose_responses=len(rows),eligible_target_contexts=int(s[s.fold==0].shape[0]),matched_tests=int(s.matched_p.notna().sum()),matched_FDR05=int((s.matched_FDR<.05).sum()),exact_FDR05=int((s.exact_FDR<.05).sum()),wall_seconds=time.time()-start,experimental_validation=False)
(O/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
