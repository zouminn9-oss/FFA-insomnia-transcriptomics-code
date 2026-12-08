"""Prior-constrained adaptation; pinned unmodified numerical kernels, donor unit."""
from pathlib import Path
import ast,os,json,sys,itertools
import numpy as np,pandas as pd,anndata as ad
from sklearn.linear_model import Ridge
from sklearn.neighbors import NearestNeighbors
from sklearn.decomposition import PCA
from tqdm.auto import tqdm
from scipy.stats import rankdata
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'10_virtual_KO';O.mkdir(exist_ok=True);OE=R/'11_virtual_OE';OE.mkdir(exist_ok=True)
rng=np.random.default_rng(20260928);src=R/'08_deep_learning/celloracle_audit_sources';ns=dict(np=np,pd=pd,Ridge=Ridge,tqdm=tqdm)
for f,names in [('celloracle__utility__utility.py',{'intersect'}),('celloracle__trajectory__oracle_GRN.py',{'_getCoefMatrix','_do_simulation'})]:
 tree=ast.parse((src/f).read_text());nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names];assert {n.name for n in nodes}==names;exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),str(src/f),'exec'),ns)
fit=ns['_getCoefMatrix'];sim=ns['_do_simulation']
# Hand-computable three-node chain and null check.
test=pd.DataFrame([[1.,1.,1.]],columns=['A','B','C']);B=pd.DataFrame([[0,.5,0],[0,0,.2],[0,0,0]],index=test.columns,columns=test.columns);I=test.copy();I['A']=0
assert np.allclose(sim(B,I,test,3),[[0,.5,.9]]);assert np.array_equal(sim(B,test,test,3),test)
a=ad.read_h5ad(R/'09_single_cell/FFA_atlas_reviewed.h5ad');prior=pd.read_csv(R/'13_regulon/dorothea_interactions.tsv',sep='\t').rename(columns={'source_genesymbol':'tf','target_genesymbol':'gene'});prior=prior[prior.dorothea_level.fillna('').str.contains(r'[ABC]')][['tf','gene','dorothea_level']].drop_duplicates(['tf','gene']);prior=prior[prior.tf!=prior.gene]
shared=set(pd.read_csv(R/'05_shared_DEG/FFA_insomnia/Shared_Concordant.tsv',sep='\t').gene);panel=['IRF1','IRF8','TCF4'];cts=['Epithelial','T_NK','Macrophage_Monocyte'];mode=sys.argv[1] if len(sys.argv)>1 else 'base'
rows=[];responses=[];checks=[];nullrows=[]
def save():
 pd.DataFrame(rows).to_csv(O/f'{mode}_donor_rescue.tsv',sep='\t',index=False);pd.DataFrame(checks).to_csv(O/f'{mode}_reconstruction.tsv',sep='\t',index=False)
 pd.DataFrame(responses).to_csv(O/f'{mode}_downstream_responses.tsv.gz',sep='\t',index=False);pd.DataFrame(nullrows).to_csv(O/f'{mode}_matched_TF_null.tsv.gz',sep='\t',index=False)
for ct in cts:
 ix=[]
 for d,j in a.obs[a.obs.celltype==ct].groupby('donor',observed=True).indices.items():
  actual=np.where(a.obs.celltype==ct)[0][j];ix.extend(rng.choice(actual,min(100,len(actual)),replace=False))
 sub=a[ix].copy();full=np.asarray(sub.X.toarray() if hasattr(sub.X,'toarray') else sub.X,dtype=np.float64)
 expressed=(full>0).mean(0)>=.02;variance=full.var(0);hvg=set(sub.var_names[np.argsort(-variance)[:1500]])
 genes=sorted((hvg|shared|set(prior.tf)|set(panel))&set(sub.var_names[expressed]));idx=sub.var_names.get_indexer(genes);raw=pd.DataFrame(full[:,idx],index=sub.obs_names,columns=genes);smooth=raw.copy()
 for d,j in sub.obs.groupby('donor',observed=True).indices.items():
  x=raw.iloc[j].values;p=PCA(n_components=min(20,len(j)-1),random_state=20260928).fit_transform(x);neigh=NearestNeighbors(n_neighbors=min(10,len(j))).fit(p).kneighbors(p,return_distance=False);smooth.iloc[j]=x[neigh].mean(1)
 pr=prior[prior.tf.isin(genes)&prior.gene.isin(genes)].copy();pr.to_csv(O/f'{ct}_prior_edges.tsv',sep='\t',index=False);sub.obs.to_csv(O/f'{ct}_sampled_cells.tsv',sep='\t')
 ds=sorted(sub.obs.loc[sub.obs.group=='Disease','donor'].unique());cfgs=[('base',10,3,True,'ABC',False,2.)] if mode=='base' else [('alpha1',1,3,True,'ABC',False,2.),('alpha100',100,3,True,'ABC',False,2.),('prop1',10,1,True,'ABC',False,2.),('prop5',10,5,True,'ABC',False,2.),('unsmoothed',10,3,False,'ABC',False,2.),('AB',10,3,True,'AB',False,2.),('shuffled',10,3,True,'ABC',True,2.),('OE1p5',10,3,True,'ABC',False,1.5)]
 for donor in ds:
  for label,alpha,nprop,sm,levels,shuffle,oef in cfgs:
   E=smooth if sm else raw;train=E.loc[sub.obs.donor!=donor];query=E.loc[sub.obs.donor==donor];ref=E.loc[(sub.obs.group=='Control')&(sub.obs.donor!=donor)].groupby(sub.obs.loc[(sub.obs.group=='Control')&(sub.obs.donor!=donor),'donor'],observed=True).mean().mean(0)
   pp=pr[pr.dorothea_level.str.contains('['+levels+']')].copy()
   if shuffle:pp['gene']=rng.permutation(pp.gene.values);pp=pp[pp.tf!=pp.gene].drop_duplicates(['tf','gene'])
   tfmap=pp.groupby('gene').tf.apply(list).to_dict();coef=fit(train,tfmap,alpha=alpha,verbose=False)
   pred=query.values@coef.values+train.mean().values-train.mean().values@coef.values
   supported=np.array([g in tfmap for g in genes]);mse=np.mean((pred[:,supported]-query.values[:,supported])**2);baseline=np.mean((train.mean().values[supported]-query.values[:,supported])**2)
   checks.append(dict(celltype=ct,donor=donor,setting=label,genes=len(genes),edges=int((coef.values!=0).sum()),heldout_mse=mse,train_mean_mse=baseline,relative_MSE_improvement=1-mse/baseline))
   assert np.allclose(sim(coef,query,query,nprop),query)
   degree=(coef!=0).sum(1);active=degree[degree>0].index.tolist();means=train.mean();zexpr=pd.Series(rankdata(means.loc[active])/len(active),index=active);zdeg=pd.Series(rankdata(degree.loc[active])/len(active),index=active)
   matched={};todo=list(panel)
   if mode=='base':
    for tf in panel:
     if tf not in active:continue
     dist=(zexpr-zexpr[tf])**2+(zdeg-zdeg[tf])**2;matched[tf]=dist.drop(index=[g for g in panel if g in dist.index]).nsmallest(20).index.tolist();todo.extend(matched[tf])
   results={}
   for tf in dict.fromkeys(todo):
    if tf not in active:
     rows.append(dict(celltype=ct,donor=donor,setting=label,gene=tf,status='NOT_TESTABLE_NO_ACTIVE_EDGES'));continue
    downstream=np.array([g!=tf and g in shared for g in genes]);delta_ref=ref.values-query.values;den=np.sum(delta_ref[:,downstream]**2);base_dist=np.mean(delta_ref[:,downstream]**2)
    for perturb,fold in [('KO',0),('OE',oef)]:
     inter=query.copy();inter[tf]=np.log1p(fold*np.expm1(query[tf]));prediction=sim(coef,inter,query,nprop);delta=prediction-query
     # positive projected shift and distance reduction both mean closer to reference.
     projection=float(np.sum(delta.values[:,downstream]*delta_ref[:,downstream])/den) if den>0 else np.nan
     rescue=1-float(np.mean((prediction.values[:,downstream]-ref.values[downstream])**2))/base_dist
     row=dict(celltype=ct,donor=donor,setting=label,gene=tf,perturbation=perturb,fold=fold,status='OK',projection_to_control=projection,relative_distance_rescue=rescue,active_outdegree=int(degree[tf]),n_score_genes=int(downstream.sum()),target_expressed_fraction=float((query[tf]>0).mean()),out_of_training_range_fraction=float(((prediction.values<train.min().values)|(prediction.values>train.max().values)).mean()))
     results[(tf,perturb)]=row
     if tf in panel:
      rows.append(row)
      if mode=='base':
       md=delta.mean();responses.extend(dict(celltype=ct,donor=donor,target=tf,perturbation=perturb,gene=g,baseline_mean_log_expression=float(query[g].mean()),predicted_mean_log_expression=float(prediction[g].mean()),predicted_log_expression_change=float(md[g]),forced_target=g==tf) for g in genes)
   if mode=='base':
    for target,controls in matched.items():
     for tf in controls:
      for perturb in ['KO','OE']:
       rr=results[(tf,perturb)].copy();rr['matched_to']=target;nullrows.append(rr)
   save();print(ct,donor,label,'DONE',flush=True)
# Descriptive donor intervals; exact sign-flip, not cell-level inference.
df=pd.DataFrame(rows);summ=[]
for key,z in df[df.status=='OK'].groupby(['celltype','setting','gene','perturbation']):
 v=z.relative_distance_rescue.values;n=len(v);null=np.array([np.mean(v*np.array(s)) for s in itertools.product([-1,1],repeat=n)]);boot=np.mean(rng.choice(v,(2000,n),replace=True),axis=1)
 summ.append(dict(zip(['celltype','setting','gene','perturbation'],key),n_donors=n,mean_rescue=float(v.mean()),CI_low=float(np.quantile(boot,.025)),CI_high=float(np.quantile(boot,.975)),exact_signflip_p=float(np.mean(np.abs(null)>=abs(v.mean())-1e-14))))
summ=pd.DataFrame(summ);summ.to_csv(O/f'{mode}_donor_summary.tsv',sep='\t',index=False);summ[summ.perturbation=='OE'].to_csv(OE/f'{mode}_donor_summary.tsv',sep='\t',index=False)
(O/f'{mode}_receipt.json').write_text(json.dumps({'status':'complete','adaptation':'DoRothEA constrained; official CellOracle numerical kernels; manual donor-safe smoothing; fold OE adapted','seed':20260928,'no_intervention_passed':True,'hand_graph_test_passed':True,'causal_validation':False},indent=2));print('ALL DONE',flush=True)
