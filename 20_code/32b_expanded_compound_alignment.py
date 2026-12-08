from pathlib import Path
import os
import re,numpy as np,pandas as pd
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'10_virtual_KO/expanded_v2';D=R/'12_virtual_drug';wanted=set(pd.read_csv(D/'DrugReflector_top10.tsv',sep='\t').pert_iname.dropna().str.lower());mp=pd.read_csv(R/'01_data/prepared/hgnc_map.tsv',sep='\t').set_index('input_symbol').symbol.to_dict()
def read(f):
 result={}
 for line in open(f):
  p=line.rstrip().split('\t');m=re.match(r'^(.*?)H-(.*)-([^-]+)$',p[0])
  if m and m.group(2).lower() in wanted:result[p[0]]=(m.group(2).lower(),{mp.get(g,g) for g in p[2:]})
 return result
up=read(D/'LINCS_L1000_Chem_Pert_up.gmt');dn=read(D/'LINCS_L1000_Chem_Pert_down.gmt');r=pd.read_csv(O/'gene_responses.tsv.gz',sep='\t');r=r[(r.fold==0)&~r.forced_target];rows=[]
for (ct,t),z in r.groupby(['celltype','target']):
 v=z.set_index('gene').mean_predicted_log_change
 for term in up.keys()&dn.keys():
  name,ug=up[term];dg=dn[term][1];ug,dg=ug-dg,dg-ug;active=[g for g in (ug|dg)&set(v.index) if abs(v[g])>1e-9]
  if len(active)<5:continue
  sign=np.array([1 if g in ug else -1 for g in active]);delta=v.loc[active].values;rows.append(dict(compound=name,celltype=ct,target=t,LINCS_context=term,active_overlap=len(active),cosine=float(np.dot(sign,delta)/(np.linalg.norm(sign)*np.linalg.norm(delta)))))
x=pd.DataFrame(rows);x.to_csv(O/'compound_KO_alignment_contexts.tsv',sep='\t',index=False);x.groupby(['compound','celltype','target']).agg(contexts=('LINCS_context','count'),median_cosine=('cosine','median'),mean_active_overlap=('active_overlap','mean')).reset_index().to_csv(O/'compound_KO_alignment_summary.tsv',sep='\t',index=False)
print(len(x),'descriptive context alignments')
