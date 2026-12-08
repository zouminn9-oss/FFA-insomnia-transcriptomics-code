from pathlib import Path
import os
import re,json
import numpy as np,pandas as pd
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'12_virtual_drug';dr=pd.read_csv(O/'DrugReflector_top10.tsv',sep='\t');wanted=set(dr.pert_iname.dropna().str.lower());mp=pd.read_csv(R/'01_data/prepared/hgnc_map.tsv',sep='\t').set_index('input_symbol').symbol.to_dict()
def read(f):
 result={}
 for line in open(f):
  p=line.rstrip('\n').split('\t');m=re.match(r'^(.*?)H-(.*)-([^-]+)$',p[0])
  if m and m.group(2).lower() in wanted:result[p[0]]=(m.group(2).lower(),{mp.get(g,g) for g in p[2:]})
 return result
up=read(O/'LINCS_L1000_Chem_Pert_up.gmt');dn=read(O/'LINCS_L1000_Chem_Pert_down.gmt');resp=pd.read_csv(R/'10_virtual_KO/base_downstream_responses.tsv.gz',sep='\t');resp=resp[(resp.perturbation=='KO')&~resp.forced_target];rows=[]
for (ct,t),z in resp.groupby(['celltype','target']):
 v=z.groupby('gene').predicted_log_expression_change.mean()
 for term in up.keys()&dn.keys():
  name,ug=up[term];dg=dn[term][1];ug,dg=ug-dg,dg-ug;common=sorted((ug|dg)&set(v.index));active=[g for g in common if abs(v[g])>1e-9]
  if len(active)<5:continue
  sign=np.array([1 if g in ug else -1 for g in active]);delta=v.loc[active].values;cos=float(np.dot(sign,delta)/(np.linalg.norm(sign)*np.linalg.norm(delta)))
  rows.append(dict(compound=name,celltype=ct,target=t,LINCS_context=term,active_overlap=len(active),drug_KO_signature_cosine=cos))
x=pd.DataFrame(rows);x.to_csv(O/'compound_KO_context_alignment.tsv',sep='\t',index=False)
if len(x):x.groupby(['compound','celltype','target']).agg(contexts=('LINCS_context','count'),median_cosine=('drug_KO_signature_cosine','median'),mean_active_overlap=('active_overlap','mean')).reset_index().to_csv(O/'compound_KO_alignment_summary.tsv',sep='\t',index=False)
(O/'integration_boundary.md').write_text('''# Compound and virtual-target integration\nA positive drug–KO signature cosine means public LINCS up/down genes align with the model-derived downstream KO mean change over at least5 active overlapping genes. Context medians are descriptive. This reuses LINCS and the same GRN predictions; it is neither independent validation nor evidence that the compound binds/inhibits the TF. Unmatched compounds or insufficient overlaps are unavailable, not zero. No direct drug–target mechanism is established.\n''')
print('Context alignments',len(x))
