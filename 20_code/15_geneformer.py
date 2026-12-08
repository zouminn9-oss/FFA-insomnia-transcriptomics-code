from pathlib import Path
import os,pickle,json,hashlib,time
import numpy as np,pandas as pd,anndata as ad,torch
from scipy import sparse
from transformers import BertForMaskedLM
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'08_deep_learning/geneformer_v2';out=R/'08_deep_learning'/os.environ.get('GENEFORMER_OUTPUT','geneformer_results');out.mkdir(exist_ok=True)
torch.set_num_threads(4);torch.manual_seed(20260928);rng=np.random.default_rng(20260928)
a=ad.read_h5ad(R/'09_single_cell/FFA_atlas_reviewed.h5ad');tok=pickle.load(open(O/'token_dictionary_gc104M.pkl','rb'));med=pickle.load(open(O/'gene_median_dictionary_gc104M.pkl','rb'));mp=pickle.load(open(O/'ensembl_mapping_dict_gc104M.pkl','rb'))
cts=['Epithelial','T_NK','Macrophage_Monocyte'];panel=['CELF2','DRAM1','GVINP1','IFI44','IRF1','IRF8','TCF4']
sel=[]
for (ct,d),ix in a.obs.groupby(['celltype','donor'],observed=True).indices.items():
 if ct in cts:sel.extend(rng.choice(ix,min(int(os.environ.get('GENEFORMER_CELLS_PER_DONOR','8')),len(ix)),replace=False))
b=a[sel].copy();b.obs.to_csv(out/'sampled_cells.tsv',sep='\t');del a
ens=[mp.get(str(e),str(e)) for e in b.var.gene_ids];unique=sorted(set(e for e in ens if e in tok and e in med));pos={e:i for i,e in enumerate(unique)}
ri=[];ci=[]
for i,e in enumerate(ens):
 if e in pos:ri.append(i);ci.append(pos[e])
collapse=sparse.csr_matrix((np.ones(len(ri)),(ri,ci)),shape=(b.n_vars,len(unique)))
counts=b.layers['counts'];X=(counts@collapse).tocsr();tot=np.asarray(counts.sum(1)).ravel();norm=np.array([med[e] for e in unique]);tokens=np.array([tok[e] for e in unique]);seq=[]
for i in range(b.n_obs):
 row=X.getrow(i);v=row.data/tot[i]*10000/norm[row.indices];order=np.argsort(-v);seq.append(tokens[row.indices[order]][:4094].tolist())
target={g:tok.get(ens[b.var_names.get_loc(g)]) if g in b.var_names else None for g in panel}
(out/'token_coverage.json').write_text(json.dumps({'target_tokens':target,'cells':b.n_obs,'mapped_genes':len(unique),'sequence_lengths':[len(s) for s in seq]},indent=2))
model=BertForMaskedLM.from_pretrained(str(O),local_files_only=True).bert.eval()
def embed(s):
 ids=torch.tensor([[tok['<cls>']]+s+[tok['<eos>']]],dtype=torch.long)
 with torch.inference_mode():h=model(input_ids=ids,attention_mask=torch.ones_like(ids)).last_hidden_state[0,1:-1].float().cpu().numpy()
 return h.mean(0),h
shared=pd.read_csv(R/'05_shared_DEG/FFA_insomnia/Shared_Concordant.tsv',sep='\t').gene
lookup={g:tok.get(ens[b.var_names.get_loc(g)]) for g in shared if g in b.var_names};inv={t:g for g,t in lookup.items() if t is not None};embs={};counts={}
base=[];gene_rows=[]
for i,s in enumerate(seq):
 e,h=embed(s);base.append(e);obs=b.obs.iloc[i]
 for j,t in enumerate(s):
  if t in inv:
   k=(str(obs.donor),str(obs.group),str(obs.celltype),inv[t]);embs[k]=embs.get(k,np.zeros(h.shape[1],dtype=np.float32))+h[j];counts[k]=counts.get(k,0)+1
 for g,t in target.items():
  if t in s:gene_rows.append({'cell':b.obs_names[i],'gene':g,'token_rank':s.index(t)+1})
 print('baseline',i,len(s),flush=True)
keys=list(embs);vectors=np.array([embs[k]/counts[k] for k in keys]);gm=pd.DataFrame(keys,columns=['donor','group','celltype','gene']);gm['n_cells']=list(counts.values());gm.to_csv(out/'shared_gene_embedding_metadata.tsv',sep='\t',index=False);np.savez_compressed(out/'shared_gene_donor_embeddings.npz',embeddings=vectors)
gr=[]
for (ct,g),ix in gm.groupby(['celltype','gene']).indices.items():
 d=[j for j in ix if gm.iloc[j].group=='Disease'];c=[j for j in ix if gm.iloc[j].group=='Control']
 if len(d)<3 or len(c)<3:continue
 vd=vectors[d].mean(0);vc=vectors[c].mean(0);shift=1-float(np.dot(vd,vc)/(np.linalg.norm(vd)*np.linalg.norm(vc)))
 gr.append(dict(gene=g,celltype=ct,contextual_gene_embedding_shift=shift,n_disease_donors=len(d),n_control_donors=len(c),disease_cells=int(gm.iloc[d].n_cells.sum()),control_cells=int(gm.iloc[c].n_cells.sum())))
grp=pd.DataFrame(gr);grp['within_context_shift_percentile']=grp.groupby('celltype').contextual_gene_embedding_shift.rank(pct=True);grp.to_csv(out/'all_shared_gene_contextual_priority.tsv',sep='\t',index=False)
base=np.array(base);np.save(out/'baseline_embeddings.npy',base);pd.DataFrame(gene_rows).to_csv(out/'target_token_presence.tsv',sep='\t',index=False)
def cos(x,y):return float(np.dot(x,y)/(np.linalg.norm(x)*np.linalg.norm(y)))
rows=[]
for i,s in enumerate(seq):
 obs=b.obs.iloc[i];controls=np.where((b.obs.celltype==obs.celltype)&(b.obs.group=='Control')&(b.obs.donor!=obs.donor))[0];ref=base[controls].mean(0)
 for g,t in target.items():
  if t not in s:
   rows.append(dict(cell=b.obs_names[i],donor=obs.donor,group=obs.group,celltype=obs.celltype,gene=g,status='TARGET_NOT_EXPRESSED_OR_TRUNCATED'));continue
  for mode in ['delete','rank_promote']:
   ss=[j for j in s if j!=t]
   if mode=='rank_promote':ss=[t]+ss
   e,_=embed(ss)
   rows.append(dict(cell=b.obs_names[i],donor=obs.donor,group=obs.group,celltype=obs.celltype,gene=g,status='OK',mode=mode,embedding_shift=1-cos(e,base[i]),control_similarity_change=cos(e,ref)-cos(base[i],ref)))
 pd.DataFrame(rows).to_csv(out/'cell_perturbation_results.tsv',sep='\t',index=False)
 print('perturb',i,flush=True)
r=pd.DataFrame(rows);r[r.status=='OK'].groupby(['donor','group','celltype','gene','mode'])[['embedding_shift','control_similarity_change']].mean().reset_index().to_csv(out/'donor_perturbation_results.tsv',sep='\t',index=False)
(out/'receipt.json').write_text(json.dumps({'model_sha256':hashlib.sha256((O/'model.safetensors').read_bytes()).hexdigest(),'torch':torch.__version__,'cells':b.n_obs,'estimand':'contextual embedding only; rank promotion is not abundance OE','status':'completed'},indent=2));print('DONE',flush=True)
