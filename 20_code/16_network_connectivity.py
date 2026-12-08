from pathlib import Path
import os
import math,json,re
import numpy as np,pandas as pd,networkx as nx
from scipy.stats import spearmanr,rankdata
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));o=R/'07_PPI';s=pd.read_csv(R/'05_shared_DEG/FFA_insomnia/Shared_Concordant.tsv',sep='\t');edges=pd.read_csv(o/'STRING_network.tsv',sep='\t');G=nx.Graph();G.add_nodes_from(s.gene)
for e in edges.itertuples():
 if e.preferredName_A in G and e.preferredName_B in G and e.score>=.7:G.add_edge(e.preferredName_A,e.preferredName_B,weight=e.score)
mcc=dict.fromkeys(G,0)
for clique in nx.find_cliques(G):
 if len(clique)>1:
  for g in clique:mcc[g]+=math.factorial(len(clique)-1)
between=nx.betweenness_centrality(G);close=nx.closeness_centrality(G)
c=pd.DataFrame([dict(gene=g,degree=G.degree(g),MCC=mcc[g],betweenness=between[g],closeness=close[g]) for g in G]);c.to_csv(o/'centrality_all_shared_genes.tsv',sep='\t',index=False);nx.write_graphml(G,o/'shared_STRING.graphml');(o/'summary.json').write_text(json.dumps({'nodes':len(G),'edges':G.number_of_edges(),'isolates':len(list(nx.isolates(G))),'components':nx.number_connected_components(G),'network_type':'STRING functional; score>=0.7; no added nodes','MCC':'sum (maximal clique size-1)!; singleton contribution zero'},indent=2))
# Independent code, overlapping LINCS data family: not biological validation.
o=R/'12_virtual_drug';stats=pd.read_csv(R/'05_shared_DEG/FFA_insomnia/common_gene_statistics.tsv',sep='\t').set_index('gene')
v=(stats.statistic_hair.rank(pct=True)-.5)*2
# Current-symbol mapping, approved symbols take precedence.
mp=pd.read_csv(R/'01_data/prepared/hgnc_map.tsv',sep='\t').set_index('input_symbol').symbol.to_dict()
def read(f):
 d={}
 for l in open(f):
  a=l.rstrip('\n').split('\t');gs={mp.get(g,g) for g in a[2:]};gs=gs&set(v.index)
  d[a[0]]=(float(v.loc[list(gs)].mean()) if len(gs)>=10 else np.nan,len(gs))
 return d
up=read(o/'LINCS_L1000_Chem_Pert_up.gmt');dn=read(o/'LINCS_L1000_Chem_Pert_down.gmt');rows=[]
for term in sorted(up.keys()&dn.keys()):
 # Context ends at first H- delimiter; compound name may contain hyphens.
 mt=re.match(r'^(.*?)H-(.*)-([^-]+)$',term)
 if mt:rows.append(dict(term=term,compound_name=mt.group(2).lower(),context=mt.group(1)+'H',dose=mt.group(3),connectivity_reversal=dn[term][0]-up[term][0],n_up=up[term][1],n_down=dn[term][1]))
x=pd.DataFrame(rows);x.to_csv(o/'LINCS_context_connectivity.tsv.gz',sep='\t',index=False)
y=x.groupby('compound_name').agg(LINCS_reversal=('connectivity_reversal','median'),LINCS_contexts=('connectivity_reversal','count')).reset_index();y['LINCS_rank']=rankdata(-y.LINCS_reversal,nan_policy='omit');y.to_csv(o/'LINCS_compound_connectivity.tsv',sep='\t',index=False)
dr=pd.read_csv(o/'DrugReflector_full_library.tsv',sep='\t');dr['compound_name']=dr.pert_iname.str.lower();z=dr.merge(y,on='compound_name',how='left');z.to_csv(o/'DrugReflector_LINCS_comparison.tsv',sep='\t',index=False)
w=z.dropna(subset=['LINCS_reversal']).drop_duplicates('compound_name');q={'matched_compounds':len(w),'LINCS_compounds':len(y),'contexts':len(x),'rank_spearman':float(spearmanr(w.aggregate_rank,w.LINCS_rank).statistic),'limitation':'Overlapping LINCS source family; context aggregation and name-based matching; gene-set comparator, not CLUE tau.'};(o/'LINCS_comparison_summary.json').write_text(json.dumps(q,indent=2));print(q)
