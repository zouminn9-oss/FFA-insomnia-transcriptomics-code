from pathlib import Path
import os
import numpy as np,pandas as pd,json,itertools
from scipy.stats import false_discovery_control
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'10_virtual_KO';rng=np.random.default_rng(20260928)
r=pd.read_csv(O/'base_donor_rescue.tsv',sep='\t');null=pd.read_csv(O/'base_matched_TF_null.tsv.gz',sep='\t');rows=[]
for (ct,g,pert),z in r[r.status=='OK'].groupby(['celltype','gene','perturbation']):
 n=null[(null.celltype==ct)&(null.matched_to==g)&(null.perturbation==pert)];donors=sorted(z.donor)
 # Same null TF across all donors. Complete matched intersection is the finite comparison pool.
 mat=n.pivot(index='gene',columns='donor',values='relative_distance_rescue').reindex(columns=donors).dropna()
 finite=mat.mean(1).values;dist=rng.choice(finite,10000,replace=True);obs=z.relative_distance_rescue.mean()
 rows.append(dict(celltype=ct,gene=g,perturbation=pert,observed_mean_rescue=obs,matched_TF_unique=len(finite),draws=10000,matched_null_mean=finite.mean(),matched_null_low=np.quantile(dist,.025),matched_null_high=np.quantile(dist,.975),monte_carlo_tail_fraction=float((dist>=obs).mean()),empirical_P_greater=(1+(finite>=obs).sum())/(len(finite)+1),n_donors=len(donors)))
p=pd.DataFrame(rows);p['empirical_FDR']=false_discovery_control(p.empirical_P_greater);p.to_csv(O/'matched_TF_10000_resampling.tsv',sep='\t',index=False)
# Model-derived pathway and regulon changes, not measured DE or inferential enrichment.
def gmt(f):
 return {a[0]:set(a[2:]) for a in [l.rstrip('\n').split('\t') for l in open(f)]}
files=list((R/'06_enrichment').rglob('*Hallmark*.gmt'));pathways=gmt(files[0]);prior=pd.read_csv(R/'13_regulon/dorothea_interactions.tsv',sep='\t');prior=prior[prior.dorothea_level.fillna('').str.contains('[ABC]') & (prior.is_stimulation!=prior.is_inhibition)];prior['mor']=np.where(prior.is_stimulation,1,-1)
x=pd.read_csv(O/'base_downstream_responses.tsv.gz',sep='\t');rows=[];regs=[]
for (ct,d,t,pert),z in x.groupby(['celltype','donor','target','perturbation']):
 v=z[~z.forced_target].set_index('gene').predicted_log_expression_change
 for path,gs in pathways.items():
  common=sorted(gs&set(v.index))
  if len(common)>=10:rows.append(dict(celltype=ct,donor=d,target=t,perturbation=pert,pathway=path,n_genes=len(common),mean_predicted_log_change=v.loc[common].mean()))
 for tf,net in prior.groupby('source_genesymbol'):
  net=net.drop_duplicates('target_genesymbol');net=net[net.target_genesymbol.isin(v.index)]
  if len(net)>=5:regs.append(dict(celltype=ct,donor=d,target=t,perturbation=pert,regulon=tf,n_targets=len(net),signed_predicted_regulon_change=float(np.dot(v.loc[net.target_genesymbol],net.mor)/np.sqrt(len(net)))))
pd.DataFrame(rows).to_csv(O/'predicted_pathway_changes.tsv',sep='\t',index=False);pd.DataFrame(regs).to_csv(O/'predicted_regulon_changes.tsv.gz',sep='\t',index=False)
sens=pd.read_csv(O/'sensitivity_donor_summary.tsv',sep='\t');base=pd.read_csv(O/'base_donor_summary.tsv',sep='\t');joined=sens.merge(base[['celltype','gene','perturbation','mean_rescue']],on=['celltype','gene','perturbation'],suffixes=('_sensitivity','_base'));joined['same_sign']=joined.mean_rescue_sensitivity*joined.mean_rescue_base>0;joined.to_csv(O/'sensitivity_direction_comparison.tsv',sep='\t',index=False)
(O/'statistics_note.md').write_text('''# Perturbation statistics\n10,000 matched-TF Monte Carlo draws sample the mean donor response of the SAME null TF across every donor, using the complete intersection of the20 nearest active TFs per target/context/donor. These are not10,000 independent genes or donors. The reported finite-pool p value is(1+number of null TF means at least the observed mean)/(1+number of complete null TFs); the Monte Carlo tail fraction is only descriptive. Matching uses expression and outgoing-degree rank. Higher rescue is tested one-sided; BH spans every tested target/context/direction. Biological replication is four disease donors. Two-sided exact sign-flip p-values have minimum0.125; percentile bootstrap intervals with four donors are descriptive and may disagree with exact tests. Pathway and regulon changes summarize model outputs without labeling them measured DEGs.\n''')
print(p.to_string(index=False));print('DONE')
