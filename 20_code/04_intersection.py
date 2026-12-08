"""Prespecified intersections, replication and rank-based sensitivity analysis."""
from pathlib import Path
import os
import pandas as pd
import numpy as np
from scipy.stats import spearmanr, rankdata, fisher_exact
from statsmodels.stats.multitest import multipletests
import json
ROOT=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));OUT=ROOT/'05_shared_DEG'
h=pd.read_csv(ROOT/'03_bulk_hair/discovery/ranked_statistics.tsv',sep='\t')
p=pd.read_csv(ROOT/'04_bulk_psych/discovery/ranked_statistics.tsv',sep='\t')
h[h.primary].to_csv(OUT/'Hair_DEGs.tsv',sep='\t',index=False)
p[p.primary].to_csv(OUT/'Psych_DEGs.tsv',sep='\t',index=False)
x=h.merge(p,on='gene',suffixes=('_hair','_psych'))
concordant=np.sign(x.logFC_hair)==np.sign(x.logFC_psych)
selected=x.primary_hair & x.primary_psych
shared=x[selected & concordant].copy();discordant=x[selected & ~concordant].copy()
shared.to_csv(OUT/'Shared_Concordant.tsv',sep='\t',index=False)
shared[shared.logFC_hair>0].to_csv(OUT/'Shared_Up.tsv',sep='\t',index=False)
shared[shared.logFC_hair<0].to_csv(OUT/'Shared_Down.tsv',sep='\t',index=False)
discordant.to_csv(OUT/'Shared_Discordant.tsv',sep='\t',index=False)
x.to_csv(OUT/'common_gene_statistics.tsv.gz',sep='\t',index=False)
stats=dict(common_tested=len(x),hair_primary=int(h.primary.sum()),psych_primary=int(p.primary.sum()),shared_up=int((shared.logFC_hair>0).sum()),shared_down=int((shared.logFC_hair<0).sum()),discordant=len(discordant),strict_shared=int((x.strict_hair & x.strict_psych & concordant).sum()),seed=20260928)
stats['common_logFC_spearman']=float(spearmanr(x.logFC_hair,x.logFC_psych).statistic)
stats['shared_logFC_spearman']=float(spearmanr(shared.logFC_hair,shared.logFC_psych).statistic) if len(shared)>2 else None
ra=rankdata(x.statistic_hair);rb=rankdata(x.statistic_psych);ra=(ra-ra.mean())/np.linalg.norm(ra-ra.mean());rb=(rb-rb.mean())/np.linalg.norm(rb-rb.mean())
rho=float(ra@rb);rng=np.random.default_rng(20260928);null=np.array([ra@rng.permutation(rb) for _ in range(10000)])
stats['rank_statistic_spearman']=rho;stats['rank_permutation_p_two_sided']=float((1+(abs(null)>=abs(rho)).sum())/(len(null)+1))
stats['rank_null']='gene-label exchangeability; correlated genes violate independence; descriptive only'
np.save(OUT/'rank_permutation_null.npy',null)
table=[[int(selected.sum()),int((x.primary_hair & ~x.primary_psych).sum())],[int((~x.primary_hair & x.primary_psych).sum()),int((~x.primary_hair & ~x.primary_psych).sum())]]
stats['overlap_fisher_p']=float(fisher_exact(table,alternative='greater').pvalue)
validation=[]
for side,path in [('hair','14_validation/hair'),('hair_strata','14_validation/hair_strata'),('psych','14_validation/psych')]:
    f=ROOT/path/'ranked_statistics.tsv'
    if not f.exists():continue
    v=pd.read_csv(f,sep='\t');z=shared[['gene','logFC_hair','logFC_psych']].merge(v,on='gene',how='left')
    z['validation_dataset']=side
    z['candidate_FDR']=np.nan
    ok=z.PValue.notna()
    if ok.any():z.loc[ok,'candidate_FDR']=multipletests(z.loc[ok,'PValue'],method='fdr_bh')[1]
    z['concordant']=np.sign(z.logFC)==np.sign(z.logFC_hair if side.startswith('hair') else z.logFC_psych)
    z['replicated']=z.concordant & (z.candidate_FDR<.05)
    validation.append(z)
if validation:pd.concat(validation).to_csv(ROOT/'14_validation/shared_gene_replication.tsv',sep='\t',index=False)
(OUT/'intersection_summary.json').write_text(json.dumps(stats,indent=2,allow_nan=False));print(json.dumps(stats,indent=2))
