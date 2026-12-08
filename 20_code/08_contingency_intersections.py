from pathlib import Path
import os
import pandas as pd
import numpy as np
from statsmodels.stats.multitest import multipletests
import json
ROOT=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));BASE=ROOT/'15_statistics/contingency'
rows=[];summaries=[]
for hair,path in [('FFA',ROOT/'14_validation/hair_strata'),('LPP',BASE/'LPP')]:
    h=pd.read_csv(path/'ranked_statistics.tsv',sep='\t')
    for psych in ['MDD','bipolar','insomnia']:
        p=pd.read_csv(BASE/psych/'ranked_statistics.tsv',sep='\t')
        x=h.merge(p,on='gene',suffixes=('_hair','_psych'))
        x['pair']=hair+'__'+psych;x['concordant']=np.sign(x.logFC_hair)==np.sign(x.logFC_psych)
        x['intersection_p']=np.where(x.concordant,np.maximum(x.PValue_hair,x.PValue_psych),1.)
        x['shared_primary']=x.primary_hair & x.primary_psych & x.concordant
        rows.append(x)
allx=pd.concat(rows,ignore_index=True);allx['six_pair_gene_FDR']=multipletests(allx.intersection_p,method='fdr_bh')[1]
allx.to_csv(BASE/'all_six_pair_statistics.tsv.gz',sep='\t',index=False)
for pair,x in allx.groupby('pair',sort=False):
    z=x[x.shared_primary].copy();z.to_csv(BASE/f'{pair}_shared.tsv',sep='\t',index=False)
    summaries.append(dict(pair=pair,common_genes=len(x),shared_up=int((z.logFC_hair>0).sum()),shared_down=int((z.logFC_hair<0).sum()),shared_family_FDR10=int((z.six_pair_gene_FDR<.1).sum()),eligible_panel=int((z.six_pair_gene_FDR<.1).sum())>=3))
pd.DataFrame(summaries).to_csv(BASE/'pair_screen_summary.tsv',sep='\t',index=False)
print(json.dumps(summaries,indent=2))
