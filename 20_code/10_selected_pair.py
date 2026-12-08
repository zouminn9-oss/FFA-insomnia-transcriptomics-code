from pathlib import Path
import os
import pandas as pd
import numpy as np
import json,shutil
from scipy.stats import spearmanr
ROOT=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));OUT=ROOT/'05_shared_DEG/FFA_insomnia';OUT.mkdir(exist_ok=True)
h=pd.read_csv(ROOT/'14_validation/hair_strata/ranked_statistics.tsv',sep='\t')
p=pd.read_csv(ROOT/'15_statistics/contingency/insomnia/ranked_statistics.tsv',sep='\t')
x=h.merge(p,on='gene',suffixes=('_hair','_psych'))
allpairs=pd.read_csv(ROOT/'15_statistics/contingency/all_six_pair_statistics.tsv.gz',sep='\t');fdr=allpairs[allpairs.pair=='FFA__insomnia'][['gene','six_pair_gene_FDR']];x=x.merge(fdr,on='gene')
both=x.primary_hair & x.primary_psych;concordant=x.logFC_hair*x.logFC_psych>0
z=x[both & concordant];d=x[both & ~concordant]
for data,name in [(h[h.primary],'Hair_DEGs'),(p[p.primary],'Psych_DEGs'),(z,'Shared_Concordant'),(z[z.logFC_hair>0],'Shared_Up'),(z[z.logFC_hair<0],'Shared_Down'),(d,'Shared_Discordant'),(x,'common_gene_statistics')]:data.to_csv(OUT/f'{name}.tsv',sep='\t',index=False)
summary=dict(hair='FFA',psychiatric='insomnia',selection='contingency_screen_after_null_FFA_PTSD',shared_up=int((z.logFC_hair>0).sum()),shared_down=int((z.logFC_hair<0).sum()),discordant=len(d),strict_concordant=int((x.strict_hair & x.strict_psych & concordant).sum()),six_pair_FDR10=int((z.six_pair_gene_FDR<.1).sum()),common_gene_n=len(x),full_gene_logFC_spearman=float(spearmanr(x.logFC_hair,x.logFC_psych).statistic),selected_gene_logFC_spearman=float(spearmanr(z.logFC_hair,z.logFC_psych).statistic),selected_correlation_warning='selection-biased; descriptive only')
(OUT/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
(ROOT/'00_audit/active_study.json').write_text(json.dumps(dict(working_pair='FFA × insomnia',original_pair='FFA × PTSD',original_pair_concordant_n=0,selection_stage='second_stage_exploratory',hair_statistics='14_validation/hair_strata/ranked_statistics.tsv',psych_statistics='15_statistics/contingency/insomnia/ranked_statistics.tsv',shared_directory='05_shared_DEG/FFA_insomnia',hair_validation='03_bulk_hair/discovery/ranked_statistics.tsv',single_cell='09_single_cell/FFA_atlas_reviewed.h5ad',readiness='NOT PUBLICATION READY; model and validation gates open'),indent=2))
