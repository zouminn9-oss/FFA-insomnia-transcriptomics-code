from pathlib import Path
import os
import pandas as pd
import numpy as np
import gzip,io,json
from scipy.stats import rankdata
ROOT=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));CACHE=Path(os.environ.get('FFA_INSOMNIA_GEO_CACHE', ROOT / '01_data'));OUT=ROOT/'01_data/prepared'
mapping=pd.read_csv(OUT/'hgnc_map.tsv',sep='\t').set_index('input_symbol').symbol.to_dict()
def series(acc):
    f=next(p for p in (CACHE/'accessibility').glob(acc+'*series_matrix*') if not p.name.startswith('._'))
    with gzip.open(f,'rt') as h:lines=h.readlines()
    s=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin'))+1
    e=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end'))
    return pd.read_csv(io.StringIO(''.join(lines[s:e])),sep='\t',index_col=0)
def mapped(x,acc):
    meta=pd.read_csv(ROOT/f'02_metadata/{acc}_samples.tsv',sep='\t');platform=meta.platform_id.unique()[0]
    probe=pd.read_csv(CACHE/f'annotations/{platform}_gene_map.tsv',sep='\t').drop_duplicates('feature',keep=False).set_index('feature').symbol.to_dict()
    genes=[mapping.get(probe.get(s,''),'') for s in x.index];x=x.copy();x.index=genes
    return x[x.index!=''].groupby(level=0).mean()
for acc in ['GSE39653','GSE98793','GSE208668','GSE53987']:
    x=series(acc); q=np.nanquantile(x.to_numpy(),[0,.5,.99,1]); print(acc,q,flush=True)
    # Scale decisions are logged; series with 99th percentile>40 is linear intensity.
    if q[2]>40:x=np.log2(x.clip(lower=1))
    if acc=='GSE39653':
        raw=pd.read_csv(CACHE/'accessibility/GSE39653_non-normalized.txt.gz',sep='\t',index_col=0)
        intensity=raw.iloc[:,::2];det=raw.iloc[:,1::2]
        common=x.index.intersection(raw.index);ar=rankdata(intensity.loc[common].values,axis=0);br=rankdata(x.loc[common].values,axis=0)
        ar-=ar.mean(axis=0);br-=br.mean(axis=0);ar/=np.linalg.norm(ar,axis=0);br/=np.linalg.norm(br,axis=0);corr=ar.T@br
        best=corr.argmax(axis=1);c=corr[np.arange(len(best)),best];margin=c-np.sort(corr,axis=1)[:,-2]
        good=len(set(best))==len(best) and min(c)>.99 and min(margin)>.01
        pd.DataFrame(dict(raw_column=intensity.columns,geo_sample=x.columns[best],rank_correlation=c,margin=margin)).to_csv(ROOT/'02_metadata/GSE39653_raw_sample_mapping.tsv',sep='\t',index=False)
        (ROOT/'02_metadata/GSE39653_raw_mapping_gate.json').write_text(json.dumps(dict(passed=bool(good),min_rho=float(min(c)),min_margin=float(min(margin)),one_to_one=len(set(best))==len(best)),indent=2))
        if good:
            intensity.columns=x.columns[best];det.columns=x.columns[best]
            intensity.to_csv(OUT/'GSE39653_probe_intensity.tsv.gz',sep='\t');det.to_csv(OUT/'GSE39653_detection_p.tsv.gz',sep='\t')
    y=mapped(x,acc);y.to_csv(OUT/f'{acc}_log2array.tsv.gz',sep='\t',index_label='gene')
x=pd.read_csv(CACHE/'accessibility/GSE328018_GSE328018_countData.txt.gz',sep='\t')
genes=[mapping.get(s,'') for s in x.GeneName];y=x.iloc[:,3:].copy();y.index=genes;y=y[y.index!=''].groupby(level=0).sum();assert (y.values>=0).all() and np.allclose(y,np.round(y))
y.to_csv(OUT/'GSE328018_counts.tsv.gz',sep='\t',index_label='gene')
