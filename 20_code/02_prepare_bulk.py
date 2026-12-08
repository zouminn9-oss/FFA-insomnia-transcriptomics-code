"""Construct gene-level matrices without testing associations or selecting genes."""
from pathlib import Path
import os
import pandas as pd
import numpy as np
import tarfile, gzip, io, json, collections

ROOT=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]))
CACHE=Path(os.environ.get('FFA_INSOMNIA_GEO_CACHE', ROOT / '01_data'))
OUT=ROOT/'01_data/prepared'; OUT.mkdir(exist_ok=True)
hgnc=pd.read_csv(CACHE/'annotations/hgnc_complete_set.txt',sep='\t',dtype=str).fillna('')
hgnc=hgnc[hgnc.status=='Approved']
approved=set(hgnc.symbol); alias=collections.defaultdict(set)
for row in hgnc.itertuples():
    for a in (row.alias_symbol+'|'+row.prev_symbol).split('|'):
        if a:alias[a].add(row.symbol)
mapping={a:next(iter(v)) for a,v in alias.items() if len(v)==1 and a not in approved}
mapping.update({s:s for s in approved})
ens=collections.defaultdict(set)
for row in hgnc.itertuples():
    if row.ensembl_gene_id:ens[row.ensembl_gene_id].add(row.symbol)
mapping.update({a:next(iter(v)) for a,v in ens.items() if len(v)==1})
pd.DataFrame(mapping.items(),columns=['input_symbol','symbol']).to_csv(OUT/'hgnc_map.tsv',sep='\t',index=False)
receipts=[]

def save(x,name,counts=False):
    n=len(x); mapped=pd.Index([mapping.get(str(s),'') for s in x.index])
    x=x.loc[mapped!=''].copy();x.index=mapped[mapped!='']
    if counts:
        assert np.isfinite(x.to_numpy()).all() and (x.to_numpy()>=0).all()
        assert np.allclose(x.to_numpy(),np.round(x.to_numpy()))
        x=x.groupby(level=0,sort=True).sum()
    else:x=x.groupby(level=0,sort=True).mean()
    x.index.name='gene';x.to_csv(OUT/f'{name}.tsv.gz',sep='\t',compression='gzip')
    receipts.append(dict(dataset=name,input_features=n,approved_genes=len(x),sample_n=x.shape[1],counts=counts))

x=pd.read_csv(CACHE/'accessibility/GSE125733_GSE125733_RNAseq_normalized_counts_Cases_vs_HC.txt.gz',sep='\t',index_col=0)
save(np.log2(x+1),'GSE125733_log2normalized')
x=pd.read_csv(CACHE/'accessibility/GSE97356_GSE97356_RawCounts.csv.gz',index_col=0)
save(x,'GSE97356_counts',True)
parts=[]
with tarfile.open(CACHE/'accessibility/GSE186075_RAW.tar') as t:
    for m in t.getmembers():
        if not m.name.endswith('.gz') or m.name.startswith('._'):continue
        with gzip.open(t.extractfile(m),'rt') as f:x=pd.read_csv(f,sep=r'\s+')
        assert x.columns[0] in ['gene','Geneid']
        countcol=2 if x.columns[-1]=='FPKM' else -1
        # Archive mixes AE symbol/FPKM tables, LP0 Ensembl and LP2 symbol counts.
        symbols=x.iloc[:,0].map(lambda s:mapping.get(str(s).split('.')[0] if str(s).startswith('ENSG') else str(s),''))
        s=pd.Series(x.iloc[:,countcol].to_numpy(),index=symbols,name=m.name.split('_')[0])
        s=s[s.index!=''].groupby(level=0).sum()
        parts.append(s)
save(pd.concat(parts,axis=1,join='inner'),'GSE186075_counts',True)
f=CACHE/'accessibility/GSE81761_GSE81761_series_matrix.txt.gz'
with gzip.open(f,'rt') as h:
    lines=h.readlines()
start=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin'))+1
end=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end'))
x=pd.read_csv(io.StringIO(''.join(lines[start:end])),sep='\t',index_col=0)
meta=pd.read_csv(ROOT/'02_metadata/GSE81761_samples.tsv',sep='\t')
platform=meta.platform_id.unique(); assert len(platform)==1
probe=pd.read_csv(CACHE/f'annotations/{platform[0]}_gene_map.tsv',sep='\t')
probe=probe.drop_duplicates('feature',keep=False).set_index('feature').symbol.to_dict()
x.index=x.index.map(probe);x=x.loc[x.index.notna()]
# GCRMA series supplied on log2 scale; an unexpected scale stops the pipeline.
q=np.nanquantile(x.to_numpy(),[0,.5,.99,1]); assert q[2]<40, q
save(x,'GSE81761_log2array')
(ROOT/'02_metadata/bulk_preparation_receipt.json').write_text(json.dumps(receipts,indent=2))
print(json.dumps(receipts,indent=2))
