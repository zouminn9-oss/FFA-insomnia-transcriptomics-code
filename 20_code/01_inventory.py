"""Verify cached GEO inputs, refresh metadata downloads, and record provenance.

Set FFA_INSOMNIA_WORKSPACE to the directory that contains the study inputs.
Set FFA_INSOMNIA_GEO_CACHE to the public GEO cache used by the preparation scripts.
The cache can be reconstructed from the public GEO series and platform records.
"""
from pathlib import Path
import os
import csv, gzip, hashlib, json, subprocess, datetime, collections

ROOT = Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]))
CACHE = Path(os.environ.get('FFA_INSOMNIA_GEO_CACHE', ROOT / '01_data'))
NOW = datetime.datetime.now(datetime.timezone.utc).isoformat()

def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''): h.update(b)
    return h.hexdigest()

def metadata(path):
    d = collections.defaultdict(list)
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): break
            if line.startswith('!'):
                r = next(csv.reader([line], delimiter='\t')); d[r[0]].append(r[1:])
    return d

def main():
    records=[]; datasets=[]
    for f in sorted((CACHE/'accessibility').glob('*series_matrix*')):
        if f.name.startswith('._'): continue
        d=metadata(f); acc=d['!Series_geo_accession'][0][0]
        names=d['!Sample_geo_accession'][0]; n=len(names)
        rows=[]
        for i in range(n):
            row={k[8:]:v[0][i] for k,v in d.items() if k.startswith('!Sample_') and k!='!Sample_characteristics_ch1' and len(v[0])==n}
            for values in d['!Sample_characteristics_ch1']:
                s=values[i]; key,val=s.split(': ',1) if ': ' in s else ('characteristic',s);row[key]=val
            rows.append(row)
        keys=list(dict.fromkeys(k for row in rows for k in row))
        with (ROOT/'02_metadata'/f'{acc}_samples.tsv').open('w') as h:
            w=csv.DictWriter(h,keys,delimiter='\t');w.writeheader();w.writerows(rows)
        datasets.append(dict(accession=acc,n_geo_records=n,title=d['!Series_title'][0][0],platform=';'.join(d['!Series_platform_id'][0]),status='CACHED_METADATA_PARSED_NOT_ALL_INCLUDED'))
        sources=[(f, f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/matrix/{f.name.replace(acc+"_", "", 1) if f.name.startswith(acc+"_"+acc) else f.name}')]
        for line in d['!Series_supplementary_file']:
            for source in line:
                url=source.replace('ftp://','https://'); name=url.rsplit('/',1)[-1]
                found=[CACHE/'accessibility'/name, CACHE/'accessibility'/f'{acc}_{name}']
                hit=next((p for p in found if p.is_file()),None)
                if hit:sources.append((hit,url))
        for path,url in sources:
            records.append(dict(path=str(path),url=url,bytes=path.stat().st_size,sha256=digest(path),verified_utc=NOW,download_date='historical_cache_unknown',status='CACHED_CHECKSUM_RECORDED'))
    # New real full downloads of small series matrices; large archives already exist.
    for acc in ['GSE186075','GSE125733','GSE97356','GSE81761','GSE314972']:
        url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/matrix/{acc}_series_matrix.txt.gz'
        dst=ROOT/'01_data'/f'{acc}_series_matrix.txt.gz'
        try:
            subprocess.run(['curl','-L','--fail','--silent','--show-error','--max-time','90',url,'-o',str(dst)],check=True)
            payload=dst.read_bytes(); gzip.decompress(payload)
            records.append(dict(path=str(dst),url=url,bytes=len(payload),sha256=digest(dst),verified_utc=NOW,download_date=NOW,status='DOWNLOADED_AND_GZIP_VERIFIED'))
        except Exception as e:
            records.append(dict(path=str(dst),url=url,bytes=0,sha256='',verified_utc=NOW,download_date=NOW,status=f'DOWNLOAD_FAILED:{e}'))
    (ROOT/'00_audit/download_manifest.json').write_text(json.dumps(records,indent=2))
    with (ROOT/'00_audit/dataset_matrix.tsv').open('w') as f:
        w=csv.DictWriter(f,list(datasets[0]),delimiter='\t');w.writeheader();w.writerows(datasets)
    print(json.dumps(collections.Counter(x['status'].split(':')[0] for x in records)))

if __name__=='__main__':main()
