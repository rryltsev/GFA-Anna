"""Run explicitly with network permission, never during an offline replicate."""
import datetime as dt, hashlib, pathlib, json, urllib.parse as up, urllib.request as ur
from threading import Lock
from concurrent.futures import ThreadPoolExecutor
P=pathlib.Path('raw/bulk')
log_lock=Lock()
REPOS=dict(D07='aha079/GFA-predicting',D08='fanlangtao/Computational-Materials-Science---20251127',
           D11='mauropalumbo75/ML_BMGs',M07='leschultz/Molecular-Dynamic-Characteristic-Temperatures-for-Predicting-Metallic-Glass-Forming-Ability',
           D20='Robert-Forrest/GFA')
def retrieve(it):
    name,url=it
    dest=P/name
    if dest.exists():
        return
    record=dict(path=str(dest.as_posix()),url=url,date=dt.datetime.now(dt.timezone.utc).isoformat())
    try:
        with ur.urlopen(ur.Request(url,headers={'User-Agent':'ResearchDataAudit/1.0'}),timeout=35) as response:
            data=response.read(40000000)
            if len(data)>=40000000: raise ValueError('over limit')
            dest.write_bytes(data)
            record.update(status='ok',size=len(data),sha256=hashlib.sha256(data).hexdigest(),
                         final_url=response.url.split('?')[0],content_type=response.headers.get('Content-type'),
                         etag=response.headers.get('ETag'),last_modified=response.headers.get('Last-modified'))
    except Exception as e:record.update(status=repr(e))
    with log_lock,(P/'download.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps(record,ensure_ascii=True)+'\n')
    print(name,record['status'],record.get('size'),flush=True)
def fetch(targets):
    P.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(8) as pool: list(pool.map(retrieve,targets.items()))
if __name__=='__main__':
    # Inputs identified in this local audit. Missing files are downloaded without executing remote code.
    manifest=pathlib.Path('inputs/bulk_urls.json')
    if manifest.exists():
        snapshots=json.loads(manifest.read_text(encoding='utf-8'))
        fetch({name:v['url'] for name,v in snapshots.items() if '_cr_' not in name})
        import time
        for name,v in snapshots.items():
            if '_cr_' in name and not (P/name).exists():
                retrieve((name,v['url']))
                time.sleep(.6)
        for name,v in snapshots.items():
            if not (P/name).is_file():print('missing:',name)
            elif hashlib.sha256((P/name).read_bytes()).hexdigest()!=v['sha256']:print('version mismatch:',name)
        raise SystemExit()
    targets={name+'_meta.json':'https://api.github.com/repos/'+repo+'/contents' for name,repo in REPOS.items()}
    targets.update({'D05_meta.json':'https://api.datacite.org/dois/10.18126/M2662X','D05_landing.html':'https://doi.org/10.18126/M2662X',
                    'D06_meta.json':'https://huggingface.co/api/datasets/foundry-ml/dataset_metallicglass_dmax',
                    'D06.parquet':'https://huggingface.co/datasets/foundry-ml/dataset_metallicglass_dmax/resolve/main/data/train-00000-of-00001.parquet',
                    'D09_meta.json':'https://data.mendeley.com/public-api/datasets/jy9skrx74g/versions/5',
                    'D10.xlsx':'https://publications.rwth-aachen.de/record/969330/files/Fe_MG_Database.xlsx',
                    'D10_landing.html':'https://publications.rwth-aachen.de/record/969330'})
    for tag,files in {'D07':['Final Dataset.xlsx','Dataset.docx'],'D08':['Appendix A.xlsx','Appendix B.xlsx'],'M07':['MDF_DMREF_Metallic_Glasses_v5.csv']}.items():
        for f in files: targets[tag+'_'+f]='https://raw.githubusercontent.com/'+REPOS[tag]+'/main/'+up.quote(f)
    fetch(targets)
