"""Retrieve public data only. No authentication, no upload, no execution of downloads."""
from pathlib import Path
from urllib.request import urlopen,Request
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from hashlib import sha256
import json,sys,time,re
folder=Path(__file__).resolve().parent
def fetch(fileurl):
    name,url=fileurl
    dest=folder/name
    if dest.exists():return dest
    info=dict(url=url,file=name,at=datetime.now(timezone.utc).isoformat())
    try:
        req=Request(url,headers={'User-Agent':'GFA-literature-research/1.0'})
        with urlopen(req,timeout=22) as resp:
            body=resp.read(32*1024*1024)
            assert len(body)<32*1024*1024
            info.update(code=resp.status,ctype=resp.headers.get_content_type(),size=len(body),sha256=sha256(body).hexdigest())
            if name.endswith('.json'):json.loads(body)
            if name.endswith('.xlsx') and not body.startswith(b'PK'):raise ValueError('not xlsx')
            if name.endswith('.pdf') and not body.startswith(b'%PDF'):raise ValueError('not pdf')
            if name.endswith('.csv') and b'html' in body[:80].lower():raise ValueError('not csv')
            dest.write_bytes(body)
    except Exception as exc:info.update(error=str(exc)[:130])
    with (folder/'access.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(info)+'\n')
    print(name,info.get('size',''),info.get('error',''),flush=True)
    return dest if dest.exists() else None
def parallel(items):
    with ThreadPoolExecutor(3) as pool:list(pool.map(fetch,items))
def init():
    terms=['"metallic glasses" "glass-forming" in:readme','"bulk metallic glasses" in:readme','"metallic glass" "Dmax" in:readme','"metallic glass" "casting diameter" in:readme']
    for i,t in enumerate(terms):
        fetch(('github'+str(i)+'.json','https://api.github.com/search/repositories?'+urlencode({'q':t,'per_page':100})))
        time.sleep(2)
    parallel([('Fe_MG_Database.xlsx','https://publications.rwth-aachen.de/record/969330/files/Fe_MG_Database.xlsx'),
              ('figshare.json','https://api.figshare.com/v2/articles?resource_doi=10.1021%2Facs.jcim.4c00873'),
              ('d10.json','https://api.datacite.org/dois/10.18154/RWTH-2023-09114'),
              ('forrest.json','https://api.github.com/repos/Robert-Forrest/EvolutionaryDesignOfBMGs/git/trees/main?recursive=1'),
              ('zhou.json','https://api.github.com/repos/ZHOU-Ziqing/ML_Metallicglass_GFA/git/trees/main?recursive=1')])
if __name__=='__main__':init()
