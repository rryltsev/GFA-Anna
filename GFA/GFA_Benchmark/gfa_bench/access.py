"""Record public release availability. No authentication or execution of remote files."""
import csv,datetime,json,urllib.request,hashlib,concurrent.futures
from pathlib import Path
R=Path('raw/access')
def get(item):
    key,url=item
    target=R/(key+'.dat')
    record=dict(id=key,requested=url,date=datetime.datetime.now(datetime.timezone.utc).isoformat(),license='unconfirmed; local verification only')
    try:
        if target.exists():return json.loads(target.with_suffix('.json').read_text(encoding='utf8'))
        req=urllib.request.Request(url,headers={'User-Agent':'GFA-research/1.0'})
        with urllib.request.urlopen(req, timeout=22) as src:
            record.update(final=src.geturl().split('?')[0],status=src.status,mime=src.info().get_content_type())
            buf=src.read(16000001)
            if len(buf)>16000000:raise ValueError('large object, metadata only')
            target.write_bytes(buf)
            record.update(bytes=len(buf),sha256=hashlib.sha256(buf).hexdigest())
            if 'api.github.com' in url:
                obj=json.loads(buf)
                record.update(entries=[n['path'] for n in obj['tree']][:500],commit=obj.get('sha'))
    except Exception as exc:record.update(error=str(exc)[:250])
    target.with_suffix('.json').write_text(json.dumps(record,ensure_ascii=False,indent=1),encoding='utf8')
    print(key,record.get('bytes'),record.get('error'),record.get('entries',[])[:8],flush=True)
    return record
if __name__=='__main__':
    R.mkdir(exist_ok=True)
    urls={}
    for d in csv.DictReader(open('inputs/sources.tsv',encoding='utf8'),delimiter='\t'):
        k,u=d['id'],d['resource']
        if k in 'D04 D16 D17 D18 D19 D21 P01 P02 M01 M05 M06 M08 M09 M10 M11 M12'.split():
            if 'github.com/' in u:u=u.replace('github.com/','api.github.com/repos/')+'/git/trees/HEAD?recursive=1'
            urls[k]=u
    urls['D03']='https://api.github.com/repos/fang-ren/Discover_MG_CoVZr/git/trees/667a90bc02c3679014e80f04b558d2e3e6cb91b3?recursive=1'
    with concurrent.futures.ThreadPoolExecutor(4) as pool:list(pool.map(get,urls.items()))
