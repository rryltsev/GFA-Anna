"""Search public records by geometry and testing vocabulary. Metadata only."""
from round9.w09.method.net import *
from urllib.parse import urlencode
from time import sleep
keys=[
'"critical casting diameter" "ternary" "metallic glasses"',
'"critical rod diameter" "glass forming"',
'"maximum diameter" "ternary" "bulk glassy alloys"',
'"critical thickness" "ternary" "amorphous rods"',
'"critical diameter" "glass-forming ability" "ternary"',
'"maximum thickness" "glassy rods" ternary',
'"critical casting thickness" "metallic glass"',
'"critical cooling diameter" "bulk metallic glass"',
'"maximum amorphous diameter" "alloy"',
'"critical sample diameter" "glass" alloys',
'"critical glassy diameter" "metallic glasses"',
'"critical glass forming size" "alloys"',
'"critical size" "critical diameter" "glassy rods"',
'"critical diameters" "metallic glasses" "rods"',
'"diameter for glass formation" "rods"',
'"amorphous rods" "critical diameter" alloys ternary',
'"大块非晶" "临界直径" 三元',
'"非晶合金" "临界尺寸" 三元',
'"非晶合金" "最大直径" 三元',
'"критический диаметр" "стеклообразующей" сплавов',
'"glass-forming ability" "critical rod" "ternary"',
'"critical casting diameter" "metallic glass" AND "diameters"',
'"complete glass formation" AND "ternary" AND "diameter"',
'"critical diameter" AND "ternary" AND "metallic glass" AND "composition dependence"',
'"fully glassy rods" AND "ternary" AND "diameters"',
'"diameter of the fully" AND "metallic glass" AND "ternary"',
'"critical diameter" AND "glass formation" AND "rods" AND "mm"'
, '"critical diameter" "metallic glass"',
'"critical diameters" "bulk metallic" alloy',
'"critical thickness" "glassy alloy" "glass-forming ability"',
'"maximum diameter" "glassy alloy" "copper mold"',
'"critical size" "ternary" "glass forming" "alloy"',
'"glass-forming ability" "critical size" "rod"',
'"diameter" "ternary" "copper mold casting" "glassy"',
'"diameter" "ternary" "copper mould casting" "glassy"',
'"bulk metallic glasses" "ternary" "maximum diameter"',
'"bulk metallic glass" "maximum glassy" "diameter"',
'"glassy rods" "ternary" "critical"',
'"formation of bulk" "ternary metal" "mm" glass',
'"critical cooling rate" "ternary" "amorphous rod"',
'"critical diameter" "rare earth" amorphous alloy',
'"copper mold casting" "ternary" "metallic glasses"',
'"copper mould casting" "ternary" "metallic glasses"',
'"composition dependence" "glass forming ability" "rods"',
'"critical casting diameter" "metallic" alloy',
'"critical glassy" "amorphous" "casting"',
'"ternary" "bulk glassy" "rods" alloy',
'"glass-forming ability" "critical diameter" glassy',
'"metallic glasses" "glass forming ability" "critical diameters"',
'"composition dependence" "critical diameter" "metallic glass"',
'"bulk amorphous" "ternary" "maximum diameter" alloy',
'"glass-forming" "critical glassy rod" alloy',
'"maximum rod diameter" "metallic glass"',
'"amorphous-forming" "critical diameter" alloy',
'"casting diameter" "glass forming ability" alloy',
'"initial crystallization" "critical diameter" bulk metal glass',
'"critical rod" metallic glass',
'"critical casting size" "amorphous alloys"',
'"maximum fully glassy" alloys',
'"bulk metallic glass" "critical diameter" -predicting'
]
fields='id,title,doi,publication_year,open_access,abstract_inverted_index'
def alex(j,p=1):
    q=keys[j];u='https://api.openalex.org/works?'+urlencode(dict(search=q,per_page=200,page=p,select=fields))
    f=get(f'a{j}_{p}.json',u)
    if f:
        n=json.loads(f.read_bytes())['meta']['count'];print(j,n,flush=True)
        if n and p==1:
            for page in range(2,min(5,(n-1)//200+1)+1):alex(j,page)
    return f
def query(j):
    q=keys[j];s='https://api.semanticscholar.org/graph/v1/paper/search/bulk?'+urlencode(dict(query=q,fields='title,abstract,openAccessPdf,year,externalIds'))
    f=get(f's{j}.json',s)
    if f:print(j,json.loads(f.read_bytes())['total'],flush=True)
    return f
def run(method,ids):
    failed=0
    for j in ids:
        if not method(j):failed+=1
        else:failed=0
        if failed>=3:break
if __name__=='__main__'and '--slow' in sys.argv:
    c.D=D
    for j in range(17,len(keys)):
        if (D/f's{j}.json').exists():continue
        u='https://api.semanticscholar.org/graph/v1/paper/search/bulk?'+urlencode(dict(query=keys[j].replace(' AND ',' '),fields='title,abstract,openAccessPdf,year,externalIds'))
        try:
            with c.urlopen(c.Request(u,headers={'User-Agent':'Alloy-Benchmark/1.0 (local academic reference check)'}),timeout=35)as a:
                b=a.read(12000000);assert len(b)<12000000;meta=json.loads(b)
                info=dict(name=f's{j}.json',url=u,utc=c.datetime.now(c.timezone.utc).isoformat(),size=len(b),status=a.status,sha256=c.sha256(b).hexdigest())
                (D/info['name']).write_bytes(b);print(j,meta['total'],len(meta['data']),flush=True)
        except Exception as exc:
            info=dict(name=f's{j}.json',url=u,utc=c.datetime.now(c.timezone.utc).isoformat(),error=repr(exc))
            print(j,info['error'],flush=True)
            if '429'in repr(exc):sleep(17)
        with (D/'access.jsonl').open('a',encoding='utf8')as file:file.write(json.dumps(info)+'\n')
        sleep(3.8)
elif __name__=='__main__':
    ids=range(*map(int,sys.argv[1:]))
    with ThreadPoolExecutor(2)as pool:
        for a in [pool.submit(run,k,ids)for k in (alex,query)]:a.result()
