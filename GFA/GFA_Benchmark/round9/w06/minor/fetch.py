"""Read public bibliographic APIs, titles only. No personal files or credentials."""
from urllib.parse import urlencode,quote
from urllib.request import Request,urlopen
from pathlib import Path as P
from datetime import datetime,timezone
from hashlib import sha256
import json,time,sys
D=P('round9/w06/minor')
def get(name,url,timeout=34):
    p=D/name
    if p.exists():return p
    info=dict(utc=datetime.now(timezone.utc).isoformat(),name=name,url=url)
    try:
        with urlopen(Request(url,headers={'User-Agent':'Alloy-Benchmark/1.0 (public bibliographic lookup)'}),timeout=timeout)as r:
            data=r.read(24000000)
            assert 0<len(data)<24000000
            if p.suffix=='.json':json.loads(data)
            if p.suffix=='.pdf':assert data.startswith(b'%PDF')
            if p.suffix=='.jpg':assert data[:2]==b'\xff\xd8'
            info.update(code=r.status,size=len(data),sha256=sha256(data).hexdigest())
        p.write_bytes(data)
    except Exception as exc:info.update(error=str(exc)[:180])
    with (D/'access.jsonl').open('a',encoding='utf8')as out:out.write(json.dumps(info)+'\n')
    print(name,info.get('size',''),info.get('error',''),flush=True)
    return p if p.exists()else None
terms=['bulk glassy alloy','glass forming ability','bulk metallic glass','bulk amorphous alloy','microalloying metallic glass',
       'critical casting thickness diameter metallic glasses','marginal glass forming alloys','minor additions binary glassy alloy',
       'minor alloying glass formation copper mold','glassy rods suction casting','bulk amorphous metals injection casting','non crystalline bulk alloy formation',
       'metallic glass composition dependence fluxing','metallic glass minor alloying ternary metal metalloid','minor elements bulk glass forming ternary',
       'bulk metallic glass metalloids doping','bulk metallic glasses oxygen nitrogen sulfur addition','alloying effect amorphous forming ability',
       'glass formation ternary Hf Pd Ni glassy','bulk metallic glass supercooled liquid region ternary melt casting',
       '块状非晶合金 玻璃形成能力','バルク金属ガラス ガラス形成能','벌크 비정질 합금 유리형성능']
def cross(a,b,n=500):
    for i in range(a,b):
        url='https://api.crossref.org/works?'+urlencode({'query.title':terms[i],'rows':n,'select':'DOI,title,published','filter':'type:journal-article'})
        f=get(f'cross{i:02}.json',url)
        if f is not None:
            z=json.loads(f.read_bytes())['message'];print(z['total-results'],len(z['items']),flush=True)
        time.sleep(1.3)
def extra():
    for k,v in enumerate(['"bulk glassy alloys"','"bulk metallic glasses"','"bulk amorphous alloys"','"glass-forming ability"']):
        args={'title':v,'format':'json','size':50}
        if k>0 and not (D/'oaire0.json').exists():break
        get(f'oaire{k}.json','https://api.openaire.eu/search/publications?'+urlencode(args))
        time.sleep(.9)
if __name__=='__main__':
    if len(sys.argv)==1:cross(0,2);extra()
    else:cross(int(sys.argv[1]),int(sys.argv[2]))
