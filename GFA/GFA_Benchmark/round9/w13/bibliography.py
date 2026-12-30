"""Public DOI metadata lookup for new backward citations. Run --fetch once before freeze."""
from round9.w13.common import *
import re,urllib.request as req,urllib.parse as up,datetime,hashlib,time
A=D/'supp'
def fetch(cross=False):
    assert not (D/'manifest.json').exists()
    A.mkdir(exist_ok=True)
    refs=get('pdf_new_refs')
    ids=[s for s in refs.doi if re.fullmatch(r'10\.\d+/.{6,}',s)and not s.endswith(('-','.'))]
    urls=[]
    for i in range(0,len(ids),20 if cross else 30):
        if cross:
            url='https://api.crossref.org/works?filter='+up.quote(','.join('doi:'+s for s in ids[i:i+20]),safe='/:,')+'&rows=20&select=DOI,title,published,URL'
            urls.append(('cr_%02d'%i,url))
        else:
            url='https://api.openalex.org/works?filter='+up.quote('doi:'+'|'.join('https://doi.org/'+s for s in ids[i:i+30]),safe='/:|')+'&per_page=100&select=doi,display_name,publication_year,primary_location'
            urls.append(('ref_%02d'%i,url))
    for name,d in [('has','10.1007/BF00902597'),('jed','10.1007/BF00900567'),('stoica','10.1088/1742-6596/144/1/012103'),('kong','10.1016/S1359-6462(00)00652-7'),('kasz','10.1109/TMAG.2008.2001994')]:
        urls.append((name,'https://api.crossref.org/works/'+d))
    for name,url in urls:
        p=A/(name+'.json')
        if p.exists():continue
        r={'url':url,'name':p.name,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
        try:
            with req.urlopen(req.Request(url,headers={'User-Agent':'GFA-literature-research/1.0'}),timeout=14)as f:raw=f.read()
            x=json.loads(raw)
            p.write_bytes(raw);r['sha256']=sha(p)
            print(name,len(x.get('results',[])),flush=True)
        except Exception as e:
            r['error']=str(e);print(name,str(e)[:50],flush=True)
        with (A/'metadata.jsonl').open('a',encoding='utf8')as f:f.write(json.dumps(r,ensure_ascii=False)+'\n')
        if cross and 'error'in r and '429'in r['error']:break
        time.sleep(1.1)
def evaluate(record=False):
    results={}
    for r in map(json.loads,(A/'metadata.jsonl').read_text(encoding='utf8').splitlines()):
        if 'error'in r:continue
        assert sha(A/r['name'])==r['sha256']
        for u in js(A/r['name']).get('message',{}).get('items',[]):
            d=u['DOI'].lower()
            title=' '.join(u.get('title',[]))
            results[d]=[u.get('published',{}).get('date-parts',[[None]])[0][0],title,'yes'if re.search(r'glass|bmg|amorph|diameter|critical .?(size|casting)|vitrif|非晶',title,re.I)else'no','']
        for u in js(A/r['name']).get('results',[]):
            d=u['doi'].rsplit('doi.org/',1)[-1].lower()
            title=u['display_name']or''
            loc=u.get('primary_location')or{}
            results[d]=[u['publication_year'],title,'yes'if re.search(r'glass|bmg|amorph|diameter|critical .?(size|casting)|vitrif|非晶',title,re.I)else'no',loc.get('pdf_url')or'']
    found=pd.DataFrame([[k,*v]for k,v in results.items()],columns=['doi','year','title','relevant','pdf'])
    out=get('pdf_new_refs').merge(found,on='doi',how='left').fillna({'title':'','pdf':'','relevant':'unmatched'})
    out['year']=pd.to_numeric(out.year,errors='coerce')
    save('ref_matches',out,record)
    print('Reference metadata',out.relevant.value_counts().to_dict())
if __name__=='__main__':
    if '--fetch'in sys.argv or '--cross'in sys.argv:fetch('--cross'in sys.argv)
    evaluate('--record'in sys.argv)
