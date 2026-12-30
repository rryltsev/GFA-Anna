"""Discover primary references from ISBN metadata. Do not import Landolt alloys as labels."""
from round9.w03.lit.books import *
from gfa_bench.data import ELEMENTS
import pandas as pd,time
def inventory():
    blocked=set(Path('round8/mining/excluded.txt').read_text().splitlines())
    reviewed=set(js_in(Path('registration.json'))['landolt_previously_screened'])
    assert len(blocked)==762 and len(reviewed)==107 and reviewed<=blocked
    notices=[];chapters=[];links=[]
    for j,isbn in enumerate(isbns,1):
        a=js(f'isbn{j}.json')['message']
        assert len(a['items'])==a['total-results']
        for r in a['items']:
            assert isbn in r['ISBN']
            name=r.get('title',[''])[0];u=r['DOI']
            m=re.fullmatch(r'([A-Z][a-z]?-[A-Z][a-z]?-[A-Z][a-z]?)(?:\s*\(\d+\))?',name.strip())
            if not m or not set(m.group(1).split('-'))<=set(ELEMENTS):
                notices.append([j,name,u]);continue
            s='-'.join(sorted(m.group(1).split('-')))
            assert len(set(s.split('-')))==3
            refs=r.get('reference',[])
            chapters.append([j,name,s,u,r.get('page',''),s in reviewed,s in blocked,len(refs)])
            if s in blocked:continue
            for ref in refs:
                d=ref.get('DOI','').lower()
                mt=re.search(r'\(((?:19|20)\d\d)\)',ref.get('unstructured',''))
                yr=int(ref['year']) if str(ref.get('year','')).isdigit() else int(mt[1]) if mt else None
                links.append([s,u,ref['key'],yr,d,ref.get('unstructured','')])
    ch=pd.DataFrame(chapters,columns='volume title system chapter pages old107 blocked nr'.split()).sort_values(['system','chapter'])
    no=pd.DataFrame(notices,columns='volume title chapter'.split()).sort_values('chapter')
    ls=pd.DataFrame(links,columns='system chapter key year doi bibliography'.split()).sort_values(['system','key'])
    print(ch.groupby(['blocked','old107']).system.agg(['count','nunique']))
    print('other titles',len(no),'associations',len(ls),'doi',ls.doi.ne('').sum(),ls.loc[ls.doi!='','doi'].nunique())
    return ch,no,ls
def js_in(f):return json.loads(f.read_bytes())
def get(ls):
    query=sorted(set(ls.loc[ls.doi!='','doi']))
    for i in range(0,len(query),8):
        fl=','.join('doi:'+d for d in query[i:i+8])
        url='https://api.crossref.org/works?'+urlencode(dict(filter=fl,rows=8,select='DOI,title,container-title,published'))
        net.fetch((f'refs{i:03d}.json',url))
        time.sleep(.4)
def main():
    ch,no,ls=inventory()
    if '--fetch' in sys.argv:get(ls)
    titles={a['DOI'].lower():a.get('title',[''])[0]for p in D.glob('refs???.json')for a in js_in(p)['message']['items']}
    ls['title']=ls.doi.map(titles).fillna('')
    focus=ls.loc[(ls.year>=1988)&(ls.doi!='')].copy()
    print('1988+ DOIs',focus.doi.nunique(),'total metadata',len(titles),'missing',ls.loc[(ls.doi!='')&(ls.title==''),'doi'].unique())
    print('focus',focus.system.nunique())
    for label,z in [('chapters',ch),('not_matched',no),('references',ls),('since1988',focus)]:z.to_csv(D/(label+'.csv'),index=False,encoding='utf-8-sig',float_format='%.0f')
if __name__=='__main__':main()
