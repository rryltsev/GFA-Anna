"""Local audit from this folder. No optimization or model evaluation."""
from pathlib import Path as P
from collections import Counter,defaultdict
import csv,hashlib,json,re,os
from decimal import Decimal
from itertools import combinations
os.chdir(P(__file__).resolve().parent)
from survey import BASE,read,rows,save,analysis
def digest(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def composition(s):
    parts=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',s)
    assert ''.join(a+b for a,b in parts)==s, s
    assert len(parts)==len(set(a for a,b in parts))==3
    assert sum(Decimal(b) for a,b in parts)==100
    return tuple(sorted((a,Decimal(b)) for a,b in parts))
def chem(k):return '-'.join(a for a,b in k)
def run():
    analysis()
    import sources
    old=BASE/'round8/mining/excluded.txt'; strictly=BASE/'round8/Dmax_строго.csv'
    prior=P('../../w03/transition/blocked.json')
    mask=set(old.read_text(encoding='utf-8-sig').splitlines());assert len(mask)==762
    blocked=set(read(prior)); assert len(blocked)==772
    assert blocked-mask=={r['Система'] for r in rows(strictly,';')}|{'Ag-P-Pt'}
    historic=[BASE/'round8/Резерв.csv', P('../../Резерв_01.csv')]+[P('../../w%02d/Резерв_%02d.csv'%(i,i)) for i in range(2,8)]
    rr=defaultdict(list);sy=Counter()
    for f in historic:
        for r in rows(f,';'):
            sy[r['Система']]+=1
            if r['Система'] in ('Cu-Zn-Zr','Cu-Ta-Zr','Cu-Se-Zr','Cu-S-Zr','Cu-Mo-Zr','Cu-Rh-Zr'):
                k=composition(r['Состав, ат.%']);assert chem(k)==r['Система']
                rr[k].append((str(f),next(v for v in list(r.values())[2:5] if v)))
    st=rows('status.tsv','\t')
    chk=[]
    for r in st:
        assert r['key'] and r['decision'] and r['url'].startswith('https://') and r['reason']
        g=r['system'];k=None
        if r['formula']:
            k=composition(r['formula']);assert chem(k)==g
        same=rr.get(k,[])
        if r['decision']=='repeat':
            assert same
            if r['Dmm']:assert any(v==r['Dmm'] for _,v in same)
        if r['decision']=='masked':assert g in mask
        if r['decision']=='conflict':assert not same
        if '-' in g:
            chk.append((r['key'],g,int(g in mask),int(g in blocked),sy[g],len(same),' '.join(v for f,v in same)))
    save('overlap.csv','key,system,mask762,mask772,n_in_old_reserves,n_same_composition,old_Dmm',chk)
    head='system,formula,kind,Dmm,url,locator,note,protocol,asset,earlier_proxy'
    reference=P('../../w07/rare/reserve.csv')
    assert reference.read_text(encoding='utf-8-sig').splitlines()[0]==head
    reserved=[] # No raw row passes the conditions for a new observation.
    save('reserve.csv',head,reserved)
    assert not rows('reserve.csv')
    conditions=Counter(r['decision'] for r in st)
    assert set(conditions)<={'repeat','masked','conflict','ribbon','film','wedge','simulation','metadata','queue47','queue58','multicomponent','few'}
    assert Decimal('47.25')*2+Decimal('4.5')==99
    masses=[]
    for publication,m,target,locator in [
        ('CN105401105B',(1.9744,2.8342,0.1914),(47.75,47.75,4.5),'Example 1 steps 1 and 4'),
        ('CN105401104A',(1.8047,2.5907,0.6046),(43,43,14),'PDF p.4 §§0026,0029')]:
        assert abs(sum(m)-5)<1e-9
        for zirconium in (91.224,91.222):
            mol=[mi/ai for mi,ai in zip(m,(63.546,zirconium,65.38))]
            at=[round(n*100/sum(mol),6) for n in mol]
            assert all(abs(a-b)<0.005 for a,b in zip(at,target))
            masses.append((publication,locator,*m,63.546,zirconium,65.38,*at))
    save('mass_check.csv','publication,locator,Cu_g,Zr_g,Zn_g,Cu_g_mol,Zr_g_mol,Zn_g_mol,Cu_at_pct,Zr_at_pct,Zn_at_pct',masses)
    assert (100-Decimal('4.5'))/2==Decimal('47.75')
    assert Counter((chem(k) for k in rr))==Counter({'Cu-Zn-Zr':6,'Cu-S-Zr':4,'Cu-Ta-Zr':1,'Cu-Se-Zr':5})
    imgs=[P('../../transition/CZSegr1.jpg'),P('../../transition/CZSegr4.jpg'),P('../../transition/CN120210694A.pdf'),P('../../w06/cu/CN100445413C.pdf'),P('../../w03/transition/jiang1.jpg'),P('../../w03/transition/jiang3.jpg'),BASE/'round8/mining/wu15.pdf',BASE/'round8/mining/wu16_1.jpg',BASE/'round8/mining/wu16_2.jpg',P('CN105401104A.pdf'),P('Wu15_Fig2.jpg')]
    import pymupdf as fitz
    with fitz.open(str(BASE/'round8/mining/wu15.pdf')) as doc:
        k=doc[4].get_images()[0][0]
        assert doc.extract_image(k)['image']==P('Wu15_Fig2.jpg').read_bytes()
    from_graph=rows('links.csv');assert not any(not r['title'] for r in from_graph)
    assert len(from_graph)==len({r['doi'] for r in from_graph})==659
    assert sum(bool(r['citing'])and bool(r['references']) for r in from_graph)==12
    paths=[old,strictly,prior,*historic,*imgs,P('search.json'),P('status.tsv'),P('links.csv'),P('reserve.csv'),P('bulk_titles.csv'),P('sources.csv')]
    paths.extend([P(x) for x in ['../../w03/transition/citing.csv','../../w03/lit/citations.csv','../../w06/minor/index.csv','../../w06/cu/title_screen.csv','../../w06/cu/CN102453845A.html','../../w06/cu/CN101586221A.html']])
    paths+= [P('mass_check.csv'),P('search_add.json'),P('queries.json'),P('seeds.json')]
    queries=read('search.json')+read('search_add.json')
    out={'excluded':len(mask),'plus_prior':len(blocked),'search_groups':len(queries),'search_queries':sum(len(q['queries'])for q in queries),'status_count':len(st),'decisions':conditions,'previous_5_focus_systems':sum(len(v) for v in rr.values()),'new_observations':0,'new_eligible_series':0,'sha256':{p.as_posix():digest(p) for p in paths}}
    P('audit.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
    print({k:v for k,v in out.items() if k!='sha256'})
if __name__=='__main__':run()
