"""Manual reading of Chinese application and grant, before joining R8 or predictions."""
import csv,hashlib,re,json,sys,itertools
from datetime import datetime,timezone
from pathlib import Path
from fractions import Fraction as F
import pymupdf
D=Path('round9/w14/patent')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(k,cols,rr,record):
    p=D/(k+'.csv')
    if record:
        assert not p.exists()
        with p.open('w',encoding='utf-8-sig',newline='')as f:
            wr=csv.writer(f);wr.writerow(cols.split());wr.writerows(rr)
    assert rows(p)==[dict(zip(cols.split(),map(str,r),strict=True))for r in rr]
def source(k):return Path('round4/light/CN101736209'+k+'.pdf')
def audit(record=False):
    manifest=D/'input.json'
    paths=[D/'transcription.csv',Path(__file__)]
    if record:assert not manifest.exists()
    for k in 'AB':
        p=source(k);m=p.with_suffix('.pdf.meta.json')
        meta=json.loads(m.read_bytes())
        assert meta['sha256']==sha(p)
        paths+=[p,m]
        with pymupdf.open(p)as doc:
            assert len(doc)==8
            for i in [4,5,6,7,8]:
                if k=='A'and i not in [6,7]:continue
                clip=pymupdf.Rect(45,60,550,{6:745,7:445}.get(i,802))
                pm=doc[i-1].get_pixmap(matrix=pymupdf.Matrix(2,2),clip=clip)
                pic=D/(k+str(i)+'.png')
                if record:pm.save(pic)
                assert pic.read_bytes()==pm.tobytes('png')
                paths.append(pic)
            b=doc[6].get_pixmap(clip=pymupdf.Rect(48,56,535,100),matrix=pymupdf.Matrix(2,2))
            assert (D/(k+'27.png')).read_bytes()==b.tobytes('png')
            paths.append(D/(k+'27.png'))
    z=rows(D/'transcription.csv')
    assert list(map(lambda x:int(x['i']),z))==list(range(1,39))
    assert len(set(q['formula']for q in z))==38
    ok=[];diags=[];seen=set();others=[]
    for t in z:
        i=int(t['i']);name=t['formula'];d=t['D'];page=6 if i<27 else 7
        a=re.findall(r'([A-Z][a-z]?)([0-9]+(?:\.[0-9]+)?)',name)
        assert name==''.join(k+num for k,num in a)
        chem={k:F(num)for k,num in a};key=tuple(sorted(chem.items()))
        assert sum(chem.values())==100 and key not in seen and min(chem.values())>0
        seen.add(key)
        assert {'Mg','Yb','Zn'}<=set(chem)
        tg,tx,tm,tl,delta,trg,g=map(F,[t[k]for k in 'Tg Tx Tm Tl dTx Trg gamma'.split()])
        assert tg<tx<tm<tl and tx-tg==delta
        e1=tg/tm-trg;e2=tx/(tg+tl)-g
        outside=lambda a:abs(a)>F(1,2000)
        diags.append([i,name,d,len(chem),round(float(e1+trg),7),round(float(e2+g),7),round(float(e1),7),round(float(e2),7),int(outside(e1)),int(outside(e2))])
        reason='contains '+','.join(sorted(set(chem)-{'Mg','Yb','Zn'}))if len(chem)>3 else ('outside explicitly linked examples 4–37'if i==38 else '')
        loc=f'PDF с. {page}, табл. 1, пример {i}, D. Определение в [0047]'
        url=meta['source']+'#page='+str(page)
        if reason:
            others.append([i,name,d,reason,loc,url]);continue
        note='[0030–0031], Ø1 мм и XRD, рис. 1' if i==1 else '[0041–0042], по методике пр. 1. Индивидуальной XRD нет'
        ok.append(['Mg-Yb-Zn',name,d,loc,'B'+str(page)+'.png',url,note])
    assert len(others)==22 and len(ok)==16
    assert [q[0]for q in diags if q[-2]]==[1,38]and [q[0]for q in diags if q[-1]]==[1,27,38]
    assert sum(a[2]!=b[2]for a,b in itertools.combinations(ok,2))==39
    save('excluded','i formula Dmm reason locator url',others,record)
    save('readings','system formula Dmm locator asset source comment',ok,record)
    save('thermal','i formula Dmm arity Trg_recalc gamma_recalc Trg_difference gamma_difference Trg_flag gamma_flag',diags,record)
    paths+=[D/(n+'.csv') for n in ('excluded','readings','thermal')]
    h={p.as_posix():sha(p)for p in paths}
    if record:
        manifest.write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),scope='Retrospective. Size of cohort known. Manual readings made from B, checked against A. No model table read in this module.',sha256=h),indent=2),encoding='utf-8')
    assert json.loads(manifest.read_bytes())['sha256']==h
    print('Chinese patent, manual reading 38 rows, 17 ternaries, 16 protocol-linked. 39 unequal pairs.')
if __name__=='__main__':audit('--record'in sys.argv)
