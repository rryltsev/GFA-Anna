"""Independent reading and extraction. Run in round5/transition with python -B compile.py."""
from pathlib import Path
import csv, hashlib, json, itertools, io
import pymupdf
import numpy as np
ROOT=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
def rows(p):
    with (ROOT/p).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t' if p.endswith('tsv') else ','))
def frozen(p,fields,data):
    with io.StringIO(newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t' if p.endswith('tsv') else ',',lineterminator='\n')
        w.writeheader();w.writerows(data)
        b=f.getvalue().encode('utf-8')
    if (ROOT/p).exists():assert (ROOT/p).read_bytes()==b
    else: (ROOT/p).write_bytes(b)
def get(p):return json.loads((ROOT/p).read_text(encoding='utf8'))
assert sha('nd96early.pdf')=='9cf752166983b76925ec166d55c2e2a059550bd4c36659e76e7dab36e1984bac'
ex=set(get('../../round4/design.json')['excluded'])|set(get('../../round4/locked.json')['systems'])
ex|={r['system'] for r in rows('../../expansion/coverage.csv') if int(r['exact'])>0}
assert ex==set(get('excluded.json')) and 'Al-Fe-Nd' not in ex
doc=pymupdf.open(ROOT/'nd96early.pdf')
pix=doc[3].get_pixmap(matrix=pymupdf.Matrix(5,5),clip=pymupdf.Rect(48,354,272,678))
im=np.frombuffer(pix.samples,dtype='uint8').reshape(pix.height,pix.width,pix.n)[:,:,0]
# Affine calibration on the frame. D (mm) and Fe (at.%) endpoints, including minor x ticks.
xy=np.array([[274,128],[1086,128],[267,1198],[1079,1200]])
axes=np.array([[5.,10.],[55.,10.],[5.,0.],[55.,0.]])
affine=np.linalg.lstsq(np.c_[xy,np.ones(4)],axes,rcond=None)[0]
records=[]
for r in rows('nd_manual.csv'):
    x,y=int(r['cx']),int(r['cy'])
    a,b=np.array([x,y,1.])@affine
    assert abs(a-int(r['fe']))<0.35 and abs(b-int(r['d']))<0.08
    # Interior of each symbol. Black on the left only identifies a mixed phase.
    darkness=[np.mean(im[y-3:y+4,x+offset-2:x+offset+3]<128) for offset in (-5,5)]
    label={(True,True):'C',(True,False):'M',(False,False):'A'}[tuple(f>0.5 for f in darkness)]
    assert label==r['label'],(r['fe'],r['d'],darkness)
    records.append(dict(**r,fe_calc=round(a,4),d_calc=round(b,4),L=round(darkness[0],3),R=round(darkness[1],3)))
assert len(records)==len(set((q['fe'],q['d']) for q in records))==30
second=rows('../early/Nd_reader2.csv')
assert sorted((r['fe'],r['d'],r['label']) for r in records)==sorted((r['fe'],r['d'],r['label']) for r in second)
assert '3-mm diameter show a mixture of amorphous and crystalline phases' in (ROOT/'Roth00_Cambridge.html').read_text(encoding='utf-8')
assert 'a maximum diameter of 7 mm when the Fe content is 20 atomic percent' in (ROOT/'US5725684A.html').read_text(encoding='utf-8')
frozen('nd_checked.csv',records[0].keys(),records)
out=[];extra=[];audit=[]
for fe in sorted({int(i['fe']) for i in records}):
    r=[i for i in records if int(i['fe'])==fe]
    values={k:sorted(int(i['d']) for i in r if i['label']==k) for k in ('A','M','C')}
    lo=max(values['A']); hi=min(values['M']+values['C'],default=float('inf'))
    assert lo<hi
    # The direct 7 mm maximum is textual (pp. 99 and 101). No values taken from the smoothed line.
    if fe==20:
        assert (lo,hi)==(7,10)
        hi=lo;d='7'
    elif np.isfinite(hi):d=f'[{lo},{hi})'
    else:d=f'>={lo}'
    formula=f'Nd{90-fe}Fe{fe}Al10'
    audit.append(dict(fe=fe,formula=formula,Dmm=d,**{k:' '.join(map(str,v)) for k,v in values.items()},
                      low=lo,high=hi,upper_excluded=lo<hi,primary=fe!=30))
    point=dict(source='Inoue96Nd',file='nd96early.pdf',doi='10.2320/matertrans1989.37.99',
         page='101-102' if fe==20 else '102',location=f'F6.Fe{fe}',method='injection_Cu_0.05MPa_rod_XRD_representative',
         formula=formula,Dmm=d,Tg='',Tx='778' if fe==20 else ('784' if fe==30 else ''),Tl='',temperature_unit='K' if fe in (20,30) else '')
    (extra if fe==30 else out).append(point)
def comparable(records):
    return sum(i['high']<j['low'] or (i['high']==j['low'] and i['upper_excluded']) for i,j in itertools.permutations(records,2))
assert len(out)==7 and len(extra)==1
schema=rows('../../round4/transition/primary.tsv')[0].keys()
frozen('primary.tsv',schema,out);frozen('extra.tsv',schema,extra);frozen('nd_bounds.csv',audit[0].keys(),audit)
summary=dict(chemical_system='Al-Fe-Nd',no_exclusion=True,points=len(out),comparable=comparable([z for z in audit if z['primary']]),
             sensitivity_pairs=comparable(audit),markers=len(records),
             max_error_fe=max(abs(i['fe_calc']-int(i['fe'])) for i in records),max_error_mm=max(abs(i['d_calc']-int(i['d'])) for i in records),
             matching_readings=len(second),
             hashes={f:sha(f) for f in ['nd96early.pdf','nd_manual.csv','nd_checked.csv','nd_bounds.csv','primary.tsv','extra.tsv',
                     '../early/Nd_reader2.csv','Roth00_Cambridge.html','US5725684A.pdf','US5725684A.html']})
print(json.dumps(summary,indent=2))
(ROOT/'checks.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
