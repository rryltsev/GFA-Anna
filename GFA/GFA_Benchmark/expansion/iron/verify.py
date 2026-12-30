"""Run as python -m expansion.iron.verify from GFA_Benchmark."""
from pathlib import Path
import csv,re,json
P=Path('expansion/iron')
def rows(file):return list(csv.DictReader(file.open(encoding='utf-8-sig')))
fields=Path('inputs/bulk_primary.tsv').read_text(encoding='utf-8-sig').splitlines()[0].split('\t')
def out(name,data):
    with (P/(name+'.tsv')).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t')
        w.writeheader();w.writerows(data)
sources={
'CoWB':('CoWB1.jpg','10.1016/j.jnoncrysol.2020.120194','120194','F1a','Cu_mould_rod_XRD','../zr/CoWB.csv'),
'CoMoB':('CoMoBgr1.jpg','10.1016/j.jnoncrysol.2019.119657','119657','F1a','Cu_mould_rod_XRD','../noble/CoMoB_reader2.csv'),
'FePC':('FePC6.jpg','10.1016/j.jnoncrysol.2022.122011','122011','F6','induction_cast_rod_SEM','../zr/FePC.csv'),
'NiTaSn':('NiTaSngr3.jpg','10.1016/j.intermet.2006.01.042','1075-1078','F3','injection_Cu_XRD','../noble/NiTaSn_reader2.csv')}
a=[];b=[];c=[];checks=[]
for k,(file,doi,page,loc,method,reader) in sources.items():
    second={}
    for row in rows(P/reader):
        formula=row['formula'] if 'formula' in row else ''.join(e+row[e] for e in re.findall('[A-Z][a-z]?',k))
        second[formula]=row['Dmm'] if 'Dmm' in row else dict(crystallized='c',**{'1mm_glassy':'g','2mm_glassy':'r'})[row['legend']]
    first={r['formula']:r['Dmm'] for r in rows(P/(k+'_read1.csv'))}
    print(k,len(first),len(second),set(first.items())^set(second.items()))
    assert first==second
    for j,(formula,d) in enumerate(first.items(),1):
        checks.append(dict(system=k,formula=formula,first=d,second=second[formula],art=file))
        rec=dict(source=k,file=file,doi=doi,page=page,location=loc+'.'+str(j),method=method,formula=formula,Dmm=d)
        if k=='NiTaSn':
            rec['Dmm']={'c':'<1','g':'>=1','r':'>=2'}[d] # sensitivity only, crystallized size unspecified
            if formula!='Ni62Ta34Sn4':c.append(rec)
        elif k=='FePC':b.append(rec)
        else:a.append(rec)
review=list(csv.DictReader((P/'review.tsv').open(encoding='utf8'),delimiter='\t'))
supp=[]
for x,d in enumerate([1.5,2.,2.,1.5,1.5],1):
    formula=f'Co{65-x}Nb8B{27+x}'
    r,=[z for z in review if z['formula']==formula]
    assert r['ref']=='25' and float(r['Dmm'])==d
    a.append(dict(source='Dun12',file='CoNbBgr3.jpg',doi='10.1016/j.jnoncrysol.2012.08.007',page='Fig.3',location=f'F3.x{x}+APS.T1.25',method='Cu_mould_rod_XRD',formula=formula,Dmm=d))
for r in review:
    if r['ref']=='24':
        supp.append(dict(source='Wang11',file='review.tsv',doi='10.1557/jmr.2011.187',page='176408-4',location='APS.T1.24.'+r['formula'],method='Cu_mould_XRD_not_verified',formula=r['formula'],Dmm=r['Dmm']))
out('support',supp)
for axis,values in [('x',[2,4,6,8,10]),('y',[32,34,36,38])]:
    for v in values:
        ta,sn=(36,v) if axis=='x' else (v,6)
        if axis=='y' and v==36:continue
        formula=f'Ni{100-ta-sn}Ta{ta}Sn{sn}'
        d='>=2' if (axis=='x' and v in (4,6,8)) or (axis=='y' and v==34) else '[1,2)' if formula in ['Ni62Ta36Sn2','Ni56Ta38Sn6'] else '<2'
        assert first[formula]=={'>=2':'r','[1,2)':'g','<2':'c'}[d]
        n=1 if axis=='x' else 2
        b.append(dict(source='NiTaSn',file=f'NiTaSngr{n}.gif',doi='10.1016/j.intermet.2006.01.042',page='1075-1078',location=f'F{n}.{axis}{v}+F3',method='injection_Cu_XRD',formula=formula,Dmm=d))
out('primary',a);out('thresholds',b);out('ambiguous',c)
with (P/'checks.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=checks[0]);w.writeheader();w.writerows(checks)
