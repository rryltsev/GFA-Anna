"""Local transcription and independent validation of S. González et al. 2009. No network."""
from pathlib import Path
from decimal import Decimal
from itertools import combinations
import csv,hashlib,json,re,sys
D=Path(__file__).resolve().parent
B=D.parents[1]
sys.path.insert(0,str(B/'local_lib'))
import pymupdf as fitz
name="10.1016@j.intermet.2009.04.012.pdf"
doi="10.1016/j.intermet.2009.04.012"
sha="91971ca24c5258ff21721b1a3384f2dd1ac71907baefc76e4dc3674983021f50"
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
sources=[Path.home()/'Downloads'/name,D.parent/'sources'/name]
S=next((p for p in sources if p.is_file() and digest(p)==sha),None)
assert S is not None, "Expected the original González PDF"
doc=fitz.open(S)
assert len(doc)==4
def save(fn,rows):
    with (D/fn).open('w',encoding='utf-8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'if fn.endswith('.tsv')else ',',lineterminator='\n')
        w.writeheader();w.writerows(rows)
def read(fn):
    with fn.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
# Visual readings. Column labels, significant digits, inequalities and source order retained.
visual1="""1 Mg65Ni20La15 0.5 451 480 778 812 29 0.55 0.38
1 Mg65Ni20LaMM15 2 452 488 789 816 36 0.55 0.38
2 Mg70Ni20La10 0.4 447 475 778 791 28 0.56 0.38
2 Mg70Ni20LaMM10 0.5 444 478 796 817 34 0.54 0.38
3 Mg70Ni13La17 <0.35 474 474 777 803 0 0.59 0.37
3 Mg70Ni13LaMM17 <0.35 487 487 775 835 0 0.58 0.37
4 Mg71Ni18La11 0.5 451 479 777 796 28 0.56 0.38
4 Mg71Ni18LaMM11 1 447 485 787 813 38 0.54 0.38
E2 Mg69Ni18La13 0.5 449 478 776 797 29 0.56 0.38
E2 Mg69Ni18LaMM13 1 451 484 781 817 33 0.55 0.38
5 Mg60Ni23.6La16.4 2.5 450 490 776 819 40 0.54 0.38
5 Mg60Ni23.6LaMM16.4 1 449 494 782 822 45 0.54 0.39
6 Mg69Ni15La16 <1 455 481 777 800 26 0.57 0.38
6 Mg69Ni15LaMM16 <1 457 487 787 844 30 0.54 0.37
7 Mg60Ni20La20 <0.2 458 485 777 851 27 0.54 0.37
7 Mg60Ni20LaMM20 0.12 468 490 770 854 22 0.55 0.37
8 Mg57Ni26La17 2 454 499 778 831 45 0.54 0.38
8 Mg57Ni26LaMM17 0.5 459 501 778 826 42 0.55 0.39
9 Mg50Ni30La20 1 453 510 803 841 57 0.54 0.39
9 Mg50Ni30LaMM20 1 456 501 827 850 45 0.53 0.38"""
visual2="""Mg65Ni20Nd15 3.5
Mg65Ni20La5Nd10 2.5
Mg65Ni20La9.29Nd5.71 1
Mg65Ni20La8.91Nd5.45Ce0.59 2
Mg65Ni20La8.38Nd5.17Pr0.89Ce0.56 2
Mg65Ni20La14.06Ce0.94 <1"""
keys="code formula Dc_mm Tg_K Tx_K Tm_K Tl_K deltaTx_K Trg_printed gamma_printed".split()
t1=[dict(zip(keys,r.split(),strict=True)) for r in visual1.splitlines()]
t2=[dict(zip(['formula','Dc_mm'],r.split(),strict=True))for r in visual2.splitlines()]
assert len(t1)==20 and len(t2)==6
text1=doc[1].get_text().split("Table 1\n")[-1].split("\nTrg\ng\n")[1].splitlines()
text2=doc[2].get_text().split("Table 2\n")[-1].split("Dc (mm)\n")[1].splitlines()
actual=[]
for i,x in enumerate(t1):
    actual+=list(x.values())[i%2:]
assert text1[:len(actual)]==actual and len(actual)==190
assert text2[:12]==visual2.split()
for x in t1:
    x['alloy_group']='LaMM' if 'LaMM'in x['formula']else 'La'
    assert sum(map(Decimal,re.findall(r'\d+(?:\.\d+)?',x["formula"])))==100
    g,t,m,l,dt=map(int,[x[k] for k in keys[3:8]])
    assert g<=t<m<l and t-g==dt
    x['Trg_recalc']=f'{g/l:.7f}'
    x['gamma_recalc']=f'{t/(g+l):.7f}'
    assert abs(g/l-float(x['Trg_printed']))<0.0101 and abs(t/(g+l)-float(x['gamma_printed']))<0.0101
    x['kind']=('ribbon_estimate' if float(x['Dc_mm'].strip('<'))<0.5 else ('upper_bound_only' if x['Dc_mm'].startswith('<')else 'rod'))
for x in t2:
    x['sum_at_pct']=str(sum(map(Decimal,re.findall(r'\d+(?:\.\d+)?',x["formula"]))))
    x['reason']='Mg-Nd-Ni, different ternary' if x['formula']=='Mg65Ni20Nd15' else 'four or more elements'
assert [k['formula']for k in t2 if Decimal(k['sum_at_pct'])!=100]==['Mg65Ni20La8.91Nd5.45Ce0.59']
save('table1.csv',t1);save('table2.csv',t2)
# Independent point check on the two curves in Fig. 2. The two coincident points at code 9 are confirmed in text.
fig2=[('4',29,'0.5','1'),('E2',31,'0.5','1'),('1',35,'0.5','2'),('5',40,'2.5','1'),('8',43,'2','0.5'),('9',50,'1','1')]
figcheck=[]
for code,at,d1,d2 in fig2:
    la,mm=[r for r in t1 if r['code']==code]
    assert la['Dc_mm']==d1 and mm['Dc_mm']==d2 and 100-int(re.findall(r'^Mg(\d+)',la['formula'])[0])==at
    figcheck.append(dict(code=code,Ni_plus_RE_at_pct=at,La_mm=d1,LaMM_mm=d2,table1_check='match'))
save('fig2.csv',figcheck)
pure=[r for r in t1 if r['alloy_group']=='La']
R6=read(B/'round6/observations.csv')
old={x['formula']:x for x in R6 if x['doi']==doi}
assert len(old)==5 and all(x['system']=='La-Mg-Ni' for x in old.values())
def compat(r):
    return dict(source='Gonzalez09',file=name,doi=doi,page='969',location='T1.'+r['code']+'.La',method='induction_Ar_XRD' if r['kind']!='ribbon_estimate'else 'ribbon_derived',formula=r['formula'],Dmm=r['Dc_mm'],Tg=r['Tg_K'],Tx=r['Tx_K'],Tl=r['Tl_K'],temperature_unit='K')
primary=[compat(r) for r in pure if r['kind']=='rod']
censored=[compat(r)for r in pure if r['kind']=='upper_bound_only']
indirect=[compat(r)for r in pure if r['kind']=='ribbon_estimate']
assert (len(primary),len(censored),len(indirect))==(6,1,3)
assert set(z['formula'] for z in primary)-set(old)=={'Mg57Ni26La17'}
save('primary.tsv',primary);save('censored.tsv',censored);save('indirect.tsv',indirect)
rows=[]
for r in pure:
    orig=old.get(r['formula'],{})
    d=r['Dc_mm']
    if orig:
        assert Decimal(orig['Dmm'])==Decimal(d)
        assert orig['Tg']==orig['Tx']==orig['Tl']==''
    rows.append(dict(code=r['code'],formula=r['formula'],Dc_mm=d,kind=r['kind'],round6_obs_id=orig.get('obs_id',''),round6_Dmm=orig.get('Dmm',''),matched_round6='yes'if orig else 'new',
                     Tg_K=r['Tg_K'],Tx_K=r['Tx_K'],Tm_K=r['Tm_K'],Tl_K=r['Tl_K']))
save('comparison.csv',rows)
def pairs(seq):
    def below(x,y):
        l,r=x['Dmm'],y['Dmm']
        return not r.startswith('<')and (Decimal(l.strip('<'))<Decimal(r)or(l.startswith('<')and Decimal(l.strip('<'))==Decimal(r)))
    return sum(below(x,y)or below(y,x)for x,y in combinations(seq,2))
scenarios=[('round6',list(old.values())),('direct',primary),('direct_plus_upper_bound',primary+censored),('including_indirect_for_audit_only',primary+censored+indirect)]
counts=[dict(scenario=k,records=len(r),comparable_pairs=pairs(r))for k,r in scenarios]
save('counts.csv',counts)
assert [n['comparable_pairs']for n in counts]==[7,12,15,35]
# No additional crystallographic coordinates are inferred from the limited liquidus map.
phase_records=read(B/'round5/phases/phases.csv')
def coord(s):return dict((e,int(v or 1))for e,v in re.findall(r'([A-Z][a-z]?)(\d*)',s))
labels=[('La2Mg17','La2Mg17'),('LaMg3','LaMg3'),('NiMg2','Mg2Ni'),('Ni2Mg','MgNi2'),('Mg2LaNi','LaMg2Ni')]
for a,b in labels:assert coord(a)==coord(b)and any(y['formula']==b and y['level']=='core'for y in phase_records)
save('fig1.csv',[dict(fig1_label=a,prior_nominal=b,source='Effenberg et al. [9], vol. 18 p. 136, via Fig. 1 p. 969',interpretation='liquidus field, Mg-rich sector')for a,b in labels])
print('Direct, censored, ribbon',len(primary),len(censored),len(indirect))
print(counts)

