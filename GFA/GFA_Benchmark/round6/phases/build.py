"""Offline build of the exploratory structural inventory. No predictions or target values."""
from pathlib import Path
import hashlib,json,csv,re,sys,itertools,collections
D=Path(__file__).resolve().parent
B=D.parents[1]
P=B/'round4/phases'
sys.path[:0]=[str(B/'local_lib'),str(B)]
from gfa_bench.phys_phases import phase_from_rows

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def record(n,rows):
    with (D/n).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def composition(f):
    m=re.findall(r'([A-Z][a-z]?)(\d*\.?\d*)',f)
    assert ''.join(a+b for a,b in m)==f
    v={e:float(n or 1) for e,n in m}
    assert len(v)==len(m) and min(v.values())>0
    return {k:100*n/sum(v.values()) for k,n in sorted(v.items())}
def sy(f):return '-'.join(composition(f))
def add(fs,src,url,note,level='core'):
    if url.startswith('10.'):url='https://doi.org/'+url
    for f in fs.split():
        assert not any(set(composition(f))<=k for k in oldsets),f
        rows.append(dict(system=sy(f),formula=f,source=src,url=url,note=note,level=level))
def admit(s,scope,ref,caution):
    el=s.split('-')
    assert el==sorted(el)
    parts=[x for x in rows if set(x['system'].split('-'))<=set(el)]
    assert {sy(x['formula']) for x in parts if x['level']=='core'}=={s}|{'-'.join(pair) for pair in itertools.combinations(el,2)}
    b=sum(x['level']=='core' and len(composition(x['formula']))==2 for x in parts)
    t=sum(x['level']=='core' and len(composition(x['formula']))==3 for x in parts)
    allow.append(dict(system=s,scope=scope,binary_core=b,ternary_core=t,extra=len(parts)-b-t,n_core_including_elements=3+b+t,reference=ref,caution=caution))
locks=json.loads((P/'sha256.json').read_text(encoding='utf8'))
for f in ('structural.csv','structural_allowlist.csv'):
    assert sha(P/f)==locks[f]
old=read(P/'structural.csv')
prior=read(P/'structural_allowlist.csv')
oldsets=[set(x['system'].split('-')) for x in prior]
assert len(old)==460 and len(prior)==12
rows=old.copy();allow=prior.copy()
# Explicit binary side of Peng's isotherm, cross-checked with the text of two assessments.
add('Al11La3 Al3La Al2La AlLa Al4La5 AlLa2 AlLa3',
    'Peng et al. 2010, Fig. 10, Al–La edge, 773 K (local al773f10.jpg)',
    '10.1016/j.jallcom.2010.07.133',
    'Семь координат стороны Al–La при 773 K. Для AlLa2 и Al4La5 есть также 10.1007/s11669-010-9774-9. Полиморфы объединены. Третьим элементом на рис. 10 был Zr, используются только бинарные составы.')
add('Al7La3','Al–La–Zr assessment, binary systems, 2011','10.1007/s11669-011-9862-5',
    'Высокотемпературная C32, 1090–1240 °C. На изотерме при 773 K отсутствует, только дополнительная версия. Не дублировать Al53La22 из альтернативного описания C32.','extra')
add('Al4C3','Multicomponent Phase Diagrams, ch. 10, pp. 342–343. CompuTherm Al-C',
    'https://computherm.com/al-c','Подтверждённый карбид (42,86 ат.% C). Возможные примесные и недоказанные соединения в бинарном ряду исключены.')
add('La2C3 LaC2','Adachi, Imanaka, Zhang 1991, §2.1.1, Fig. 1, pp. 64–65','10.1016/S0168-1273(05)80005-4',
    'Номиналы двух карбидов с конечными областями гомогенности. Две модификации LaC2 имеют одну номинальную координату.')
add('La3AlC','Villars, Cenzual & Gladyshevskii 2015, ISBN 978-3-11-031113-6, Al-C-La #33965',
    'https://books.google.com/books?id=DSp1BgAAQBAJ',
    'Единственная позиция справочника, кубическая cP5, Pm-3m, a=0,5109 нм. Также Roberts 1976, DOI 10.1063/1.555540, табл. 2, с. 595. Номинал La:Al:C = 3:1:1. Заполнение углеродной подрешётки приближённое.')
admit('Al-C-La','structural_only','Villars et al. 2015, Al-C-La',
    'Сечение при 572 °C охватывает лишь богатый Al угол согласно Adachi et al., §6.2. Одна тройная структурная координата и три отдельно проверенные бинарные стороны. Равновесие всех фаз при единой температуре не установлено.')

checks=[]
sides=[]
for a in allow:
    s=a['system']
    el=s.split('-')
    for mode in ['binary','core','extended']:
        n=3+int(a['binary_core'])+(mode!='binary')*int(a['ternary_core'])+(mode=='extended')*int(a['extra'])
        nn,v=phase_from_rows(el,rows,mode=mode)
        assert len(nn)==n and max(abs(v.sum(1)-1))<1e-12,(s,nn,n)
        if a in prior:
            orig,z=phase_from_rows(el,old,mode=mode)
            assert orig==nn and (v==z).all()
        checks.append(dict(system=s,mode=mode,n=n,prior_unchanged='yes' if a in prior else 'n/a',validated=True))
    if a in prior:continue
    for k in itertools.chain(itertools.combinations(el,2),[el]):
        part=[x for x in rows if set(x['system'].split('-'))==set(k)]
        core=[x['formula'] for x in part if x['level']=='core']
        sides.append(dict(system=s,subset='-'.join(k),n_core=len(core),formulas='|'.join(core),extra='|'.join(x['formula'] for x in part if x['level']!='core'),sources='|'.join(dict.fromkeys(x['source'] for x in part)),urls='|'.join(dict.fromkeys(x['url'] for x in part))))
assert rows[:len(old)]==old and allow[:len(prior)]==prior
record('structural.csv',rows)
record('structural_allowlist.csv',allow)
record('checks.csv',checks)
record('side_audit.csv',sides)
record('compositions.csv',[dict(**r,at_percent=json.dumps(composition(r['formula']))) for r in rows])
names=['structural','structural_allowlist','checks','side_audit','compositions']
(D/'sha256.json').write_text(json.dumps({f+'.csv':sha(D/(f+'.csv')) for f in names},indent=2)+'\n',encoding='utf8')
print('phases',len(rows),'systems',len(allow),'checks',len(checks),'old',len(prior))
for a in allow[len(prior):]:print(a['system'],a['binary_core'],a['ternary_core'],a['extra'])

