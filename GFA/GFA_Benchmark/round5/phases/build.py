"""Offline build of additional measured complete ternary sections. No predictions or target values."""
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
locks=json.loads((P.parent/'phase_inputs.json').read_text(encoding='utf-8'))['sha256']
for f in ('phases.csv','allowlist.csv'):assert sha(P/f)==locks['round4/phases/'+f]
old=read(P/'phases.csv');prior=read(P/'allowlist.csv')
oldsets=[set(x['system'].split('-')) for x in prior]
assert len(old)==340 and len(prior)==21
rows=old.copy();allow=prior.copy()
feng='10.1007/s11669-013-0276-4'
later='10.1016/j.physb.2025.417722'
meta=json.loads((D/'ndref.json').read_text(encoding='utf8'))['message']
assert meta['DOI']==later and meta['reference'][46]['DOI']==feng
src='Feng et al., 2014, 773 K. Reproduced in 10.1016/j.physb.2025.417722 Fig. 4b, ref. 47'
add('Nd3Al Nd2Al NdAl NdAl2 NdAl3 Nd3Al11',src,feng,'Шесть двойных номиналов стороны Al–Nd. δ является областью растворимости Fe на основе NdAl2.')
add('Fe3Al FeAl FeAl2 Fe2Al5 Fe4Al13',src,feng,'Пять соединений Al–Fe, включая упорядоченные B2 и D03.')
add('Nd2Fe17',src,feng,'Основа ψ с растворимым Al. На экспериментальном сечении Nd5Fe17 подписана, но нет точки и границы поля.')
add('Nd5Fe17','Thermodynamic description of the Nd-Fe-Al system, 2025, Fig. 4a',later,'Только в дополнительной версии по расчётному сечению 773 K. Отсутствует в экспериментальной топологии на рис. 4b.','extra')
add('NdFe2Al10','Feng et al., abstract, τ1',feng,'Стехиометрическая фаза, подтверждённая в сечении 773 K.')
add('Al8Fe4Nd Nd30Fe62Al8','Feng et al., abstract, τ2 and λ',feng,'Номинальные предельные составы x→0+ для Al(8+x)Fe(4−x)Nd и Nd30Fe(62−x)Al(8+x). Оба конца открыты, это вычислительные приближения, не измерения крайних точек.')
add('Al8.7Fe3.3Nd Nd30Fe45Al25','Feng et al., abstract, τ2 and λ',feng,'Предельные составы x→0.7− и 17− соответственно. Только дополнительная версия.','extra')
admit('Al-Fe-Nd','reviewed_range',feng,'Полное экспериментальное сечение при 773 K, 12 бинарных и 3 тройных соединения. Границы двух открытых диапазонов номинально представлены пределами при x→0+. Nd5Fe17 добавлена только в extended по более позднему расчёту.')

la='https://nrat.ukrintei.ua/searchdoc/0413U005335/'
la_src='O. B. Mykhalichko, 2013, 0413U005335, thesis abstract pp. 5–7, Fig. 1a, Table 1'
add('Cu9Ga4 Cu0.78Ga0.22',la_src,la,'Две структурные модификации Cu9Ga4 на сечении сведены к одной координате. Cu0.78Ga0.22 по подписи.')
add('LaCu6 LaCu5 LaCu2',la_src,la,'Все подписанные соединения стороны Cu–La при 600 °C.')
add('LaGa6 LaGa2 LaGa La5Ga3 La3Ga',la_src,la,'На стороне Ga–La фаза LaGa(2+x) представлена номиналом при x=0. Для неё отмечена растворимость Cu до 11 ат.%.')
add('LaCu8.87Ga4.13 LaCu2.23Ga2.77 LaCu4.16Ga0.84 LaCu1.63Ga2.37 LaCu1.72Ga0.28',la_src,la,'Соединения 1–5 из рис. 1а и табл. 1. Для №2 приведён единственный состав, для остальных выбраны первые концы в авторском порядке (больше Cu).')
add('LaCu5.93Ga7.07 LaCu2.87Ga2.13 LaCu0.58Ga3.42 LaCu0.79Ga1.21',la_src,la,'Вторые концы соединений №1, 3, 4, 5 в порядке рисунка. Только дополнительный режим.','extra')
admit('Cu-Ga-La','reviewed_range','0413U005335, pp. 5–7','Полное сечение при 600 °C, 112 сплавов. Для четырёх тройных областей гомогенности основные координаты по первым концам авторских интервалов. Подписи обеих модификаций Cu9Ga4 дают одну точку.')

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
record('phases.csv',rows)
record('allowlist.csv',allow)
record('checks.csv',checks)
record('side_audit.csv',sides)
record('compositions.csv',[dict(**r,at_percent=json.dumps(composition(r['formula']))) for r in rows])
names=['phases','allowlist','checks','side_audit','compositions']
(D/'sha256.json').write_text(json.dumps({f+'.csv':sha(D/(f+'.csv')) for f in names},indent=2)+'\n',encoding='utf8')
print('phases',len(rows),'systems',len(allow),'checks',len(checks),'old',len(prior))
for a in allow[len(prior):]:print(a['system'],a['binary_core'],a['ternary_core'],a['extra'])

