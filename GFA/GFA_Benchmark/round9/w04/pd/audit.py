"""Check direct palladium data, prior registers and old melt-spin candidates, offline."""
from pathlib import Path as P
import re,json,csv,gzip,hashlib,collections
from decimal import Decimal as D
from pdnet import table
base=P('../../..')
old=base/'round8/precious'
m0=base/'round8/mining/excluded.txt'
m1=P('blocked.json')
exc=set(m0.read_text('utf-8-sig').splitlines())
blocked=set(json.loads(m1.read_text('utf8')))
assert len(exc)==762 and len(blocked)==772 and not exc-blocked

def formula(f):
    parts=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',f)
    assert ''.join(k+x for k,x in parts)==f
    assert len(set(k for k,x in parts))==len(parts)==3
    assert sum(D(x) for k,x in parts)==100 and min(D(x) for k,x in parts)>0
    return '-'.join(sorted(k for k,x in parts))
def h(f):
    return hashlib.sha256(P(f).read_bytes()).hexdigest()

# Independent page readings, see notes.md.
co='Pd78Si16.5Co5.5'
ge='Pd77.5Cu6Ge16.5'
assert formula(co)=='Co-Pd-Si' and formula(ge)=='Cu-Ge-Pd'
assert not {formula(co),formula(ge)}&blocked
coA='https://patentimages.storage.googleapis.com/4a/95/2b/355b08f9d2f613/CN103911562A.pdf'
coB='https://patentimages.storage.googleapis.com/d5/64/e5/ecfb61ad5bc4ca/CN103911562B.pdf'
geB='https://patentimages.storage.googleapis.com/55/4e/80/e3185bdcbc7aff/CN107779790B.pdf'
for src,url in [(old/'CN103911562A.html',coA),(P('CN103911562B.html'),coB),(old/'CN107779790B.html',geB)]:
    assert url in src.read_text('utf8')
prior=[base/'round8/Резерв.csv',P('../../Резерв_01.csv'),P('../../w03/Резерв_03.csv')]
for p in prior:
    assert co not in p.read_text('utf-8-sig')
table('reserve.csv','system formula kind Dmm url locator note protocol asset earlier_proxy',[
 [formula(co),co,'exact',3,coB+'#page=8',
  'CN103911562B §0069 ex.12 p.8. CN103911562A pp.5–8 §§0031–32, 0057–58, 0068–69.',
  'Авторский критический размер стержня. Инжекция в медную форму. XRD поперечного сечения Cu Kα по ссылке примера 12 на процедуру 1. Отдельная дифрактограмма №12 не опубликована.',
  'CN103911562_injection_Cu_section_XRD','CN103911562B_8.png','round8/precious/notes.md']
])
table('physical.csv','formula Tg_C deltaTx_K yield_MPa plastic_pct Dcrit_mm location',[
 [co,376,61,1720,0.6,3,'CN103911562A/B Table row 12 p.8']])
table('unverified.csv','formula reported_size_mm rod_confirmed url location reason',[
 [ge,'>=2','no',geB+'#page=9','CN107779790B §§0073–80 p.9, Fig.1 p.11. CN107779790A §0054 p.9.',
  'Закалка из кварцевой трубки, есть гало XRD и нижний предел размера. Обозначение диаметра отсутствует. Формула примера и рисунка отличается от ошибочной записи §0059.']
])

# Read all matching prior positives from the catalogue, verify labels and literal formulations.
catalog=P('../../catalog/leads.csv')
r11=P('../../catalog/r11_Alloys_Dataset_Supplementary_filesA_.csv')
r21=P('../../catalog/r21_features_trainset_all.csv')
land=base/'raw/glass_ternary_landolt.json.gz'
data={n:list(csv.reader(p.open(encoding='utf-8-sig',newline=''))) for n,p in [('R11',r11),('R21',r21)]}
ref=collections.defaultdict(list)
for j,(f,phase,proc,y) in enumerate(json.loads(gzip.open(land).read())['data']):
    ref[f].append((j,phase,proc,y))
out=[]
for r in csv.DictReader(catalog.open(encoding='utf-8-sig')):
    s=r['system'].split('-')
    if 'Pd' not in s or set(s)&{'Ag','Pt','Au'}:continue
    assert r['system'] not in blocked
    f=r['formula'].replace(' ','')
    k=r['source']
    assert k in data and r['possible_proxy']=='True'
    idx=int(r['row'])
    j=0 if k=='R11' else 1
    assert data[k][idx-1][j].lower()==f.lower()
    assert D(data[k][idx-1][j+1])==D(r['label_mm'])
    ok=[str(ln) for ln,phase,p,y in ref[f] if phase=='AM' and p=='meltspin' and y==1]
    assert ok
    out.append([k,idx,r['system'],f,r['label_mm'],'|'.join(ok),'|'.join(str(t[1]) for t in ref[f])])
table('meltspin.csv','source csv_line system formula conditional_label landolt_AM_meltspin_indices_0based all_landolt_phases',out)
assert len(out)==97 and co not in {r[3] for r in out}
for k in ('R11','R21'):
    print(k,collections.Counter(z[4] for z in out if z[0]==k))
result=dict(exclusions_base=len(exc),exclusions_adjusted=len(blocked),verified_systems=0,reserve_exact=1,
  reserve_bound=0,reserve_sample=0,strict_pairs=0,unclear_geometry=1,
  pd_catalog_rows=len(out),distinct_catalogue_formulas=len({r[3] for r in out}),
  unique_triples=len({r[2] for r in out}),co_pd_si_catalogue=len({r[3] for r in out if r[2]==formula(co)}),
  sha256={str(p):h(p) for p in [m0,m1,catalog,r11,r21,land,*prior,old/'CN103911562A.pdf',
   old/'CN107779790B.pdf',P('CN103911562B.pdf'),P('CN107779790A.pdf'),P('meltspin.csv'),P('physical.csv'),P('reserve.csv'),P('unverified.csv')]})
print({k:v for k,v in result.items() if k!='sha256'})
P('audit.json').write_text(json.dumps(result,indent=1,ensure_ascii=False),encoding='utf8')
