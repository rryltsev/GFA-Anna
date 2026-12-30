"""Offline audit. Reads frozen catalog inputs. Writes only beside this script."""
from pathlib import Path
from decimal import Decimal
import json,csv,hashlib,sys,re
D=Path(__file__).resolve().parent
B=D.parents[2]
sys.path.insert(0,str(B/'local_lib'))
import pymupdf as pm
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
import pathlib,os
os.chdir(B)
def js(name,obj):(D/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def load(name):return json.loads((D/name).read_text(encoding='utf-8-sig'))
import csv,collections,re,hashlib,json
def read(f,d=','):
 with open(f,encoding='utf-8-sig',newline='')as r:return list(csv.DictReader(r,delimiter=d))
def write(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
mask=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
mask|={r['system']for r in read('round8/light/excluded.csv')}
mask|={r['Система']for r in read('round8/Резерв.csv',';')}
priors=[pathlib.Path('round9/light/reserve.csv'),pathlib.Path('round9/transition/reserve.csv')]+list(pathlib.Path('round9').glob('w0[23456]/*/reserve.csv'))
for p in priors:mask|={r['system']for r in read(p)if r.get('system')}

ix=[1373,2471,5766,6160,8905,10158]
records=read('round9/w06/minor/index.csv')
initial=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
assert len(initial)==762 and len(mask)==794
write('mask.csv',[dict(system=k,historical=k in initial)for k in sorted(mask)])
sources={}
for line in (D/'download.jsonl').read_text(encoding='utf8').splitlines():
 v=json.loads(line)
 if v['status']=='ok':
  f=D/v['name']
  assert sha(f)==v['sha256']
  sources[f.name]=v
write('sources.csv',list(sources.values()))
queries=[]
for p in sorted(D.glob('*.jsonl')):
 if p.stem in ('download','blocks'):continue
 for line in p.read_text(encoding='utf8').splitlines():
  v=json.loads(line)
  queries.append(dict(topic=p.stem,query=v['q'],hits=json.dumps(v['results'],ensure_ascii=False)))
write('queries.csv',queries)


resyms="Sc Y La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split()
rawrx=r'rare.?earth|R[.−-]E|(?:\bRE[-,])|scandium|yttrium|lanthan|cerium|praseodym|neodym|samarium|europium|gadolinium|terbium|dysprosium|holmium|erbium|thulium|ytterbium|lutetium|misch.?metal|magnetocalori'
rex=[(i,v)for i,v in enumerate(records)if (set(resyms)&set(v['symbols'].split('-'))or re.search(rawrx,v['title'],re.I))and re.search(r'bulk.{0,25}(?:amorphous|metallic glass|glassy)|glass.{0,6}forming|BMG|bulk alloy|bulk glass|bulk metalli|glass.{0,5}formation|glassy alloy|glass-formability|cast.{0,9}alloy',v['title'],re.I)]

history=set((D/'prior_dois.txt').read_text(encoding='utf8').splitlines())
def past(v):
 if v['doi'] and v['doi'].lower()in history:return 'previous reference'
 if v['symbols']in mask:return 'matching excluded name'
 if int(v['n_symbols'])>=4:return '4+ labels'
 return 'check'

screen=[dict(index=i,doi=v['doi'],symbols_in_title=v['symbols'],title=v['title'],rough_screen=past(v),requested=i in ix) for i,v in rex]
write('index_screen.csv',screen)
stats=collections.Counter(v['rough_screen']for v in screen)
assert len(screen)==646 and stats['check']==138
print('screen',stats)
def formula(s):
 s=''.join(s.split())
 parts=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',s)
 if ''.join(a+b for a,b in parts)!=s:return ()
 return tuple(sorted((a,Decimal(b))for a,b in parts))
def sy(f):return '-'.join(a for a,_ in formula(f))
def triple(f):
 z=formula(f)
 return len(z)==len(set(a for a,_ in z))==3 and sum(x for a,x in z)==Decimal(100)and all(b>0 for a,b in z)
rows=[]
for i,(name,d)in enumerate([('Co72Er3B25','1'),('Co69Dy3.5B27.5','1'),('Co68Ho2B30','1.5'),('Co74Y3.5B22.5','1'),('Co76Gd4B20','1')],1):
 assert triple(name)
 rows.append(dict(source='CN110938785B',page=9,table=1,example=i,formula=name,dc_mm=d,system=sy(name),mask762=sy(name)in initial,prior_794=sy(name)in mask))
assert [r['example']for r in rows if not r['mask762']]==[3]
write('ho_table.csv',rows)
ref_pr='https://www.sciencedirect.com/science/article/pii/S1359646205007542'
def pdfurl(k,i):return sources[k+'.pdf']['url']+'#page='+str(i)
res=[]
def add_res(name,kind,d,url,loc,note,protocol,asset):
 assert sy(name)not in initial and triple(name)and (D/asset).is_file()
 assert kind in ('exact','sample')and Decimal(d)>0
 res.append(dict(system=sy(name),formula=name,kind=kind,Dmm=d,url=url,locator=loc,note=note,protocol=protocol,asset=asset,earlier_proxy=''))
r=rows[2]
add_res(r['formula'],'exact',r['dc_mm'],pdfurl('hoCN',9),
 'CN110938785B, p. 6 §§0046–0056, p. 7 §§0062–0064, p. 8 §0105, p. 9 §0108 Table 1 example 3. Tg 551 °C, ΔTx 29 °C.',
 'Резерв. Критический размер dc в табл. 1 равен диаметру стержня из примера 3. Пример отсылает к шагам 2–5 примера 1 с литьём под давлением газа в медную форму и XRD. Индивидуальная дифрактограмма для Ho не опубликована. Один состав.',
 'CN110938785B_arc_induction_gas_pressure_copper_mould','hoCN_9.jpg')
add_res('Pr60Co30Al10','sample','3',ref_pr,
 'Meng et al., Scripta Materialia 54 (2006) 777–781, DOI 10.1016/j.scriptamat.2005.11.023. Experiments and superheated fragility refinement, Fig. 1 second trace, Fig. 2 bottom trace.',
 'Общий диаметр цилиндров для XRD (Cu Kα) и DSC после дуговой плавки в аргоне и литья всасыванием. Состав подписан на DSC. Отдельную XRD для этого состава и критический диаметр установить не удалось. Упоминание 29 мм не доказывает стекло.',
 'Meng2006_Ar_arc_suction_XRD_DSC','Pr1a1.jpg')
for i,name in enumerate(['Sm52Al24Co24','Sm54Al23Co23'],2):
 add_res(name,'sample','3',pdfurl('SmBos',2),
  f'Liu et al., Chin. Phys. B 19 (2010) 017102-2 §2, sample {i}, DOI 10.1088/1674-1056/19/1/017102. See also Lu et al., JMMM 322 (2010) 2845–2850 Fig. 1, DOI 10.1016/j.jmmm.2010.04.040.',
  'Размер стержня для измерений. Исходные слитки выплавлены дугой в аргоне. Форма могла быть придана позднее. Авторы сообщают об аморфности со ссылкой на предыдущие исследования. Нет индивидуальной XRD и предела литья. Повтор Lu отдельно не учитывался.'+(' В CN100560774C на с. 15 формула в выводе XRD противоречит тексту самого примера №2. Дополнительного образца по патенту нет.' if i==2 else ''),
  'Liu2010_Ar_arc_shaped_measurement_rods','SmBos_2.jpg')
assert list(res[0])==list(read('round9/w06/cu/reserve.csv')[0])
checks={formula(t['formula'])for t in res}
assert len(checks)==len(res)
known={}
for f in ['round8/Резерв.csv',*sorted(priors),'round9/catalog/leads.csv','data/bulk.csv']:
 dest=read(f,';' if str(f).startswith('round8/')else ',')
 for v in dest:
  sysname=v.get('Система') or v.get('system') or v.get('system_bulk')
  if sysname and sysname not in {r['system'] for r in res}:continue
  key=formula(v.get('Состав, ат.%')or v.get('formula')or '')
  if f=='data/bulk.csv':
   try:
    d=json.loads(v['composition'])
    if isinstance(d,dict):key=tuple(sorted((a,Decimal(str(b)))for a,b in d.items()))
   except (TypeError,ValueError):pass
  if key:known.setdefault(key,[]).append(str(f))
assert not (checks&known.keys())
write('reserve.csv',res)
write('dedup.csv',[dict(formula=t['formula'],mask762=t['system']in initial,prior_system=t['system']in mask,previous_composition=formula(t['formula'])in known,eligible_series=False)for t in res])
index6=[]
def evidence(i,where,what,kind,asset):
 v=records[i]
 assert (D/asset).is_file()
 index6.append(dict(index=i,doi=v['doi'],title=v['title'],access=kind,locator=where,result=what,asset=asset))
evidence(1373,'2569–70, Figs. 1, 3, 4 and Table 1','Gd60Cu20Ni10Al10 diameter scan + 4 comparators at 1.5 mm, all quaternary. Fe-bearing trace differs from caption.','pdf','A1373_3.jpg')
evidence(2471,'2244, Table I and Fig. 1, 2246 ref. 4','Sc(60−x)Y20Co20Alx, x=14/20/24. Fourth component Y20. Dy/Gd comparison data shared with 6160.','pdf','A2471_2.jpg')
evidence(5766,'Figs. 1c, 4, contextual checks Figs. 2, 3, 5, 6','Fe72B22Y6 in 762, Fe78B22 binary. Mo/C and Co families multi-element. No new ternary diameters identified.','publisher figures only','FeB1.jpg')
evidence(6160,'1490, Table 1 and Fig. 1','All Dy-based observations quaternary or higher. Formula conflict between 5 mm spectrum label and caption.','pdf','A6160_2.jpg')
evidence(8905,'2, §§2–3, Fig. 1','Fe66RE5Nb6B23, RE Dy/Ho/Er/Tm. Explicit 2/3/4/4.5 mm maxima, each alloy quaternary.','pdf','A8905_2.jpg')
evidence(10158,'Publisher preview, abstract and experiment. Fig. 1','Co71Mo9P14B6, 4.5 mm, quaternary. Fig. 1 does not itself label composition.','publisher preview and figure','CM1.jpg')
assert [v['index']for v in index6]==ix
write('index6.csv',index6)

# Frozen family copies. PDF-viewer pagination, including front matter.
fam=[('SmA','round4/light/CN1869274A','4dce5b7e7409b632ac22d7240307cfe8dc33505dd2b881e34f85c712f9b6ba31'),('SmC','round5/light/CN100560774C','86abf73978bf0c66884dbde8bca40bf1a2af5def957dae7044617f24debfe91c')]
familyrows=[]
for key,f,checksum in fam:
 p=Path(f+'.pdf')
 t=Path(f+'.html').read_text(encoding='utf-8',errors='ignore')
 assert sha(p)==checksum and '37443050'in t
 uri=re.search('https?://patentimages[^ "><]+?pdf',t).group(0)
 pp=[15,17,19,20]if key=='SmA' else list(range(13,21))
 assert all((D/f'{key}_{i}.jpg').is_file()for i in pp)
 familyrows.append(dict(family=37443050,key=key,source=p.as_posix(),url=uri,sha256=checksum,reviewed=' '.join(map(str,pp))))
write('family_sources.csv',familyrows)
example=[
 ('Sm50Al25Co25',13,13,'','',579,640,867,893,'Nominal Sm50, text estimates actual Sm about 50.5%.'),
 ('Sm58Al21Co21',15,15,'','Sm52Al24Co24',554,585,868,895,'XRD conclusion switches to 52/24/24. No separate cast inferred.'),
 ('Sm54Al19.8Co26.2',16,16,'','',535,555,855,882,'No discrepancy between example and Table 1.'),
 ('Sm54Al27.6Co18.4',17,17,'Sm54.5Al27.3Co18.2','',571,610,868,924,'Table 1 label differs from casting and XRD.'),
 ('Sm52Al26.2Co21.8',18,19,'','Sm52Al26.1Co21.8',574,636,868,896,'XRD first label sums to 99.9. XRD conclusion agrees with casting.')]
# MSF p.1269, publisher-indexed table preview. Its rows match the patent at all four temperatures.
msf=[('Sm54.5Al27.3Co18.2',571,610,868,924),('Sm52.2Al26.1Co21.7',574,636,868,896),('Sm50Al25Co25',579,640,867,893)]
previous={v['Состав, ат.%']for v in read('round8/Резерв.csv',';') if v['Система']=='Al-Co-Sm'}
evidence_sm=[]
for i,(name,p,q,tab,diff,tg,tx,tm,tl,note)in enumerate(example,1):
 assert triple(name)and name in previous
 related=[(j,b)for j,(b,*t)in enumerate(msf,1)if t==[tg,tx,tm,tl]]
 assert len(related)==int(i in(1,4,5))
 j,b=related[0]if related else ('','')
 evidence_sm.append(dict(example=i,cast_nominal=name,cast_page=p,XRD_page=q,XRD_conflict=diff,table_1_page=20,table_formula=tab or name,rod_test_mm=3,Tg_K=tg,Tx_K=tx,Tm_K=tm,Tl_K=tl,MSF_1269_row=j,MSF_formula=b,matched_temperature_count=4 if b else 0,comment=note))
write('family_37443050.csv',evidence_sm)
assert sum(r['matched_temperature_count']for r in evidence_sm)==12

blocks=[];docs=[]
def add(key,rows):
 f=key+'.pdf'
 z=pm.open(D/f)
 for i,page,ty,t in rows:
  a=f'{key}_{i}.jpg'
  assert (D/a).is_file() and 1<=i<=len(z)
  blocks.append(dict(id=f'{key}-{i}',document=f,page=i,print_page=page,order=1,type=ty,content=t,asset=a))
 docs.append(dict(name=f,original=sources[f]['url'].split('/')[-1],url=sources[f]['url'],sha256=sha(D/f),pages=len(z),requested=[v[0]for v in rows],reviewed=[v[0]for v in rows],gaps=[],method='builtin_vlm',reason='Strictly local processing, no upload',scope='Targeted evidence, one block per reviewed page',checks='Visual comparison of printed formula, units and labels to text and table'))
 z.close()

add('A1373',[
 (2,'2569','text+figure','Gd60Cu20Ni10Al10 at 1.5 mm. Weak crystalline reflections prevent strict acceptance.'),
 (3,'2570','figure+table','Fig. 3 shows a diameter scan for one quaternary alloy. Fig. 4 shows five quaternaries at 1.5 mm, including Gd60Fe20Ni10Al10 per label rather than the repeated Cu alloy in caption. Table 1, Nd comparison Tg/Tx/Tm 438/478/728 K.')])
add('A2471',[
 (2,'2244','table+figure','Table I thermal comparators for Gd/Dy coincide with A6160. Fig. 1 labels x=14/20/24 give 1/3/3 mm for Sc(60−x)Y20Co20Alx, despite the generic 3 mm in caption. Text reports crystallinity for x=14 at 3 mm.'),
 (3,'2245','text','Thermal stability discussion refers to these Sc quaternaries, including Sc36Y20Co20Al24.'),
 (4,'2246','reference','Reference 4 identifies then unpublished Dy- and Gd-based glass work of Li and Wang.')])
add('A6160',[
 (2,'1490','table+figure','Table 1 gives Dy40Y16Al24Co20 633/682/1011/1031 K, Gd40Y16Al24Co20 598/653/972/995 K, same as A2471. Fig. 1 label of 5 mm spectrum is Dy40Y16Al24Co20, unlike caption Dy46Y10Al24Co20. Other 3 mm rod has Fe2.'),
 (3,'1491','text','Discussion of constituent chemistry includes binary interactions of Dy with Al and Co. The rod still contains Y.')])
add('A8905',[(2,'2','text+figure','Fig. 1 and §3. Four critical diameters 2/3/4/4.5 mm for RE=Dy/Ho/Er/Tm. Fe66RE5Nb6B23 retains Nb6. XRD and SEM, copper mould. Do not count the 1 mm test size.')])
add('hoCN',[
 (6,'PDF 6','procedure','CN110938785B, example 1 steps 2–5 include arc melting, remelting by induction in quartz, pressure injection into copper mould, XRD and thermal analysis.'),
 (7,'PDF 7','procedure','Example 3 §§0062–0064. Co68Ho2B30 rod diameter 1.5 mm. Same steps 2–5 as example 1.'),
 (8,'PDF 8','definition','§0105 specifies critical size dc, not a thermal quantity.'),
 (9,'PDF 9','table','§0108 Table 1, row 3, Co68Ho2B30 dc 1.5 mm, Tg 551 °C, ΔTx 29 °C. Four other ternary examples are masked.')])
add('SmBos',[
 (1,'017102-1','title','H.-M. Liu and coauthors study the boson peak of Sm–Al–Co metallic glasses.'),
 (2,'017102-2','text','§2 samples 1/2/3 correspond to Sm50Al25Co25, Sm52Al24Co24 and Sm54Al23Co23. Rods for measurements are 3 mm in diameter. No direct critical value or individual XRD.'),
 (3,'017102-3','figure','Low-temperature heat-capacity data. No diameter series.'),
 (5,'017102-5','reference','Reference 16 Wu et al., Intermetallics 15 (2007) 652 is a Ni system. Reference 17 Wu et al., J. Univ. Sci. Technol. Beijing 14 (2007) 50 concerns Sm–Al–Co.')])
(D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in blocks),encoding='utf8')
(D/'document.md').write_text('# Focused article evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',encoding='utf8')
js('extraction.json',dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']))
print('mask',len(mask),'queries',len(queries),'sources',len(sources),'PDF pages',len(blocks),'reserve',len(res))

