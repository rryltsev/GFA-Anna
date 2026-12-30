"""Local evidence audit after the two w12 locks. No changes to old data or to the common queue.
Usage: python -B afterlock.py [--write]. The default verifies all four CSVs plus the source hashes.
"""
from papers import *
from fractions import Fraction as F
import io
R=base/'round8'
N=base/'round9'
W=N/'w12'
def output(name,header,records,save):
 dest=P(name)
 stream=io.StringIO(newline='')
 csvw=csv.writer(stream)
 csvw.writerow(header.split(','))
 csvw.writerows(records)
 data=stream.getvalue().encode('utf-8-sig')
 if save:dest.write_bytes(data)
 else:assert dest.read_bytes()==data,name
def parse(s):
 t=re.findall(r'([A-Z][a-z]?)([\d.]+)',s)
 assert len(t)==len(dict(t))==3 and ''.join(k+v for k,v in t)==s,s
 z=tuple(sorted((k,F(v))for k,v in t))
 assert all(y>0 for k,y in z) and sum(y for k,y in z)==100,s
 return z
def gethash(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(save=False):
 excluded=set((R/'mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines())
 nine={r['Система']for r in rows(R/'Dmax_строго.csv',';')}
 assert len(excluded)==762 and len(nine)==9
 banned=excluded|nine|{'Ag-P-Pt'}
 assert len(banned)==772 and banned==set(r['system']for r in rows(R/'light/excluded.csv'))
 old_paths=[R/'Резерв.csv',N/'Резерв_01.csv']+[N/f'w{i:02}/Резерв_{i:02}.csv'for i in range(2,13)]
 old={}
 for p in old_paths:
  for r in rows(p,';'):
   key=parse(r['Состав, ат.%'])
   assert key not in old
   old[key]=r
 assert len(old)==107 and sum('Fe-Ga-Nd'==r['Система'] for r in old.values())==2
 data=rows(W/'formulas.csv')
 assert len(data)==22508 and all(r['system']!='Fe-Ga-Nd' for r in data)
 assert {r['raw']for r in data if r['system']=='Al-Fe-Sm'}=={'Sm70Fe20Al10'}
 trg=N/'w05/catalog/12978419_Metallic_Glass_Forming_with_features.csv'
 oldtrg=rows(trg)[482-2]
 assert oldtrg['Material compositions']=='Sm60Fe30Al10'and oldtrg['Trg']=='0.626'and'Dmax' not in oldtrg
 hdr=next(iter((W/'patents/reserve.csv').read_text(encoding='utf-8-sig').splitlines()))
 assert hdr=='system,formula,kind,Dmm,url,locator,note,protocol,asset,earlier_proxy'
 sources=[]
 for meta in sorted(P().glob('*.meta.json')):
  q=obj(meta);p=P(q['name'])
  assert p==P(p.name)
  if 'error'not in q:
   assert q['status']==200 and gethash(p)==q['sha256'] and p.stat().st_size==q['size'],p
  sources.append([q[k]for k in ('name','source','time')]+[q.get(k,'')for k in ('status','error','size','sha256','pages')])
 output('files.csv','filename,URL,access_utc,status,error,bytes,sha256,pages',sources,save)
 for gif in [P('Kong_gr1.gif'),P('Kong_gr2.gif'),P('Kong_gr3.gif'),N/'w10/supp/6292_gr2.gif']:
  dst=gif.with_suffix('.png')if gif.name.startswith('Kong')else P('Fan_gr2.png')
  with Image.open(gif)as x,Image.open(dst)as y:
   assert y.size==x.size and x.convert('RGB').tobytes()==y.convert('RGB').tobytes()
 assert gethash(N/'w10/supp/6292_gr2.gif')=='f05a4a37c7fdb0e164cd7c23e0cac8701dff016f347477b37e994d42dffd471a'
 assert gethash(P('stoica.pdf'))=='f969bd9ea3b341f57d78faa9026d79b156f8eaa038959d2f550fba30c02ad042'
 with fitz.open('stoica.pdf')as doc:
  assert len(doc)==7
  pg=[' '.join(p.get_text().split())for p in doc]
  assert '10.1088/1742-6596/144/1/012103' in pg[2]
  assert 'centrifugal' in pg[2].lower() and '0.07093' in pg[2]
  assert '(Nd100-xGax)80Fe20' in pg[3] and 'Fig. 2' in pg[4]
  assert 'x = 5 (which corresponds to 4 at.% Ga' in pg[5] and 'x = 10 (which corresponds to 12 at.% Ga' in pg[5]
 records=[];proof=[]
 stoica_url=obj('stoica.pdf.meta.json')['source']+'#page=5'
 for x in [5,10,15]:
  ga=80*x//100
  assert 100*ga==80*x
  formula=f'Nd{80-ga}Ga{ga}Fe20'
  locator=f'PDF с. 3–5, печ. с. 2 §2, с. 3 §3b, с. 4 рис. 2b–d, x={x}. Печ. с. 5–6, рис. 3 и выводы.'
  note='(Nd100−xGax)80Fe20. Центробежное литьё в медную форму. Стержни длиной 50 мм. Пики на XRD Mo Kα при Ø3, 5 и 7 мм. Верхняя граница условна при монотонности по диаметру, авторского Dmax нет.'
  if x!=5:note+=' На печ. с. 5 у 7 мм указано x=10 → 12 ат.% Ga, что расходится с формулой. Взяты номиналы по рис. 2. При 3 мм пики у всех трёх.'
  records.append(['Fe-Ga-Nd',formula,'bound','<3',stoica_url,locator,note,'Stoica2009_centrifugal_Cu_rod_MoXRD','stoica_5.png',''])
  for j,(diameter,rate) in enumerate([(3,150),(5,100),(7,50)]):
   proof.append([formula,x,ga,diameter,rate,('2b','2c','2d')[j],'peaks','stoica_5.png'])
 output('stoica_xrd.csv','formula,x,Ga_at_pct,D_test_mm,cooling_estimate_author_K_s,figure,XRD,asset',proof,save)
 kongdoi='10.1016/S1359-6462(00)00652-7'
 assert obj('Kong_meta.json')['message']['DOI'].lower()==kongdoi.lower()
 kong='https://www.sciencedirect.com/science/article/abs/pii/S1359646200006527'
 records.append(['Al-Fe-Sm','Sm60Fe30Al10','bound','<1',kong,
  'Scripta Mater. 44 (2001) 829–834, Experimental procedures, рис. 1e, рис. 2a,b (cast rod, незалитый квадрат, правая шкала).',
  'Литьё при низком давлении в медную форму, стержень Ø1 × 30 мм. Видны пики XRD, по рис. 2b кристалличность около 60 %. При обычной монотонности только верхняя граница. Рис. 1a–d относятся к лентам. Полного текста нет.',
  'Kong2001_low_pressure_Cu_rod_XRD_DSC','Kong_gr1.gif','Figshare 7017254, строка 482, только Trg=0,626.'])
 keys=set()
 for r in records:
  syskey,formula,kind,u=r[:4]
  key=parse(formula)
  assert '-'.join(k for k,_ in key)==syskey and syskey not in banned
  assert key not in old and key not in keys and P(r[8]).is_file()
  assert kind=='bound'and u.startswith('<')
  keys.add(key)
 assert len(keys)==4 and len(keys | old.keys())==111
 output('reserve.csv',hdr,records,save)
 repeated=[]
 doi='10.1109/TMAG.2008.2001994'
 abstract=obj('kaszuwara_oa.json')['abstract_inverted_index']
 full=' '.join(w for i,w in sorted((i,w)for w,ix in abstract.items()for i in ix))
 assert all(q in full for q in ['Nd60Fe30Al(10-x)Gax','1 mm','copper die','x = 10 crystalline phases predominate'])
 assert obj('kaszuwara_meta.json')['message']['DOI'].lower()==doi.lower()
 oldrow=old[parse('Nd60Fe30Ga10')]
 assert oldrow['Только размер образца, мм']=='2' and 'US5725684' in oldrow['Ссылка']
 repeated.append(['Fe-Ga-Nd','Nd60Fe30Ga10','bound','<1',f'https://doi.org/{doi}',
   'IEEE Trans. Magn. 44 (2008) 4250–4253, Abstract, x = 10 в Nd60Fe30Al(10−x)Gax.',
   'Аннотация. Литой стержень Ø1 мм, медная форма, DSC и XRD указывают преимущественно кристаллическое состояние при x=10. Условная граница для данного протокола. Полного текста нет.',
   'Kaszuwara2008_Cu_die_1mm_abstract','kaszuwara_oa.json','Тот же состав, что у Inoue в w12. В патенте образец для измерений Ø2, без отдельного XRD.'])
 output('repeats.csv',hdr,repeated,save)
 ask=[
 ['Al–Fe–Sm','H. Z. Kong, Y. Li, J. Ding (2001). Magnetic hardening in amorphous alloy Sm60Fe30Al10. Scripta Materialia 44, 829–834.',kongdoi,'https://doi.org/10.1016/S1359-6462%2800%2900652-7',
  'Получены рис. 1–3 и фрагмент Experimental procedures. Для Sm60Fe30Al10 на 1e видны пики при 1 мм, на 2b открытый квадрат у 60 %. Нужны подписи, метод оценки кристалличности стержня и проверка других испытанных диаметров. Отличать от Sm70Fe20Al10 из № 88.'],
 ['Fe–Ga–Nd','W. Kaszuwara, B. Michalski, M. Leonowicz, J. Latuch (2008). Effect of Gallium Addition on the Magnetic Properties of Nd60Fe30Al(10−x)Gax Alloy. IEEE Transactions on Magnetics 44, 4250–4253.',doi,'https://doi.org/'+doi,
  'Аннотация сообщает преимущественно кристаллический стержень Nd60Fe30Ga10 при 1 мм. Нужны дифрактограмма для x=10, способ заполнения медной формы, другие диаметры, если есть. Тот же номинал имеется в US5725684A, рис. 18, для магнитных измерений при 2 мм без XRD.']]
 output('queue.csv','Система,Статья,DOI,Ссылка,Что проверить',ask,save)
 print('new=4 exact=0 upper=4 comparable=0 protocols=2 repeated=1 old_nominals=107 excluded=762+9+1')
if __name__=='__main__':check('--write'in sys.argv)
