from pathlib import Path
from docx import Document
from docx.oxml.ns import qn
from lxml import etree as ET
import zipfile,csv,re,os,hashlib
d=Path(__file__).parent
import sys
docpath=Path(sys.argv[1]) if len(sys.argv)>1 else d.resolve().parents[1]/'gfa_r9/GFA_R9_report_2.3.4.docx'
doc=Document(docpath)
assert len(doc.tables)==12 and len(doc.inline_shapes)==5
assert len(doc.element.findall('.//'+qn('m:oMath')))==9
with zipfile.ZipFile(docpath) as f,zipfile.ZipFile(d/'template4.docx') as ref:
 assert f.testzip()==None
 for part in ref.namelist():
  if part not in ['word/header1.xml','_rels/.rels','word/document.xml','word/_rels/document.xml.rels','[Content_Types].xml']:
   assert f.read(part)==ref.read(part),part
 for part in f.namelist():
  if part.endswith(('.rels','.xml')):
   xml=f.read(part).decode()
   assert not any(x in xml for x in ('C:\\','Администратор','file:///','??','_x0000_')),part
 t=ET.fromstring(f.read('word/document.xml'))
 paras=[''.join(y.text or '' for y in x.iter(qn('w:t'))).replace('\u00a0',' ') for x in t.iter(qn('w:p'))]
 cit={int(z) for para in paras if not para.startswith('[') for g in re.findall(r'\[(\d{3}(?:, \d{3})*)\]',para) for z in g.split(', ')}
 print('refs',sorted(cit))
 assert set(range(409,445))<=cit
 assert sum(x.startswith('Рисунок 2.3.') for x in paras)==5
 assert sum(x.startswith('Таблица 2.3.') for x in paras)==12
 assert all(x.count('~')==0 and '_{' not in x for x in paras)
 urls=[z.target_ref for z in doc.part.rels.values() if z.is_external]
 assert len(urls)==41 and all(r.startswith('https://') for r in urls),urls
 print(len(urls),'external hyperlinks')
def txt(row):return [''.join(x.itertext()) if False else ''.join(v.text or '' for v in x.iter(qn('w:t'))).replace('\xa0',' ')for x in row._tr.tc_lst]
def rd(n):
 with (d.resolve().parents[1]/'gfa_r9'/n).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
z={(r['variant'],r['model_id']):r for r in rd('all_rounds/summary.csv')}
seen=set()
def metric(key,vals):
 r=z[key]
 for x,k in zip(vals,('mae','C','hit2','best2')):
  if r[k]=='':assert x=='–';continue
  v=float(r[k])*(100 if k in ('C','hit2') else 1)
  assert abs(float(x.replace(',','.'))-v)<(.00500001 if k in ('C','hit2') else .00050001),(x,k,v)
 seen.add(key)
for row in doc.tables[10].rows[2:]:
 a=txt(row);k=a[0].split()[0];metric(('strict',k),a[1:5])
 if a[5:]!=['–']*4:metric(('blocked',k),a[5:])
for row in doc.tables[11].rows[1:]:
 a=txt(row);k=a[0].split()[0]
 mod='phase_adaptation' if k=='KIM' else 'diagnostic_blocked' if '(II)' in a[0] else 'diagnostic'
 metric((mod,k),a[3:])
assert seen==set(z)
print('All',len(seen),'variants reconciled')
print(len(paras),'paragraphs including table cells')
for r in doc.tables[5].rows[1:]:
 a=txt(r);k={'B':'B_delta_Hmix','−P':'negP','HE':'HE','δ':'delta','γ1':'gamma1','Медиана':'Median','Случайный выбор':'Random','Ward':'D05_Ward'}.get(a[0],a[0])
 metric(('strict',k),a[1:5])
 assert abs(float(a[-1].replace(',','.'))-float(z['strict',k]['regret2']))<.000501
print('Main table checked')
print(hashlib.sha256(docpath.read_bytes()).hexdigest())
