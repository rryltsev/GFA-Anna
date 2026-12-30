"""Проверка без изменения файлов. Запуск из GFA_Benchmark."""
from indexer import q,O,P,rows
import json,hashlib,zipfile,collections,xml.etree.ElementTree as ET
from urllib.parse import unquote
f=lambda x:float(x.replace(',','.'))
def tbl(file):return rows(O/(file+'.csv'))
def main():
 r=tbl('Реестр');n={int(t['№'])for t in r};meta=json.loads((O/'manifest.json').read_text('utf8'))
 assert len(n)==84 and set(q)-n=={27,83} and sum(int(i['Страниц'])for i in r)==810
 assert {int(t['№'])for t in rows('literature_request/Очередь_10.csv')}=={27,83}
 assert meta['visual_pages']==sum(len(j['checked_visually'])for j in meta['files'])==217
 assert len(set(j['sha256'] for j in meta['files']))==len(meta['files'])==84
 for j in meta['files']:
  assert j['sha256']==hashlib.sha256((O/j['source']).read_bytes()).hexdigest()
 assert len([t for t in r if t['Ветка']=='Dmax'])==39
 assert len(tbl('Dmax_аудит'))==277 and {int(t['№'])for t in tbl('Dmax_аудит')}=={int(t['№'])for t in r if t['Ветка']=='Dmax'}
 assert len(tbl('Резерв'))==12 and max(int(i['Составов в этой работе'])for i in tbl('Резерв'))==3
 a=tbl('Анализы_фаз');key=lambda t:(t['№ PDF'],t['T'],t['Сплав'])
 assert len(a)==754 and len(set(map(key,a)))==344 and len({key(t)for t in a if 'расстояние' in t['Замечания']})==67
 assert {t['Сплав']for t in a if 'жидкость' in t['Замечания']}=={'B1','B2','B4','B5','B6','B7'}
 assert len(tbl('phase/coordinates'))==149
 assert len(tbl('Сценарии_H15'))==112
 for j in tbl('Центры_H15'):
  for z in ('1','2','3'):assert abs(f(j['p'+z])-.15*f(j['b'+z])-.85*f(j['z'+z]))<1e-8
 for j in tbl('Сценарии_H15'):
  assert abs((int(j['wins'])+f(j['ties'])/2)/int(j['pairs'])-f(j['C15']))<1e-9
  if j['method']=='H' and j['grid'] in ('0','501') and j['scenario']!='core':
   s=[k for k in tbl('Смена_порядка') if k['system']==j['system'] and k['scenario']==j['scenario']]
   assert len(s)==int(j['changed_orders'])
   p=next(t for t in tbl('Сценарии_H15')if t['system']==j['system']and t['method']=='H'and t['scope']==j['scope']and t['scenario']=='core')
   assert abs(sum(f(k['delta'])for k in s)-(f(j['C15'])-f(p['C15']))*int(j['pairs']))<1e-6
 for j in tbl('Метрики'):
  if j['system']=='среднее 9':assert int(j['n'])==120 and int(j['pairs'])==(641 if j['variant']=='основной'else 639)
 assert len(tbl('Устойчивость'))==69 and len(tbl('Смена_порядка'))==152
 for file in [O/'Анализ_84_статей.docx',P('literature_request/Статьи_для_скачивания_10.docx'),O/'Анализ_статей.xlsx']:
  with zipfile.ZipFile(file)as z:
   assert z.testzip() is None
   count=0
   for x in z.namelist():
    if x.endswith(('.xml','.rels')):
     root=ET.fromstring(z.read(x))
     if x.endswith('.rels'):
      for t in root:
       if t.get('TargetMode')=='External' and not t.get('Target').startswith('http'):
        assert (file.parent/unquote(t.get('Target'))).is_file(),(file,t.get('Target'))
        count+=1
   if file.suffix=='.xlsx':assert len(ET.fromstring(z.read('xl/workbook.xml')).find('{*}sheets'))==12
   print(file.name,'OK',count,'local relationships',hashlib.sha256(file.read_bytes()).hexdigest()[:12])
 print('Checks passed. 84 PDFs, 810 pages, 217 visual checks by page, 12 reserve points, 754 assays, 112 scenarios including grids.')
if __name__=='__main__':main()
