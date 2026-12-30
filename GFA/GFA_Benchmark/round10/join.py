from indexer import O,U,q,rows,dump
import hashlib,collections,json
from pathlib import Path as P
cat=rows(O/'catalog.csv')
a=sum([rows(O/(s+'.csv')) for s in ['central','rare/papers','bulk/papers','phase/papers']],[])
g={int(r['id']):r for r in a}
assert len(g)==len(a)==len(cat)==len(set(t['sha256'] for t in cat))==84
assert set(q)-set(g)=={27,83}
dump('../literature_request/Очередь_10.csv',[dict(q[i],Добавлена='нет')for i in (27,83)])
R=[]; meta=[];count=0
for t in cat:
 i=int(t['id']);r=g[i];h=q[i];v=sorted(set(map(int,r['visual'].split(','))))
 n=int(t['pages']);assert 0<min(v)<=max(v)<=n
 count+=len(v)
 R.append(dict(zip('№;Приоритет;Ветка;Система;Результат;Решение;Локатор;Страниц;Сверено визуально;DOI;Статья;PDF'.split(';'),[i,h['Приоритет'],h['Ветка'],h['Система'],r['finding'],r['decision'],r['pages'],n,', '.join(map(str,v)),t['DOI'],h['Статья'],'../papers-new-2/'+t['file']])))
 assert hashlib.sha256((U/t['file']).read_bytes()).hexdigest()==t['sha256']
 p=O/'index'/str(i);info=json.loads((p/'index.json').read_text('utf8'))
 blocks=[json.loads(k)for k in (p/'blocks.jsonl').read_text('utf8').splitlines()]
 assert len(blocks)==len(set(k['id']for k in blocks)) and len(info['characters'])==n
 assert (p/'source.md').read_text('utf8').count('## PDF ')==n
 meta.append(dict(id=i,source='../papers-new-2/'+t['file'],doi=t['DOI'],pages=n,sha256=t['sha256'],index=f'index/{i}/',checked_visually=v,low_text=info['low_text'],blocks=len(blocks)))
dump('Реестр.csv',R)
print('visual',count)
(O/'manifest.json').write_text(json.dumps(dict(method='builtin_vlm',reason='Local-only analysis. Selective visual verification of figures, tables and text. No external PDF transfer.',scope='Embedded text layer and coordinates for search only. No full visual transcription.',visual_pages=count,files=meta),ensure_ascii=False,indent=2),'utf8')
mask=set(P('round8/mining/excluded.txt').read_text('utf-8-sig').splitlines())
old={r['Система']for r in rows('round9/Системы.csv')}
D=[]
def add(i,s,f,k,d,b,z,u,m,l,c,spec=None):
 i=int(i);st='маска' if s in mask else 'ранее учтена' if s in old else 'вне маски'
 D.append(dict(zip('№;Система;Состав;Вид;Dmax, мм;Граница, мм;Размер образца, мм;Другое;Метод;Допуск;Локатор;Комментарий;DOI'.split(';'),[i,s,f,k,d,b,z,u,m,spec or (st+' • '+('число' if d else 'не Dmax')),l,c,q[i]['DOI']])))
for t in rows(O/'bulk/observations.csv'):
 add(t['id'],t['system'],t['formula'] or t['label'],t['kind'],t['Dmax_mm'],t['bound_mm'],t['rod_test_mm'],t['other_dimension'],t['method'],t['locator'],t['comment'])
for t in rows(O/'rare/compositions.csv'):
 b=' '.join(sym+t[key]for sym,key in [('≥','ge_mm'),('<','lt_mm'),('≈','approx_mm')] if t[key])
 add(t['id'],t['system'],t['formula'],t['kind'],t['Dmax_mm'],b,t['sample_mm'],'',t['protocol'],t['locator'],t['comment'])
for t in rows(O/'rare/other.csv'):
 add(t['id'],t['system'],t['formula'],t['kind'],'','','',t['value'],'',t['locator'],t['reason'],'справочно')
for t in rows(O/'Ce_сверка.csv'):
 add(108,'Ce-Cu-Ga',t['formula'],'exact',t['Dc_mm'],t['bracket_mm'],'','','Литьё, ДСК 10 K/мин',t['pdf'],'Первичная таблица. ДСК не определяет диаметр.','основная • подтверждено')
 if t['Dc_97_mm']:
  add(97,'Ce-Cu-Ga',t['formula'],'secondary','','','',t['Dc_97_mm']+' мм','ДСК 20 K/мин',t['source2'],'Расхождение с №108' if t['dDc']!='0' else 'Совпадает с №108','повтор')
for x in (1,2):
 add(108,'Ce-Cu-Ga',f'Ce70Ga{x}Cu{30-x}','fail','','<2','2','','Литьё, рентгенография','PDF 2, §3, первый абзац','По тексту стержень 2 мм не дал стекла. Граница условна при монотонности.','контроль • не Dmax')
for t in rows(O/'Ce_партии.csv'):
 ex=t['type']=='число'
 add(82,'Ce-Cu-Ga',t['nominal'],'batch',t['Dc_mm'] if ex else '','' if ex else '≥'+t['Dc_mm'],t['fail_mm'],'Первая неудача указана в графе размера','Партия '+t['sample'],t['ref'],'Один номинал, разная чистота Ce.','контроль партий')
D.sort(key=lambda r:r['№'])
print(len(D),set(i for i in g if q[i]['Ветка']=='Dmax')-{r['№']for r in D})
print(collections.Counter((t['Допуск'],t['Система'])for t in D if t['Dmax, мм']))
dump('Dmax_аудит.csv',D)
