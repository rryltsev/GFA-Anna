"""Поиск по текстовому слою без сетевых запросов. Изображения проверяются отдельно."""
import pymupdf as pdf,json,csv,hashlib,re,collections
from pathlib import Path as P
U=P('papers-new-2'); O=P('round10')
def rows(p):return list(csv.DictReader(P(p).open(encoding='utf-8-sig'),delimiter=';'))
def dump(name,data):
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  out=csv.DictWriter(f,delimiter=';',fieldnames=list(data[0]));out.writeheader();out.writerows(data)
def pack(p):
 h=hashlib.sha256(p.read_bytes()).hexdigest();doc=pdf.open(p)
 n=int(p.stem); path=O/'index'/str(n);path.mkdir(parents=True,exist_ok=True)
 blocks=[];md=[];line=[];sizes=[];sets=set()
 for i,page in enumerate(doc,1):
  text=page.get_text('text');line.append(text);sizes.append(len(text.strip()))
  md.append('## PDF '+str(i)+'\n\n'+text)
  for j,(x0,y0,x1,y1,ss,*_) in enumerate(page.get_text('blocks'),1):
   block={'id':f'p{i:03d}-b{j:03d}','page':i,'order':j,'type':'text_layer','bbox_pt':[round(a,2) for a in [x0,y0,x1,y1]],'content':ss}
   assert block['id'] not in sets; sets.add(block['id']);blocks.append(json.dumps(block,ensure_ascii=False))
 (path/'source.md').write_text('\n\n'.join(md),'utf-8')
 (path/'blocks.jsonl').write_text('\n'.join(blocks),'utf-8')
 dq=q[n]['DOI'].lower()
 a=re.sub(r'\s+','',' '.join(line[:2]).lower())
 mt=re.sub(r'\s+','',str(doc.metadata).lower())
 direct='текст' if dq in a else 'метаданные' if dq in mt else 'проверка'
 info=dict(file=str(p),id=n,sha256=h,pages=len(doc),characters=sizes,title=doc.metadata.get('title'),doi_check=direct,expected=dq,low_text=[i+1 for i,m in enumerate(sizes) if m<180])
 (path/'index.json').write_text(json.dumps(info,ensure_ascii=False,indent=1),'utf-8')
 return dict(id=n,file=p.name,pages=len(doc),bytes=p.stat().st_size,sha256=h,DOI=q[n]['DOI'],match=direct,low_text=','.join(map(str,info['low_text'])),first=' '.join(line[0].split())[:170])
q={int(t['№']):t for t in rows('literature_request/Очередь_09.csv')}
if __name__=='__main__':
 files=sorted(U.glob('*.pdf'),key=lambda p:int(p.stem));results=[pack(p) for p in files]
 dump('catalog.csv',results)
 print('docs',len(results),'unique',len(set(t['sha256'] for t in results)),'pages',sum(t['pages']for t in results),collections.Counter(t['match']for t in results))
 for t in results:
  if t['match']=='проверка' or t['low_text']:print(t['id'],t['pages'],t['low_text'],t['first'][:65])
