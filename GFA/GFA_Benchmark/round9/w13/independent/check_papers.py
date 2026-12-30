"""Extra post-lock correspondences. Run with -B. No writes."""
from papers import *
def check():
 first=next(r for r in rows(base/'round9/Резерв_01.csv',';')if r['Состав, ат.%']=='Nd60Co30Al10')
 assert first['Только размер образца, мм']=='2'
 new=rows('reserve.csv'); assert len(new)==4
 kumar=rows('Kumar_repeat.csv')
 assert len(kumar)==1
 k=kumar[0]
 assert k['formula']==first['Состав, ат.%']and k['kind']=='bound'and k['Dmm']=='>=3'
 assert '10.1016/S1359-6454(02)00394-4' in k['locator']
 assert k['formula']not in {v['formula']for v in new}
 with Image.open(k['asset'])as first,Image.open('Kumar_gr1.png')as second:
  assert first.convert('RGB').tobytes()==second.convert('RGB').tobytes()
 for pdf in ['wang.pdf','zhang04.pdf']:
  with fitz.open(pdf)as doc:
   assert 'partially crystalline' in ' '.join(doc[0].get_text().split())
   assert 'Kumar' in doc[-1].get_text() and '229' in doc[-1].get_text()
 for name in ['notes.md','README.md']:
  for link in re.findall(r'\]\(([^ )]+)\)',text(name)):
   if link.startswith('https://'):continue
   assert P(link.split('#')[0]).is_file(),link
 assert len(obj('search.json'))==58 and sum(len(z['queries'])for z in obj('search.json'))==175
 print('Kumar repeat, Xia references, local links and search ledger checked.')
if __name__=='__main__':check()
