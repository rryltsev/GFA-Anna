"""Check local files and selected article anchors. No calculations on alloys."""
from pathlib import Path
import csv,json,hashlib,re,sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[2]/'local_lib'))
import pymupdf
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
sources={}
for l in (D/'download.jsonl').read_text('utf8').splitlines():
 r=json.loads(l)
 if r['status']=='ok':
  assert sha(D/r['name'])==r['sha256']
  sources[r['name']]=r
for name in re.findall(r'\]\((?!https?://)([^)]*)\)',(D/'notes.md').read_text('utf8')):
 assert (D/name).is_file(),name
p=(D/'Er400.html').read_text('utf8')
assert 'Al<sub>16.64</sub>Ni<sub>16.55</sub>Er<sub>66.81</sub>'in p or 'Al16.64Ni16.55Er66.81' in re.sub('<[^>]+>','',p)
with (D/'selected_400.csv').open(encoding='utf-8-sig',newline='') as f:sel=list(csv.DictReader(f))
assert [v['alloy']for v in sel if v['phase']=='tau8']==['18','40','41','45']
assert [v['alloy']for v in sel if v['phase']=='tau11']==['16','42']
assert all(not v['measured_'+el]for v in sel if v['phase']=='(Ni)' for el in ['Al','Ni','Er'])
ex=[]
for doc,where in [('REE13.pdf',{41:'Tb and Dy shared diagram with Rykhal et al. 1980 as source',42:'Figure 51 partial, 1070 K',48:'Figure 62 partial, 1070 K',54:'Reference to Rykhal et al., 1980, p. 77',55:'Reference to Zarechnyuk et al., p. 81'}),('ErMDPI.pdf',{4:'Limit to 0–67 at.% Er at 600 °C, and Fig. 4 at 800 °C',5:'Reproduced Zhao map at 600 °C',6:'Table 1 reported formulas',19:'Calculated section, Al-rich corner',20:'Calculated section, Al-rich corner'})]:
 with pymupdf.open(D/doc) as z:
  for n,t in where.items():
   asset=f'{Path(doc).stem}{n}.jpg'
   assert (D/asset).exists()
   ex.append(dict(document=doc,page=n,asset=asset,type='mixed',order=1,content=t))
  if doc=='ErMDPI.pdf':
   assert '0 to 67 at.' in z[3].get_text()
   assert 'AlNiEr4' in z[5].get_text().replace(' ','')
  else:
   assert 'Rykhal' in z[40].get_text()
   assert 'partial' in z[47].get_text()
for fig,txt in [('Er400_9.jpg','Partial section, 400 °C'),('Er400_T2.jpg','Selected entries in selected_400.csv'),('Er400_5.jpg','Figure 5, sample 16'),('Er400_6.jpg','Figure 6, sample 23'),('Er600F14HR.jpg','Zhao 600 °C partial section, tau11 near AlNiEr4'),('Er600F15HR.jpg','Zhao 700 °C partial section, tau11 and tau12 labels reversed in diagram')]:
 ex.append(dict(document=fig,page=None,asset=fig,type='figure',order=1,content=txt))
if '--freeze' in sys.argv:
 (D/'blocks.jsonl').write_text(''.join(json.dumps(v,ensure_ascii=False)+'\n'for v in ex),encoding='utf8')
 (D/'document.md').write_text('# Targeted visual checks\n\n'+'\n\n'.join(f"[{v['asset']}]({v['asset']}) {v['content']}"for v in ex),encoding='utf8')
 (D/'extraction.json').write_text(json.dumps(dict(method='builtin_vlm',reason='Local processing only',scope='Selected pages and figures in blocks.jsonl',gaps='Original articles of 1980 and 1982 unavailable, 2021 Calphad publisher figures only',blocks=len(ex)),ensure_ascii=False,indent=2)+'\n',encoding='utf8')
files={v.name:sha(v)for v in sorted(D.iterdir())if v.is_file()and v.name!='locked.json'}
if '--freeze'in sys.argv and not (D/'locked.json').is_file():(D/'locked.json').write_text(json.dumps(files,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
assert files==json.loads((D/'locked.json').read_text('utf8'))
assert ex==[json.loads(s) for s in (D/'blocks.jsonl').read_text('utf8').splitlines()]
print(len(files),'stable files,',len(sources),'verified downloads,',len(sel),'selected rows, 0 complete experimental sections verified')
