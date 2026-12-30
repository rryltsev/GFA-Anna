import csv,json,re
from pathlib import Path as P
old={row['doi'][16:].lower() for row in csv.DictReader(P('../../round8/mining/expanded.csv').open(encoding='utf-8-sig'))}
old.update(P('../../literature_request/Все_DOI_08.txt').read_text(encoding='utf-8-sig').lower().splitlines())
blocked=set(json.loads(P('blocked.json').read_text()))
el='As Al Ag Au B Be Bi C Ca Cd Co Cr Cu Dy Er Fe Ga Gd Ge Hf Ho In La Lu Li Mg Mn Mo Nb Nd Ni O P Pb Pd Pr Pt Re Rh Ru S Sb Sc Se Si Sm Sn Sr Ta Te Ti V W Y Yb Zn Zr'.split()
terms={v:k for k,v in zip('Al B C Co Cr Cu Fe Hf Mn Mo Ni Nb Se S Ti Ta W V Zn Zr'.split(),'aluminium boron carbon cobalt chromium copper iron hafnium manganese molybdenum nickel niobium selenium sulfur titanium tantalum tungsten vanadium zinc zirconium'.split())}
terms.update(aluminum='Al')
def parse(t):
 t=re.sub(r'<[^>]+>','',t)
 t=re.sub(r'\b('+'|'.join(terms)+r')\b',lambda m:terms[m[0].lower()],t,flags=re.I)
 eq=re.findall(r'(?<![a-z])(?:(?:'+'|'.join(sorted(el,key=len,reverse=True))+r')(?=[^a-z]|$))+',t)
 return sorted(set(e for m in eq for e in re.findall(r'[A-Z][a-z]?',m)))
out={}
for f in list(P('.').glob('cr*.json'))+list(P('.').glob('ct*.json')):
 if 'meta' in str(f):continue
 for r in json.loads(f.read_text(encoding='utf-8'))['message']['items']:
  doi=r['DOI'].lower();t=re.sub('<[^>]*>','',' '.join(r.get('title',[])))
  if doi in old: continue
  if not re.search('glass|amorphous',t,re.I):continue
  if re.search('molecular dynamics|simulation|force field|cladding|hydrogen storage|coating|melt spinning|sputter|film|coating|oxidation|polymer|nanocryst|milling|supercapac|embrittlement|bonding|kinetics of',t,re.I):continue
  elems=parse(t);sys='-'.join(elems)
  out[doi]=(sys,t,str(len(elems)==3 and sys not in blocked))
with open('filtered.tsv','w',encoding='utf8',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['doi','elements','title','possible'])
 for doi,(sys,t,test) in out.items():
  w.writerow([doi,sys,t,test])
  if test=='True' or len(sys.split('-'))==2 and re.search('minor|addition|ternary|microalloy|adding',t,re.I):print(sys,doi,t[:115])
