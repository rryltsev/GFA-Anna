"""Search only in public bibliographic metadata, not in outcomes or model scores."""
from pathlib import Path
import json,re,html,csv,unicodedata
R=Path('round6/early')
m=json.loads(Path('round5/design.json').read_text())
exc=set(m['excluded']+m['kept']+['Al-Fe-Nd','Cu-Ga-La','B-Fe-Y'])
els=set('Li Be B C N O F Na Mg Al Si P S K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th U'.split())
def norm(t):return unicodedata.normalize('NFKC',html.unescape(re.sub(r'</?[^>]+>','',t))).replace('–','-').replace('−','-').replace('‐','-').replace('‒','-').replace('‑','-').replace('—','-')
def get(f):
 o=json.loads(f.read_text(encoding='utf-8-sig'))
 if 'results' in o:
    for g in o['results']:yield norm(g['title'] or ''),str(g.get('doi','')).replace('https://doi.org/','')
 else:
    for g in o['message']['items']:yield norm(g.get('title',[''])[0]),g.get('DOI','')
def chemistry(t):
    t=re.sub('BMGs?|GFA|MGs?|HRTEM|XRD|B2 phase|MD|SPS|RE|TM|HEA|DSC|PDF|Tg','',t)
    atoms=sorted(set(w for w in re.findall(r'(?<![a-z])[A-Z][a-z]?(?=$|[^a-z]|x|y)',t) if w in els))
    return '-'.join(atoms)
def run():
 rows={}
 for f in sorted(list(R.glob('oa*.json'))+list(R.glob('cr*.json'))):
    for t,doi in get(f):
        s=chemistry(t)
        k=(doi or t).lower()
        if k not in rows:rows[k]=[s,t,doi,f.name]
 with open(R/'metadata.tsv','w',encoding='utf8',newline='') as fp:
    w=csv.writer(fp,delimiter='\t');w.writerow(['system','title','doi','file']);w.writerows(rows.values())
 sc={k:v for k,v in rows.items() if v[0] not in exc and v[0].count('-')==2 and not re.search('oxide|tellur|sulfide|chalcogenide|chalco|silicate|viscosity of|phase change|Se-Te|quantum|polym|perovskite|bismuth',v[1],re.I)}
 print(len(rows),'not assigned',sum(not s for s,t,k,n in rows.values()),'new candidates',len(sc))
 print(' '.join(sorted(set(v[0] for v in sc.values()))))
if __name__=='__main__':run()

