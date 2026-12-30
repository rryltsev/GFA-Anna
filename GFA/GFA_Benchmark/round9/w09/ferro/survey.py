"""Local review index. Symbols in titles are hints only, never labels."""
from pathlib import Path as P
import re,csv,json,html
from collections import defaultdict,Counter
def load(file):
    return json.loads(P(file).read_text(encoding='utf-8-sig'))
def rows(file,sep=','):
    with P(file).open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def save(file,header,data):
    with P(file).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split(','))
        w.writerows(data)
def graph():
    prior=set()
    for name,column in [('w06/minor/index.csv','doi'),('w05/transition/forward.csv','doi'),('w08/ni/graph.csv','key')]:
        prior.update(r[column].strip().lower() for r in rows('../../'+name) if r[column])
    blocked=set(load('../../w03/transition/blocked.json'))
    SYM=set('Li Be B C N O F Na Mg Al Si P S Cl K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi'.split())
    def chem(t):
        t=re.sub(r'<[^>]*>','',html.unescape(str(t))).replace('\ue5f8','-')
        return sorted(set(re.findall(r'(?<![a-z])(?:[A-Z][a-z]?)(?![a-z])',t)).intersection(SYM))
    data=defaultdict(lambda:dict(doi='',url='',year='',title='',sources=set()))
    def add(file,id,doi,title,year):
        k=(doi or id or '').strip().lower()
        if not k:return
        v=data[k]
        v['sources'].add(file)
        if not v['title'] and title:v['title']=' '.join(title.split())
        if year:v['year']=year
        if doi:v['doi']=k
        v['url']='https://doi.org/'+k if doi else 'https://www.semanticscholar.org/paper/'+k
    for f in sorted(P('.').glob('*CR.json')):
        recc=load(f)['message']
        openalex=load(f.stem[:-2]+'OA.json')
        assert openalex['doi'].lower().endswith(recc['DOI'].lower())
        add(f.name,None,recc['DOI'],recc['title'][0],openalex.get('publication_year'))
        for b in recc.get('reference',[]):
            add(f.name,None,b.get('DOI'),b.get('article-title'),b.get('year'))
    for f in sorted([*P('.').glob('bulk_*.json'),*P('.').glob('*S2.json')]):
        if '.meta.' in f.name:continue
        j=load(f)
        for rec in j.get('data',j.get('citations',[])):
            add(f.name,rec.get('paperId'),(rec.get('externalIds') or {}).get('DOI'),rec.get('title'),rec.get('year'))
    records=[]
    for k,v in sorted(data.items()):
        sy=chem(v['title']);system='-'.join(sy)
        t=v['title']
        hit=bool(re.search(r'\bbulk\b|amorphous rods?|glass.{0,2}form|critical (?:cast|thick|diam)|rod.shap|conventional cast|glassy rods?|cast glass',t,re.I))
        records.append((v['doi'],v['url'],v['year'],t,system,len(sy),int(hit),int(system in blocked),int(k in prior),' '.join(sorted(v['sources']))))
    save('index.csv','doi,url,year,title,symbol_hint,count_hint,rod_or_GFA_keywords,masked_hint,indexed_doi,sources',records)
    print('Total',len(records),'previously in selected metadata files',sum(i[-2] for i in records),'unmasked 3 symbols, GFA/bulk keyword in title, new doi',sum(i[5]==3 and i[6] and not i[7] and not i[8] for i in records))
if __name__=='__main__':graph()
