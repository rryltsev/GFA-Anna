"""Audit of targeted abstract index. Occurrences including false positives are only discovery leads."""
from round9.w11.plan import *
from round8.strict import data,historic
import re,json,unicodedata,itertools
from collections import defaultdict
def text(s):
    return re.sub(r'\s+',' ',unicodedata.normalize('NFKC',s or '').translate(str.maketrans({c:'-'for c in '−–‐—‑'}))).strip()
e='Li Be B C N O F Na Mg Al Si P S K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th U'.split()
parts=r'(?:'+'|'.join(sorted(e,key=len,reverse=True))+r')'
rechain=re.compile(r'(?<![a-zA-Z])(?:'+parts+r'(?:(?:\s?[-+._{}()\[\]/*=,0-9xyzαβδ]){0,13}\s?)){2,}'+parts+r'(?![a-z])')
def match(s):
    for m in rechain.finditer(s):
        f=m.group(0)
        seq=re.findall('[A-Z][a-z]?',re.sub('[xyz]','',f))
        # preserve element names including Dy and Yb
        seq=re.findall(parts,f)
        if len(set(seq))==3 and f not in ('BMG','BMGs'):yield '-'.join(sorted(set(seq))),f
def main():
    ban=set((R/'mining/excluded.txt').read_text().splitlines())
    h,oldsource,oldpoint,sup=historic()
    strict=set(data()[0].system)
    earlier=set()
    for p in [U/'rods/index.csv',U/'supp/literature.csv',w/'w09/method/papers.csv']:
        t=pd.read_csv(p,dtype=str,keep_default_na=False)
        for c in t:
            if c.lower()=='doi':earlier.update(a.lower()for a in t[c]if a)
    recs=defaultdict(list)
    count=0
    for p in sorted(d.glob('se*.json')):
        info=js(p);assert not info.get('token')
        for i,r in enumerate(info['data']):
            doi=(r.get('externalIds')or{}).get('DOI','').lower()
            count+=1
            recs[doi or r['paperId']].append((p.stem+'#'+str(i),doi,r))
    rows=[];hit=[]
    for uid,g in sorted(recs.items()):
        _,doi,r=max(g,key=lambda t:len(t[-1]['abstract'] or ''))
        refs='|'.join(p for p,_,_ in g)
        title=text(r['title']);ab=text(r['abstract']);s=title+' '+ab
        mentions=set();new=set()
        for typ,txt in [('title',title),('abstract',ab)]:
            for system,a in sorted(set(match(txt))):
                mentions.add(system)
                state='excluded'if system in ban else 'strict'if system in strict else 'lead'
                if state=='lead':
                    assert system not in h and not any(set(system.split('-'))<=a for a in sup)
                    new.add(system)
                hit.append([uid,typ,system,a,state])
        geom=bool(re.search(r'\b(?:diame|cylind|rods?\b|d\s*(?:max|c|cri)\b|critical (?:casting |sample |rod )?(?:size|dimension))',s,re.I))
        mm=bool(re.search(r'\d\s*(?:milli[m]|mm\b)',s,re.I))
        alt=bool(re.search(r'\b(?:ternary|three[ -]component|ternar|microalloy|composition dependence|critical diameter|addition of|upon addition|binary eutectic)',s,re.I))
        rows.append([uid,refs,doi,str(r['year']or ''),title,int(bool(ab)),int(doi in earlier),int(doi in oldsource),int(geom),int(mm),int(alt),'|'.join(sorted(mentions)),'|'.join(sorted(new)),(r['openAccessPdf']or{}).get('url')or ''])
    t=tab('abstracts','uid refs doi year title abstract prior_index early_doi geometry mm relevant mentions novel open_pdf',rows)
    b=tab('mentions','uid field system occurrence state',hit)
    print('indexed',count,len(t),sum(t.abstract),sum(t.prior_index),'geometry',sum(t.geometry),'length',sum(t.mm))
    print('mentions',len(b),'leads',len(t[t.novel!='']),b[b.state=='lead'].system.nunique())
if __name__=='__main__':main()
