"""Extract simple one-sublattice liquid RK parameters from the specified SGTE files.
Use: python -B extract.py /path/to/sgte-binary [--verify]
No TDB code is executed. Reject unsupported models and syntax.
"""
import argparse,csv,hashlib,re
from pathlib import Path
from collections import defaultdict

BASE=Path(__file__).resolve().parent
def read(path):
    with (BASE/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def save(name,rows):
    with (BASE/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def year(name):
    y=int(re.search(r'-(\d\d)',name)[1])
    return y+(1900 if y>50 else 2000)

def coeffs(expression):
    # The selected assessments use 1, T, T ln T, T^2. Missing orders are zero.
    parts=re.findall(r'([+-]?(?:\d+\.?\d*|\.\d+))(\*T\*LN\(T\)|\*T\*\*2|\*T)?',expression)
    assert parts and ''.join(q+s for q,s in parts)==expression,expression
    d={'':0.,'*T':0.,'*T*LN(T)':0.,'*T**2':0.}
    for token,suffix in parts:d[suffix]+=float(token)
    return dict(zip('abcd',d.values()),e=0.)

def parse(p,pair):
    raw=p.read_bytes()
    text=raw.decode('latin1')
    A,B=pair.upper().split('-')
    head=' '.join(' '.join(x[1:].strip() for x in text.strip().splitlines()[:8] if x.startswith('$')).split('Dataset created')[0].split())
    assert head and 'PHASE LIQUID:L % 1 1 !' in text
    site=re.search(r'CONST LIQUID:L\s*:\s*(.*?)\s*:\s*!',text)[1].split()
    status='usable'
    if site!=[A,B]:status='associated_species'
    elif 'THETA(LIQUID,' in text:status='third_generation'
    elif 'EXP(' in text:status='exponential_not_used'
    src=dict(pair=pair,model=p.stem,year=year(p.name),selection=status,
             url='https://orchid-project.org/data/databases/sgte-binary/'+p.name,
             sha256=hashlib.sha256(raw).hexdigest(),constituents=' '.join(site),
             reference=head)
    if status!='usable':return src,[]
    assert re.search(r'TEMP-LIM\s+298\.15\s+6000\.00',text)
    code='\n'.join(x.split('$')[0] for x in text.splitlines())
    entries=list(re.finditer(r'PAR\s+(\w+)\(LIQUID,([^)]*)\)([^!]*)!',code))
    assert len(entries)==len(re.findall(r'\(LIQUID,',code)) and len(entries)>2
    terms=[]
    for m in entries:
        kind,args,rest=m.groups()
        if kind=='G':
            assert args in (A,B)
            continue
        assert kind=='L' and args.startswith(A+','+B+';')
        k=int(args.partition(';')[2])
        clean=re.sub(r'\s+','',rest)
        match=re.fullmatch(r',,([^;]+);,,N(.*)',clean)
        assert match,(p,clean)
        terms.append(dict(pair=pair,model=p.stem,k=k,**coeffs(match[1]),
                          locator=code[:m.start()].count('\n')+1,reference_code=match[2]))
    assert len(terms)==len(set(r['k'] for r in terms)) and min(r['k'] for r in terms)==0
    return src,terms

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path)
    ap.add_argument('--verify',action='store_true')
    args=ap.parse_args()
    pairs={r['pair'].replace('-',''):r['pair'] for r in read('../BinaryComparison/results/archive157.csv') if not r['CALPHAD']}
    files=[args.folder/(r['model']+'.tdb') for r in read('sources.csv')] if args.verify else list(args.folder.glob('*.tdb'))
    sources=[];coefs=[];seen=set()
    for p in sorted(files,key=lambda p:(p.name.split('-')[0],-year(p.name),p.name)):
        pair=pairs[p.name.split('-')[0]]
        s,c=parse(p,pair)
        if c:
            s['selection']='alternate' if pair in seen else 'primary'
            seen.add(pair)
        sources.append(s)
        coefs.extend(c)
    assert len(files)==68 and set(pairs.values())-seen=={'Na-Tl'}
    for name,rows in [('sources.csv',sources),('coefficients.csv',coefs)]:
        if args.verify:
            assert [{k:str(v) for k,v in r.items()} for r in rows]==read(name),name
        else:save(name,rows)
    print(len(sources),'sources,',len(seen),'pairs,',len(coefs),'terms.')
if __name__=='__main__':main()
