"""Triage only. A lexical hit never becomes a measurement or a phase automatically."""
from round9.w14.scan.extract import cached,sha,rd,D,OLD,docs
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction
from itertools import combinations
from gfa_bench.ml import ELEMENTS
import sys,json,csv,re,unicodedata
P=Path
chem=r'(?:'+r'|'.join(sorted(ELEMENTS,key=lambda x:-len(x)))+')'
atom=re.compile(r'('+chem+r')\s*(\d+(?:[.,]\d+)?)')
label=re.compile(r'(?<![A-Za-z])('+chem+r')\s*[-/]\s*('+chem+r')\s*[-/]\s*('+chem+r')(?![a-zA-Z])')
mass=re.compile(r'(?<![a-zA-Z])(?:'+chem+r'\s*\d+(?:[.,]\d+)?\s*[-]?\s*){3,10}')
units=re.compile(r'(?i)(?:\d(?:[.,]\d+)?\s*mm\b|[\u03d5ØΦø]\s*\d|\(\s*mm\s*\))')
rods=re.compile(r'(?i)diamet|rod\b|rods\b|cylind|bulk\s+(?:glass|metall)|\bD\s*[-_]?\s*(?:max|[Cc]|cr)\b')
active=re.compile(r'(?i)critic|maximum|full[y]?\s+amorph|glassy|glass[- ]form|gfa|xrd\b|BMG')
def normalize(s):
    t=unicodedata.normalize('NFKC',s).translate(str.maketrans({c:'-'for c in '−–‐—‑—'}))
    return re.sub(r'\s+',' ',t)
def hits(s):
    r=[]
    for z in mass.finditer(s):
        m=z.group().strip().rstrip('-').strip();a=atom.findall(m)
        if len(a)!=3 or len(set(k for k,v in a))!=3:continue
        b={k:Fraction(v.replace(',','.'))for k,v in a}
        if min(b.values())<=0 or not(Fraction('99.4')<=sum(b.values())<=Fraction('100.6') or sum(b.values())==1):continue
        n='-'.join(sorted(b))
        key='|'.join('%s=%.8f'%(k,b[k]/sum(b.values()))for k in sorted(b))
        near=s[max(0,z.start()-160):z.end()+160]
        r.append((m,n,key,float(sum(b.values())),int(bool(units.search(near))),int(bool(rods.search(near)))))
    return r
def save(n,col,x,rec):
    p=D/(n+'.csv')
    if rec:
        with p.open('w',encoding='utf-8-sig',newline='')as f:
            w=csv.writer(f);w.writerow(col.split());w.writerows(x)
    assert [list(r.values())for r in rd(p)]==[list(map(str,v))for v in x],n
def main(record=False):
    assert sha(D/'ocr.jsonl.gz')=='c9af23f2254631f0beb790d61cb6c1d034b0834148a6faf656feac3f854053e9'
    paths=docs()
    for v in paths:assert sha(v['file'])==v['sha256']
    mask=set(P('round8/mining/excluded.txt').read_text().splitlines())
    fixed={z['system']for z in rd('round8/observations.csv')}
    def group(s):return 'masked'if s in mask else('confirmed'if s in fixed else('control'if s=='Ag-P-Pt'else'candidate'))
    prior={r['composition']for r in rd(OLD/'pdf_points.csv')}
    pages=[];o=[];matches=[];loc=[];seen=set();form=defaultdict(set);qual=defaultdict(set);exact=defaultdict(set);scale=defaultdict(set);files=defaultdict(list);xy=defaultdict(set)
    for v,row in zip(json.loads((D/'plan.json').read_bytes()),cached(),strict=True):
        f,i,full,out=row
        assert row[:3]==v and (f,i)not in seen;seen.add((f,i))
        assert [x[0]for x in out]==([1660,2450]if full else [2060])
        for w,h,text,error in out:
            assert not error and len(h)==64
            s=normalize(text);n=len(s)
            q=[len(r.findall(s))for r in [units,rods,active]]
            # Preserve OCR line boundaries as a second view. Joining consecutive
            # ternary formulae without punctuation would turn them into one long string.
            variants=normalize(text.replace('\n',' | '))
            perline=hits(variants)
            pp=list({(v[0],v[2]):v for v in [*hits(s),*perline]}.values())
            labs=sorted({'-'.join(sorted(v))for v in label.findall(s)if len(set(v))==3})
            pages.append([f,i,int(full),w,h,n,*q,len(pp),len(labs)])
            loc.extend([[f,i,w,z,group(z),*q]for z in labs])
            files[f].append([i,w,n,*q,len(pp),len(labs)])
            for m,system,key,y,a,b in pp:
                o.append([f,i,w,m,system,key,y,a,b,group(system),int(key in prior)])
                form[(f,system)].add(key);exact[system].add(key)
                scale[(f,i,system,key)].add(w)
                if a or b:qual[f,system].add(key)
                if 'CN101736209B.pdf'in f:xy[key].add(w)
    for (f,s),v in sorted(form.items()):
        matches.append([f,s,group(s),len(v),len(qual[f,s]),len(v-prior),len(exact[s]),len(exact[s]-prior)])
    docsum=[]
    for f,data in sorted(files.items()):
        docsum.append([f,len(set(v[0]for v in data)),len(data),sum(v[2]>120 for v in data),*[len(set(v[0]for v in data if v[i]))for i in range(3,8)]])
    control=[]
    for r in rd(D.parent/'patent/readings.csv'):
        (raw,s,k,t,*z),=hits(r['formula'])
        control.append([raw,r['Dmm'],int(1660 in xy[k]),int(2450 in xy[k]),int(bool(xy[k]))])
    save('renders','file page full longest_pixels raster_sha256 chars unit rod glass formula label',pages,record)
    save('formula','file page longest_pixels raw system key total near_mm near_rod status w13',o,record)
    save('summary','file system status compositions near new_keys all_docs all_new',matches,record)
    save('labels','file page longest_pixels system status unit rod glass',loc,record)
    save('files','file pages runs chars120 unit rod glass formula label',docsum,record)
    save('positive_control','formula Dmm at1660 at2450 union',control,record)
    print('Indexed',len(files),'documents',len(seen),'pages',len(pages),'renders, full scans',sum(v[2]for v in pages)//2)
    print('Signals',len(o),len(loc),'formula keys',sum(map(len,exact.values())),'control',sum(x[-1]for x in control),'/16')
    print('Candidates',len({x[1]for x in matches if x[2]=='candidate'}),'keys',sum(len(z)for k,z in exact.items()if group(k)=='candidate'),'near',sum(len(q)for(f,k),q in qual.items()if group(k)=='candidate'))
if __name__=='__main__':main('--record'in sys.argv)
