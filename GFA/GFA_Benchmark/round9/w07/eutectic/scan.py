"""Offline discovery by normalized formula, including grouped components and table headers."""
from round9.w07.eutectic.index import *
from gfa_bench.data import ELEMENTS
from itertools import combinations
import math
EL=set(ELEMENTS)|set('Te Cd Sb As In Se Ir Pb Bi Li Na K Cs Hg Sc Rh Re Tm Er Yb Lu Th U Sm Ho Dy'.split())
block=set(P('round8/mining/excluded.txt').read_text().splitlines())
A=r'[A-Z][a-z]?'
N=r'(?:[0-9]{1,3}(?:\.[0-9]+)?|\.[0-9]+)'
unit=rf'{A}\s*{N}';sub=rf'\(\s*(?:{unit}\s*){{2,6}}\)\s*{N}'
tag=rf'(?:(?:{sub})|(?:{unit}))'
pattern=re.compile(rf'(?<![a-zA-Z]){tag}(?:[\s\-]*{tag}){{1,9}}(?![0-9a-z\.][0-9])')
group=re.compile(rf'\(\s*((?:{unit}\s*){{2,6}})\)\s*({N})')
atom=re.compile(rf'({A})\s*({N})')
def build(pairs):
    if any(a not in EL for a,b in pairs):return
    d0=defaultdict(float)
    for a,c in pairs:d0[a]+=float(c)
    return {k:v for k,v in d0.items()if v>0}
def normalized(d):
    if not d:return
    total=sum(d.values())
    if abs(total-100)>.15 and abs(total-1)>.0015:return
    return {k:100*x/total for k,x in d.items()}
def formulas(t):
    for match in pattern.finditer(t):
        txt=match[0];pairs=[];ok=True
        for gr,frac in group.findall(txt):
            d=normalized(build(atom.findall(gr)))
            if not d:ok=False;break
            for k,v in d.items():pairs.append((k,v*float(frac)/100))
        if not ok:continue
        pairs+=atom.findall(group.sub(' ',txt))
        d=normalized(build(pairs))
        if d and len(d)==3:yield 'group'if '('in txt else 'formula',txt,d
def notes(t):
    t=re.sub(r'<(?:/)?(?:sub|sup|b|i|span)(?:\s[^>]*)?>','',t,flags=re.I)
    t=unicodedata.normalize('NFKC',text(t)).replace('−','-').replace('–','-').replace('—','-')
    t=re.sub(r'(?<=\d),\s?(?=\d)','.',t)
    return t
def tables(content):
    for j,rows in enumerate(re.findall('<table[^>]*>(.*?)</table>',content,re.S)):
        head={}
        for i,row in enumerate(re.findall('<tr[^>]*>(.*?)</tr>',rows,re.S)):
            cells=[notes(a)for a in re.findall(r'<t[hd]\b[^>]*>(.*?)</t[hd]>',row,re.S)]
            elems={l:t for l,t in enumerate(cells)if t in EL}
            if len(elems)>=3:head=elems;continue
            if not head or max(head)>=len(cells):continue
            nums=[];rem=[]
            for l,s in head.items():
                v=cells[l].strip(' %')
                if v in ['','-','--','/']:v='0'
                if re.fullmatch(N,v):nums.append((s,float(v)))
                elif v.lower()in ['bal.','balance','bal','余量','rest']:rem.append(s)
                else:break
            else:
                if len(rem)==1 and sum(v for s,v in nums)<100:nums.append((rem[0],100-sum(v for s,v in nums)))
                elif rem:continue
                d=normalized(build(nums))
                if d and len(d)==3:yield 'table','table %d row %d '%(j+1,i+1)+' '.join(f'{e}{n:g}'for e,n in nums if n>0),d
def summary(a):
    key='-'.join(sorted(a))
    return key,'|'.join(f'{e}={a[e]:.5f}'for e in sorted(a))
def main():
    old=rd('parents')
    filenames=[P(x['path'])for x in old]+sorted(D.glob('*.html'))
    entries=[];docs=[];fams=defaultdict(set);pr=defaultdict(set)
    for p in filenames:
        s,n,f,t=infos(p);f=f or n
        a=re.search(r'<section itemprop="description".*?</section>',s,re.S)
        if not a:continue
        raw=a[0];u=notes(raw)
        w=len(re.findall('临界直径|临界尺寸|最大直径|critical (?:casting|rod|glass |sample )?.{0,10}(?:thickness|diameter|size)|maximum diameter|largest diameter|臨界直径|최대직경',u,re.I))
        matches=list(formulas(u))+list(tables(raw));seen=set();cnt=0
        for how,formula,z in matches:
            system,point=summary(z)
            if (system,point,how)in seen:continue
            seen.add((system,point,how));outside=system not in block
            if outside:cnt+=1
            entries.append([f,n,system,point,how,formula,w,int(outside)])
            if outside:
                fams[f,system].add(point)
                pr[f,system].add(n)
        docs.append([n,f,p.as_posix(),t,len(u),w,len(matches),cnt])
    save('patents','pub family path title chars size_markers hits outside_candidates',docs)
    save('formula_hits','family pub system point how original size_markers outside',entries)
    save('groups','family system candidates pubs',[[k[0],k[1],len(v),'|'.join(sorted(pr[k]))]for k,v in sorted(fams.items(),key=lambda x:(-len(x[1]),x[0]))])
    print('analysed',len(docs),len({v[1]for v in docs}),'hits',len(entries),'methods',Counter(r[4]for r in entries),'outside',sum(r[-1]for r in entries),'groups',len(fams),'at least 5',sum(len(v)>=5 for v in fams.values()))
if __name__=='__main__':main()
