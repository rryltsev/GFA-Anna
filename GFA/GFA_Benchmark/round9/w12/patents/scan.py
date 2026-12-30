"""Independent, overinclusive pointer list, not extracted measurements."""
from chem import *
def guess(form):
 return '-'.join(keys(form))
def hold(k):return int(k in blocked)
def complement(line):
 # Only hypotheses for a missing outer balance element A-Bn-Cm or A(BpCq), to be confirmed manually.
 pattern=r'(?<![A-Za-z0-9])('+E+r')[- .:]?(?:\(?('+E+r')('+num+r')[- .:]?('+E+r')('+num+r')\)?)(?![a-zA-Z0-9])'
 for m in re.finditer(pattern,line):
  e1,e2,v1,e3,v2=m.groups()
  if len({e1,e2,e3})!=3:continue
  z=float(v1)+float(v2)
  if z>=100 or z<1:continue
  yield m[0],{e1:round(100-z,6),e2:float(v1),e3:float(v2)}
def anchors(lines):
 for ix,(loc,row)in enumerate(lines):
  normalized=norm(row)
  for m in regex.finditer(normalized):
   f=m[0];z=keys(f)
   if len(z)<3:continue
   t=values(f)
   if t is None:
    if len(z)==3:yield ix,'uncertain',f,None
    continue
   if t:
    if len(z)==3 or (len(z)<=5 and len(t)==1):
     yield ix,'param',f,None
    continue
   c=decode(f)
   if len(c)==3:yield ix,'grouped'if '('in f else'flat',f,c
  for f,c in complement(normalized):yield ix,'hypothetical_rest',f,c
 for ix,kind,f,z in parse_rows(lines):yield ix,kind,f,z
def edge(t,pattern,n=115):
 m=pattern.search(t)
 if not m:return ''
 a=max(0,m.start()-n//2);return t[a:a+n]
def scan():
 examples()
 write('atomic_masses.csv','element,abridged_CIAAW_2024',masses.items())
 hit=defaultdict(dict);initial=[];wts=[];tempt=[];sums=[]
 group=defaultdict(set);ori=defaultdict(set);enc=defaultdict(set)
 oldnames={r['path']:r['pub']for r in old}
 for r in oldhits:ori[r['pub'][:-3]if r['pub'].endswith(('_zh','_en'))else r['pub']].add(r['formula'])
 for p in rows('registry.csv'):
  n=p['publication'];family=p['family']or n
  allforms=defaultdict(dict)
  blob=(base/p['path']).read_bytes()
  assert hashlib.sha256(blob).hexdigest()==p['sha256']
  raw=desc(p)
  for mode,s in variants(raw):
   lines=list(parts(s))
   if not lines:lines=[('whole',strip(s))]
   z=sum(len(t)for _i,t in lines)
   initial.append([n,p['path'],mode,len(lines),z,len(strip(s)),len(cap.findall(strip(s))),len(weight.findall(strip(s))),len(balance.findall(strip(s)))])
   if mode=='mix':
    for i,(loc,line)in enumerate(lines):
     w=weight.search(line);b=balance.search(line)
     if w or b:
      code=('W'if w else'')+('R'if b else'')
      note=edge(line,weight if w else balance)
      wts.append([n,p['path'],i+1,loc,code,int(bool(cap.search(line))),note])
     if re.search('(?i)x *= *[0-9]|x 为|x为|分别为\\d|x =|x\\s*分别|x\\s*is\\s*\\d|x=\\d',line)and cap.search(line):
      tempt.append([n,p['path'],i+1,loc,edge(line,cap)])
   for i,kind,f,c in anchors(lines):
    k=key(c)if c else guess(f)
    if not k:continue
    nm=names(c)if c else ''
    loc,rawline=lines[i]
    prev=lines[i-1][1]if i>0 else ''
    nxt=lines[i+1][1]if i+1<len(lines)else''
    near=' '.join([prev,rawline,nxt])
    score=(4 if cap.search(rawline)else 2 if cap.search(near) else 0)+int('|'in rawline)
    was=int(bool(nm)and nm in ori[n])
    clip=edge(rawline,cap)or edge(nxt,cap)or edge(prev,cap)or rawline[:80]
    a=(n,kind,k,nm or f)
    z=[n,family,p['path'],mode,i+1,loc,kind,k,f,nm,hold(k),int(k in used),was,score,int(bool(weight.search(near))),clip]
    y=hit[n]
    if a not in y or y[a][13]<score:y[a]=z
 out=[a for name in sorted(hit)for a in sorted(hit[name].values())]
 for z in out:group[z[0],z[7],z[1]].add(tuple(z))
 for (n,k,f),zz in group.items():
  typed=Counter(z[6]for z in zz)
  fixed={z[9]for z in zz if z[9] and z[6]not in ('param','hypothetical_rest')}
  nr={z[9]for z in zz if z[6]=='hypothetical_rest'}
  sums.append([n,f,k,hold(k),int(k in used),len(fixed),min([z[12]for z in zz]),max([z[13]for z in zz]),len(nr),typed['param'],typed['grouped'],' '.join(sorted(fixed))[:280]])
 write('candidates.csv','publication,family,path,variant,block,locator,kind,elements,expression,candidate,blocked,prior_system,w11_same_string,proximity,weight_word,locator_clip',out)
 write('groups.csv','publication,family,elements,blocked,prior_system,fixed,all_in_w11,proximity,rest_hypotheses,parametric,grouped,formulas',sorted(sums,key=lambda r:(r[3],r[4],-r[5],-r[9],r[0])))
 write('layout.csv','pub,path,variant,blocks,retained_chars,body_chars,shape_markers,weight_markers,balance_markers',initial)
 write('balance.csv','pub,path,block,locator,detector,shape,locator_clip',wts)
 write('parameters.csv','pub,path,block,locator,locator_clip',tempt)
 print('all expressions by publication',Counter(z[6]for z in out))
 print('outside mask and past reserves',Counter(z[6]for z in out if z[10]==0 and z[11]==0))
 print('expressions weight/balance/params',len(out),len(wts),len(tempt))
if __name__=='__main__':scan()
