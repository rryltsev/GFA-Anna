"""Alternative scan of the active pre-W12 patent text, retaining ambiguous leads separately."""
from chem import *
from check import sig
rsep=r'(?:(?:\s*[:∶=／/、,;·\-]\s*)|\s+)'
prop=r'(?:at\.?\s*%|wt\.?\s*%|%|at\.?\b|atomic\s*%|mass\s*%)?'
# Include ratios (E1:E2:E3 = N1:N2:N3) and written element-amount tuples.
inver=re.compile(r'(?<![A-Za-z0-9.])' + rsep.join([r'('+num+r')\s*'+prop+r'\s*('+E+r')']*3)+r'(?![A-Za-z0-9])')
direct=re.compile(r'(?<![A-Za-z0-9.])' + rsep.join([r'('+E+r')\s*[:：=]?\s*('+num+r')\s*'+prop]*3)+r'(?![0-9])')
ratio=re.compile(r'(?<![A-Za-z])('+E+r')'+rsep+r'('+E+r')'+rsep+r'('+E+r')(?:之间|的|原子|质量|配|比|为|atom|ratio|equal|[ :.∶=]){1,22}('+num+r')'+rsep+r'('+num+r')'+rsep+r'('+num+r')(?![\d.])')
remain=re.compile(r'(?<![a-zA-Z])('+E+r')\s*(?:[:=])?\s*('+num+r')\s*'+prop+r'.{1,9}?('+E+r')\s*(?:[:=])?\s*('+num+r')\s*'+prop+r'.{0,18}?(?:余量|其余|其餘|残部|残り|余额|잔부|나머지|balance|remainder)\s*(?:is|being|の|を|为|為|的|为其余|of)?\s*('+E+r')(?![a-z])')
def solve(v,mode):
 if mode=='reverse':a,b,c,d,e,f=v;return {b:float(a),d:float(c),f:float(e)}
 if mode=='direct':a,b,c,d,e,f=v;return {a:float(b),c:float(d),e:float(f)}
 if mode=='ratio':a,b,c,d,e,f=v;return {a:float(d),b:float(e),c:float(f)}
 a,b,c,d,e=v;return {a:float(b),c:float(d),e:100-float(b)-float(d)}
matches=[('reverse',inver),('direct',direct),('ratio',ratio),('rest_text',remain)]
def extract():
 for statement,mode,comp in [('40 Cu- 35 Pd-25 P','reverse','Cu40Pd35P25'),('Cu=40%, Pd=35%, P=25%','direct','Cu40Pd35P25'),('Cu∶Pd∶P 原子比为40∶35∶25','ratio','Cu40Pd35P25'),('Cu 40at.%, Pd 35at.%, 余量的P','rest_text','Cu40Pd35P25')]:
  m=dict(matches)[mode].search(statement);assert m,mode
  assert sig(names(solve(m.groups(),mode)))==sig(comp)
 old={};new={};seen=set()
 for r in rows('candidates.csv'):
  if r['candidate']and r['kind']!='hypothetical_rest':
   try:seen.add((r['publication'],sig(r['candidate'])))
   except AssertionError:pass
 for r in rows('registry.csv'):
  n=r['publication'];raw=desc(r)
  for mode,s in variants(raw):
   clean=ud.normalize('NFKC',strip(s)).translate(str.maketrans('‐‑‒–—−﹣﹘','--------'))
   for method,pattern in matches:
    for m in pattern.finditer(clean):
     v=solve(m.groups(),method)
     if len(v)!=3 or min(v.values())<=0 or not conv(v):continue
     q=conv(v);system=key(q);form=names(q)
     try:comp=sig(form)
     except AssertionError:continue
     pre=(n,comp)in seen
     clip=clean[max(0,m.start()-45):m.end()+60]
     new.setdefault((n,method,comp),[n,r['path'],method,mode,form,system,int(system in blocked),int(system in used),int(pre),m[0],clip])
 path='ratio_pointers.csv'
 out=sorted(new.values())
 write(path,'publication,path,kind,mode,candidate,system,blocked,prior_system,same_as_base_scan,matched,nearby',out)
 print('all/unknown',len(out),Counter(r[2]for r in out if not r[8]))
 for i in out:
  if not i[6] and not i[8]:print(i[0],i[2],i[4],i[10][:87])
if __name__=='__main__':extract()
