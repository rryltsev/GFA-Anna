"""Candidate generation only, never a source of labels. Parse fixed ratio and complement formulas."""
from inventory import *
import unicodedata as ud
old=rows('../../w11/noble/minima.csv')
oldhits=rows('../../w11/noble/fraction_scan.csv')
msk=set(text(base/'round8/mining/excluded.txt').split())
strict={x['Система']for x in rows('../../../round8/Dmax_строго.csv',';')}
priorfiles=[base/'round8/Резерв.csv',P('../../Резерв_01.csv')]+[P('../../w%02d/Резерв_%02d.csv'%(i,i))for i in range(2,12)]
prior=[q for f in priorfiles for q in rows(f,';')]
used={x['Система']for x in prior}
assert len(prior)==105 and len(strict)==9 and len(msk)==762
blocked=msk|strict|{'Ag-P-Pt'}
def mass():
 out={}
 for tr in re.findall(r'<tr\b[^>]*>(.*?)</tr>',text('ciaaw.html'),re.S):
  z=[strip(c)for c in re.findall(r'<td\b[^>]*>(.*?)</td>',tr,re.S)]
  if len(z)<4:continue
  n,el,name,m=z[:4];m=re.sub(r'\s+','',m).split('±')[0]
  if not n.isdigit()or not re.fullmatch(r'\d+(?:\.\d+)?',m):continue
  out[el]=float(m)
 return out
masses=mass()
E=r'(?:'+'|'.join(sorted(masses,key=lambda s:-len(s)))+')'
num=r'(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+)'
V=r'[xyzwabcd]'
var=r'(?:\d+(?:\.\d+)?\*?)?'+V
expr=r'(?:'+num+r'(?:[-+]'+var+r'){0,4}|'+var+r')'
idx=r'(?:'+expr+r'|\('+expr+r'\))'
br=r'(?:(?:'+E+r')'+idx+r')'
group=r'\((?:'+br+r'){1,10}\)'+idx
component=r'(?:'+br+'|'+group+')'
regex=re.compile(r'(?<![a-zA-Z])(?:'+component+r'){1,10}(?![a-z])')
group_rx=re.compile(r'\(((?:'+br+r'){1,10})\)('+idx+r')')
plain_rx=re.compile(r'('+E+r')('+idx+r')')
# No inference of a complement from an unindexed element at this stage.
def key(comp):return '-'.join(sorted(comp))
def names(comp):return ''.join('%s%g'%(e,c)for e,c in comp.items())
def conv(v):
 if not v or min(v.values())<0:return {}
 tot=sum(v.values())
 if abs(tot-1)<0.0009:k=100.
 elif abs(tot-100)<0.09:k=1.
 else:return {}
 return {e:round(val*k,7)for e,val in v.items()if val>0.000001}
def aggregate(x):
 v=defaultdict(float)
 for e,c in x:v[e]+=c
 return v
def to_atom(w):
 q={e:u/masses[e]for e,u in w.items()};s=sum(q.values())
 return {e:100*u/s for e,u in q.items()}
def calc(term,params):
 if term.startswith('('):term=term[1:-1]
 acc=0
 for token in re.findall('[+-]?[^+-]+',term):
  sign=-1 if token.startswith('-') else 1
  token=token.strip('+-')
  if token[-1].isalpha():val=params[token[-1]]*float(token[:-1].rstrip('*')or 1)
  else:val=float(token)
  acc+=sign*val
 return acc
def decode(form,params=None):
 vals=[];j=0
 while j<len(form):
  g=group_rx.match(form,j)
  if g:
   parts=[(e,calc(x,params))for e,x in plain_rx.findall(g[1])]
   if len(parts)==1:vals+=parts
   else:
    q=conv(aggregate(parts))
    if not q:return {}
    vals.extend((e,c/100*calc(g[2],params))for e,c in q.items())
  else:
   g=plain_rx.match(form,j)
   if not g:return {}
   vals.append((g[1],calc(g[2],params)))
  j=g.end()
 if len(vals)<2 or min(v for e,v in vals)<-1e-7:return {}
 return conv(aggregate(vals))
def keys(form):
 return sorted(set(e for e,x in plain_rx.findall(form)))
def norm(s):
 raw=ud.normalize('NFKC',s)
 raw=re.sub(r'[ℓₗ]','l',raw)
 raw=raw.translate(str.maketrans('‐‑‒–—−﹣﹘[]{}','--------()()'))
 raw=re.sub(r'(?<=\d),\s*(?=\d)','.',raw)
 raw=re.sub(r'\s*_\s*','',raw)
 raw=re.sub(r'\s*([+\-])\s*',r'\1',raw)
 raw=re.sub(r'(?<=[\d)])[-\s]+(?=[A-Z]|\(\s*[A-Z])','',raw)
 raw=re.sub(r'(?<=[A-Z])\s+(?=[0-9(])','',raw)
 raw=re.sub(r'\b('+E+r')\s+(?=[0-9(])',r'\1',raw)
 raw=re.sub(r'('+E+r')\s+(?=[0-9])',r'\1',raw)
 return raw
def values(form):
 # Parameter names only, without conflating B or Si with a lowercase coefficient.
 i=0;terms=[]
 while i<len(form):
  g=group_rx.match(form,i)
  if g:
   terms+= [v for e,v in plain_rx.findall(g[1])]
  else:g=plain_rx.match(form,i)
  if not g:return None
  terms.append(g[2]);i=g.end()
 return sorted(set(re.findall(V,''.join(terms))))
cap=re.compile(r'(?:diamet|dmax|d_max|Dcr|critical cast|critical rod|cylind|mm\b|φ|Ø|直径|尺寸|毫米|臨界|直徑|直径|最大径|독경|직경|mm가|Durchmess|критич|диаметр)',re.I)
weight=re.compile(r'(?i)wt\.?\s*[%％]|mass\.?\s*(?:frac|percent|[%％])|weight\s*(?:%|percent|fraction)|重量|质量(?:分数|百|%)|質量|по массе|gew\.?[% ]')
balance=re.compile(r'(?i)余量|为余|其余|剩余|残り|残部|残量|balance\b|remain(?:der|ing)\b|rest (?:is|by)|잔량|잔부|나머지|остальн')
def parts(s):
 blocks=re.findall(r'<(div(?=\s+class="description-(?:paragraph|line)")|p|tr|heading)\b([^>]*?)(?<!/)>(.*?)</\1>',s,re.S|re.I)
 for tag,a,u in blocks:
  m=re.search('(?:num|id)="([^"]*)"',a)
  if tag=='tr':c=[strip(z)for z in re.findall('<t[dh][^>]*>(.*?)</t[dh]>',u,re.S)];v=' | '.join(c)
  else:v=strip(u)
  if v:yield m[1]if m else tag,v
 # Search tables separately, even if the surrounding div was retained.
 # Repeated hits are collapsed at publication/element/expression level by scan().
 for j,u in enumerate(re.findall(r'<tr\b[^>]*>(.*?)</tr>',s,re.S|re.I)):
  cells=[strip(z)for z in re.findall('<t[dh][^>]*>(.*?)</t[dh]>',u,re.S|re.I)]
  if cells:yield 'tr_'+str(j+1),' | '.join(cells)
def variants(raw):
 yield 'mix',raw
 if 'google-src-text'in raw:
  yield 'en',re.sub(r'<span class="google-src-text">.*?</span>','',raw,flags=re.S)
def parse_rows(lines):
 # Independent reading of transposed elemental columns for compositional tables.
 headings={}
 for i,(idx,line) in enumerate(lines):
  if ' | 'not in line:headings={};continue
  cells=[z.strip() for z in line.split(' | ')]
  syms={i:z for i,z in enumerate(cells)if z in masses}
  if len(syms)>=3:
   headings=syms;continue
  if len(headings)<3 or max(headings)>=len(cells):continue
  pairs={};rest=[]
  for j,e in headings.items():
   val=cells[j]
   if not val or re.fullmatch('[-—–]+',val):continue
   if re.fullmatch(num,val):pairs[e]=float(val)
   elif balance.search(val):rest.append(e)
  if len(rest)==1 and sum(pairs.values())<100:pairs[rest[0]]=100-sum(pairs.values())
  w=conv(pairs)
  if len(w)==3:yield i,'table_balance'if rest else'columns',names(w),w
def examples():
 assert abs(masses['Si']-28.085)<.003
 assert decode('Pt0.71Co0.06Si0.23')=={'Pt':71,'Co':6,'Si':23}
 assert decode('(Y0.3La0.7)60Cu40')=={'Y':18,'La':42,'Cu':40}
 assert decode('(Cu50Zr50)100-xAgx',{'x':6})=={'Cu':47,'Zr':47,'Ag':6}
 assert decode('Cu(100-x-y)ZrxAgy',{'x':48,'y':6})=={'Cu':46,'Zr':48,'Ag':6}
 assert keys('(Ni0.625Nb0.375)100-xAgx')==['Ag','Nb','Ni']
 assert values('(Ni0.625Nb0.375)100-xAgx')==['x']
 assert decode('Zr50Al8Ni42-xCux',{'x':1})=={'Zr':50,'Al':8,'Ni':41,'Cu':1}
 assert decode('NiMo30Si10')=={}
 assert decode('Zr50Al8Ni42-xCux',{'x':43})=={}
 assert decode('Cu99Ni15Ag22')=={}
 assert norm('Pt 0.71 Co 0.06 Si 0.23')=='Pt0.71Co0.06Si0.23'
 assert regex.search(norm('(Y0.3La0.7)60Cu40'))[0]=='(Y0.3La0.7)60Cu40'
if __name__=='__main__':examples();print(len(masses),'elements')
