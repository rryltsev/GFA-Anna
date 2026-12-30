"""Compare candidate coverage by exact publication number and sorted atomic tuples, not raw formula spelling."""
from check import *

def run():
 mapping={r['path']:r['publication']for r in rows('all_local.csv')}
 assert {mapping[x['path']]for x in old}==set(mapping.values())
 prior_comp={sig(x['Состав, ат.%'])for x in prior}
 ids={}
 for src in oldhits:
  f=src['formula'];v=decode(norm(f))
  if len(v)!=3:
   assert f=='Fe72M6B22'
   continue
  k=mapping[src['path']],sig(f)
  ids[k]=[src['path'],f]
 nxt=defaultdict(list)
 for file,mname in [('candidates.csv','normal'),('ratio_pointers.csv','ratios')]:
  for src in rows(file):
   f=src['candidate']
   if not f or src['kind']in('param','hypothetical_rest','uncertain'):continue
   try:x=sig(f)
   except AssertionError:continue
   nxt[src['publication'],x].append([mname,src['kind'],src['path'],f])
 out=[]
 change=Counter()
 for k in sorted(set(ids)|set(nxt)):
  pub,x=k;system=key(dict(x))
  flag='both'if k in ids and k in nxt else'w11_only'if k in ids else'w12_pointer_only'
  change[flag]+=1
  out.append([pub,system,render_dict(dict(x)),flag,int(system in blocked),int(x in prior_comp),ids.get(k,['',''])[1],'|'.join(sorted({z[1]for z in nxt.get(k,[])})),ids[k][0]if k in ids else nxt[k][0][2]])
 write('w11_delta.csv','publication,elements,sorted_formula,detector_set,blocked,already_reserved,w11_as_printed,w12_kinds,source_html',out)
 print('comparison',change)
 outside=[r for r in out if not r[4]and not r[5]and r[3]=='w12_pointer_only']
 print('new pointers outside prior rows, not a count of experiments:',len(outside))
 print('w11-only outside prior, cases to inspect',[(r[0],r[2])for r in out if not r[4]and not r[5]and r[3]=='w11_only'][:15])
 for r in rows('reserve.csv'):
  assert any(s[0]=='US5725684A'and s[2]==render_dict(dict(sig(r['formula'])))and s[3]=='w12_pointer_only'for s in outside)
 print('reserve and comparison consistent')
if __name__=='__main__':run()
