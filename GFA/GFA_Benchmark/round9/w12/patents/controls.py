"""Secondary checks only, with original units preserved. No row from here is eligible for reserve."""
from check import *

def mass_check():
 # CN1528938A PDF p.9 Table 1 Fe is yu (remainder), p.10 Table 2 gives at.% and four distinct shape columns.
 entries=[
 ([4.61,6.01,3.72,0,.84,2.02,0,0,.47,2.18],'Fe74Cr2Mo2Sn2P10C2B4Si4',2.5),
 ([4.54,5.92,7.34,0,.83,3.98,0,0,.46,2.15],'Fe70Cr4Mo4Sn2P10C2B4Si4',2),
 ([4.48,5.84,10.86,0,.82,5.89,0,0,.45,2.12],'Fe66Cr6Mo6Sn2P10C2B4Si4',1),
 ([4.61,6.01,3.73,0,.84,2.02,.99,0,.47,2.18],'Fe73Cr2V1Mo2Sn2P10C2B4Si4',1.5),
 ([9.99,5.79,3.59,0,.81,.97,.95,1.71,.45,2.10],'Fe70.5Cr1V1Zr1Mo2Sn4.5P10C2B4Si4',2),
 ([17.1,5.02,1.73,0,.78,.94,.92,1.64,.43,2.02],'Fe69Cr1V1Zr1Mo1Sn8P9C2B4Si4',1.5),
 ([4.57,5.96,3.7,1.79,.83,2,0,0,.46,2.16],'Fe73Cr2Mo2Nb1Sn2P10C2B4Si4',1.5),
 ([4.58,5.97,1.85,3.58,.83,2,0,0,.46,2.16],'Fe73Cr2Mo1Nb2Sn2P10C2B4Si4',1.5),
 ([4.58,5.97,1.85,3.58,.83,2.01,.98,0,.46,2.17],'Fe72Cr2V1Mo1Nb2Sn2P10C2B4Si4',2)]
 g=[]
 for i,(w,nom,rod) in enumerate(entries,1):
  v={e:a for e,a in zip('Sn P Mo Nb B Cr V Zr C Si'.split(),w)if a}
  u=decode(nom)
  head=render_dict(v)+'Fe(balance)'
  v['Fe']=round(100-sum(w),5)
  q=to_atom(v)
  assert q.keys()==u.keys() and len(q)>3
  err=max(abs(q[e]-u[e])for e in u)
  g.append([i,head,v['Fe'],nom,render_dict(q),round(err,5),len(q),rod,'not a ternary. rod sample only'])
 w={'B':2.96,'Si':5.32,'Fe':91.7};u=decode('Fe78Si9B13')
 assert key(w) in msk
 q=to_atom(w)
 g.append([10,render_dict(w),'',names(u),render_dict(q),round(max(abs(q[e]-u[e])for e in u),5),len(q),'','masked, 15-60 micrometre strip only, printed wt sum 99.98'])
 write('CN1528938A_control.csv','row,T1_wt_percent,secondary_Fe_wt,T2_at_percent,secondary_at_percent_from_T1,max_delta_at_percent,components,T2_rod_mm,reason',g)
 print('mass controls n/max discrepancy',len(g),max(r[5]for r in g))
def ir():
 a=rows(base/'round3/transition/supplemented.tsv','\t')
 b=rows('../../w07/ir/compare.csv')
 known={sig(r['Состав, ат.%'])for r in prior}
 out=[]
 for z in a:
  if z['source']!='IrCN18':continue
  f=z['formula'];n=z['location'].split('.')[-1]
  x,=[r for r in b if r['patent_row']==n]
  assert sig(x['formula'])==sig(f) and '>='+x['patent_D_mm']==z['Dmm']
  out.append([z['doi'],z['page'],z['location'],f,z['Dmm'],x['patent_D_mm'],x['Li2019_mm'],int(sig(f)in known),'already saved, no new reading or diameter'])
 assert len(out)==7 and len({sig(r[3])for r in out})==7
 assert not any(r[-2] for r in out)
 write('ir_crosscheck.csv','patent,pdf_page,row,formula,round3_lower_bound,w07_same_patent_reading_mm,w07_Li2019_mm,also_in_reserves_105,status',out)
 print('overlap round3/w07',len(out))
def manifests():
 p=rows('sources.csv')
 st={r['publication']:r for r in rows('status.csv')}
 assert set(st)=={r['file'][:-4]for r in p if r['file'].endswith('.pdf') and r['sha256']}
 write('pdf_audit.csv','publication,pages_checked,assessment,url,pdf_sha256',[[s['publication'],s['pages_checked'],s['assessment'],x['url'],x['sha256']]for x in p if x['file'].endswith('.pdf')and x['sha256']for s in [st[x['file'][:-4]]]])
 print('PDFs',len(st))
if __name__=='__main__':
 mass_check();ir();manifests()
