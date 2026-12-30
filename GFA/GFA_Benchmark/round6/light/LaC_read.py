"""Independent La-Al-C figure check, all coordinates from Elsevier's figure 1.
Run in round6/light, local only. Outputs Figure1_check.csv and LaC_audit.json.
"""
import numpy as np
import csv, re, itertools, hashlib
from scipy import ndimage as ndi
from PIL import Image
from collections import Counter
from survey import j, table, write, read, P

def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()

figures={f'lacgr{i}{s}.jpg':None for i in [1,2,3] for s in ['', '_lrg']}
for f in figures:
 meta=j(f+'.meta.json')
 figures[f]=sha(f)
 assert figures[f]==meta['sha256']
 assert 'S0966979514001083-' in meta['source']
for i in [1,2,3]:
 assert sha('../early/LaCgr%d.jpg'%i)==figures['lacgr%d.jpg'%i]
assert 'Al-C-La' not in j('blocked.json')
manual=list(csv.DictReader(read('LaC_reader2.csv').splitlines()))
n=len(manual)
assert len(set(r['formula'] for r in manual))==n==24

rgb=np.asarray(Image.open("lacgr1_lrg.jpg"),dtype=float)
assert rgb.shape==(1445,1583,3)
# The vertices are (La, Al, C) = (50,15,35), (85,15,0), (50,50,0).
V=np.array([[87.5,1474,780.5],[1267.5,1267.5,67.5],[1,1,1]])
coords=np.array([[50,85,50],[15,15,50],[35,0,0]])
T=coords @ np.linalg.inv(V)
out=[]
for d,yl in [(1,264),(2,198),(3,133)]:
 # Legend swatches, from the printed labels "1 mm", "2 mm", "3 mm".
 colour=rgb[yl,1302,:]
 mask=np.max(abs(rgb-colour),axis=2)<64
 comps,k=ndi.label(mask)
 sizes=np.bincount(comps.ravel())
 wanted=[i for i,v in enumerate(sizes) if i and v>150]
 assert len(wanted)=={1:15,2:8,3:4}[d]
 centers=ndi.center_of_mass(mask,comps,wanted)
 legend=0
 for i,(y,x) in zip(wanted,centers):
  if x>1200:
   assert abs(x-1302)<2 and abs(y-yl)<2
   legend+=1
   continue
  nominal=T @ [x,y,1.]
  v=np.round(nominal/2.5)*2.5
  err=np.max(abs(nominal-v))
  assert err<.05 and v.sum()==100
  f='La{:g}Al{:g}C{:g}'.format(*v)
  out.append(dict(formula=f,Dmm=d,La=v[0],Al=v[1],C=v[2],x_px=round(x,3),y_px=round(y,3),mask_px=int(sizes[i]),La_fit=round(nominal[0],5),Al_fit=round(nominal[1],5),C_fit=round(nominal[2],5),max_residual_atpct=round(float(err),5)))
 assert legend==1
out.sort(key=lambda r:(-r['Al'],r['La']))
for a,b in zip(manual,out,strict=True):
 assert a['formula']==b['formula'] and a['Dmm']==str(b['Dmm'])
xrd=['La62.5Al27.5C10','La60Al30C10','La57.5Al32.5C10']
thermal=['La57.5Al32.5C10','La60Al30C10','La62.5Al27.5C10','La65Al25C10','La67.5Al22.5C10']
assert xrd==[r['formula'] for r in out if r['Dmm']==3][::-1]
assert thermal==[r['formula'] for r in out if r['C']==10 and r['Al'] in [32.5,30,27.5,25,22.5]]
cross={'La60Al30C10':3,'La65Al25C10':2}
jncs=j('JNCS_control.json')
assert {r['formula']:r['Dmm'] for r in jncs['checks']}==cross
proc=j('LaC_OP.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']
assert proc['pid']['$']=='10.1016/j.intermet.2014.03.020'
abstract=re.sub(r'\s+','',proc['description']['$'])
assert all(f in abstract for f in xrd)
assert 'maximaldiametersupto3mm' in abstract
assert all({r['formula']:r['Dmm'] for r in out}[f]==d for f,d in cross.items())
for i,r in enumerate(out):
 r.update(fig1_order=i+1,fig2_xrd_topdown=xrd.index(r['formula'])+1 if r['formula'] in xrd else '',fig3_dsc_topdown=thermal.index(r['formula'])+1 if r['formula'] in thermal else '',also_explicit_in_jncs=cross.get(r['formula'],''))
table('Figure1_check.csv',out)
fields=read('../../round5/light/primary.tsv').splitlines()[0].split('\t')
with open('plotted_diameters.tsv','w',encoding='utf8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
 w.writeheader()
 for r in out:
  w.writerow(dict(source='Zhang14LaC',file='lacgr1_lrg.jpg',doi='10.1016/j.intermet.2014.03.020',page='92-96',location=f"Fig1.{r['fig1_order']:02d}",method='rod_Fig1_XRD_3mm_CuKa',formula=r['formula'],Dmm=r['Dmm']))
pairs=sum(a['Dmm']!=b['Dmm'] for a,b in itertools.combinations(out,2))
pairs_alt=sum(a['Dmm']!=b['Dmm'] for a,b in itertools.combinations([v for v in out if v['formula'] in thermal],2))
assert pairs==161 and pairs_alt==6
strict=sum(a['Dmm']<b['Dmm'] and a['formula'] in cross for a,b in itertools.permutations(out,2))
assert strict==3
assert set(cross)-set(xrd)=={'La65Al25C10'}
c10_pairs=sum(a['Dmm']!=b['Dmm'] for a,b in itertools.combinations([v for v in out if v['C']==10],2))
assert c10_pairs==16
write('LaC_audit.json',dict(system='Al-C-La',doi='10.1016/j.intermet.2014.03.020',figure1_sha256=figures,manual_sha256=sha('LaC_reader2.csv'),
 max_residual_atpct=max(r['max_residual_atpct'] for r in out),n=n,diameter_counts=Counter(r['Dmm'] for r in out),pairs_if_nominal_diameters=pairs,
 n_fig3_C10=5,pairs_if_C10_Fig3_nominal=pairs_alt,
 n_all_C10=sum(int(r['C']==10) for r in out),n_fig2_xrd=3,
 alternative_diameters_stated_in_JNCS_10_1016_j_jnoncrysol_2014_05_002=cross,
 pairs_if_only_those_two_exact_all_others_lower=strict,
 pairs_if_red_exact_all_others_lower=0,pairs_if_red_exact_and_JNCS_match=strict,
 pairs_if_nominal_all_C10=c10_pairs,plotted_sha256=sha('plotted_diameters.tsv'),
 abstract_sha256=sha('LaC_OP.json'),control_sha256=sha('JNCS_control.json')))
print('OK',n,pairs,pairs_alt,strict)
