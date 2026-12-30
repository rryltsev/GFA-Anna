"""Offline audit. Run in round7/zhang using python -B audit.py.
Original files are only read. All outputs are local to this folder.
"""
import json,re,hashlib,csv,itertools,io
from pathlib import Path as P
import pymupdf as fitz
import numpy as np
from scipy import ndimage as ndi
from PIL import Image
home=P.home()/'Downloads'
r6=P('../../round6/light')
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def records(p):
 with open(p,encoding="utf-8-sig",newline='') as f:return list(csv.DictReader(f,delimiter='\t' if str(p).endswith('.tsv') else ','))
def save(p,data):
 with open(p,'w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t' if str(p).endswith('.tsv') else ',',lineterminator='\n')
  w.writeheader();w.writerows(data)
def write(p,data):P(p).write_text(json.dumps(data,indent=1,ensure_ascii=False)+'\n',encoding='utf8')
names={'lac':'zhang2014.pdf','jncs':'zhang2014 (1).pdf'}
expected={'lac':'7e5fd515dfa2ceabeee28fafdc4a414772d87929efa96749c542f0a12b7decac','jncs':'1665197128553c27649126f0900e2bd089376bed3af67530c944b33e4504295c'}
doi={'lac':'10.1016/j.intermet.2014.03.020','jncs':'10.1016/j.jnoncrysol.2014.05.002'}
offset={'lac':91,'jncs':17}
for k,n in names.items():assert sha(home/n)==expected[k]
docs={k:fitz.open(home/n) for k,n in names.items()}
for k,d in docs.items():assert len(d)==5 and doi[k] in d[0].get_text()
L1,L2,J1,J2,phase=[records(p+'.csv') for p in ['Intermetallics_T1','Intermetallics_T2','JNCS_T1','JNCS_T2','JNCS_fig4']]
# Verify manual visual transcripts against original, row by row in extracted PDF text.
for k,n,rows,idx in [('lac',1,L1,2),('lac',2,L2,2),('jncs',1,J1,2),('jncs',2,J2,3)]:
 data=docs[k][idx].get_text().split('Table '+str(n)+'\n')[-1]
 raw=re.sub(r'[\s,]+','',data).replace('\x05','±')
 for row in rows:
  vals=[v for v in row.values()]
  if k=='jncs':
   vals=['X='+vals[1]]+vals[2:]
   if n==1:vals=vals[:-2]+[vals[-2]+'±'+vals[-1] if vals[-2]!='–' else '–']
  elif n==2:vals=vals[:3]+[vals[3]+'±'+vals[4],vals[5]+'±'+vals[6]]+vals[7:]
  assert ''.join(vals) in raw,(k,n,vals)
for row in L1+J1:
 g,x,m,l=[float(row[z+'_K']) for z in ['Tg','Tx','Tm','Tl']]
 assert g<x<m<l and x-g==float(row['deltaTx_K'])
 assert round(g/l,2)==float(row['Trg'])
 if 'gamma' in row:assert round(x/(g+l),2)==float(row['gamma'])
assert L1[1]=={k:J1[0][k] for k in L1[1]}
assert all(J2[0][k]==L2[1][k] for k in ['formula','rho_g_cm3','E_GPa','G_GPa','B_GPa','nu','G_over_B'])
assert [z['formula'] for z in J1]==[z['formula'] for z in J2]==[z['formula'] for z in phase]
assert [z['formula'] for z in L1]==[z['formula'] for z in L2]
for q,d in docs.items():
 for index,p in enumerate(d):
  target=P(f'{q}_{index+1}.png')
  if not target.exists():p.get_pixmap(matrix=fitz.Matrix(1.65,1.65)).save(target)
# Figure 1, from the actual PDF image object rather than the round-6 JPEG.
p=docs['lac'][1]
item=next(o for o in p.get_image_info(xrefs=True) if o['width']==950 and o['height']==867)
a=np.asarray(Image.open(io.BytesIO(docs['lac'].extract_image(item['xref'])['image'])).convert('RGB'),float)
V=np.array([[52,884,468],[760,760,40],[1,1,1]])
T=np.array([[50,85,50],[15,15,50],[35,0,0]]) @ np.linalg.inv(V)
F={}
for size,ly in [(3,80),(2,119),(1,159)]:
 mask=(np.max(abs(a-a[ly,781]),axis=2)<72)
 cc,n=ndi.label(mask)
 sel=[i for i,m in enumerate(np.bincount(cc.ravel())) if i and m>75]
 assert len(sel)=={1:15,2:8,3:4}[size]
 for y,x in ndi.center_of_mass(mask,cc,sel):
  if x>700:
   assert abs(ly-y)<2
   continue
  v=T@[x,y,1.]
  la,al,c=nom=np.round(v/2.5)*2.5
  err=max(abs(v-nom))
  assert err<.08 and la+al+c==100 and 20<=al<=35 and 5<=c<=15 and 30<=al+c<=45
  formula=f"La{la:g}Al{al:g}C{c:g}"
  assert formula not in F
  F[formula]=dict(formula=formula,Dmm=size,La=la,Al=al,C=c,x_px=round(x,2),y_px=round(y,2),max_delta_atpct=round(float(err),5))
assert len(F)==24
old=records(r6/'plotted_diameters.tsv')
assert {r['formula']:int(r['Dmm']) for r in old}=={f:r['Dmm'] for f,r in F.items()}
tab={r['formula']:r for r in L1}
assert all(F[f]['Dmm']==int(row['Dmm']) for f,row in tab.items())
assert {f for f,r in F.items() if r['Dmm']==3}=={r['formula'] for r in L1[:3]}
jn={r['formula']:r['Dmm'] for r in J1}
jn['La65Al25C10']='2' # §3, printed p.19 first paragraph only, not a new Ga-series sample
assert len(set(jn)&set(F))==2
assert all(F[f]['Dmm']==int(jn[f]) for f in set(jn)&set(F))
all24=[]
for r in old:
 f=r['formula'];d=F[f]['Dmm']
 t=tab.get(f,{})
 all24.append(dict(**F[f],fig1_order=r['location'],fig1_pdf_page=2,fig1_journal_page=93,
  explicit_dc=int(f in tab),low_mm=d,high_mm=d if t else '',bound='=' if t else '>=',
  table1_row=(list(tab).index(f)+1 if t else ''),table1_journal_page=94 if t else '',
  XRD_Fig2=int(d==3),DSC_Fig3=int(bool(t)),JNCS_p19_dc_mm=jn.get(f,''),
  **{key:t.get(key,'') for key in ['Tg_K','Tx_K','Tm_K','Tl_K','deltaTx_K','Trg']}))
save('comparison24.csv',all24)
primary=[dict(source='Zhang14LaC',file=names['lac'],doi=doi['lac'],page=94,location=f'T1.{i}',method='Cu_mold_rod_XRD_CuKa_representative_F2',
  formula=r['formula'],Dmm=r['Dmm'],Tg=r['Tg_K'],Tx=r['Tx_K'],Tl=r['Tl_K'],temperature_unit='K') for i,r in enumerate(L1,1)]
assert list(primary[0])==list(old[0])
save('primary.tsv',primary)
pairs=[]
for a,b in itertools.combinations(all24,2):
 if a['low_mm']>b['low_mm']:a,b=b,a
 if a['high_mm']!='' and a['high_mm']<b['low_mm']:
  pairs.append(dict(lower=a['formula'],higher=b['formula'],upper_bound_low_mm=a['high_mm'],lower_bound_high_mm=b['low_mm']))
assert len(pairs)==6 and all(set([q['lower'],q['higher']])<=set(tab) for q in pairs)
save('explicit_pairs.csv',pairs)
assert sum(a['Dmm']!=b['Dmm'] for a,b in itertools.combinations(all24,2))==161
out=dict(source_files=names,sha256=expected,doi=doi,intermetallics_plot_n=len(F),matches_round6=24,max_projection_error_atpct=max(r['max_delta_atpct'] for r in all24),
explicit_dc_in_Intermetallics=len(tab),lower_bounds=19,strict_pairs=6,strict_pairs_24_including_bounds=6,pairs_if_all_sizes_exact=161,
matching_diameters_between_studies=['La60Al30C10','La65Al25C10'],new_ternaries=0,new_quaternaries=4,verified_table_rows=20,
sha256_data={p.name:sha(p) for p in list(P('.').glob('*.csv'))+[P('primary.tsv')]},
round6_plotted_diameters_sha256=sha(r6/'plotted_diameters.tsv'))
write('audit.json',out)
print('OK',out['max_projection_error_atpct'],len(primary),len(pairs),len(all24))
