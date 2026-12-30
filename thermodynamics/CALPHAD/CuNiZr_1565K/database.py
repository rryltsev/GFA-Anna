"""Cu–Ni–Zr. Reconstruct the 2018 Hermana et al. Table 3 and evaluate alternative readings."""
from pathlib import Path
import re,sys,csv,time
import numpy as np
from pycalphad import Database,Model,Workspace,variables as v, calculate, equilibrium
from pycalphad.core.utils import filter_phases
root=Path(__file__).parent.resolve()
out=root/'results'
out.mkdir(exist_ok=True)
tdb=root/'tdb'
elements=['CU','NI','ZR','VA']
files=['CuNi-92Mey-LB','CuZr-16Hsi','NiZr-07Wan']
models={'A':'Mey Cu-Ni liquid + Hermana ternary','P':'Table 3 Cu-Ni liquid as printed','X':'variant A without ternary LIQUID term','B':'three unextended binary descriptions','R':'A with rounded site ratios from Table 3'}
def read(p):
 with (root/p).open(encoding='utf-8-sig')as g:return list(csv.DictReader(g))
def save(name,data):
 with (out/name).open('w',encoding='utf-8-sig',newline='')as fp:
  w=csv.DictWriter(fp, list(dict.fromkeys(k for r in data for k in r)));w.writeheader();w.writerows(data)
def commands(f):
 s='\n'.join(l.split('$')[0]for l in (tdb/(f+'.tdb')).read_text().splitlines())
 for x in s.split('!'):
  t=' '.join(x.split())
  if t.startswith(('PAR ','FUNCTION ','ELEMENT ')):yield t
def form(m='A'):
 assert m in models
 lines=['$ Cu-Ni-Zr | '+models[m]+' | independent reconstruction, not original Pandat input.',
 '$ Hermana et al. 10.1016/j.jnoncrysol.2017.12.016 Table 3. See README.md and SOURCES.md.',
 '$ SGTE binary files, B. Hallstedt via ORCHID, CC BY 4.0. Prepared for pycalphad.',
 '$ CU NI ZR. Energies in J/mol. Axis order for liquid interactions CU NI ZR.',
 'TYPE_DEFINITION % SEQ * !','TYPE_DEFINITION A GES AMEND_PHASE_DESCRIPTION @ MAGNETIC -3 0.28 !','TYPE_DEFINITION B GES AMEND_PHASE_DESCRIPTION @ MAGNETIC -1 0.4 !']
 def phase(name,sites,comp,tag=''):
  lines.extend([f'PHASE {name} %{tag} {len(sites)} '+ ' '.join(str(i)for i in sites)+' !',f'CONSTITUENT {name} :'+comp+': !'])
 def par(key,val):
  lines.append(f'PARAMETER {key} 298.15 {val}; 3000 N !')
 def L(ph,comb,co):
  for i,p in enumerate(co):par(f'L({ph},{comb};{i})',p)
 cs={}
 for f in files:
  for z in commands(f):
   key=z.split()[1].split(')')[0]+')' if z.startswith('PAR ')else ' '.join(z.split()[:2])
   if key in cs:
    assert cs[key]==z,(key,cs[key],z)
   else:cs[key]=z
 for k,z in cs.items():
  if not z.startswith('PAR ') and k not in ('FUNCTION R','FUNCTION ZERO','FUNCTION UN_ASS','FUNCTION GOMEZR'):
   lines.append(z+' !')
 phase('LIQUID',[1],'CU NI ZR')
 for p,n,t in [('FCC_A1',1,'A'),('BCC_A2',3,'B'),('HCP_A3',.5,'A')]:
  phase(p,[1,n],'CU NI ZR:VA',t)
 phase('NI5ZR_C15B',[5,1],('NI ZR' if m=='B'else 'CU NI ZR')+':VA ZR')
 for k,z in cs.items():
  if not z.startswith('PAR '):continue
  p=k.split('(')[1].split(',')[0]
  if m!='B'and p not in ('LIQUID','FCC_A1','HCP_A3','BCC_A2','NI5ZR_C15B'):continue
  if m!='B' and (k.startswith('L(HCP_A3,CU,NI:VA;')or k.startswith('L(BCC_A2,CU,NI:VA;')):continue
  if m=='P' and k=='L(LIQUID,CU,NI;0)':z=z.replace('+12048.61+1.29893*T','-12048.61+1.29093*T')
  if m=='B' and p not in ('LIQUID','FCC_A1','HCP_A3','BCC_A2','NI5ZR_C15B'):
   ss={'CU9ZR2_C15B':(9,2),'CU51ZR14':(51,14),'CU8ZR3':(8,3),'CU10ZR7':(10,7),'CUZR_B2':(1,1),'CUZR2':(1,2),'NI7ZR2':(7,2),'NI3ZR_D019':(3,1),'NI21ZR8':(21,8),'NI10ZR7':(10,7),'NI11ZR9':(11,9),'NIZR_B33':(1,1),'NIZR2_C16':(1,2)}
   phase(p,ss[p],p[:2]+':ZR')
  lines.append(z+' !')
 if m!='B':
  if m!='X':L('LIQUID','CU,NI,ZR',[-88930,73360,-85000])
  L('FCC_A1','CU,NI,ZR:VA',[-10000]*3)
  L('HCP_A3','CU,NI:VA',[12000]);L('BCC_A2','CU,NI:VA',[10000])
  par('G(NI5ZR_C15B,CU:VA;0)','5*GHSERCU+40000')
  par('G(NI5ZR_C15B,CU:ZR;0)','5*GHSERCU+GHSERZR-60480+24.6751*T')
  L('NI5ZR_C15B','CU,NI:ZR',[-36000,30000,-38500])
  # Phase, counts of Me and Zr, printed Me ratio, Cu and Ni offsets per mole of atoms, interaction
  rows=[
   ('NI7ZR2',7,2,.77778,'-8200','-40124.763+3.65542*T',-200),
   ('NI3ZR_D019',3,1,.75,None,'-41284.6125+3.50676*T',None),
   ('NI21ZR8',21,8,.72414,'-10100','-42232.172+3.2575*T',-2300),
   ('NI11ZR9',11,9,.55,None,'-44486.381+0.83*T',None),
   ('NIZR_B33',1,1,.50,'-9250','-45028.75+0.9721*T',-2900),
   ('NIZR2_C16',1,2,.33333,'-6558.9+0.380966*T','-31745.503-2.3202*T',-8000),
   ('CU9ZR2_C15B',9,2,.8182,'-9931.53-0.5372*T','-27900',-1250),
   ('CU51ZR14',51,14,.7846,'-12216.4-0.115*T','-31400',-1000),
   ('CU8ZR3',8,3,.7273,'-13105.8+0.0319*T','-36800',-580),
   ('CUZR_B2',1,1,.5,'-9388.7-4.0134*T','-42600+0.9721*T',-3500),
   ('CUZR2',1,2,.3333,'-12451.26+0.380996*T','-27115-2.3202*T',-7400),
   ('CUNI10ZR7',10,7,.5882,'-15353+1.335*T','-45247.706+1.6637*T',-8900)]
  for ph,a,b,u,ec,en,k in rows:
   f=u if m=='R' else a/(a+b)
   a,b=f'{f:.12f}',f'{1-f:.12f}'
   phase(ph,[a,b],'CU NI:ZR'if ec else 'NI:ZR')
   for el,eqn in [('CU',ec),('NI',en)]:
    if eqn:par('G('+ph+','+el+':ZR;0)',a+'*GHSER'+el+'+'+b+'*GHSERZR'+eqn)
   if k is not None:L(ph,'CU,NI:ZR',[k])
 return '\n'.join(lines)+'\n'
def build(m='A'):
 return Database.from_string(form(m),fmt='tdb')
if __name__=='__main__':
 for m in models:
  db=build(m)
  print(m,len(db.phases),len(db._parameters.all()),filter_phases(db,elements))
  (tdb/('CuNiZr_'+m+'.tdb')).write_text(form(m))
