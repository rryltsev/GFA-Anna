"""Hand-coded direct reading of the two diagrams, sorted by the vertical coordinate (B).
A = open circle, M = open square, C = black disk in original legend.
"""
import csv
from pathlib import Path
from collections import Counter
R3={42:{6:'C'},40:{6:'M',4:'C'},38:{6:'A',4:'M',2:'C'},
36:{10:'M',8:'A',4:'A',3:'M'},34:{14:'C',10:'A',6:'A',4:'A',3:'A',2:'C'},
**{b:{16:'C',14:'A',10:'A',6:'A',4:'A',3:'A',2:'M' if b==22 else 'C'} for b in (30,26,22,18)},
16:{4:'A'},15:{1:'C'},14:{16:'C',14:'A',10:'A',6:'A',2:'M'},12:{16:'C',14:'M',10:'M',4:'M',2:'C'},10:{6:'M',4:'C'}}
R4={28:{i:'C' for i in range(5,9)},26:{9:'C',8:'M',7:'M',6:'A',5:'M',4:'C'},
24:{10:'C',**{i:'A' for i in range(5,10)},4:'M',3:'C'},22:{11:'C',10:'M',**{i:'A' for i in range(4,10)},3:'M',2:'C'},
20:{10:'C',**{i:'A' for i in range(4,10)},3:'M',2:'C'},18:{9:'C',**{i:'M' for i in range(4,9)},3:'C'},16:{i:'C' for i in range(4,9)}}
maps={}
with open('FeBY_reader1.csv','w',encoding='utf8',newline='') as f:
 w=csv.writer(f)
 w.writerow(('figure','Fe','Y','B','symbol'))
 for fig,diagram in [(3,R3),(4,R4)]:
  for b,row in diagram.items():
   for y,label in row.items():
    w.writerow([fig,100-b-y,y,b,label])
    maps.setdefault((b,y),{})[fig]=label
print([sum(len(v) for v in d.values()) for d in [R3,R4]],len(maps))
def sig(path):
 with open(path,encoding='utf8') as f:
  values=[(int(r[0]),*map(int,r[-4:-1]),r[-1].upper()) if len(r)==5 else (int(r[0]),*map(int,r[2:5]),r[5].upper()) for r in list(csv.reader(f))[1:]]
  assert len(values)==len(set(values))==107
  return set(values)
assert sig('FeBY_reader1.csv')==sig('../early/FeBY_reader2.csv')
rows=[]
kept=[]
why=[]
for (b,y),results in maps.items():
 fe=100-b-y
 f=f'Fe{fe}Y{y}B{b}'
 reason=''
 if not (2<=y<=16 and 12<=b<=42): reason='Outside nominal CN example 1, p.20. US example 1 has a wider range.'
 if b==26 and y in (4,8): reason='Conflict between Fig.2B traces at 1 mm and Fig.4.'
 if b==24 and y==4: reason='Fig.4 mixed, potential conflict with DSC Fig.5.'
 obs={0.5 if fig==3 else 1:label for fig,label in results.items()}
 loc='+'.join(f'Fig{i}' for i in results)
 pages='+'.join(str(32+i) for i in results)
 if (b,y)==(22,6):
  obs[2]='A'
  loc+='+Fig2B+Ex2'
  pages+='+34+21'
 lo=max((d for d,label in obs.items() if label=='A'),default=0)
 hi=min((d for d,label in obs.items() if label!='A'),default=None)
 assert hi is None or hi>lo
 bound=(f'>={lo:g}' if hi is None else (f'<{hi:g}' if not lo else f'[{lo:g},{hi:g})'))
 line=['CN100477025C','ybCN.pdf','CN100477025C',pages,loc+'.'+f,'injection_Cu_XRD',f,bound,'','','','']
 rows.append(line)
 if not reason: kept.append(line)
 why.append([f,results.get(3,''),results.get(4,''),obs.get(2,''),bound,reason])
def output(name,head,rows):
 with open(name,'w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n')
  w.writerow(head)
  w.writerows(rows)
assert len(kept)==90
head=Path('primary.tsv').read_text(encoding='utf8').splitlines()[0].split('\t')
output('bounds.tsv',head,kept)
output('bounds_all.tsv',head,rows)
output('FeBY_screen.tsv',['formula','F3_0.5','F4_1','F2B_2','map_bound','reason_excluded'],why)
for a in [rows,kept]:
 print(len(a),Counter(x[7] for x in a))
print([row for row in why if row[-1]])
