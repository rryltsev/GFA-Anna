"""Local reading of Zhang et al. 2012, Fig. 1. No external OCR or data transfers."""
from light_tools import *
import csv
SRC=P('C:/SCIENCE/CURRENT/Аня диссер/Ho–Al–Co bulk metallic glass.pdf')
if not P(SRC.name).is_file():P(SRC.name).write_bytes(SRC.read_bytes())
assert json.loads(P('local-ho.json').read_text(encoding='utf8'))['sha256']==hashlib.sha256(P(SRC.name).read_bytes()).hexdigest()
with fitz.open(SRC.name) as d:
 d[1].get_pixmap(matrix=fitz.Matrix(6,6),clip=fitz.Rect(315,47,542,220)).save('HoFig1.png')
xyD=[(565,281,2),(604,351,4),(684,351,2),
     (484,420,3),(565,420,7),(644,420,4),
     (524,489,5),(604,489,10),(684,489,2),(764,489,1),
     (484,559,4),(565,559,5),(644,559,5),(724,559,1),
     (524,628,2),(604,628,2),(684,628,2),(644,697,2)]
def snap(v):return round(v/2.5)*2.5
base=P('primary.tsv')
rows=list(csv.reader(base.read_text(encoding='utf-8-sig').splitlines(),delimiter='\t'))
head=rows[0]
rows=[r for r in rows if r[0]!='Zhang12Ho']
extra=[]
audit=[['x','y','Ho_cont','Al_cont','Co_cont','Ho','Al','Co','D_fig1','formula','D_injected','section2']]
for j,(x,y,d) in enumerate(xyD,1):
 al=15+25*(835-y)/692
 ho=50+25*(x-244)/800-(al-15)*.5
 co=100-al-ho
 H,A,C=[snap(v) for v in (ho,al,co)]
 assert sum([H,A,C])==100
 assert max([abs(H-ho),abs(A-al),abs(C-co)])<.12
 formula=f'Ho{H:g}Al{A:g}Co{C:g}'
 loc=f'Fig1.{j}'
 lead=['Zhang12Ho',SRC.name,'10.1016/j.jmmm.2012.07.018','4065']
 if d==10:
  assert formula=='Ho55Al27.5Co17.5'
  extra.append(lead+[loc+'.Fig2','tilt_cast_XRD',formula,10,642,708,1145,'K'])
  loc+='.Fig2'
 value=d if d<10 else '>=8'
 rows.append(lead+[loc,'injection_Cu_XRD',formula,value,'','','',''])
 audit.append([x,y,round(ho,3),round(al,3),round(co,3),H,A,C,d,formula,value,55<=H<=65])
 print(formula,value,55<=H<=65)
for file,items,sep in [('primary.tsv',rows,'\t'),('tilt_only.tsv',[head]+extra,'\t'),('Ho_reader1.csv',audit,',')]:
 with open(file,'w',encoding='utf8',newline='') as out:
  csv.writer(out,delimiter=sep,lineterminator='\n').writerows(items)
