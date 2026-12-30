from pathlib import Path
import csv
import re
from collections import Counter
from itertools import combinations
rows=[]
def add(source,file,doi,page,loc,formula,d,tg='',tx='',tl=''):
    rows.append([source,file,doi,page,loc,'injection_Cu',formula,d,tg,tx,tl,'K'])
for n,(form,d) in enumerate([('Ti50Zr5Cu45',1),('Ti45Zr5Cu50',2),('Ti42.5Zr10Cu47.5',2),('Ti37.5Zr12.5Cu50',2),
                              ('Ti42.5Zr7.5Cu50',3),('Ti40Zr10Cu50',3),('Ti35Zr15Cu50',1)],1):
    add('Men05','46_10_2218.pdf','10.2320/matertrans.46.2218','2218' if n<7 else '2219','sec3.'+str(n),form,d)
doi='10.7907/ZH3G-JF43'
for loc,form,d,tg,tx,tl in [('T8.1.2','Cu48Zr50Ag2',2,668,719,1192),('T8.1.3','Cu45Zr50Ag5',4,669,728,1188),
 ('T8.1.4','Cu43Zr50Ag7',4,669,727,1171),('T8.1.5','Cu40Zr50Ag10',5,667,733,1177),('T8.1.6','Cu38Zr50Ag12',4,663,734,1187),
 ('T8.2.2','Cu57Zr36Ag7',4,712,755,1156),('T8.2.3','Cu54Zr36Ag10',6,719,759,1146)]:
    add('Duan08Ag','Duan10.pdf',doi,143,loc,form,'>='+str(d),tg,tx,tl)
add('Duan08Ag','Duan10.pdf',doi,'146,147','F8.3.1','Cu60Zr36Ag4','<3')
def readmap(path,cols):
    data={}
    for r in csv.DictReader(open(path,encoding='utf-8-sig')):
        key=tuple(float(r[c]) for c in cols)
        if key in data:assert r['Dmm']==data[key]
        data[key]=r['Dmm']
    return data
cols=['Cu','Zr','Be']
a=readmap('reader1.csv',cols)
b=readmap('../Duan5_reader2.csv',cols)
assert a==b and len(a)==31
for n,((cu,zr,be),d) in enumerate(a.items(),1):
    add('Duan08Be','Duan7.pdf',doi,97,'F5.1.'+str(n),f'Cu{cu:g}Zr{zr:g}Be{be:g}',d)
cols=['Ni','Nb','Zr']
a=readmap('NiNbZr.csv',cols)
b=readmap('../NiNbZr_reader2.csv',cols)
assert a.keys()==b.keys() and len(a)==20
for n,((ni,nb,zr),d) in enumerate(a.items(),1):
    if d=='triangle' and (ni,nb,zr) in [(62,32,6),(63,32,5),(63,33,4),(62,34,4)]:
        d='2.5' # supported by patent examples 5, 6, 3 and 7
    if d=='triangle' or d!=b[(ni,nb,zr)]:continue
    if d=='2-2.5':d='>=2'
    add('Chen07','Chen07_1.jpg','10.1016/j.jallcom.2007.02.114','109-113','F1.'+str(n),f'Ni{ni:g}Nb{nb:g}Zr{zr:g}',d)
with open('primary.tsv','w',encoding='utf-8',newline='') as f:
    f.write(Path('../../inputs/bulk_primary.tsv').read_text(encoding='utf-8-sig').splitlines()[0]+'\n')
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    for row in rows:
        assert sum(float(v) for v in re.findall(r'\d+(?:\.\d+)?',row[6]))==100
        w.writerow(row)
print(Counter(row[0] for row in rows))
