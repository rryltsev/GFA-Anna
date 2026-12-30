"""OSTI 474905. Independent first reading of symbol centres, inverse affine conversion,
and reconciliation against Table 2 (p12) and reader 2 (open circles)."""
from pathlib import Path
import csv
from math import hypot
NI = [(76,1197),(1332,1203),(709,99)]
CU = [(96,1098),(1248,1101),(674,87)]
markers = {
 (8,'open'): [(454,978),(549,923),(612,946),(706,913),(800,925),(925,926),(1081,982),(618,1045),(793,1046),(912,1058)],
 (8,'filled'): [(505,1001),(581,979),(643,979),(675,968),(706,980),(730,1024),(768,1003),(806,1024),(844,958),(957,982)],
 (9,'open'): [(557,896),(614,896),(701,845),(799,835),(873,845),(908,846),(960,897),(1017,897),(643,946),(683,977),(764,978),(873,948),(914,919)],
 (9,'filled'): [(654,927),(672,896),(695,936),(718,917),(729,896),(736,884),(757,947),(764,937),(787,896),(799,937),(804,865),(804,907),(833,876),(833,918),(845,896),(873,886),(891,876),(902,897)]
}
# (Pd, P): (Tg, Tx) in deg C
T2 = {
 8:{(25,18):(285,377),(30,20):(310,400),(35,20):(308,410),(37,21):(310,405),(40,20):(303,405),(44,16):(300,395),(46,18):(300,389),(50,16):(292,396),(50,22):(311,403),(60,20):(315,371)},
 9:{(40,20):(275,326),(40,17):(281,324),(44,16):(300,331),(45,20):(287,360),(50,20):(289,346),(50,16):(316,344),(50,15):(312,340),(50,23):(292,319),(55,20):(315,382),(58,22):(323,372),(60,20):(323,387)}
}
def invert(verts,x,y):
 (x0,y0),(x1,y1),(x2,y2)=verts
 dx,dy=x-x0,y-y0
 a,b,c,d=x1-x0,x2-x0,y1-y0,y2-y0
 D=a*d-b*c
 return (100*(dx*d-dy*b)/D,100*(dy*a-dx*c)/D)
def main():
 folder=Path(__file__).parent
 r2=list(csv.DictReader((folder.parent/'OSTI_reader2.csv').read_text(encoding='utf-8-sig').splitlines()))
 r2filled=list(csv.DictReader((folder.parent/'OSTI_solid_reader2.csv').read_text(encoding='utf-8-sig').splitlines()))
 taken={8:set(),9:set()}
 audit=[]
 rows=[]
 for (page,color),xy in markers.items():
  m='Ni' if page==8 else 'Cu'
  method='arc_Ni2P_B2O3_silica_water' if page==8 else 'SPEX_B2O3_silica_water'
  th='10' if page==8 else '7'
  for j,(x,y) in enumerate(xy,1):
   pd,p=invert(NI if page==8 else CU,x,y)
   a,b=round(pd),round(p)
   formula=f'Pd{a}{m}{100-a-b}P{b}'
   error=max(abs(pd-a),abs(p-b),abs(pd+p-a-b))
   assert error<0.5 and (a,b) not in taken[page]
   taken[page].add((a,b))
   table=T2[page].get((a,b))
   second=''
   if color=='open':
    assert table is None
    row=min((k for k in r2 if int(k['fig'])==page),key=lambda r:hypot(x-int(r['x']),y-int(r['y'])))
    second=f"({row['x']},{row['y']})"
    assert (a,b)==(int(row['Pd_round']),int(row['P_round']))
   if page==9 and color=='filled':
    row=min(r2filled,key=lambda r:hypot(x-int(r['x']),y-int(r['y'])))
    second=f"({row['x']},{row['y']})"
    assert (a,b)==(int(row['Pd_round']),int(row['P_round']))
   status='Table2' if table else 'double_read' if second else 'figure_only'
   loc=f'Fig{page-6}.{color}.{j}.'+status
   value=('>=' if color=='filled' else '<')+th
   print(loc,formula,value,round(error,2))
   audit.append([page,loc,x,y,round(pd,3),round(p,3),round(error,3),formula,second,value])
   tg,tx=table or ('','')
   rows.append(['OSTI474905','474905.pdf','10.2172/474905',page,loc,method,formula,value,tg,tx,'','C' if table else ''])
 assert all(set(T2[n])<=taken[n] for n in T2)
 for x in [5,10,15,20,25,30,35]:
  formula=f'Ni62Nb{38-x}Ta{x}'
  rows.append(['He2017NiTa','ninta1.jpg','10.1016/j.jnoncrysol.2017.07.004','','Fig1a.x'+str(x),'suction_water_cooled_Cu_mold_Ar',formula,'>=2' if x<=25 else '<2','','','',''])
 h=(folder/'primary.tsv').read_text().splitlines()[0].split('\t')
 for fname,header,content,delim in [('thresholds.tsv',h,rows,'\t'), ('symbols.csv','page,location,x,y,Pd_raw,P_raw,max_abs_rounding_at_percent,formula,reader2_xy,Dmm'.split(','),audit,',')]:
  with (folder/fname).open('w',encoding='utf8',newline='') as out:
   w=csv.writer(out,delimiter=delim,lineterminator='\n')
   w.writerow(header)
   w.writerows(content)
if __name__=='__main__':main()
