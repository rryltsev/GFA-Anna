"""CN108977737A, Table 1. Diameters are demonstrated, not upper limits."""
import csv
fields=next(csv.reader(open("primary.tsv",encoding="utf-8-sig"),delimiter="\t"))
rows=[
 (1,"Ir25Ni35Ta40",2,1078.8,1166.4),
 (2,"Ir30Ni30Ta40",2,1122.5,1213.1),
 (3,"Ir35Ni25Ta40",2,1156.1,1259.5),
 (4,"Ir35Ni30Ta35",2,1120.7,1193.5),
 (7,"Ir33Ni28Ta39",3,1125.1,1215.5),
 (8,"Ir40Ni20Ta40",1,1200.5,1250.5),
 (25,"Ir20Ni40Ta40",2,1012.2,1085.7)]
with open("supplemented.tsv","w",encoding="utf-8-sig",newline="") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(fields)
 for i,formula,d,tg,tx in rows:
  w.writerow(["IrCN18","CN108977737A.pdf","CN108977737A",7 if i<25 else 8,
              f"T1.{i}","Cu_mould_suction_Ar_rod_XRD_subset",formula,f">={d}",tg,tx,"","K"])
with open("ir_superiority.tsv","w",encoding="utf-8-sig",newline="") as f:
 w=csv.writer(f,delimiter="\t")
 w.writerow(["source","other_no","other_formula","best_no","best_formula","scope","basis","xrd_in_patent"])
 for i,formula,*_ in rows:
  if i==7: continue
  w.writerow(["IrCN18",i,formula,7,"Ir33Ni28Ta39","qualitative_author_comparison","CN108977737A pp.5-6 [0044-0048]",int(i<=4)])
