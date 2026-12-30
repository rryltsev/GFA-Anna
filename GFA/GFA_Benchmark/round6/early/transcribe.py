"""Reading of Fig. 1 by Al rows. Do not use model outputs here."""
import csv
from pathlib import Path
base=Path(__file__).parent
data={35:[(55,1),(57.5,1),(60,1)],32.5:[(55,1),(57.5,3),(60,2),(62.5,1)],
      30:[(55,1),(57.5,2),(60,3),(62.5,2)],27.5:[(60,1),(62.5,3),(65,1)],
      25:[(60,1),(62.5,2),(65,2),(67.5,1)],22.5:[(65,2),(67.5,2),(70,1)],
      20:[(65,1),(67.5,1),(70,1)]}
with open(base/'LaC_reader1.csv','x',encoding='utf8',newline='') as a,open(base/'primary.tsv','x',encoding='utf8',newline='') as b:
    fw=csv.writer(a);pw=csv.writer(b,delimiter='\t')
    fw.writerow(['La','Al','C','Dmm'])
    pw.writerow('source file doi page location method formula Dmm Tg Tx Tl temperature_unit Fig1_mm basis corroboration'.split())
    i=0
    for al,v in data.items():
        for la,m in v:
            i+=1;c=100-la-al
            f=f'La{la:g}Al{al:g}C{c:g}'
            fw.writerow([la,al,c,m])
            second=f in ('La60Al30C10','La65Al25C10')
            basis='abstract+Fig.2' if m==3 else 'Fig.1+dc_in_JNCS' if second else 'Fig.1_lower_bound'
            pw.writerow(['Zhang14LaC','LaCgr1.jpg','10.1016/j.intermet.2014.03.020','92-96',f'Fig.1.{i:02}','rod_map_XRD_3mm',f,
                m if m==3 or second else f'>={m}','','','','',m,basis,'10.1016/j.jnoncrysol.2014.05.002' if second else ''])
