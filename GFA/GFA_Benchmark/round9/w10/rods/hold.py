"""Supplementary audit of nominal labels, never generates Dmax values."""
import csv
from pathlib import Path
here=Path(__file__).resolve().parent
def store(name,header,rows):
    with (here/name).open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(header.split(','))
        w.writerows(rows)
# Read Fig. 1 in panel and top-to-bottom order. Preserve separate sample and chemistry fields.
url='https://www.hplpb.com.cn/cn/article/pdf/preview/5865.pdf#page=2'
gaodata=[
 ('1a','upper','Nd-1-1','broad halo, no assigned sharp reflections','fully amorphous','Ni4NdB','79.13'),
 ('1a','middle','Nd-1-2','NiB, NdNi4B','partial','',''),
 ('1a','lower','Nd-1-3','NiB, NdNi4B, Ni, Nd','partial','',''),
 ('1b','upper','Nd-2-2','Nd2Ni17, Ni4B3, Nd3Ni13B2','partial','',''),
 ('1b','middle','Nd-2-1','Nd2Ni17, Ni4B3 (Fig. 1), Ni3B (§2.1)','partial','Ni13Nd3B2','69.37'),
 ('1b','lower','Nd-2-3','Nd2Ni17, Ni4B3, Nd3Ni13B2','partial','','')]
assert len(set(e[2] for e in gaodata))==6
store('Gao_xrd.csv','fig,row,sample_id,diameter_mm,length_mm,features,structure,inferred_formula_not_joined,inferred_undercooling_C,formula_verified,critical_size_verified,locator,url',(
     [fig,pos,sid,6,30,lines,state,potential,dt,0,0,'pp. 229–231 §1.1, §2.1–2.3, Fig. 1–3, p. 233 abstract',url]
     for fig,pos,sid,lines,state,potential,dt in gaodata))
# Undetermined identity of alloy in Fig. 1. No silent conversion to observations.
store('hold.csv','system,formula_as_reported,kind,diameter_mm,locator,reason,url,asset',[
 ['B-Nd-Ni','Ni4NdB','nominal only','6','Gao et al. 2012 pp.229,233, abstracts. Fig.2 and §2.2','Likely Nd-1-1, no explicit crosswalk. Pr listed in §1.1.',url,'HPL_5865_zh.pdf'],
 ['B-Nd-Ni','Ni13Nd3B2','nominal only','6','Gao et al. 2012 pp.229,233, abstracts. Fig.2 and §2.2','Likely Nd-2-1, no explicit crosswalk. Pr listed in §1.1.',url,'HPL_5865_zh.pdf'],
 ['Mg-Ni-Si','Mg75Ni15Si10','sample reported in indexed abstract only','3','2006, 2, pp.73–76, indexed abstract W2262585810','Cylinders 3,4,5,6,7,8 mm. At 3 mm presence of amorphous material only. Full paper and composition units missing.','https://api.openalex.org/works/W2262585810','OA_MgNiSi.json']])
