import csv,sys,re,pathlib,io,collections
D=pathlib.Path(__file__).resolve().parent
cols='source file doi page location method formula Dmm Tg Tx Tl temperature_unit'.split()
def rows(name):return list(csv.DictReader((D/(name+'.tsv')).open(encoding='utf-8-sig'),delimiter='\t'))
def out(name,r,header=cols):
 with (D/(name+'.tsv')).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,header,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(r)
def row(*args):return dict(zip(cols,args))
if not (D/'patent.tsv').exists():out('patent',rows('primary'))
a=rows('patent')
ce=[row('Xu13','S0966979512003688-gr3.jpg','10.1016/j.intermet.2012.09.015','1-5','F3a+F1.x'+str(x),'diameter_XRD',f'Ce70Ga{x}Cu{30-x}',d) for x,d in zip([4,6,8,10,11,12,13,15],[3,10,10,10,8,8,3,2])]
la=[row('Gonzalez09','S0966979509001307-gr2.jpg','10.1016/j.intermet.2009.04.012','968-971','F2+F1.'+i,'induction_Ar_XRD',f,d) for i,f,d in [('4','Mg71Ni18La11',.5),('E2','Mg69Ni18La13',.5),('1','Mg65Ni20La15',.5),('5','Mg60Ni23.6La16.4',2.5),('8','Mg57Ni26La17',2),('9','Mg50Ni30La20',1)]]
out('graphs',ce+la)
out('la_three_plus',la)
out('cega_article',ce)
data="""T1
Mg76.9Ag15.4Ca7.7 1.1 1.7 125 141 432 ref13
Mg75Ag15Ca10 0.7 1 132 146 432
Mg75Ag20Ca5 0.8 1 142 155 442
Mg72.5Ag17.5Ca10 1.1 1.5 135 152 435
Mg72.5Ag20Ca7.5 0.5 - 155 167 446
Mg69.2Ag15.4Ca15.4 0.3 - - - 519 ref13
Mg70Ag20Ca10 1 1.5 143 156 439
Mg69.2Ag23.1Ca7.7 1 1.5 129 155 440 ref13
Mg70Ag25Ca5 0.5 - - - -
Mg67.5Ag22.5Ca10 0.8 1 148 162 437
Mg61.5Ag23.1Ca15.4 0.7 1 138 168 595 ref13
T2
Mg76.7Ag15.4Yb7.7 1.1 1.7 107 146 426 sum99.8_F3_Mg76.9
Mg75Ag15Yb10 0.8 1 122 146 431
Mg75Ag17.5Yb7.5 1 1.5 123 155 433
Mg72.5Ag15Yb12.5 0.5 - 147 176 478
Mg72.5Ag17.5Yb10 0.7 1 132 165 437
Mg72.5Ag20Yb7.5 1 1 109 156 434
Mg70Ag17.5Yb12.5 0.6 - - 174 460
Mg70Ag20Yb10 0.9 1 142 170 434
Mg70Ag22.5Yb7.5 1.1 1.5 129 180 436
Mg70Ag25Yb5 <0.5 - - - 513
Mg67.5Ag22.5Yb10 0.6 - 139 172 438 F3b_label_mismatch
Mg67.5Ag25Yb7.5 1 1.5 125 182 433 F3b_label_mismatch
T3
Mg75Pd15Ca10 0.5 - 117 129 534
Mg72.5Pd15Ca12.5 0.8 1 117 134 544
Mg72.5Pd17.5Ca10 1.6 2 155 174 527
Mg72.5Pd20Ca7.5 1.4 2 163 199 582
Mg72.5Pd22.5Ca5 0.7 1 186 203 620
Mg70Pd17.5Ca12.5 1.1 1.5 151 178 532
Mg70Pd20Ca10 2.4 3 168 208 586
Mg70Pd22.5Ca7.5 0.9 1 183 215 624
Mg67.5Pd22.5Ca10 1.8 2.5 200 223 625
Mg67.5Pd25Ca7.5 0.8 1 212 229 642
T4
Mg77.5Pd15Yb7.5 - 1 151 168 507
Mg75Pd17.5Yb7.5 - 1 155 178 523
Mg75Pd15Yb10 - 2 147 163 498
Mg73.75Pd16.25Yb10 - 4 149 187 506 setup_max
Mg72.5Pd20Yb7.5 - 1 169 199 569
Mg72.5Pd18.75Yb8.75 - 2 166 194 536
Mg72.5Pd17.5Yb10 - 3 155 191 513
Mg72.5Pd15Yb12.5 - 1 146 165 508
Mg70Pd20Yb10 - 1 172 208 549
Mg70Pd17.5Yb12.5 - 1 160 187 532
Mg70Pd15Yb15 - 1 145 167 528
Mg67.5Pd22.5Yb10 - 1 180 212 567
Mg67.5Pd20Yb12.5 - 1 162 185 526
Mg67.5Pd17.5Yb15 - 1 159 177 531
M1
Mg55Cu36Yb9 1.4 2 95 125 488
Mg54.5Cu27.3Yb18.2 0.9 1 115 133 496
Mg50Cu36.4Yb13.6 1.9 2.5 119 138 484
Mg50Cu30Yb20 1.1 1.5 114 132 485
Mg45.5Cu36.4Yb18.2 1.1 1.5 118 135 485 rounded_100.1
Mg44Cu40.5Yb15.5 1.6 2 120 147 580
Mg43Cu30Yb27 1.7 2 120 147 584
Mg40.8Cu36.4Yb22.9 2.5 3.5 117 138 483 rounded_100.1
Mg36.4Cu27.3Yb36.4 2.2 3 116 140 503 rounded_100.1
Mg33.4Cu33.3Yb33.3 2 2.5 118 139 502
M2
Cu45.5Mg36.4Yb18.1 2.4 3 110 139 640
Cu45.5Mg27.25Yb27.25 1.8 2.5 117 145 630
Cu45.5Mg22.7Yb31.8 0.8 1 127 152 607
Cu40.9Mg36.4Yb22.7 2.3 3 112 139 663
Cu40.9Mg31.8Yb27.3 2.2 3 120 140 637
Cu40.4Mg27.3Yb31.8 0.7 1 139 154 604 sum99.5
Cu36.4Mg36.4Yb27.2 2.2 3 117 141 556
Cu36.4Mg31.8Yb31.8 1.3 1.5 123 143 573
Cu36.4Mg27.2Yb36.4 0.8 1 133 156 470
M3
Yb70Mg10Cu20 0.6 - 136 155 472
Yb65Mg17.5Cu17.5 1.2 1.5 122 142 457
Yb60Mg20Cu20 1.9 2.5 140 158 438
Yb60Mg15Cu25 0.7 1 144 160 468
Yb60Mg13Cu27 1 1 138 158 468
Yb55Mg30Cu15 1.2 1.5 136 153 474
Yb55Mg25Cu20 1.3 1.5 146 161 475
Yb55Mg20Cu25 1.1 1.5 153 170 501
Yb55Mg15Cu30 0.4 - 158 174 625
Yb50Mg30Cu20 0.8 1 151 166 464
Yb50Mg25Cu25 0.8 1 146 169 453
Yb45Mg25Cu30 0.6 - 151 168 477
Yb40Mg30Cu30 0.8 1 142 161 462
"""
allr=[];base=[]
for line in data.splitlines():
 if len(line)==2:
  tag=line; j=int(tag[1]); i=0
  continue
 i+=1
 f,z,d,tg,tx,tl,*flags=line.split()
 if tag[0]=='T':
  meta=['Laws17','Electron_band_theory_inspired_design_of_magnesium_precious_metal_bulk_metallic_glasses_with_high_thermal_stability_and_extended_ductility.pdf','10.1038/s41598-017-03643-7',j+3,f'T{j}.{i}','vacuum_cast_rods']
 else:
  meta=['Shamlaye17','MgCuYb.pdf','10.1016/j.actamat.2017.02.013',[190,192,193][j-1],f'T{j}.{i}','suction_cast_rods']
 r=row(*meta,f,'>=4' if 'setup_max' in flags else d,*['' if t=='-' else t for t in (tg,tx,tl)],'C')
 sm=round(sum(map(float,re.findall(r'[\d.]+',f))),4)
 ok=(abs(sm-100)<.15 and 'ref13' not in flags and d!='-')
 if ok:base.append(r)
 allr.append(dict(**r,Dc_published=d,Zc_published=z,formula_sum=sm,flags='|'.join(flags),decision='keep' if ok else 'exclude'))
assert len(allr)==79 and len(base)==63,(len(allr),len(base))
out('all_mg',allr,allr[0].keys())
out('primary',base+ce+[x for x in la if x['location']!='F2+F1.8'])
out('primary_mg',base)
print(collections.Counter('-'.join(sorted(re.findall('[A-Z][a-z]*',r['formula']))) for r in rows('primary')))

