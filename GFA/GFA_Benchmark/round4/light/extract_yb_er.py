"""Prepare Yb-Zn-Mg from patent CN101736209B, and a separate reassessment of Hui et al.
Run from this directory in a copy preserving the relative evidence directories.
No models, predictions or response scores are read.
"""
import csv,json,hashlib,re,itertools
from pathlib import Path as P

def digest(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def read(p):return list(csv.DictReader(P(p).read_text(encoding='utf-8-sig').splitlines(),delimiter='\t' if p.endswith('.tsv') else ','))
def meta(p):return json.loads(P(p).read_text(encoding='utf-8-sig'))
def write(p,rows):
 with open(p,'w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n')
  w.writerow(('source','file','doi','page','location','method','formula','Dmm','Tg','Tx','Tl','temperature_unit'))
  w.writerows(rows)

reg=meta('../../registration.json')
old=meta('../../round3/design.json')
blocked=sorted(set(reg['excluded']+reg['landolt_previously_screened']+old['prior_RF_ternaries']+[r['system'] for r in read('../../round3/coverage.csv')]))
assert blocked==meta('blocked.json')
assert not set(['Mg-Yb-Zn','Al-Co-Er']) & set(blocked)
for file in ['CN101736209B.pdf','ErCN.pdf','YbWang09.pdf']:
 assert digest(file)==meta(file+'.meta.json')['sha256']
acr=read('Yb_read1.csv')
a=[(r['row'],'Yb'+r['Yb']+'Zn'+r['Zn']+'Mg'+r['Mg'],r['D'],r['Tg'],r['Tx'],r['Tm'],r['Tl']) for r in acr]
b=[tuple(r[k] for k in ['row','formula','Dmm','Tg','Tx','Tm','Tl']) for r in read('../early/Yb_reader2.csv')]
assert len(a)==17 and a==b
assert set(r[0] for r in a)==set(map(str,[1,*range(4,13),*range(22,26),31,32,38]))
rows=[]
for i,formula,d,tg,tx,tm,tl in a:
 assert sum(map(float,re.findall(r'[\d.]+',formula)))==100 and float(tg)<float(tx)<float(tm)<float(tl)
 rows.append(['CN101736209B','CN101736209B.pdf','CN101736209B',6 if int(i)<27 else 7,'T1.'+i,'injection_Cu_XRD_representative',formula,d,tg,tx,tl,'K'])
assert sum(r[7]!=t[7] for r,t in itertools.combinations(rows[:-1],2))==39
assert sum(r[7]!=t[7] for r,t in itertools.combinations(rows,2))==42
write('primary.tsv',rows[:-1])
write('yb_all.tsv',rows)
# Er, Chinese Figs.2 and 3 cross-validation against indexed English figures.
comps=[(60,12,28),(60,16,24),(60,18,22),(58,14,28),(58,16,26),(58,18,24),(58,20,22),(58,24,18),(58,22,20),(56,24,20)]
f=['Er%dAl%dCo%d'%c for c in comps]
d=['2']+8*['3']+['5']
en=meta('ErEnglishEvidence.json')
assert en['fig2']==[[x,y] for x,y in zip(f,d)]
assert en['fig3']==f[2:][::-1]
assert en['critical_quote'].find('critical diameter of 5 mm')>0
er=[['Hui11Er','ErCN.pdf',en['doi'],2813,'Fig2.trace'+str(i),'Cu_mold_XRD',formula,sign+diam,'','','',''] for i,(formula,diam,sign) in enumerate(zip(f,d,['<']*2+['>=']*7+['']),1)]
assert [(r[6],r[7]) for r in er]==[(r['formula'],r['Dmm']) for r in read('../../round3/light/er_intervals.tsv')]
write('er_recheck.tsv',er)
print('Verified 17 Yb records including #38 and 10 Er records. Independent Yb readings agree on compositions, diameters and temperatures.')
