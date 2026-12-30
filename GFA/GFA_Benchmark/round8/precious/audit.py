from pathlib import Path as P
import csv, hashlib, json, itertools
from mask import blocked,strict
def tab(name,rows,fields,delim='\t'):
 with P(name).open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter=delim)
  w.writerow(fields.split());w.writerows(rows)
tab('primary.tsv',[],'source file doi page location method formula Dmm Tg Tx Tl temperature_unit')
# Fresh read from PDF p.38, checked against sheet 3 and the first publication
ag=[
 ('Pt64Ag14P22','<0.5','','','',''),
 ('Pt63.5Ag13.5P23','0.5','246.6','289.0','578.3','686.0'),
 ('Pt62.6Ag12.9P24.5','0.5','259.2','288.6','672.1','693.7'),
 ('Pt61.8Ag12.2P26','1','267.6','285.2','670.8','699.8'),
 ('Pt61.3Ag11.7P27','0.5','268.1','283.1','669.5','696.7'),
 ('Pt60.7Ag11.3P28','<0.5','','','','')]
prev=csv.DictReader(P('../../expansion/noble/primary.tsv').open(encoding='utf-8-sig'),delimiter='\t')
assert [(i['formula'],i['Dmm'],i['Tg'],i['Tx'],i['Tl']) for i in prev if i['source']=='PtUS18b' and 'Ag' in i['formula']]==[v[:4]+v[-1:] for v in ag]
assert 'Ag-P-Pt' not in strict
tab('PtAgP.tsv',[(i,*v,'US10161018B2','38/T3,T4;5/F3','37/T3/US20160340758A1') for i,v in enumerate(ag,11)],'example formula Dmm Tg_C Tx_C Ts_C Tl_C patent locators duplicate')
tab('PtSiB.tsv',[(a,f,'10.1016/j.jallcom.2016.12.017','Fig.2'+a) for a,f in zip('abcdefg','Pt75Si19B6 Pt73Si18B9 Pt72Si15B13 Pt73Si12B15 Pt71Si10B19 Pt70Si8B22 Pt71Si5B24'.split())],'panel formula doi locator')
exact=[float(d[1]) for d in ag if '<' not in d[1]]
print('Pt-Ag-P',len(ag),len(exact),sum(x!=y for x,y in itertools.combinations(exact,2)))
metadata=[json.loads(f.read_text(encoding='utf8')) for f in P('.').glob('*.meta.json')]
for m in metadata:
 if 'sha256' in m:assert hashlib.sha256(P(m['name']).read_bytes()).hexdigest()==m['sha256']
keys='name source time status size sha256 error'
tab('manifest.tsv',[[i.get(k,'') for k in keys.split()] for i in sorted(metadata,key=lambda a:a['name'])],keys)
print(len(metadata),sum('sha256' in m for m in metadata))
