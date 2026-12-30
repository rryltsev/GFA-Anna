"""R21 check. Run here with Python 3.10+ and no network."""
from pathlib import Path as P
import gzip,csv,collections,re,json,hashlib,statistics

def dump(name,fields,rows):
    with open(name,'w',encoding='utf8',newline='') as o:
        w=csv.writer(o)
        w.writerow(fields.split())
        w.writerows(rows)

def system(f):
    return '-'.join(sorted(set(re.findall('[A-Z][a-z]?',f))))

def nonzero(f):
    return '-'.join(sorted({s for s,m in re.findall('([A-Z][a-z]?)([0-9.]*)',f) if float(m or 1)>0}))

r21=P('../../catalog/r21_features_trainset_all.csv')
rawp=P('../../../raw/glass_ternary_landolt.json.gz')
raw=json.loads(gzip.open(rawp).read())['data']
d=collections.defaultdict(list)
for i,(f,phase,proc,gfa) in enumerate(raw):
    d[f].append((i,phase,proc,gfa))
rows=list(csv.reader(r21.open(encoding='utf-8-sig')))
targets=('C-Co-W','C-Ni-Si','Al-Fe-Ni')
cross=[]
near=[]
confirmed=[]
# Hand-transcribed Table 1 p.112 of Zhao et al., 10.1016/j.jmst.2021.01.042
tab={'Co55Ta10B35':(1,966,1038,1442,1520),
     'Co55Ta10B33Si2':(3,920,988,1362,1384),
     'Co55Ta10B30Si5':(3,890,949,1290,1313),
     'Co63Ta10B25Si2':(4,870,918,1370,1398)}
for i,row in enumerate(rows,1):
    if i==1:continue
    idx,f,di=row[:3]
    s=system(f)
    if nonzero(f) in (*targets,'B-Co-Hf'):
        assert nonzero(f)==s
    if s in targets:
        assert di in ('0','0.1','0.2'),(i,s,f,di)
    if s in targets:
        m=[r for r in d[f] if r[2]=='meltspin']
        assert m and all(r[2]=='meltspin' for r in m)
        average=statistics.mean(set(0.2*r[3] for r in m))
        assert float(di)==average
        cross.append([i,idx,s,f,di,*['|'.join(map(str,j)) for j in zip(*m)],average,nonzero(f)])
    if 6225<=i<=6256:
        near.append([i,idx,s,f,di,int(f in tab)])
        if f in tab:
            assert float(di)==tab[f][0]
            confirmed.append([i,idx,s,f,*tab[f]])
assert len(confirmed)==4 and len(cross)==140 and sum(r[4]=="0.1" for r in cross)==8
assert sum(r[4]=="0.2" for r in cross)==16
assert [i for i,r in enumerate(rows,1) if system(r[1])=='B-Co-Hf']==[6249]
assert sum(r[-1]!=r[2] for r in cross)==4 and all(r[4]=='0' for r in cross if r[-1]!=r[2])
dump('ribbon_crosswalk.csv','R21_csv_line R21_index nominal_system formula R21_Dmax landolt_indices_0based phases processing gfa average_distinct_proxy_labels system',cross)
dump('neighbor_check.csv','R21_csv_line R21_index system formula Dmm Tg_K Tx_K Tm_K Tl_K',confirmed)
dump('r21_nearby.csv','R21_csv_line R21_index system formula R21_Dmax matched_Zhao_Table1',near)
print(collections.Counter((r[-1],r[4]) for r in cross))
print({s:s in json.loads(P('blocked.json').read_text()) for s in (*targets,'B-Co-Hf','B-Co-Ta')})
print("Other protocols ignored:",[r for r in raw if system(r[0]) in targets and r[2]!='meltspin' and r[0] in {k[3] for k in cross}])
P('input_hashes.json').write_text(json.dumps({str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [r21,rawp,P('GongPS.pdf'),P('Zhao.pdf'),P('blocked.json')]},indent=2))
