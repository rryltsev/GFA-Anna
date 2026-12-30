"""Local-only integrity and duplicate tests. Python -B, no network."""
from util import *
from collections import defaultdict
from itertools import combinations

root=d.parents[2]
pin={'round9/w10/ir_regions.csv':'4e1cf009fd848680ddd75de3a3453f8b39a81f3eda3ff4982b4f27b7a185d77b',
     'round9/w10/supp/Ir1b.png':'313afd26c891905b5b249eac25b8b4e557014770b676459e5059ec512774cfdb'}
for f,h in pin.items():assert sha(root/f)==h
files=['branch_H/phases/phases.csv','branch_H/phases/partial_phases.csv','engine/data/phases.csv',
       *['round'+str(i)+'/phases/phases.csv' for i in range(3,6)],'round6/phases/compositions.csv','round6/phases/structural.csv',
       'round8/phase_points.csv','round8/phase_search/amendments.csv','round9/phase/amendments.csv']
files+=sorted(p.relative_to(root).as_posix() for p in (root/'round9').glob('w0*/phase/*.csv') if p.name in {'amendments.csv','replacements.csv','scenarios.csv','solid_solution.csv'})
files+=['round9/w10/phase/Ni-P-Ta.csv','round9/w10/phase/Nb-Ni-Sb.csv','round9/w10/phase/binary_options.csv']
systems=['Ir-Ni-Ta','Al-Fe-Gd','Al-Co-Sm']
def elements(formula):return set(re.findall('[A-Z][a-z]?',formula))
obs=defaultdict(list)
log=[]
for name in files:
    path=root/name
    old=read(path);t,b=0,0
    for row in old:
        formula=row['formula']
        for s in systems:
            key=elements(formula)
            if len(key)>1 and key<=set(s.split('-')):
                z=frac(formula,s)
                t+=int(len(key)==3);b+=int(len(key)==2)
                obs[s].append((z,name,formula))
    log.append([name,len(old),t,b,sha(path)])
assert sum(v[2] for v in log)==0
name='round9/w10/ir_regions.csv'
for row in read(root/name):
    if row['case']=='base' and row['label']:
        obs['Ir-Ni-Ta'].append((frac(row['label'],'Ir-Ni-Ta'),name,row['label']))
log.append([name,14,4,'',sha(root/name)])
save('registry.csv','path rows relevant_ternary relevant_binary sha256',log)
dups=[]
for name in ['Ir_points.csv','Ir_950.csv','Gd773.csv','Gd773_options.csv','Sm873.csv']:
    for r in read(name):
        s=r['system'];f=r['formula']
        if not f:continue
        p=frac(f,s);q=np.array([float(r['x'+e]) for e in s.split('-')])
        assert min(q)>=0 and abs(q.sum()-1)<1.e-9 and abs(p-q).max()<1.e-9
        cand=[(float(abs(x-p).max())*100,reg,f0)for x,reg,f0 in obs[s]]
        ties=sorted(set(f0 for dist,reg,f0 in cand if dist<1e-7))
        nearest=min(cand) if cand else ('','','')
        dups.append([name,s,f,' | '.join(ties),*nearest])
save('duplicates.csv','file system formula equivalent_old_formulas nearest_pp closest_registry closest_formula',dups)
assert sum(bool(r[3]) for r in dups if r[0]=='Ir_points.csv' and len(elements(r[2]))==3)==4
assert sum(bool(r[3]) for r in dups if r[0]=='Ir_950.csv')==1
assert not any(r[3] for r in dups if r[1]!='Ir-Ni-Ta' and len(elements(r[2]))==3)
for r in read('Ir_sensitivity.csv'):
    p=np.array([float(r['x'+e]) for e in ['Ir','Ni','Ta']])
    assert min(p)>=0 and abs(p.sum()-1)<1e-9
    m=next(t for t in read('Ir_ranges.csv') if t['w10_id']==r['w10_id'])
    for x,e in zip(p,['Ir','Ni','Ta']):
        assert float(m['lo'+e])-int(r['pad_pp'])/100-1.e-9<=x<=float(m['hi'+e])+int(r['pad_pp'])/100+1.e-9
ok=logs()
for f,m in ok.items():assert sha(f)==m['sha256']
save('sources.csv','path status bytes sha256 URL',[[f,m['status'],m['size'],m['sha256'],m['url']] for f,m in sorted(ok.items())])
log=[json.loads(s) for s in (d/'download.jsonl').read_text(encoding='utf8').splitlines()]
save('unavailable.csv','requested result URL',[[r['path'],r['status'],r['url']] for r in log if 'sha256' not in r])
save('manifest.csv','path bytes sha256',[[p.name,p.stat().st_size,sha(p)] for p in sorted(d.glob('*')) if p.is_file() and p.name!='manifest.csv'])
print('OK.',len(log) ,'requests,',len(ok),'retrieved files.',len(files),'earlier formula registers plus 4 Li labels. No new system admitted.')
