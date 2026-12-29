"""Local training-set audit and chemistry summaries. Never export the external training matrices."""
from pathlib import Path
from collections import defaultdict
import argparse,csv,sys
from support import read,check,validate,profile,select,select_pool,digest,POOLS

def main(root,base,out):
    lab=read(root/'results/labels.csv')
    ext=read(base/'lit01/training_blocked.csv')
    gfa=read(base/'lit04/pool/pool.csv')
    validate(lab+ext+gfa)
    check((len(lab),len(ext),len(gfa))==(120,41,4341),'R9')
    groups={r['fold']:r for r in read(root/'seeds/splits.csv')}
    m13=read(base/'lit01/M13_fits.csv')
    g_hash={r['train_hash'] for r in read(base/'lit04/gfa_seeds.csv')}
    check(len(g_hash)==1,'GFA hash')
    check(not {r['source_group'] for r in gfa}&{r['source_group'] for r in ext+lab},'GFA sources')
    check(not any(set(s.split('-'))<=set(t.split('-')) for s in {r['system'] for r in lab+ext}
                  for t in {r['system'] for r in gfa}),'GFA supersets')
    pred=read(root/'all_rounds/predictions.csv')
    use={(r['variant'],r['model_id']) for r in read(root/'all_rounds/summary.csv')
         if r['variant'] in ('strict','blocked') and r['full']=='True' and (r['mae'] or r['model_id'] in ('X21_C','X21_R','D05_GFA'))}
    ref=defaultdict(list)
    for r in pred:
        if (r['variant'],r['model_id']) in use:ref[r['variant'],r['system'],r['model_id']].append(r)
    tables=defaultdict(list)
    def record(v,pool,s,train):
        d,e,z=profile(v,pool,s,lab,train)
        tables['coverage'].append(d);tables['elements'].extend(e);tables['points'].extend(z)
    for s in sorted({r['system'] for r in lab}):
        record('shared','GFA',s,gfa)
        record('shared','BMG',s,[r for r in gfa if r['gfa']=='BMG'])
        for v in ('strict','blocked'):
            f=s if v=='strict' else 'blocked'
            fold=groups[f];tr=set(fold['train_ids'].split())
            train=[r for r in (lab if v=='strict' else ext) if r['obs_id'] in tr]
            check(len(train)==len(tr)==int(fold['n_train']),'train IDs')
            pools={name:select(name,train,s) for name in POOLS}
            for name,a in pools.items():record(v,name,s,a)
            for mode,m in sorted(use):
                if mode!=v:continue
                rows=ref[v,s,m]
                check({r['obs_id'] for r in rows}=={r['obs_id'] for r in lab if r['system']==s},(v,s,m))
                name='GFA' if m=='D05_GFA' else select_pool(m)
                if name=='no_fit':
                    h='';n=0
                elif name=='GFA':
                    h=next(iter(g_hash));n=len(gfa)
                else:
                    a=pools[name];n=len(a);h=digest(a)
                    if m.startswith('D05_'):h=fold['train_base_hash']
                    if m.startswith('M13_'):
                        logs=[r for r in m13 if r['fold']==f and r['model_id']==m]
                        check(len(logs)==3 and all(set(r['train_ids'].split())==tr for r in logs),'M13 membership')
                        check(len({r['train_hash'] for r in logs})==1,'M13 hash')
                        h=logs[0]['train_hash']
                check(all(r['train_hash']==h and int(r['n_train'])==n and r['fold']==f for r in rows),(v,s,m,n,h))
                tables['memberships'].append(dict(variant=v,model=m,system=s,pool=name,n_train=n,train_hash=h))
    out.mkdir(exist_ok=True,parents=True)
    for name,rows in tables.items():
        with (out/(name+'.csv')).open('w',encoding='utf8',newline='') as file:
            writer=csv.DictWriter(file,rows[0],lineterminator='\n')
            writer.writeheader();writer.writerows(rows)
    print('OK | R9 pool reconstruction |',{n:len(t) for n,t in tables.items()})

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,required=True)
    ap.add_argument('--base',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    main(**vars(ap.parse_args()))
