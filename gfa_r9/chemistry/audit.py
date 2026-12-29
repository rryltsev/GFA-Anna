"""Chemical support diagnostics on the frozen R9 panel. Standard library only."""
from pathlib import Path
from collections import defaultdict
from statistics import fmean,correlation
from itertools import combinations
from hashlib import sha256
import sys,argparse

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from support import read,check,same,select,select_pool,validate,profile,digest,POOLS
FILES={'coverage':'14D0E38535B61C5B466D0D79A7DBFA86E0FB6C28B64E52BB769EFCBAE175308E',
       'elements':'1BADD28BE6B854A5960A940F114E5A102EEF10978F7CE24323A41CA6FB3BF967',
       'memberships':'6AE281DF959F619FFBF0903DF0C4E9FB9062D7296EE62E7FD3226EADABB321B2',
       'points':'EC601AEB2D25A64060F44A15B0B7D5E221B72A0349C61CCD1A2B90DCFFA260B1'}

def index(rows,*cols):
    z={tuple(r[k] for k in cols):r for r in rows}
    check(len(z)==len(rows),cols)
    return z

def ranks(x):
    return [sum(b<a-1e-12 for b in x)+.5*sum(abs(a-b)<=1e-12 for b in x) for a in x]

def rho(rows,k,t):
    a,b=[ranks([r[q] for r in rows]) for q in (k,t)]
    if min(len(set(a)),len(set(b)))>1:return correlation(a,b)

def concordance(points,fixed):
    # Count pairs of observations in one system only. Distances tied to 1e-12 are excluded.
    more=less=ties=0
    for (x,d,a),(y,e,b) in combinations(points,2):
        if (fixed and d!=e) or abs(x-y)<=1e-12:continue
        if abs(a-b)<=1e-9:ties+=1
        elif (x>y)==(a>b):more+=1
        else:less+=1
    n=more+less+ties
    return n,ties,(more+.5*ties)/n if n else None

def run(root,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import make_csv
    def inp(name):
        path=HERE/'inputs'/(name+'.csv')
        check(sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()==FILES[name],name)
        return read(path)
    lab=read(root/'results/labels.csv')
    validate(lab)
    by=defaultdict(list)
    for r in lab:
        check(r['low']==r['high'] and r['units']=='mm','target')
        by[r['system']].append(r)
    systems=sorted(by)
    check((len(systems),len(lab))==(9,120),'panel')
    splits={r['fold']:r for r in read(root/'seeds/splits.csv')}
    base=('variant','pool','system')
    cv=index(inp('coverage'),*base)
    els=index(inp('elements'),*base,'term')
    pts=index(inp('points'),*base,'obs_id')
    mb=index(inp('memberships'),'variant','model','system')
    check(tuple(map(len,(cv,els,pts,mb)))==(90,540,1200,1350),'sizes')
    hashes={}
    for s in systems:
        test=by[s]
        tr=set(splits[s]['train_ids'].split())
        train=[r for r in lab if r['obs_id'] in tr]
        check(set(splits[s]['test_ids'].split())=={r['obs_id'] for r in test} and
              len(tr)==len(train)==int(splits[s]['n_train']),'split')
        check({r['obs_id'] for r in lab if r['source_group']!=test[0]['source_group']}==tr,'source')
        for name in POOLS:
            sample=select(name,train,s)
            hashes[s,name]=digest(sample)
            d,b,z=profile('strict',name,s,lab,sample)
            key=('strict',name,s)
            for tables,lookup,sub in [([d],cv,None),(b,els,'term'),(z,pts,'obs_id')]:
                for r in tables:
                    old=lookup[key+((r[sub],) if sub else ())]
                    for k,v in r.items():
                        if isinstance(v,str):check(old[k]==v,k)
                        else:same(old[k],v)
    tab=defaultdict(list)
    stats={}
    for key,c in sorted(cv.items()):
        v,p,s=key
        test=by[s]
        z=[pts[key+(r['obs_id'],)] for r in test]
        distances=[float(a['nearest']) for a in z]
        for a in z:
            check(0<=float(a['absent_fraction'])<=float(a['nearest'])+1.e-12 and
                  float(a['nearest'])<=float(a['next_source'] or 1)<=1 and
                  bool(a['next_source'])==(int(c['n_sources'])>=2),'support bounds')
        t=dict(**c,n=len(test),source=test[0]['source_group'],avg_mm=fmean(float(r['low']) for r in test),
               ge5=sum(float(r['low'])>=5 for r in test),min_tv=min(distances),max_tv=max(distances))
        for k in ('nearest','next_source','absent_fraction','single_fraction'):
            t[k]=fmean(float(a[k]) for a in z) if z[0][k] else None
        stats[key]=t;tab['support'].append(t)
    pred=index(read(root/'all_rounds/predictions.csv'),'variant','model_id','obs_id')
    ref=index(read(root/'all_rounds/by_system.csv'),'variant','model_id','system')
    full={(r['variant'],r['model_id']):r for r in read(root/'all_rounds/summary.csv')
          if r['variant'] in ('blocked','strict') and r['full']=='True' and r['mae']}
    check(len(full)==144,'models')
    for (v,m,s),rec in mb.items():
        name='GFA' if m=='D05_GFA' else select_pool(m)
        check(rec['pool']==name,m)
        f=s if v=='strict' else 'blocked'
        if name!='no_fit':
            same(rec['n_train'],cv['shared' if name=='GFA' else v,name,s]['n_train'])
        if m.startswith('D05_') and name!='GFA':check(rec['train_hash']==splits[f]['train_base_hash'],m)
        elif v=='strict' and name not in ('GFA','no_fit') and not m.startswith('M13_'):
            check(rec['train_hash']==hashes[s,name],m)
        for r in by[s]:
            a=pred[v,m,r['obs_id']]
            check(a['status']=='ok' and a['fold']==f and a['train_hash']==rec['train_hash'] and
                  a['n_train']==rec['n_train'] and a['system']==s and a['source_group']==r['source_group'],(m,s))
    details={}
    for (v,m),overall in sorted(full.items()):
        name=select_pool(m)
        # Direct formulas have no fitted support. Compare to the full reference pool as a control.
        pool='diameter' if name=='no_fit' else name
        z=[]
        for s in systems:
            key=v,pool,s
            support=stats[key]
            test=by[s]
            points=[]
            for r in test:
                oid=r['obs_id'];d=float(r['low']);a=pred[v,m,oid]
                points.append((float(pts[key+(oid,)]['nearest']),d,abs(float(a['pred_mm'])-d)))
            x=ref[v,m,s]
            mae=fmean(a for _,_,a in points)
            same(x['mae'],mae)
            t=dict(variant=v,model=m,system=s,fit=name,reference=pool,source=support['source'],
                   pair=int(support['n_pairs'])>0,n=len(test),ge5=support['ge5'],avg_mm=support['avg_mm'],
                   nearest=support['nearest'],absent=support['absent_fraction'],mae=mae,
                   delta_median=mae-float(ref[v,'Median',s]['mae']),C=float(x['C']),
                   hit2=float(x['hit2']),best2=float(x['best2']))
            for prefix,fixed in (('all',False),('equal',True)):
                n,ties,q=concordance(points,fixed)
                t[prefix+'_pairs']=n;t[prefix+'_ties']=ties;t[prefix+'_rate']=q
            z.append(t);details[v,m,s]=t;tab['errors'].append(t)
        for k in ('mae','C','hit2','best2'):same(overall[k],fmean(t[k] for t in z))
        for label,part in [('all',z),('max_lt5',[t for t in z if not t['ge5']]),
                           ('pair',[t for t in z if t['pair']]),('no_pair',[t for t in z if not t['pair']]),
                           ('no_pair_max_lt5',[t for t in z if not t['pair'] and not t['ge5']])]:
            if not part:continue
            src=sorted({t['source'] for t in part})
            u=dict(variant=v,model=m,fit=name,reference=pool,subset=label,n=sum(t['n'] for t in part),
                   systems=len(part),sources=len(src),ge5=sum(t['ge5'] for t in part))
            for k in ('nearest','absent','avg_mm','mae','delta_median','C','hit2','best2','all_rate','equal_rate'):
                good=[t for t in part if t[k] is not None]
                means=[fmean(t[k] for t in good if t['source']==a) for a in src if any(t['source']==a for t in good)]
                u[k]=fmean(t[k] for t in good) if good else None
                u[k+'_source']=fmean(means) if means else None
                if k.endswith('_rate'):
                    u[k+'_systems']=len(good)
                    u[k+'_pairs']=sum(t[k.replace('rate','pairs')] for t in good)
            for x in ('nearest','absent'):
                for y in ('mae','avg_mm','delta_median','C'):
                    u['rho_'+x+'_'+y]=rho(part,x,y) if len(part)>=5 else None
            tab['groups'].append(u)
        for drop in sorted({t['source'] for t in z}):
            part=[t for t in z if t['source']!=drop]
            u=dict(variant=v,model=m,fit=name,reference=pool,excluded=drop,systems=len(part))
            for y in ('mae','avg_mm','delta_median','C'):
                u['rho_nearest_'+y]=rho(part,'nearest',y)
            for k in ('all_rate','equal_rate'):
                vals=[t[k] for t in part if t[k] is not None]
                u[k]=fmean(vals) if vals else None
            tab['omit_source'].append(u)
    for v in ('strict','blocked'):
        for s in systems:
            left=details[v,'M09_RF16',s];right=details[v,'M09_RF16_pruned',s]
            a,b=[stats[v,k,s] for k in ('diameter','pruned')]
            same(int(a['n_pairs'])>0,int(a['n_train'])>int(b['n_train']))
            check(int(b['n_pairs'])==0 and b['nearest']>=a['nearest']-1e-12,s)
            delta=[float(pred[v,'M09_RF16_pruned',r['obs_id']]['pred_mm'])-
                   float(pred[v,'M09_RF16',r['obs_id']]['pred_mm']) for r in by[s]]
            if not left['pair']:check(all(x==0 for x in delta),s)
            t=dict(variant=v,system=s,source=a['source'],n=a['n'],pairs=a['pairs'],train_full=a['n_train'],
                   train_pruned=b['n_train'],delta_pred=fmean(delta),changed=sum(abs(x)>1e-9 for x in delta))
            for k in ('nearest','mae','C','hit2','best2'):
                t[k]=left[k];t[k+'_pruned']=right[k];t['delta_'+k]=right[k]-left[k]
            tab['ablation'].append(t)
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for k,rows in tab.items():make_csv(out/(k+'.csv'),rows,verify)
    print('OK | strict chemical distances rebuilt, 1350 memberships |',{k:len(a) for k,a in tab.items()})

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',dest='verify',action='store_true')
    run(**vars(ap.parse_args()))
