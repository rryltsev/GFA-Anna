"""Design strata of the frozen R9 union. Only reaggregation, no refitting. Python 3.10+."""
import argparse,sys,csv,math,hashlib
from pathlib import Path
from fractions import Fraction
from itertools import combinations
from collections import defaultdict
from statistics import fmean

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from plot import figure
LAW='10.1038/s41598-017-03643-7'
SHAM='10.1016/j.actamat.2017.02.013'
CORE=('all','packing','other')
STATS=('C','hit2','best2','regret2','mae','hit_gain','mm_gain')
CHECKS=('points','complete_points','systems','series','sources','pairs','full','micro_C')+STATS[:5]
def check(ok,context):
    if not ok:raise ValueError(context)
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream))
def eq(a,b):
    if a in ('',None) or b in ('',None):check(a in ('',None) and b in ('',None),(a,b))
    elif str(a) in ('True','False'):check(str(a)==str(b),(a,b))
    else:check(abs(float(a)-float(b))<1e-10,(a,b))
def hull_fraction(rows):
    # In the (x1,x2) plane the full simplex has area 1/2. Work with exact normalized ratios.
    xy=[]
    for r in rows:
        system,*u=r['key'].split('|')
        x,y,z=map(Fraction,u)
        check(system==r['system'] and x+y+z==1 and min(x,y,z)>0,'composition')
        xy.append((x,y))
    def cross(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    def half(seq):
        q=[]
        for p in seq:
            while len(q)>1 and cross(q[-2],q[-1],p)<=0:q.pop()
            q.append(p)
        return q[:-1]
    v=half(sorted(xy))+half(sorted(xy,reverse=True))
    return float(abs(sum(x*b-y*a for (x,y),(a,b) in zip(v,v[1:]+v[:1]))))
def compare(t,ref):
    for k in CHECKS:
        try:eq(t[k],ref[k])
        except ValueError as err:raise ValueError((ref['model_id'],ref.get('panel','all'),k,t[k],ref[k])) from err
def check_stage(path,scores):
    rows=[r for r in read(path) if r['panel'] in CORE]
    for r in rows:compare(scores[r['variant'],r['model_id'],r['panel']],r)
    return len(rows)

def main(root,out,verify,lit):
    sys.path.insert(0,str(root))
    from spatial.run import make_csv
    if not verify:out.mkdir(parents=True,exist_ok=True)
    def emit(key,rows):make_csv(out/(key+'.csv'),rows,verify)
    lab=read(root/'results/labels.csv')
    syslist=sorted({r['system'] for r in lab})
    by={s:[r for r in lab if r['system']==s] for s in syslist}
    src={s:by[s][0]['source_group'] for s in syslist}
    law=[s for s in syslist if src[s]==LAW]
    other=[s for s in syslist if src[s] not in (LAW,SHAM)]
    design=[s for s in syslist if s not in other]
    check(law==['Ag-Mg-Yb','Ca-Mg-Pd','Mg-Pd-Yb'] and set(design)-set(law)=={'Cu-Mg-Yb'},'design')
    check(len(syslist)==9 and len(lab)==120 and len(set(src.values()))==7,'panel')
    geo=[];values={};ncomp={}
    for s,g in by.items():
        check(len({r['series_id'] for r in g})==len({r['source_group'] for r in g})==1,s)
        y=values[s]=[float(t['low']) for t in g]
        pairs=ncomp[s]=sum(a!=b for a,b in combinations(y,2))
        fixed=[el for j,el in enumerate(s.split('-')) if len({t['key'].split('|')[j+1] for t in g})==1]
        draw=[max(a,b) for a,b in combinations(y,2)]
        geo.append(dict(system=s,source=src[s],panel='packing' if s in design else 'other',n=len(g),pairs=pairs,
                        Mg=int('Mg' in s.split('-')),Yb=int('Yb' in s.split('-')),fixed=' '.join(fixed),
                        hull_pct=100*hull_fraction(g),minimum=min(y),maximum=max(y),leaders=y.count(max(y)),
                        ge5=sum(a>=5 for a in y),random_hit2=draw.count(max(y))/len(draw),random_best2=fmean(draw)))
    emit('geometry',geo)
    geometry={r['system']:r for r in geo}
    lines=[s for s in syslist if geometry[s]['hull_pct']==0]
    check(lines==['Al-C-La','Ce-Cu-Ga'],'lines')
    panels=dict(all=syslist,packing=design,other=other,laws=law,shamlaye=['Cu-Mg-Yb'],
                packing_plus_B=sorted(design+['B-Co-W']),other_without_B=[s for s in other if s!='B-Co-W'],
                other_without_lines=[s for s in other if s not in lines],
                other_without_ge5=[s for s in other if not geometry[s]['ge5']])
    levels=[]
    for name,subset in panels.items():
        block=[geometry[s] for s in subset]
        levels.append(dict(panel=name,systems=len(block),sources=len({r['source'] for r in block}),
                      **{k:sum(r[k] for r in block) for k in ['n','pairs','Mg','Yb','ge5']},
                      **{k:fmean(r[k] for r in block) for k in ['maximum','random_hit2','random_best2']},
                      members=' '.join(subset)))
    check([(r['n'],r['pairs'],r['ge5']) for r in levels[:3]]==[(120,641,9),(57,383,0),(63,258,9)],'sizes')
    emit('groups',levels)
    meta={(r['variant'],r['model_id']):r for r in read(root/'all_rounds/summary.csv')}
    forecasts=defaultdict(dict)
    for r in read(root/'all_rounds/predictions.csv'):
        k=r['variant'],r['model_id'],r['system']
        check(r['obs_id'] not in forecasts[k],k)
        forecasts[k][r['obs_id']]=r
    saved={(r['variant'],r['model_id'],r['system']):r for r in read(root/'all_rounds/by_system.csv')}
    coverage={};per={}
    for v,m in meta:
        eps=0 if m in ('entropy','gamma1','gamma2','gamma3','gamma3_clip') else 1e-9
        for s,g in by.items():
            key=v,m,s
            sample=[forecasts[key][r['obs_id']] for r in g]
            coverage[key]=sum(bool(t['score']) for t in sample)
            if coverage[key]<len(g):
                check(key not in saved,key)
                continue
            x=[float(t['score']) for t in sample]
            y=values[s]
            check(all(map(math.isfinite,x)),key)
            pairs=list(combinations(range(len(g)),2))
            correct=sum(.5 if abs(x[i]-x[j])<=eps else float((x[i]>x[j])==(y[i]>y[j]))
                        for i,j in pairs if y[i]!=y[j])
            cut=sorted(x)[-2]
            required={i for i,a in enumerate(x) if a>cut+eps}
            d=[max(y[i],y[j]) for i,j in pairs if required<={i,j} and min(x[i],x[j])>=cut-eps]
            hit=d.count(max(y))/len(d)
            best=fmean(d)
            mae=fmean(abs(a-float(t['pred_mm'])) for a,t in zip(y,sample)) if all(t['pred_mm'] for t in sample) else None
            row=dict(C=correct/ncomp[s],hit2=hit,best2=best,regret2=max(y)-best,mae=mae,
                     hit_gain=hit-geometry[s]['random_hit2'],mm_gain=best-geometry[s]['random_best2'],correct=correct)
            for k in STATS[:5]:eq(row[k],saved[key][k])
            per[key]=row
    check(len(per)==len(saved)==1447 and len(meta)==166,'union')
    def avg(v,m,subset,k,weight='system'):
        block=defaultdict(list)
        for s in subset:
            a=per[v,m,s][k]
            if a is None:return None
            block[s if weight=='system' else src[s]].append(a)
        return fmean(fmean(g) for g in block.values()) if block else None
    main_rows={};detail=[];paired=[];swap=[];gaps=[]
    for v,m in sorted(meta):
        full=all((v,m,s) in per for s in syslist)
        for panel,subset in panels.items():
            group=[s for s in subset if (v,m,s) in per]
            pairs=sum(ncomp[s] for s in group)
            est=dict(variant=v,model_id=m,panel=panel,points=sum(coverage[v,m,s] for s in subset),
                     complete_points=sum(len(by[s]) for s in group),systems=len(group),series=len(group),
                     sources=len({src[s] for s in group}),pairs=pairs,full=group==subset,
                     micro_C=sum(per[v,m,s]['correct'] for s in group)/pairs if pairs else None,
                     **{k:avg(v,m,group,k) for k in STATS},
                     **{'source_'+k:avg(v,m,group,k,'source') for k in STATS},
                     included=' '.join(group))
            if panel=='all':compare(est,meta[v,m])
            if panel not in CORE:
                if full:detail.append(est)
                continue
            main_rows[v,m,panel]=est
            if not group:continue
            for control in ('H','negP'):
                cv='blocked' if v in ('blocked','diagnostic_blocked') else 'strict'
                for weight in ('system','source'):
                    row=dict(variant=v,model_id=m,panel=panel,control=control,control_variant=cv,
                             weight=weight,systems=len(group),full=group==subset)
                    for k in ('C','hit2','best2','mae'):
                        a,b=avg(v,m,group,k,weight),avg(cv,control,group,k,weight)
                        row['delta_'+k]=None if a is None or b is None else a-b
                    paired.append(row)
        if not full:continue
        # With the original 3+1 sources structure there are exactly six two-source groups of four systems.
        for candidate in sorted(set(syslist)-set(law)):
            a=law+[candidate]
            b=[s for s in syslist if s not in a]
            item=dict(variant=v,model_id=m,fourth=candidate,original=candidate=='Cu-Mg-Yb')
            for k in STATS:
                x,z=avg(v,m,a,k),avg(v,m,b,k)
                item['delta_'+k]=None if x is None or z is None else x-z
            swap.append(item)
        for weight,prefix in [('system',''),('source','source_')]:
            item=dict(variant=v,model_id=m,weight=weight)
            for k in STATS:
                x,z=[main_rows[v,m,name][prefix+k] for name in ('packing','other')]
                item['delta_'+k]=None if x is None or z is None else x-z
            gaps.append(item)
    for panel,expected in zip(CORE,[(53.35,57.60,51.16,53.30),(46.04,52.90,45.43,52.80),(59.19,61.36,55.74,53.69)]):
        for m,t in zip(('H','negP','W','RF'),expected):eq(round(100*main_rows['strict',m,panel]['C'],2),t)
    check(len(main_rows)==498 and len(swap)==930 and len(gaps)==310,'strata counts')
    n=check_stage(root/'results/panels.csv',main_rows)
    check(n==114,'LIT04')
    if lit:
        total=0
        for j in range(1,5):
            base=lit/'runs/R9'/f'lit0{j}'
            h={name:sha for sha,name in (r.split('  ',1) for r in (base/'manifest.sha256').read_text('utf-8-sig').splitlines() if r)}
            path=base/'panels.csv'
            check(hashlib.sha256(path.read_bytes()).hexdigest()==h['panels.csv'],j)
            total+=check_stage(path,main_rows)
        check(total==486,'LIT01-04')
        print('OK | 486 old rows checked against four private manifests')
    emit('panels',list(main_rows.values()))
    emit('sensitivity',detail)
    emit('paired',paired)
    emit('gaps',gaps)
    emit('two_sources',swap)
    stable=[]
    for v in ('strict','blocked'):
        eligible=sorted(m for u,m in meta if u==v and main_rows[v,m,'all']['full'])
        for k,base in [('C',.5),('hit_gain',0),('mm_gain',0)]:
            good=[{m for m in eligible if main_rows[v,m,name][k]>base+1e-10} for name in CORE]
            both=good[1]&good[2]
            check(both<=good[0],k)
            stable.append(dict(variant=v,metric=k,eligible=len(eligible),all_above=len(good[0]),
                          packing_above=len(good[1]),other_above=len(good[2]),both_above=len(both),
                          above_all_but_not_both=len(good[0]-both),
                          both_models=' '.join(sorted(both))))
    emit('stability',stable)
    picture=figure(geo,per)
    if verify:check(picture==(out/'two_trials.svg').read_text(encoding='utf8'),'figure')
    else:(out/'two_trials.svg').write_text(picture,encoding='utf8',newline='\n')
    print('OK | 166 variants, 498 strata, 12 controls, 1447 system scores, 114 public LIT04 controls')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--root',type=Path,default=HERE.parent)
    cli.add_argument('--lit',type=Path)
    cli.add_argument('--out',type=Path,default=HERE/'tables')
    cli.add_argument('--check',action='store_true')
    args=cli.parse_args()
    main(args.root.resolve(),args.out.resolve(),args.check,args.lit)
