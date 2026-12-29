"""Join the sealed R9 analyses, reconstruct the main numbers and test dependence on panel composition."""
import argparse,sys,hashlib,math
from collections import defaultdict
from statistics import fmean
from itertools import combinations
from pathlib import Path
HERE=Path(__file__).resolve().parent
VAR=('strict','blocked')
FOCUS=('H','D05_Ward','delta','D20_multi','Random')
def require(ok,info):
    if not ok:raise ValueError(info)
def equal(x,y):
    require((x in ('',None) and y in ('',None)) or
            (x not in ('',None) and y not in ('',None) and math.isclose(float(x),float(y),abs_tol=2e-10,rel_tol=2e-10)),(x,y))
def unique(rows,keys):
    d={}
    for r in rows:
        k=tuple(r[t] for t in keys.split())
        require(k not in d,k)
        d[k]=r
    return d
def run(root,check):
    root=root.resolve()
    sys.path.insert(0,str(root))
    from spatial.run import read,make_csv,eps
    from ward.fourth.src.verify_metrics import ranking
    out=HERE/'tables'
    if not check:out.mkdir(exist_ok=True)
    def emit(name,rows):make_csv(out/(name+'.csv'),rows,check)
    sources={}
    def load(name):
        p=root/(name+'.csv')
        rows=read(p)
        sources[name]=dict(table=name,rows=len(rows),sha256=hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest())
        return rows
    lab=load('results/labels')
    by=defaultdict(list)
    for r in lab:by[r['system']].append(r)
    systems=sorted(by)
    src={s:g[0]['source_group'] for s,g in by.items()}
    require(len(systems)==9 and len(set(src.values()))==7 and len(lab)==120,'R9 panel')
    require(all(len({r['series_id'] for r in g})==len({r['source_group'] for r in g})==1 for g in by.values()),'one series per system')
    measured={s:[float(r['low']) for r in g] for s,g in by.items()}
    require(sum(sum(t>=5 for t in y) for y in measured.values())==9 and
            {s for s,y in measured.items() if max(y)>=5}=={'Al-Co-Ho','Ce-Cu-Ga'},'large diameters')
    summary=unique(load('all_rounds/summary'),'variant model_id')
    saved=unique(load('all_rounds/by_system'),'variant model_id system')
    meta=unique(load('unified/tables/methods'),'variant model_id')
    lineage=unique(load('evidence/tables/variants'),'variant predictor')
    registry=load('evidence/tables/coverage')
    require(len(registry)==34 and sum(int(r['variants'])>0 for r in registry)==23 and
            sum(int(r['strict_full_mm'])>0 for r in registry)==20,'registry')
    require(summary.keys()==meta.keys()==lineage.keys() and len(summary)==166,'union')
    pred=unique(load('all_rounds/predictions'),'variant model_id obs_id')
    require(len(pred)==19920 and sum(bool(r['score']) for r in pred.values())==19273,'scores')
    threshold=unique(load('tail/tables/threshold'),'variant model_id field')
    panel=unique(load('design/tables/panels'),'variant model_id panel')
    areas=unique([r for r in load('spatial/tables/summary') if
                  (r['mode'],r['cells'],r['q'],r['threshold'])==('area','40000','0.2','5')],'model_id')
    keep=unique([r for r in load('spatial/tables/by_system') if
                 (r['mode'],r['cells'],r['q'],r['threshold'])==('area','40000','0.2','5')],'model_id system')
    values={};combined=[];full=[]
    for (v,m),q in sorted(summary.items()):
        if v not in VAR:continue
        ids=[]
        tp=fn=fp=0
        for s in systems:
            y=measured[s]
            g=[pred[v,m,r['obs_id']] for r in by[s]]
            k=v,m,s
            if any(not r['score'] for r in g):
                require(k not in saved,k)
                continue
            x=[float(r['score']) for r in g]
            z=ranking(y,x,eps(m))[0]
            a=[float(r['pred_mm']) for r in g if r['pred_mm']]
            z['mae']=None
            if len(a)==len(y):
                z['mae']=fmean(abs(t-p) for t,p in zip(y,a))
                tp+=sum(t>=5 and p>=5 for t,p in zip(y,a))
                fn+=sum(t>=5 and p<5 for t,p in zip(y,a))
                fp+=sum(t<5 and p>=5 for t,p in zip(y,a))
            for metric in ('C','hit2','best2','regret2','mae','pairs'):equal(z[metric],saved[k][metric])
            values[k]=z
            ids.append(s)
        info=meta[v,m];e=lineage[v,m]
        require(int(q['systems'])==len(ids) and (q['full']=='True')==(len(ids)==9),'systems')
        a=areas.get((m,),{}) if v=='strict' else {}
        rec=dict(variant=v,model_id=m,entry=e['entry'],role=info['role'],gate=info['gate'],
                 method_id=info['registry_id'],implementation=info['implementation'],registry_confirmation=info['confirmation'],stages=e['stages'],
                 systems=len(ids),points=int(q['points']),complete_points=int(q['complete_points']),n_mm=int(e['n_mm']))
        for metric in ('C','hit2','best2','regret2','mae'):
            data={s:values[v,m,s][metric] for s in ids if values[v,m,s][metric]!=None}
            val=fmean(data.values()) if data else None
            equal(val,q[metric])
            rec[metric]=val
            same_source=sorted({src[s] for s in data})
            other=fmean(fmean(data[s] for s in data if src[s]==j) for j in same_source) if data else None
            equal(other,panel[v,m,'all']['source_'+metric])
            rec['source_'+metric]=other
        if rec['n_mm']==120:
            require(len(ids)==9 and tp+fn==9,(v,m))
            for k,n in [('tp',tp),('fn',fn),('fp',fp)]:equal(n,threshold[v,m,'pred_mm'][k])
            full.append((v,m))
        rec.update(tp5=tp if rec['n_mm']==120 else None,fp5=fp if rec['n_mm']==120 else None,
                   area_systems=a.get('systems'),area_positive_systems=a.get('positive'),
                   area_R_macro=a.get('macro_R'),area_R_pooled=a.get('pooled_R'),area_U_positive=a.get('U_positive'))
        combined.append(rec)
    require(len(combined)==156 and len(values)==sum(r['variant'] in VAR for r in saved.values()),'coverage')
    require([sum(t==v for t,m in full) for v in VAR]==[73,71] and
            all(r['tp5']==0 for r in combined if r['variant']=='strict' and r['n_mm']==120),'5 mm threshold')
    emit('methods',combined)
    # Compare both objectives separately. No ranking by a composite score.
    system_rows=[]
    for s in systems:
        y=measured[s]
        best=[max(a,b) for a,b in combinations(y,2)]
        r=values['strict','Random',s]
        equal(fmean(best),r['best2'])
        equal(best.count(max(y))/len(best),r['hit2'])
        rec=dict(system=s,source_group=src[s],n=len(y),pairs=r['pairs'],observed_max=max(y),
                 n_ge5=sum(a>=5 for a in y),leaders=y.count(max(y)))
        for m in FOCUS:
            a=values['strict',m,s]
            for k in ('mae','C','hit2','best2'):rec[m+'_'+k]=a[k]
            for k in ('U','R'):rec[m+'_area_'+k]=keep[m,s][k]
        system_rows.append(rec)
    require(sum(r['pairs'] for r in system_rows)==641,'pairs')
    emit('systems',system_rows)
    trade=[];counts=[]
    for v,m in full:
        if v!='strict':continue
        for weight in ('system','source_group'):
            blocks={s:s if weight=='system' else src[s] for s in systems}
            for omit in ['',*sorted(set(blocks.values()))]:
                remain=sorted(set(blocks.values())-{omit})
                def avg(method,k):
                    return fmean(fmean(values[v,method,s][k] for s in systems if blocks[s]==j) for j in remain)
                mae=avg('H','mae')-avg(m,'mae')
                gain=avg(m,'best2')-avg('Random','best2')
                record=dict(model_id=m,role=meta[v,m]['role'],gate=meta[v,m]['gate'],weight=weight,omit=omit,
                         n=len(remain),lower_mae_vs_H_mm=mae,better_pair_vs_random_mm=gain,
                         hit2_vs_random=avg(m,'hit2')-avg('Random','hit2'),C_vs_H=avg(m,'C')-avg('H','C'),
                         both=mae>1e-12 and gain>1e-12)
                trade.append(record)
    for weight in ('system','source_group'):
        for group in ('all_mm','eligible','literature'):
            rows=[r for r in trade if r['weight']==weight and
                  (group=='all_mm' or (r['gate']=='eligible' and (group=='eligible' or r['role']=='literature')))]
            a=[r for r in rows if not r['omit']]
            ok=[r['model_id'] for r in a if r['both']]
            stable=[m for m in ok if all(t['both'] for t in rows if t['model_id']==m)]
            counts.append(dict(weight=weight,scope=group,n=len(a),
                 lower_mae_vs_H=sum(r['lower_mae_vs_H_mm']>1e-12 for r in a),
                 better_pair_vs_random=sum(r['better_pair_vs_random_mm']>1e-12 for r in a),
                 higher_hit2_vs_random=sum(r['hit2_vs_random']>1e-12 for r in a),
                 higher_C_vs_H=sum(r['C_vs_H']>1e-12 for r in a),both=len(ok),models=' '.join(sorted(ok)),
                 all_omissions=len(stable),stable_models=' '.join(sorted(stable))))
    require(len(trade)==1314 and [r['n'] for r in counts]==[73,70,30]*2,'joint panel')
    require([(r['lower_mae_vs_H'],r['better_pair_vs_random'],r['both']) for r in counts]==
           [(6,11,3),(5,10,2),(0,5,0),(17,11,5),(16,10,4),(2,5,0)],'scope checks')
    require([r['stable_models'] for r in counts]==['delta','delta','','delta','delta',''],'single omissions')
    emit('comparisons',trade);emit('counts',counts)
    strata=[]
    for m in FOCUS:
        for band,ids in [('all',systems),('at_least_one_ge5',[s for s in systems if max(measured[s])>=5]),
                         ('all_lt5',[s for s in systems if max(measured[s])<5])]:
            group=[values['strict',m,s] for s in ids]
            best=fmean(row['best2'] for row in group)
            random=fmean(values['strict','Random',s]['best2'] for s in ids)
            strata.append(dict(model_id=m,panel=band,systems=len(ids),points=sum(len(by[s]) for s in ids),
                          C=fmean(row['C'] for row in group),hit2=fmean(row['hit2'] for row in group),
                          mae=fmean(row['mae'] for row in group) if m!='Random' else None,
                          best2=best,random_best2=random,best2_gain=best-random))
    emit('subsets',strata)
    # Reconcile the key numerical claims with prior analyses, including different denominators.
    rows=[]
    def fact(name,value,expected,unit):
        equal(value,expected)
        rows.append(dict(measure=name,value=value,unit=unit))
    for m in FOCUS:
        q=areas[m,]
        positive=[r for r in system_rows if r['n_ge5']]
        fact(m+'_area_macro',fmean(float(r[m+'_area_R']) for r in positive),q['macro_R'],'fraction')
        fact(m+'_area_hits',sum(r['n_ge5']*float(r[m+'_area_R']) for r in positive),q['expected_hits'],'points')
    a=unique(load('calibration/tables/summary'),'variant model weight')['strict','delta','system']
    fact('delta_level_pct',100*float(a['level_gain'])/float(a['gain']),100*(float(a['baseline_mae'])-float(a['flat_mae']))/(float(a['baseline_mae'])-float(a['mae'])),'percent')
    decomp=unique(load('tail/tables/decomposition'),'variant model_id')
    for m in ('H','D05_Ward'):
        q=decomp['strict',m]
        fact(m+'_mae_ge5_share',float(q['contribution_ge5'])/float(q['mae_macro']),q['share_ge5'],'fraction')
    inferred=unique(load('inference/tables/paired'),'variant reference other metric unit')
    for k in ('mae','C','hit2','regret2'):
        for u in ('system','source_group'):
            r=inferred['strict','H','D05_Ward',k,u]
            name=('source_' if u=='source_group' else '')+k
            left,right=[float(panel['strict',m,'all'][name]) for m in ('H','D05_Ward')]
            fact('H_vs_Ward_'+k+'_'+u,(left-right)*(-1 if k in ('mae','regret2') else 1),r['effect'],
                 'mm' if k in ('mae','regret2') else 'fraction')
    f=[r for r in load('filter/results/paired') if r['pct']=='20']
    details=[r for r in load('filter/results/by_system') if r['pct']=='20']
    require(len(f)==9 and len(details)==81,'filter coverage')
    for r in f:
        a=[z for z in details if z['second']==r['second']]
        require(sum(int(z['k']) for z in a)==int(r['evaluations'])==29 and int(r['melts'])==18,'budget')
        for k in ('hit2','best2_mm'):
            for prefix in ('H_','random_'):equal(fmean(float(z[prefix+k]) for z in a),r[prefix+k])
            fact('filter_'+r['second']+'_'+k,float(r['H_'+k])-float(r['random_'+k]),r['delta_'+k],
                 'fraction' if k=='hit2' else 'mm')
    emit('filters',f)
    for r in load('filter_cost/tables/times'):
        if r['pct']=='20' and r['method']=='H' and r['reuse'] in ('new','predictions'):
            fact('Ward_speed_'+r['domain']+'_'+r['reuse'],float(r['direct_s'])/float(r['med_s']),r['speedup'],'ratio')
    h=unique(load('h_feature/tables/paired'),'variant weight kind metric reference')
    cases=[r for r in load('stress_h/tables/paired') if r['weight']=='system' and r['mode']=='scenario' and r['model']=='RF_BP']
    for k in ('C','hit2','best2','mae'):
        t=[r for r in cases if r['metric']==k]
        require(len(t)==13,k)
        fact('BPH_vs_BP_'+k,float(h['strict','system','triple',k,'RF_BP']['mean']),
             next(r['gain'] for r in t if r['case']=='all'),'mm' if k in ('mae','best2') else 'fraction')
        fact('BPH_favourable_'+k,sum(float(r['gain'])>1e-12 for r in t),{'C':5,'hit2':5,'best2':5,'mae':9}[k],'panels')
    emit('checks',rows)
    emit('inputs',[sources[k] for k in sorted(sources)])
    sys.path.insert(0,str(HERE))
    from render import render
    render(HERE,combined,system_rows,counts,f,check)
    print('Synthesis:',len(combined),'variants,',len(trade),'paired panel checks,',len(rows),'links,',len(sources),'inputs')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=HERE.parent)
    p.add_argument('--check',action='store_true')
    run(**vars(p.parse_args()))
