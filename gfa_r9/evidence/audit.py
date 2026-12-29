"""Public R9 model-to-publication crosswalk. Offline, no dependence on the local LIT code."""
from pathlib import Path
import csv,io,argparse,hashlib,math
from collections import Counter,defaultdict

HERE=Path(__file__).resolve().parent
def check(ok,msg):
    if not ok:raise ValueError(msg)
def read(path,sep=','):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def save(path,rows,verify):
    buf=io.StringIO()
    writer=csv.DictWriter(buf,rows[0].keys(),lineterminator='\n')
    writer.writeheader();writer.writerows(rows)
    content=buf.getvalue().encode()
    if verify:check(content==path.read_bytes().replace(b'\r\n',b'\n'),path)
    else:
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(content)

PINS={'history':'FDB6B2E95C9B45347FC159C7062799ADB1397AF09BDD4628B618C99B3A682665',
      'sources':'A264F139D8F1976144F3DBADA84A1A9B2CFDB4F7697813C8C34AAAED6BC1BF8C',
      'additional':'926F6605507FA30D49D43ACBCB5C8CBAE52A252F3F3E1E94C32BB0AF6F9DD220',
      'materials':'2F6819CB6F18D46AF1EF49405B226C7522B25716AB53EEACBA567F82FB9EBAE4',
      'checks':'C6A3D30F7F6A753CDBB307835F6F0A64F9D55245D75C743664A5CA4F52B9BBFB'}

def source(k):
    p=HERE/'inputs'/(k+'.csv')
    check(hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()==PINS[k],k)
    return read(p)

def index(rows,*keys):
    out={tuple(t[k] for k in keys):t for t in rows}
    check(len(out)==len(rows),keys)
    return out

def main(root,out,verify):
    def union(k):return read(root/'all_rounds'/(k+'.csv'))
    reg=read(root/'results/model_registry.tsv','\t')
    registry={t['model_id']:t for t in reg}
    history=index(source('history'),'stage','model_id')
    check(len(registry)==len(reg)==34 and len(history)==136,'registry')
    ready=[]
    for stage in ['lit01','lit02','lit03','lit04']:
        rows=[history[stage,k] for k in registry]
        count=Counter(t['implementation'] for t in rows)
        ready.append(dict(stage=stage,entries=len(rows),available=len(rows)-count['unavailable'],
                          **{k:count[k] for k in ('formula_verified','recipe_refit','adapted','author_weights','unavailable')}))
    check([t['available'] for t in ready]==[18,20,22,23],'evolution')
    models={}
    for k,t in registry.items():
        for field,v in history['lit04',k].items():
            if field!='stage':check(v==t[field],(k,field))
        for m in t['predictors'].split():
            check(m not in models,m)
            models[m]=k
    # Historical predictions dropped from the last list of predictors. A postprocessing control is related to X20_SR.
    extras={'M10_base':'M10','M10_mixup':'M10','M11_archive_cutmix':'M11','M11_archive_mixup':'M11',
            'M11_archive_full':'M11','gamma3_clip':'X20_SR'}
    check(set(extras).isdisjoint(models),'extra predictors')
    links={**models,**extras}
    key=('variant','model_id')
    stats=index(union('summary'),*key);lineage=index(union('lineage'),*key)
    public=index(read(root/'results/summary.csv'),*key)
    check(len(stats)==166 and stats.keys()==lineage.keys(),'union')
    check({k for k,v in lineage.items() if v['in_lit04']=='True'}==set(public),'stage 4')
    check(set(links)<={m for v,m in stats},'unmapped')
    labels={t['obs_id']:t for t in read(root/'results/labels.csv')}
    forecasts=defaultdict(dict)
    for t in union('predictions'):
        i=t['obs_id'];g=t['variant'],t['model_id']
        check(i not in forecasts[g] and labels[i]['system']==t['system'],g)
        forecasts[g][i]=t
    check(forecasts.keys()==stats.keys(),'summary')
    detail=[]
    for (v,m),r in sorted(stats.items()):
        group=v,m
        data=forecasts[group]
        check(set(data)==set(labels),group)
        fam=links.get(m,'project')
        def valid(t,k):return bool(t[k]) and math.isfinite(float(t[k]))
        def complete(k):
            ok=[i for i,t in data.items() if valid(t,k)]
            missing={t['system'] for t in data.values() if not valid(t,k)}
            return len(ok),len([i for i in ok if data[i]['system'] not in missing]),' '.join(sorted(missing))
        n,c,missing=complete('score');mm,cm,_=complete('pred_mm')
        check((n,c)==(int(r['points']),int(r['complete_points'])),group)
        check((n==120)==(r['full']=='True'),group)
        if cm==120:check(bool(r['mae']),group)
        if v.startswith('diagnostic'):role='diagnostic'
        elif v=='phase_adaptation':role='phase_only'
        elif m=='negP':role='project_reference'
        elif fam=='M12' or m=='gamma3_clip' or fam=='project':role='control_or_baseline'
        elif fam=='W14':role='failed_reference'
        elif n<120:role='partial'
        elif m=='D05_GFA':role='probability_BMG'
        elif m=='X21_C':role='conditional_probability_ge5'
        elif m=='X21_R':role='conditional_regression'
        elif m=='LMF15_mask':role='mask'
        else:role='full_prediction'
        detail.append(dict(entry=fam,variant=v,predictor=m,role=role,
            mapping='registry' if m in models else 'supplementary' if m in extras else 'project',
            stages=lineage[group]['stages'],in_lit04=group in public,points=n,complete_points=c,
            incomplete_systems=missing,n_mm=mm,complete_mm=cm,C=r['C'],hit2=r['hit2'],best2=r['best2'],mae=r['mae']))
    coverage=[]
    for k,r in registry.items():
        z=[a for a in detail if a['entry']==k]
        check(bool(z)==(r['implementation']!='unavailable'),k)
        strict=[a for a in z if a['variant']=='strict']
        coverage.append(dict(entry=k,label=r['label'],doi=r['doi'],implementation=r['implementation'],
            confirmation=r['confirmation'],independence=r['independence'],declared_points=r['points'],
            variants=len(z),strict=len(strict),strict_full=sum(a['points']==120 for a in strict),
            strict_full_mm=sum(a['complete_mm']==120 for a in strict),
            blocked=sum(a['variant']=='blocked' for a in z),
            diagnostic=sum(a['role']=='diagnostic' for a in z),phase=sum(a['role']=='phase_only' for a in z),
            first_available=next((t['stage'] for t in ready if history[t['stage'],k]['implementation']!='unavailable'),''),
            qualifiers=r['design'],predictors=' '.join(sorted({t['predictor'] for t in z}))))
    totals=[]
    for v in sorted({t['variant'] for t in detail}):
        z=[a for a in detail if a['variant']==v]
        totals.append(dict(variant=v,combinations=len(z),in_lit04=sum(a['in_lit04'] for a in z),
            registered=sum(a['entry']!='project' for a in z),entries=len({a['entry'] for a in z}-{'project'}),
            full=sum(a['points']==120 for a in z),full_mm=sum(a['complete_mm']==120 for a in z),
            full_mm_entries=len({a['entry'] for a in z if a['complete_mm']==120}-{'project'}),
            score_values=sum(a['points'] for a in z),missing_scores=sum(120-a['points'] for a in z)))
    check(sum(a['score_values'] for a in totals)==19273,'coverage')
    check(sum(a['in_lit04'] for a in totals)==76,'final')
    check(len(source('sources'))==24 and len(source('checks'))==25,'logs')
    check(Counter(t['kind'] for t in source('materials'))==dict(paper=5,partial_archive=1,oqmd=1,magpie=1,supplement=1),'files')
    extended=read(root/'results/reference_checks.csv')+source('additional')
    check(len(extended)==50 and [r['model'] for r in extended if r['status']!='reference_pass']==['W14'],'checks')
    for t in extended[44:49]:
        digits=len(t['expected'].split('.')[1])
        check(round(float(t['observed']),digits)==float(t['expected']),t)
    tables=dict(variants=detail,coverage=coverage,stages=ready,totals=totals)
    for k,z in tables.items():save(out/(k+'.csv'),z,verify)
    print('OK | 34 registry entries, 166 variants, 19920 observations with predictions or exclusions, 50 checks including W14 failure')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',dest='verify',action='store_true')
    main(**vars(ap.parse_args()))
