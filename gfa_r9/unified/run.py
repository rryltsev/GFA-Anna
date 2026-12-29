"""Combined R9 budget and source analysis. Reuse the original LIT04 scoring functions without changing them."""
from pathlib import Path
from collections import defaultdict,Counter
from tempfile import TemporaryDirectory
from statistics import fmean
from fractions import Fraction
import argparse,csv,io,json,shutil,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import m13

PROJECT={'delta','negHR','major','minus1','minus2','minus3','plus1','plus2','plus3',
         'RF_BP','RF_BPW','RF_BPH','RF_BPfixed','gamma3_clip'}
REFIT={'M13_MLP','M13_CBNN'}
CONTROL={'Random','Median','entropy','CTRL_CNN100','CTRL_S4_RF','D05_fixed','D05_plain','D20_single',
         'M10_RF','RF_base','RF_BP','RF_BPH','RF_BPW','RF_BPfixed','M13_MLP','major',
         'minus1','minus2','minus3','plus1','plus2','plus3','gamma3_clip','Z22_clip','Z22_all'}
PROJECT_MAIN={'H','HE','H15','W','negP','B_delta_Hmix','RF','delta','negHR'}
def role(v,m):
    if v not in ('strict','blocked'):return 'diagnostic'
    if m=='X21_R':return 'conditional'
    if m in CONTROL or m.startswith('M12_'):return 'control'
    if m in PROJECT_MAIN:return 'project'
    if m in ('D05_GFA','X21_C'):return 'class_score'
    if m in ('Z23_DNN','Z23_KNN','Z23_XGB'):return 'stack_component'
    return 'literature'

def expect(ok,key):
    if not ok:raise ValueError(key)
def keyed(rows,fields):
    d={tuple(r[k] for k in fields.split()):r for r in rows}
    expect(len(d)==len(rows),fields)
    return d
def read(f):return m13.read(f)
def check_subset(before,after,fields,ignore=()):
    old=keyed(before,fields)
    new=keyed(after,fields)
    for key,r in old.items():
        q=new[key]
        for f,t in r.items():
            if f not in ignore:expect(t==q[f],(key,f,t,q[f]))
    return len(old)
def registry(data):
    # Expand only the in-memory scoring registry, preserving the original cards and files.
    rows=list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')),delimiter='\t'))
    for r in rows:
        if r['model_id']=='M13':
            r['predictors']=' '.join(m for m in r['predictors'].split() if m not in REFIT)
    for name,models,impl,conf,indep in [('R9',PROJECT,'project','internal','not_applicable'),
                                         ('M13_local',REFIT,'adapted','partial','clear')]:
        rows.append(dict(model_id=name,predictors=' '.join(sorted(models)),implementation=impl,
                         confirmation=conf,independence=indep))
    buf=io.StringIO()
    w=csv.DictWriter(buf,rows[0],delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode()
def prepare_sources(root,src):
    data={k:(root/('results' if k.endswith('tsv') else 'all_rounds')/k).read_bytes() for k in src.INPUT}
    data['model_registry.tsv']=registry(data['model_registry.tsv'])
    panel,sources,methods,scores,details,use=src.prepare(data)
    for r in methods:
        v,m=r['variant'],r['model_id']
        r['role']=role(v,m)
        if r['role']=='conditional':
            r['gate']='conditional_on_known_ge5'
            r['eligible_metrics']=''
            for metric in src.METRICS:use.pop((v,metric,m),None)
        r['comparison_group']=('descriptive' if r['gate']!='eligible' else
                               'control' if r['role']=='control' else 'candidate')
    for r in scores+details:
        if r['model_id']=='X21_R':r['tested']=False
    expect(all('not_registered' not in r['gate'] for r in methods if r['variant'] in src.VARIANTS),'unknown method')
    contrasts,drops,families=src.compare(panel,sources,use)
    src.direct_check(contrasts,drops)
    return methods,scores,details,contrasts,drops,families

def historical(root,src,scores,details,contrasts,drops):
    old=root/'sources/tables'
    header='variant metric reference other'
    prev=keyed(read(old/'contrasts.csv'),header)
    current=keyed(contrasts,header)
    expect(set(prev)<=set(current), 'missing old contrasts')
    added=defaultdict(list)
    counts={}
    for key,r in current.items():
        r['prior_contrast']=key in prev
        r['p_holm_lit04_family']=r['p_holm_lit04_all']=r['p_holm_added_family']=None
        if key in prev:
            o=prev[key]
            r['p_holm_lit04_family']=float(o['p_holm_family'])
            r['p_holm_lit04_all']=float(o['p_holm_all'])
        else:added[r['variant'],r['metric'],r['family']].append(r)
    for k,rows in added.items():src.holm(rows,'p_holm_added_family')
    for name,rows,fields,ignore in [
        ('equal_sources',scores,'variant model_id metric',()),
        ('source_scores',details,'variant model_id metric source_group',()),
        ('contrasts',contrasts,header,('p_holm_family','p_holm_all')),
        ('source_omissions',drops,header+' source_group',())]:
        now=src.parse(src.encode(rows),'data.csv')
        counts[name]=check_subset(read(old/(name+'.csv')),now,fields,ignore)
    for key,o in prev.items():
        if o['family'] in ['H_protocol','Ward_controls','Ward_external']:
            src.same(current[key]['p_holm_family'],o['p_holm_family'],key)
    return counts

def budgets(root,work,a,v):
    inp=work/'input'
    raw=work/'output'
    inp.mkdir()
    raw.mkdir()
    for k in a.INPUTS:shutil.copyfile(root/('results' if k=='labels.csv' else 'all_rounds')/k,inp/k)
    files=a.build(inp)
    for k,b in files.items():(raw/k).write_bytes(b)
    v.run(inp,raw) # independent dynamic program, enumeration and complete reverse-order rerun
    data={f.stem:read(f) for f in raw.glob('*.csv')}
    stats=json.loads((raw/'verification.json').read_text())
    stats.pop('script_sha256')
    original=root/'budgets/results'
    same_counts={}
    panels={r['included']:r['panel'] for r in data['panels']}
    replacements={r['panel']:panels[r['included']] for r in read(original/'panels.csv')}
    for name,fields in [('full','panel variant model_id budget'),('common','panel variant model_id budget'),
                         ('candidates','obs_id'),('by_system','variant model_id system budget'),
                         ('coverage','variant model_id'),('hit2_check','variant model_id'),
                         ('tie_changes','variant model_id system')]:
        prev=read(original/(name+'.csv'))
        for r in prev:
            for k in ['panel','native_panel']:
                if k in r:r[k]=replacements[r[k]]
        same_counts[name]=check_subset(prev,data[name],fields)
    for i,r in enumerate(data['hit2_check']):
        data['hit2_check'][i]={k.replace('lit04_','input_'):t for k,t in r.items()}
    return data,stats,same_counts
def budget_views(data,methods,src):
    byid={(r['variant'],r['model_id']):r for r in methods}
    rolemap={k:(r['role'],r['comparison_group']) for k,r in byid.items()}
    rolemap['reference','uniform']=('random_reference','reference')
    groups=defaultdict(list)
    for r in data['full']+data['common']:
        r['role'],r['comparison_group']=rolemap[r['variant'],r['model_id']]
        if r['panel']=='full' and r['comparison_group'] in ('control','candidate'):
            groups[r['variant'],r['budget'],r['comparison_group']].append(r)
    # All models and controls remain visible. Only complete, eligible rows enter these two sets.
    leaders=[]
    for (var,bud,category),rows in sorted(groups.items()):
        d=dict(variant=var,budget=bud,comparison_group=category,n=len(rows),total_k=rows[0]['total_k'])
        for metric in ('best_mm','hit','share'):
            x=max(float(r[metric]) for r in rows)
            d[metric]=x
            d[metric+'_models']=' '.join(r['model_id'] for r in rows if abs(float(r[metric])-x)<1e-12)
        leaders.append(d)
    details=keyed(data['by_system'],'variant model_id system budget')
    sources={r['system']:r['source_group'] for r in data['candidates']}
    gains=[]
    for r in data['full']:
        v,m,b=r['variant'],r['model_id'],r['budget']
        if v not in src.VARIANTS:continue
        d=dict(variant=v,model_id=m,budget=b,role=r['role'],comparison_group=r['comparison_group'])
        for metric,suffix,key in [('best_mm','mm','gain_mm'),('hit','hit','gain_hit')]:
            delta={sy:float(details[v,m,sy,b][metric])-float(details['reference','uniform',sy,b][metric]) for sy in sources}
            blocks={group:fmean(z for s,z in delta.items() if sources[s]==group) for group in sorted(set(sources.values()))}
            vals=[fmean(z for s,z in blocks.items() if s!=g) for g in blocks]
            src.same(fmean(delta.values()),r[key],(v,m,b,key))
            d['system_'+suffix]=fmean(delta.values())
            d['source_'+suffix]=fmean(blocks.values())
            d['min_omit_'+suffix]=min(vals)
            d['max_omit_'+suffix]=max(vals)
            d['wins_'+suffix]=sum(x>1e-12 for x in blocks.values())
            d['losses_'+suffix]=sum(x< -1e-12 for x in blocks.values())
            d['others7_'+suffix]=fmean(z for s,z in delta.items() if s not in ('Al-Co-Ho','Ce-Cu-Ga'))
        gains.append(d)
    return leaders,gains
def main(root,out,check):
    if not __debug__:raise ValueError('Run with Python assertions enabled')
    sys.path[:0]=[str(root/'budgets'),str(root/'sources')]
    import analyze as a,verify as v,sources as src
    m13.verify(root,HERE/'refits.csv')
    with TemporaryDirectory(prefix='r9_union_') as tmp:
        data,stats,old_budget=budgets(root,Path(tmp),a,v)
    methods,scores,details,contrasts,drops,families=prepare_sources(root,src)
    old_source=historical(root,src,scores,details,contrasts,drops)
    leaders,gains=budget_views(data,methods,src)
    external=keyed(data['coverage'],'variant model_id')
    for r in methods:
        h=external[r['variant'],r['model_id']]
        r['panel']=h['native_panel']
        r['missing_systems']=h['missing_systems']
    tables={k:data[k] for k in ['full','common','panels','by_system','hit2_check','tie_changes']}
    tables.update(methods=methods,leaders=leaders,gains=gains,equal_sources=scores,contrasts=contrasts,
                  source_omissions=drops,families=families,source_scores=details)
    analysis=dict(rows={k:len(rows) for k,rows in tables.items()},reconciled_budgets=old_budget,
        reconciled_source_results=old_source,verification=stats,
        n_new_contrasts=sum(not r['prior_contrast'] for r in contrasts),
        raw_005=sum(r['p_exact']<=Fraction(1,20) for r in contrasts),
        family_005=sum(r['p_holm_family']<=Fraction(1,20) for r in contrasts),
        global_005=sum(r['p_holm_all']<=Fraction(1,20) for r in contrasts),
        extra_005=sum(r['p_holm_added_family']<=Fraction(1,20) for r in contrasts if not r['prior_contrast']),
        weighting_reversals=sum(r['weighting_reversal'] for r in contrasts),
        omission_reversals=sum(r['reversals']>0 for r in contrasts))
    products={k+'.csv':src.encode(rows) for k,rows in tables.items()}
    products['audit.json']=(json.dumps(analysis,indent=2,sort_keys=True)+'\n').encode()
    if not check:out.mkdir(exist_ok=True,parents=True)
    for k,b in products.items():
        if check:expect((out/k).read_bytes()==b,('changed',k))
        else:(out/k).write_bytes(b)
    print('OK | R9 combined |',analysis['rows'],'| new contrasts',analysis['n_new_contrasts'])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=HERE.parent)
    p.add_argument('--out',type=Path,default=HERE/'tables')
    p.add_argument('--check',action='store_true')
    opts=p.parse_args()
    main(opts.root.resolve(),opts.out,opts.check)
