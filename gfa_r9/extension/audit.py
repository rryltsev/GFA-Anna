"""Check released aggregates, reproduce strict counts and run portable DOI and ID tests."""
from pathlib import Path
import csv,json,sys,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from guard import grouped_config,check_promotions,check,row_check,Invalid,norm

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def reject(fn,reason,*args):
    try:fn(*args)
    except Invalid as exc:check(str(exc)==reason,reason)
    else:raise ValueError(reason)

def main(root):
    labels=read(root/'results/labels.csv')
    splits={r['fold']:r for r in read(root/'seeds/splits.csv')}
    table=HERE/'tables'
    checks=read(table/'challenges.csv')
    cases={r['case']:r for r in checks}
    check(len(cases)==len(checks)==49 and all(r['passed']=='True' and r['expected']==r['guarded'] for r in checks),'cases')
    check(sum('/' in r['guarded'] for r in checks)==15,'positive')
    check(sum('/' in r['loader'] and '/' not in r['guarded'] for r in checks)==12,'earlier stop')
    check(sum('/' in r['guarded'] and r['loader']!=r['guarded'] for r in checks)==7,'changed membership')
    for r in labels:check(norm(r['originating_doi'])==r['source_group'],'R9 sources')
    check(len(labels)==120 and len({r['source_group'] for r in labels})==7,'R9')
    # Repeat the common-source count for each spelling using only published R9 metadata.
    doi=next(r['source_group'] for r in labels if r['system']=='Ag-Mg-Yb')
    for name,spelling,aliases in [
        ('plain',doi,{}),('case',' '+doi.upper()+' ',{}),('prefix','doi: '+doi,{}),
        ('resolver','https://doi.org/'+doi,{}),('encoded','https://dx.doi.org/'+doi.replace('/','%2F'),{}),
        ('nested','doi: https://doi.org/'+doi,{}),('alias','alt',{'alt':doi}),
        ('alias_chain','alt',{'alt':'preprint','preprint':doi})]:
        origins=[r['originating_doi'] for r in labels]+[spelling]
        mapping=grouped_config({'source_aliases':aliases},origins)['source_aliases']
        def lookup(v,edge):return edge.get(v.strip().lower(),v.strip().lower())
        for k,edges in (('loader',aliases),('guarded',mapping)):
            n=sum(lookup(o,edges)!=lookup(spelling,edges) for o in origins[:-1])
            check(cases['shared_'+name][k]==f'{n}/26',(name,k))
        check(lookup(spelling,mapping)==doi,'group')
    reject(grouped_config,'alias_cycle',{'source_aliases':{'a':'b','b':'a'}},[])
    reject(grouped_config,'conflicting_alias',{'source_aliases':{doi:'a','https://doi.org/'+doi:'b'}},[])
    r=dict(labels[0],location='test',method='T',first_seen='2026-12-29')
    row_check([r]);check_promotions([r],[r])
    for k,v,reason in [('first_seen','pending','first_seen'),('location','  ','location'),('open_high','1','open_bounds'),
                       ('method',' X','method_spacing'),('obs_id','a b','obs_id_spacing')]:
        reject(row_check,reason,[dict(r,**{k:v})])
    reject(row_check,'obs_id_collision',[r,r])
    for k in ('system','source_group','method','key','low','high'):
        reject(check_promotions,'external_id_collision',[dict(r,**{k:'changed'})],[r])
    by=read(table/'folds.csv')
    info=json.loads((table/'report.json').read_text(encoding='utf-8'))
    check(len(by)==info['folds']==11 and {a['fold'] for a in by}==set(splits)|{'B-Co-Mo'},'folds')
    for r in by:
        s=r['fold']
        if s=='blocked':expected=int(splits[s]['n_train'])-15,len(labels)+15,5,8
        elif s=='B-Co-Mo':expected=len(labels),15,7,1
        else:
            test=[a for a in labels if a['system']==s]
            tr={a['obs_id'] for a in labels if a['source_group']!=test[0]['source_group']}
            check(set(splits[s]['train_ids'].split())==tr,s)
            expected=len(tr)+15,len(test),7,1
        check(tuple(int(r[k]) for k in ('train','test','train_sources','test_sources'))==expected,s)
        check(all(float(r[k])==0 for k in ('shared_sources','shared_keys','shared_ids','max_score_change')),s)
        check(r['perturbed']==r['test'] and r['identical_forest']=='True' and int(r['blocked_probes'])==4,s)
    check(sum(int(r['perturbed']) for r in by)==270,'targets')
    check(info['technical_only'] and info['passed'] and info['gfa_identical_forest'],'status')
    check(info['individual']==135*2*(3*3+1) and info['sets']==8 and info['rows']==135*8,'scores')
    check(info['gfa_holdout_matches']==0 and info['identical_models']==4+11*7,'model checks')
    check((info['n_test'],info['external'],info['gfa_held_out'],info['excluded_challenges'])==(135,26,161,44),'panel')
    check(info['features']==209 and info['element_permutations']==6 and 0<=info['max_abs_feature_permutation']<1e-9,'features')
    hashes={r['train_hash'] for r in read(root/'chemistry/inputs/memberships.csv') if r['model']=='D05_GFA'}
    check(info['gfa_rows']==4341 and hashes=={info['gfa_sha256']},'upstream fit')
    print('OK | technical extension, 49 intake cases, 11 folds, 270 perturbations, 81 model checks')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--check',action='store_true',help='read-only by default')
    main(ap.parse_args().root)
