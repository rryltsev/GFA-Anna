"""Check the combined panel and exercise four renamed runs with deliberately artificial test data."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import argparse,sys,json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from assemble import (STAGES,KEYS,HEADERS,digest,parse,serialize,index,validate,derive,assemble,require,verify_bundle)
from expand import layout,run as expand

def fixture():
    config=dict(snapshot='TEST_ONLY',tie=1e-9)
    tables={k:[] for k in KEYS}
    for sid,s,src,n in [('A','S1','T1',5),('B','S1','T2',6),('C','S2','T1',5)]:
        for j in range(1,n+1):
            i=sid+str(j)
            tables['labels'].append(dict(obs_id=i,system=s,series_id=sid,panel='Rnew',source_group=src,
                originating_doi=src,formula='test'+i,x1=str(j/10),x2='0.1',x3=str((9-j)/10),low=str(j),high=str(j),
                open_low='0',open_high='0',units='mm',geometry='rod',target='Dmax_mm',key='test_'+i))
            for m in ('test_rank','test_partial','test_empty'):
                missing=m=='test_empty' or (m=='test_partial' and i=='B6')
                x=j if sid=='A' else 7-j if sid=='B' else (5 if j==4 else j)
                value='' if missing else str(x if m=='test_rank' else 1)
                tables['predictions'].append(dict(snapshot=config['snapshot'],fold=s,system=s,source_group=src,series=sid,
                  obs_id=i,panel='Rnew',variant='strict',model_id=m,score=value,raw_score=value,
                  pred_mm=value if m=='test_rank' else '',status='missing' if missing else 'ok',reason='test' if missing else ''))
    derived=derive(*(index(tables[t],KEYS[t]) for t in ('labels','predictions')),config)
    for t,rows in derived.items():tables[t]=parse(serialize(rows.values(),HEADERS[t].split()))
    return config,tables

def write_fixture(path,mode):
    cfg,tables=fixture()
    folders,out=layout(path,cfg['snapshot'],'new_series_03')
    hashes=[]
    for j,f in enumerate(folders):
        f.mkdir(exist_ok=False,parents=True)
        snap={'stage':j}
        if j:snap['base_manifest']=hashes[0]
        if j>=2:snap['prior_manifest']=hashes[j-1]
        if j==3 and mode=='parent':snap['prior_manifest']='0'*64
        if j==3 and mode=='config':cfg['tie']=1e-7
        data={'snapshot.json':json.dumps(snap).encode(),'config.json':json.dumps(cfg).encode()}
        for t,rows in tables.items():
            # Different sets of methods. The last stage is not the union.
            names=[('test_rank','test_partial'),('test_rank','test_empty'),('test_partial','test_empty'),('test_rank',)][j]
            subset=[dict(r) for r in rows if t=='labels' or r['model_id'] in names]
            if j%2:subset.reverse()
            if j==3 and t=='predictions' and mode=='conflict':subset[0]['score']='77'
            if j==3 and t=='predictions' and mode=='duplicate':subset.append(subset[-1])
            if j==3 and t=='predictions' and mode=='missing':subset.pop()
            if j==3 and t=='predictions' and mode=='extra':subset.append(dict(subset[-1],obs_id='unseen'))
            if j==3 and t=='labels' and mode=='panel':subset[0]['formula']='changed'
            if j==0 and t=='predictions' and mode=='fold':subset[0]['fold']='unseen'
            if j==0 and t=='predictions' and mode=='source':subset[0]['source_group']='unseen'
            if j==0 and t=='predictions' and mode=='nonfinite':subset[0]['score']='NaN'
            if j==0 and t=='predictions' and mode=='status':subset[0]['status']='missing'
            if j==0 and t=='predictions' and mode=='bad_score':subset[0]['score']='55'
            if j==0 and t=='by_system' and mode=='wrong_system':subset[0]['C']='0.123'
            if j==0 and t=='by_series' and mode=='bad_ties':subset[0]['slots']='99'
            if j==0 and t=='by_series' and mode=='missing_series':subset.pop()
            if j==0 and t=='summary' and mode=='wrong_average':subset[0]['C']='0.65'
            if j==0 and t=='summary' and mode=='extra_summary':subset.append(dict(subset[-1],model_id='unknown'))
            data[t+'.csv']=serialize(subset)
        for name,b in data.items():(f/name).write_bytes(b)
        if j==3 and mode=='unsealed':del data['summary.csv']
        manifest=''.join(digest(b)+'  '+name+'\n' for name,b in sorted(data.items())).encode()
        if j==3 and mode=='path':manifest+=b'0  ../other.csv\n'
        if j==3 and mode=='checksum':(f/'summary.csv').write_bytes(b'changed')
        (f/'manifest.sha256').write_bytes(manifest)
        hashes.append(digest(manifest))
    return folders,out

def test_fixture(tmp):
    folders,out=write_fixture(tmp/'good','good')
    result=assemble(folders,out)
    require([result[k] for k in ('points','series','systems','variants','predictions','usable')]==[16,3,2,3,48,31],'counts')
    got={r['model_id']:r for r in parse((out/'summary.csv').read_bytes())}
    lineage={r['model_id']:r for r in parse((out/'lineage.csv').read_bytes())}
    require(lineage['test_rank']['in_lit04']=='True' and lineage['test_rank']['stages']=='lit01 lit02 lit04'
            and lineage['test_partial']['in_lit04']=='False','renamed stages')
    # Manually derived controls: 10 correct, 15 wrong, then 9 correct and one tie.
    checks={'test_rank':dict(points=16,systems=2,series=3,sources=2,pairs=35,C=.725,hit2=.75,
                             micro_C=19.5/35,best2=4.25,mae=.85,mae5=1.),
            'test_partial':dict(points=15,complete_points=10,systems=2,series=2,sources=1,pairs=20,C=.5,hit2=.4,best2=4),
            'test_empty':dict(points=0,complete_points=0,systems=0,series=0,sources=0,pairs=0)}
    for m,values in checks.items():
        for k,y in values.items():require(abs(float(got[m][k])-y)<1e-12,(m,k,got[m][k],y))
    require(not got['test_partial']['mae'] and not got['test_empty']['C'] and got['test_partial']['full']=='False','partial')
    for n in ('summary','lineage','labels','by_system','by_series','predictions','inputs'):
        require((out/(n+'.csv')).is_file(),n)
    cases=[dict(case='renamed_multi_series',expected='pass',actual='pass')]
    def reject(mode,func,marker):
        try:func()
        except ValueError as err:
            require(marker in str(err),(mode,marker,str(err)))
            cases.append(dict(case=mode,expected=marker,actual=marker))
        else:raise ValueError(('unexpected acceptance',mode))
    prior=(out/'manifest.sha256').read_bytes()
    reject('overwrite',lambda:assemble(folders,out),'output already exists')
    require(prior==(out/'manifest.sha256').read_bytes(),'modified existing output')
    reject('nested',lambda:assemble(folders,folders[0]/'extra'),'nested in input')
    reject('repeated_run',lambda:assemble([folders[0]]*4,tmp/'invalid'),'four distinct runs')
    reject('old_panel',lambda:layout(tmp,'R9','tag'),'protected snapshot')
    reject('technical_panel',lambda:layout(tmp,'R7_FIXTURE_NOT_EVIDENCE','tag'),'protected snapshot')
    reject('unsafe_tag',lambda:layout(tmp,'EXP','../tag'),'snapshot or id')
    # Simulate only the external guard + four training stages, never execute a training command in the public audit.
    lab=tmp/'driver'
    config=tmp/'input.json'
    checked=tmp/'checked.json'
    config.write_text('{"snapshot":"TEST_ONLY"}',encoding='utf8')
    def guarded(command,cwd,check):
        require(command==[sys.executable,'-B',HERE.parent/'extension/guard.py','--config',config.resolve(),
                          '--out',checked.resolve(),'--lit',lab.resolve(),'--expand','new_series_03']
                and check and cwd==lab.resolve().parent,'guard call')
        checked.write_bytes(config.read_bytes())
        write_fixture(lab,'good')
    with patch('expand.subprocess.run',side_effect=guarded) as call:
        expand(config,lab,'new_series_03',checked)
        require(call.call_count==1,'guard count')
    _,bundle=layout(lab,'TEST_ONLY','new_series_03')
    require((bundle/'manifest.sha256').read_bytes()==prior,'driver output')
    cases.append(dict(case='driver_stub',expected='pass',actual='pass'))
    reject('no_rerun',lambda:expand(config,lab,'new_series_03',checked),'already exists')
    (bundle/'summary.csv').write_bytes(b'changed')
    reject('edited_bundle',lambda:verify_bundle(bundle),'bundle checksum')
    for mode,marker in dict(parent='broken parent chain',config='configuration mismatch',conflict='conflict',
            duplicate='duplicate or empty key',missing='prediction grid',extra='prediction grid',panel='panel changed',
            fold='fold',source='metadata',nonfinite='nonfinite',status='status',bad_score='metric',
            wrong_system='metric',bad_ties='metric',missing_series='coverage',wrong_average='metric',
            extra_summary='coverage',unsealed='unsealed input',path='invalid manifest path',checksum='checksum').items():
        folders,out=write_fixture(tmp/mode,mode)
        reject(mode,lambda:assemble(folders,out),marker)
        require(not out.exists(),('partial output',mode))
    return cases

def run(root,check,runs):
    base=root/'all_rounds'
    paths={name:(root/'results' if name=='labels' else base)/(name+'.csv') for name in KEYS}
    data={t:index(parse(f.read_bytes()),KEYS[t]) for t,f in paths.items()}
    counts=validate(data,dict(snapshot='R9',tie=1.e-9))
    require(counts['predictions']==19920 and counts['variants']==166 and counts['usable']==19273,'R9')
    paths.update({t:base/(t+'.csv') for t in ('inputs','lineage')})
    local=parse((HERE/'local.csv').read_bytes())
    require([int(r['series']) for r in local]==[3,10,11,12,13] and
            sum(int(r['numeric_fields']) for r in local)==13711 and
            all(r['max_error_lt_1e_minus11']=='True' for r in local),'local control summary')
    with TemporaryDirectory() as folder:
        tmp=Path(folder)
        tests=test_fixture(tmp)
        if runs:
            out=tmp/'r9'
            report=assemble([runs/t for t in STAGES],out)
            require(all(report[k]==v for k,v in counts.items()),'R9 mismatch')
            require(report['verified_files']==[281,462,492,290],'file counts')
            for name,path in paths.items():
                require(path.read_bytes().replace(b'\r\n',b'\n')==(out/(name+'.csv')).read_bytes(),('R9 file',name))
            print('Local R9: 1525 files, seven identical tables')
    controls=[dict(file=f.name,rows=len(parse(f.read_bytes())),sha256=digest(f.read_bytes().replace(b'\r\n',b'\n'))) for f in paths.values()]
    for name,rows in [('tests',tests),('controls',controls)]:
        file=HERE/(name+'.csv')
        if check:require(serialize(rows)==file.read_bytes().replace(b'\r\n',b'\n'),name)
        else:file.write_bytes(serialize(rows))
    print('Assembly verified',counts,'test cases',len(tests))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--check',action='store_true')
    ap.add_argument('--runs',type=Path,help='Optional local R9 run directory')
    run(**vars(ap.parse_args()))
