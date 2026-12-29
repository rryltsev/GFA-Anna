"""Local regression of the independent metrics against LIT01. No benchmark updates."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from assemble import KEYS,HEADERS,parse,index,serialize,derive,validate,require
from audit import fixture

def run(lit,replay,check):
    if not __debug__:raise RuntimeError('Enable assertions')
    lit=lit.resolve()
    sys.path[:0]=[str(p) for p in (lit.parent/'local_lib',lit/'packages',lit/'src',lit.parent)]
    import dataio as io
    import metrics
    require(Path(metrics.__file__).resolve()==lit/'src/metrics.py','wrong metrics')
    results=[]
    def compare(label,cfg,d,p):
        series=metrics.by_series(p,d.set_index('obs_id'),cfg)
        tables=dict(labels=d,predictions=p,by_series=series,by_system=metrics.systems(series),summary=metrics.summary(series))
        parsed={}
        for t,df in tables.items():
            path=tmp/(t+'.csv')
            io.write(path,df)
            parsed[t]=index(parse(path.read_bytes()),KEYS[t])
        stats=validate(parsed,cfg)
        expected=derive(parsed['labels'],parsed['predictions'],cfg)
        errors=[abs(float(parsed[t][k][col])-val) for t in HEADERS for k,row in expected[t].items()
                for col,val in row.items() if isinstance(val,(float,int))]
        require(max(errors)<1e-11,label)
        results.append(dict(test_only=label,**{k:stats[k] for k in ('points','systems','series','variants','predictions',
                           'usable','series_rows','system_rows')},numeric_fields=len(errors),max_error_lt_1e_minus11=True))
        print(label,len(errors),'max abs',max(errors))
    with TemporaryDirectory() as folder:
        tmp=Path(folder)
        cfg,tables=fixture()
        frames=[]
        for name in ('labels','predictions'):
            path=tmp/(name+'.csv')
            path.write_bytes(serialize(tables[name]))
            frames.append(io.read(path))
        compare('constructed',cfg,*frames)
        cfg=io.js(replay/'base/config.json')
        require(cfg['snapshot']=='R7_FIXTURE_NOT_EVIDENCE','technical snapshot only')
        d=io.read(replay/'base/labels.csv')
        z=io.read(replay/'out/ward_seeds.csv')
        require(len(d)==135 and len(z)==2700 and d.system.nunique()==10,'technical input')
        keys='snapshot obs_id system series source_group panel fold variant model_id'.split()
        p=z.groupby(keys,as_index=False).score.mean()
        p['pred_mm']=p.score.where(p.model_id!='D05_GFA')
        p['status']='ok'
        p['reason']=''
        compare('technical_10',cfg,d,p)
        for s in ('B-Co-Mo','B-Co-W','Cu-Mg-Yb'):
            sub=d.index[d.system==s]
            require(len(sub)>=10,'technical series')
            d.loc[sub[::2],'series_id']+='_TEST_SECOND'
            p['series']=p.obs_id.map(d.set_index('obs_id').series_id)
            compare('technical_'+str(d.series_id.nunique()),cfg,d,p)
    require([r['series'] for r in results]==[3,10,11,12,13],'series counts')
    out=HERE/'local.csv'
    if check:require(out.read_bytes().replace(b'\r\n',b'\n')==serialize(results),'local regression')
    else:out.write_bytes(serialize(results))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--replay',type=Path,required=True)
    ap.add_argument('--check',action='store_true')
    run(**vars(ap.parse_args()))
