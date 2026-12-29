"""Independent, standard-library validation and assembly of closed LIT01..04 runs."""
import argparse,csv,hashlib,io,json,math
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from statistics import fmean,median
from tempfile import TemporaryDirectory

STAGES=('lit01','lit02','lit03','lit04')
LABELS='obs_id panel system series_id source_group originating_doi formula x1 x2 x3 low high open_low open_high units geometry target key'.split()
KEYS={'labels':'obs_id','predictions':'variant model_id obs_id','summary':'variant model_id',
      'by_series':'variant model_id series','by_system':'variant model_id system'}
METRICS='C hit2 best2 regret2 mae rmse medae bias mae5 C_exact C_tol hit2_exact hit2_tol'.split()
COUNTS='n pairs right wrong tied'.split()
HEADERS={
    'summary':'variant model_id points complete_points systems series sources pairs full micro_C '+' '.join(METRICS),
    'by_system':'variant model_id system '+' '.join(METRICS+COUNTS)+' series source_group',
    'by_series':'variant model_id series system source_group panel observed covered full n pairs leaders right tied wrong C hit2 best2 regret2 mae rmse medae bias mae5 measured fixed boundary slots C_exact hit2_exact C_tol hit2_tol'}
def require(ok,why):
    if not ok:raise ValueError(why)
def digest(data):return hashlib.sha256(data).hexdigest()
def parse(data):
    f=csv.DictReader(io.StringIO(data.decode('utf-8-sig'),newline=''))
    require(f.fieldnames and all(f.fieldnames) and len(set(f.fieldnames))==len(f.fieldnames),'header')
    rows=list(f)
    require(all(None not in r and None not in r.values() for r in rows),'row width')
    return rows
def serialize(rows,fields=None):
    rows=list(rows)
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=fields or list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode('utf8')
def index(rows,fields):
    out={}
    for r in rows:
        k=tuple(r[f] for f in fields.split())
        require(all(k) and k not in out,('duplicate or empty key',k))
        out[k]=r
    return out
def number(x):
    z=float(x)
    require(math.isfinite(z),'nonfinite')
    return z
def mean(values):
    v=[p for p in values if p is not None]
    return fmean(v) if v else None

def sealed(folder):
    """Only consume the same bytes that were verified. Stream all other listed files."""
    manifest=(folder/'manifest.sha256').read_bytes()
    needed={t+'.csv' for t in KEYS}|{'config.json','snapshot.json'}
    seen=set()
    data={}
    for line in manifest.decode('utf-8-sig').splitlines():
        sha,name=line.split('  ',1)
        rel=Path(name)
        p=(folder/rel).resolve()
        require(not rel.is_absolute() and p.is_relative_to(folder) and p.is_file() and p not in seen,'invalid manifest path')
        seen.add(p)
        if name in needed:
            data[name]=p.read_bytes()
            actual=digest(data[name])
        else:
            h=hashlib.sha256()
            with p.open('rb') as f:
                for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
            actual=h.hexdigest()
        require(actual==sha,('checksum',name))
    require(set(data)==needed,'unsealed input')
    return data,digest(manifest),len(seen)

def rank(y,x,tol):
    pairs=[(i,j) for i,a in enumerate(y) for j,b in enumerate(y) if a<b]
    require(len(pairs)>=3,'too few informative pairs')
    right=sum(x[j]-x[i]>tol for i,j in pairs)
    tied=sum(abs(x[j]-x[i])<=tol for i,j in pairs)
    cut=sorted(x)[-2]
    top=[i for i,p in enumerate(x) if p>cut+tol]
    border=[i for i,p in enumerate(x) if abs(p-cut)<=tol]
    choices=[max(y[i] for i in (*top,*rest)) for rest in combinations(border,2-len(top))]
    require(choices,'top two')
    best=fmean(choices)
    return dict(n=len(y),pairs=len(pairs),leaders=y.count(max(y)),right=right,tied=tied,wrong=len(pairs)-right-tied,
                C=(right+.5*tied)/len(pairs),hit2=choices.count(max(y))/len(choices),best2=best,
                regret2=max(y)-best,slots=2-len(top)),top,border

def derive(labels,pred,config):
    """Compute expected fields from labels and predictions without assuming one series per system."""
    series=defaultdict(list)
    for (i,),r in labels.items():
        require(number(r['high'])==number(r['low'])>0 and r['geometry']=='rod' and r['units']=='mm',('label',i))
        require(all(r[t] for t in ('series_id','system','source_group','formula','key','panel')),('label metadata',i))
        series[r['series_id']].append(i)
    require(labels and pred,'empty panel')
    for sid,ids in series.items():
        group=[labels[i,] for i in ids]
        for key in ('system','source_group','panel','originating_doi'):
            require(len({r[key] for r in group})==1,('mixed series',sid,key))
        require(len({r['key'] for r in group})==len(ids)>=5,('series size or duplicate composition',sid))
        require(sum(number(a['low'])!=number(b['low']) for a,b in combinations(group,2))>=3,('indistinguishable',sid))
    models=sorted({k[:2] for k in pred})
    require(set(pred)=={(v,m,i) for v,m in models for (i,) in labels},'prediction grid')
    out={k:{} for k in HEADERS}
    for v,m in models:
        blocks=defaultdict(list)
        covered=complete=0
        sources=set()
        for sid,ids in series.items():
            g=[labels[i,] for i in ids]
            sample=[pred[v,m,i] for i in ids]
            for r,l in zip(sample,g):
                require(r['snapshot']==config['snapshot'] and r['series']==sid and
                        all(r[k]==l[k] for k in ('source_group','system','panel')),('metadata',m,l['obs_id']))
                if v in ('strict','blocked'):
                    require(r['fold']==(l['system'] if v=='strict' else 'blocked'),('fold',m,l['obs_id']))
                require((r['status']=='ok')==bool(r['score']) and
                        (r['score'] or (r['reason'] and not r['pred_mm'])),('status',m,l['obs_id']))
                for k in ('score','pred_mm','raw_score','p_ge5'):
                    if r.get(k):number(r[k])
            n=sum(bool(r['score']) for r in sample)
            covered+=n
            base=g[0]
            s=base['system']
            row=dict(variant=v,model_id=m,series=sid,system=s,source_group=base['source_group'],panel=base['panel'],
                     observed=len(g),covered=n,full=str(n==len(g)))
            out['by_series'][v,m,sid]=row
            if n<len(g):continue
            y=[number(r['low']) for r in g]
            x=[number(r['score']) for r in sample]
            tol=0. if m in ('gamma1','gamma2','gamma3','gamma3_clip','entropy') else number(config['tie'])
            require(tol>=0,'tie')
            z,top,border=rank(y,x,tol)
            row.update(z)
            for t,label in ((0.,'exact'),(1e-9,'tol')):
                res=z if t==tol else rank(y,x,t)[0]
                for k in ('C','hit2'):row[k+'_'+label]=res[k]
            def names(ix):return ' '.join(g[i]['formula'] for i in ix)
            row.update(measured=names(i for i,a in enumerate(y) if a==max(y)),fixed=names(top),boundary=names(border))
            if all(p['pred_mm'] for p in sample):
                err=[number(p['pred_mm'])-a for a,p in zip(y,sample)]
                row.update(mae=fmean(map(abs,err)),rmse=math.sqrt(fmean(a*a for a in err)),medae=median(map(abs,err)),
                           bias=fmean(err),mae5=mean(abs(e) for e,a in zip(err,y) if a>=5))
            blocks[s].append(row)
            sources.add(base['source_group'])
            complete+=len(y)
        systems=[]
        for s,items in blocks.items():
            u=dict(variant=v,model_id=m,system=s,series=len(items),source_group='|'.join(sorted({r['source_group'] for r in items})),
                   **{k:sum(r[k] for r in items) for k in COUNTS},**{k:mean(r.get(k) for r in items) for k in METRICS})
            out['by_system'][v,m,s]=u
            systems.append(u)
        pairs=sum(s['pairs'] for s in systems)
        out['summary'][v,m]=dict(variant=v,model_id=m,points=covered,complete_points=complete,systems=len(systems),
                        series=sum(s['series'] for s in systems),sources=len(sources),pairs=pairs,full=str(covered==len(labels)),
                        micro_C=sum(s['right']+.5*s['tied'] for s in systems)/pairs if pairs else None,
                        **{k:mean(s[k] for s in systems) for k in METRICS})
    return out

def validate(tables,config):
    expected=derive(tables['labels'],tables['predictions'],config)
    for table,ref in expected.items():
        require(tables[table].keys()==ref.keys(),('coverage',table))
        for key,desired in ref.items():
            actual=tables[table][key]
            for col in HEADERS[table].split():
                x,y=actual[col],desired.get(col)
                if col in ('fixed','measured','boundary') and y is not None:ok=Counter(x.split())==Counter(y.split())
                elif y is None:ok=x==''
                elif isinstance(y,str):ok=x==y
                else:ok=x!='' and math.isclose(number(x),y,abs_tol=2e-12,rel_tol=2e-12)
                require(ok,('metric',table,key,col,x,y))
    return dict(snapshot=config['snapshot'],points=len(tables['labels']),series=len({r['series_id'] for r in tables['labels'].values()}),
                systems=len({r['system'] for r in tables['labels'].values()}),variants=len(expected['summary']),
                predictions=len(tables['predictions']),usable=sum(bool(r['score']) for r in tables['predictions'].values()),
                series_rows=len(expected['by_series']),system_rows=len(expected['by_system']))

def verify_bundle(folder):
    names=[name+'.csv' for name in (*KEYS,'inputs','lineage')]+['audit.json']
    data={n:(folder/n).read_bytes() for n in names}
    expected=''.join(digest(data[n])+'  '+n+'\n' for n in sorted(data))
    require(expected==(folder/'manifest.sha256').read_text(encoding='utf8'),'bundle checksum')
    tables={name:index(parse(data[name+'.csv']),fields) for name,fields in KEYS.items()}
    report=json.loads(data['audit.json'])
    counts=validate(tables,report)
    require(all(report[k]==v for k,v in counts.items()),'bundle counts')
    stages=index(parse(data['lineage.csv']),'variant model_id')
    require(stages.keys()==tables['summary'].keys(),'lineage')
    for entry in stages.values():
        tags=entry['stages'].split()
        require(tags and tags==[s for s in STAGES if s in tags] and
                entry['in_lit04']==str(STAGES[-1] in tags),'stage membership')
    inputs=index(parse(data['inputs.csv']),'stage table')
    require(len(inputs)==4*len(KEYS),'input count')
    for stage in STAGES:
        for name,tab in tables.items():
            seen=[STAGES if name=='labels' else stages[k[:2]]['stages'].split() for k in tab]
            n=sum(stage in tags for tags in seen)
            added=sum(stage==tags[0] for tags in seen)
            totals=inputs[stage,name]
            require([int(totals[k]) for k in ('rows','added','repeated')]==[n,added,n-added],'input totals')
    return report

def assemble(inputs,out):
    folders=[p.resolve() for p in inputs]
    require(len(set(folders))==len(folders)==4,'four distinct runs')
    require(not out.exists() and not out.is_symlink(),'output already exists')
    require(not any(out.resolve().is_relative_to(p) for p in folders),'nested in input')
    union={name:{} for name in KEYS}
    stages=defaultdict(list)
    hashes=[]
    audit=[];counts=[]
    for j,(stage,folder) in enumerate(zip(STAGES,folders)):
        raw,h,n=sealed(folder)
        cfg=json.loads(raw['config.json'].decode('utf-8-sig'))
        snap=json.loads(raw['snapshot.json'].decode('utf-8-sig'))
        if not j:config=cfg
        require(cfg==config and snap.get('config',cfg)==config,'configuration mismatch')
        require(snap.get('base_manifest')==(hashes[0] if j else None) and
                snap.get('prior_manifest')==(hashes[-1] if j>=2 else None),'broken parent chain')
        counts.append(n)
        hashes.append(h)
        rows={name:index(parse(raw[name+'.csv']),fields) for name,fields in KEYS.items()}
        if j:require(rows['labels']==union['labels'],'panel changed')
        for key in rows['summary']:stages[key].append(stage)
        for name,items in rows.items():
            dest=union[name]
            before=len(dest)
            for k,r in items.items():
                require(dest.setdefault(k,r)==r,('conflict',stage,name,k))
            added=len(dest)-before
            audit.append(dict(stage=stage,table=name,rows=len(items),added=added,repeated=len(items)-added,
                              input_sha256=digest(raw[name+'.csv'])))
        validate(rows,cfg)
    report=validate(union,config)
    report.update(verified_files=counts,manifest_sha256=hashes,tie=config['tie'])
    lineage=[dict(variant=v,model_id=m,stages=' '.join(stages[v,m]),in_lit04='lit04' in stages[v,m]) for v,m in sorted(stages)]
    payload={name+'.csv':serialize((tab[k] for k in sorted(tab)),HEADERS[name].split() if name in HEADERS else None)
             for name,tab in union.items() if name!='labels'}
    payload['labels.csv']=serialize(({k:r[k] for k in LABELS} for r in union['labels'].values()),LABELS)
    payload['inputs.csv']=serialize(sorted(audit,key=lambda r:(list(KEYS).index(r['table']),r['stage'])))
    payload['lineage.csv']=serialize(lineage)
    payload['audit.json']=(json.dumps(report,indent=2,ensure_ascii=False)+'\n').encode('utf8')
    payload['manifest.sha256']=''.join(digest(payload[n])+'  '+n+'\n' for n in sorted(payload)).encode()
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage=Path(tmp)/'bundle'
        stage.mkdir()
        for name,data in payload.items():(stage/name).write_bytes(data)
        verify_bundle(stage)
        require(not out.exists() and not out.is_symlink(),'output already exists')
        stage.rename(out)
    return report

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--input',type=Path,nargs=4)
    group.add_argument('--verify',type=Path)
    ap.add_argument('--out',type=Path)
    args=ap.parse_args()
    if bool(args.input)!=bool(args.out):ap.error('Use --out only with --input')
    print(json.dumps(verify_bundle(args.verify) if args.verify else assemble(args.input,args.out)))
