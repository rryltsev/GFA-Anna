"""Offline checks of D02/M02-M04 and experimental cooling rates from D12-D15.

Run in GFA_Benchmark: python -m gfa_bench.rcoff. No remote code is imported.
"""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from hashlib import sha256
import json, re, gzip, tarfile, math, zipfile, pickletools
from xml.etree import ElementTree as ET
import pandas as pd
import numpy as np
from sklearn.model_selection import KFold, StratifiedKFold
from sklearn.metrics import balanced_accuracy_score, roc_auc_score, accuracy_score, f1_score
from .rcoff_fetch import BASE, RAW

DATA=BASE/'data'
SPLITS=BASE/'splits'
def read_json(path):
    body=path.read_bytes()
    if path.suffix=='.gz': body=gzip.decompress(body)
    return json.loads(body)

def sheet(book,num):
    """Raw XLSX XML reader: retain 1-indexed source rows, ignore styles, no macros."""
    if 'xl/sharedStrings.xml' in book.namelist():
        strings=[''.join(t.text or '' for t in i.findall('.//{*}t'))
                 for i in ET.fromstring(book.read('xl/sharedStrings.xml'))]
    else: strings=[]
    records={}
    for _,e in ET.iterparse(book.open(f'xl/worksheets/sheet{num}.xml')):
        if e.tag.endswith('}row'):
            row={}
            for c in e.findall('{*}c'):
                val=c.findtext('{*}v')
                if c.get('t')=='inlineStr': val=''.join(t.text or '' for t in c.findall('.//{*}t'))
                elif c.get('t')=='s': val=strings[int(val)]
                if val is not None and val.strip(): row[re.match('[A-Z]+',c.get('r'))[0]]=val.strip()
            if row:records[int(e.get('r'))]=row
            e.clear()
    return pd.DataFrame.from_dict(records,orient='index').sort_index()

def system(formula):
    return '-'.join(sorted(set(re.findall('[A-Z][a-z]?', formula))))

def official():
    assert sha256((RAW/'D02.json.gz').read_bytes()).hexdigest()=='36beb654e2a463ee2a6572105bea0ca2961eee7c7b26a25377bff2c3b338e53a'
    raw=read_json(RAW/'D02.json.gz')
    assert raw['columns']==['composition','gfa'] and raw['index']==list(range(5680))
    df=pd.DataFrame(**raw)
    ids=np.asarray([f'mb-glass-{i+1:04d}' for i in df.index])
    df['obs_id']=ids
    df['system']=df.composition.map(system)
    reg=read_json(BASE/'registration.json')
    df['new_ternary']=df.system.str.count('-').eq(2)&~df.system.isin(reg['excluded'])
    df['unscreened']=df.new_ternary&~df.system.isin(reg.get('landolt_previously_screened',[]))
    df.set_index('obs_id',inplace=True)
    split=read_json(RAW/'D02.split.json')['splits']['matbench_glass']
    assert list(sorted(split))==[f'fold_{j}' for j in range(5)]
    assert sorted(i for k in split.values() for i in k['test'])==list(ids)
    (SPLITS/'matbench_official.json').write_text(json.dumps(split,indent=1))
    ref_strat=StratifiedKFold(5,shuffle=True,random_state=18012019)
    trial=KFold(5,shuffle=True,random_state=18012019)
    matches=[]
    for j,((_,test),(_,alt)) in enumerate(zip(ref_strat.split(ids,df.gfa),trial.split(ids))):
        fold=split[f'fold_{j}']
        assert not set(fold['train'])&set(fold['test'])
        assert sorted(fold['train']+fold['test'])==list(ids)
        assert list(ids[test])==fold['test']
        df.loc[fold['test'],'fold']=j
        matches.append(dict(fold=j,n=len(test),stratified_same=len(test),
                            kfold_same=len(set(test)&set(alt))))
    df['fold']=df.fold.astype(int)
    pd.DataFrame(matches).to_csv(DATA/'matbench_M04_splits.csv',index=False)
    metrics=[]
    for source in ['M02','M03']:
        z=read_json(RAW/(source+'.json.gz'))
        assert z['benchmark_name']=='matbench_v0.1'
        results=z['tasks']['matbench_glass']['results']
        assert set(results)==set(split)
        for fold,entry in results.items():
            test=split[fold]['test']
            assert set(entry['data'])==set(test)
            scores=np.array([entry['data'][i] for i in test])
            assert np.isfinite(scores).all() and scores.min()>=0 and scores.max()<=1
            assert (scores.dtype==np.bool_)==(source=='M03')
            df.loc[test,source]=scores.astype(float)
            labels=df.loc[test,'gfa'].values
            hard=scores>0.5
            for subset,mask in [('all',np.ones(len(test),bool)),('new_ternary',df.loc[test,'new_ternary'].values),
                                ('unscreened',df.loc[test,'unscreened'].values)]:
                y=labels[mask]
                if len(np.unique(y))<2: continue
                ba=balanced_accuracy_score(y,hard[mask])
                auc=roc_auc_score(y,scores[mask]) if source=='M02' else np.nan
                if subset=='all':
                    assert abs(ba-entry['scores']['balanced_accuracy'])<1e-11
                    assert abs(ba-entry['scores']['rocauc'])<1e-11
                metrics.append(dict(model=source,subset=subset,fold=fold,n=len(y),positive=int(y.sum()),
                                    BA=ba,AUC_probability=auc,accuracy=accuracy_score(y,hard[mask]),
                                    F1=f1_score(y,hard[mask]),archive_rocauc=entry['scores']['rocauc'] if subset=='all' else np.nan))
    assert not df[['M02','M03']].isna().any().any()
    df['M03']=df.M03.astype(bool)
    df.reset_index().to_parquet(DATA/'matbench_oof.parquet',index=False)
    m=pd.DataFrame(metrics).sort_values(['model','subset','fold'])
    m.to_csv(DATA/'matbench_folds.csv',index=False)
    summary=m.groupby(['model','subset']).agg(folds=('fold','size'),n=('n','sum'),positive=('positive','sum'),
                   BA=('BA','mean'),AUC_probability=('AUC_probability','mean'),accuracy=('accuracy','mean'),F1=('F1','mean'))
    summary.to_csv(DATA/'matbench_summary.csv')
    print(summary)
    assert round(summary.loc[('M02','all'),'BA'],4)==.9603
    assert round(summary.loc[('M02','all'),'AUC_probability'],4)==.9899
    return summary

def extract_D15():
    """Two HTTP range slices from the 14.27 GB gzip stream.

    Decode at preidentified DEFLATE block boundaries using two complementary
    histories. Any back-reference into the missing 32768-byte history would
    produce a different byte for the two histories. Require equality of every
    tar header and every payload byte, a valid tar checksum, and a second,
    independently stored copy of every composition and label in another fold.
    """
    import zlib
    output=[]
    audit=[]
    for pos,start,shift,model,split in [(470,81352,0,'all',69),(600,43072,2,'mastml',22)]:
        name=f'D15.sample{pos}.bin'
        meta=read_json(RAW/(name+'.meta.json'))
        body=(RAW/name).read_bytes()
        assert meta['range']==[pos*2**20,(pos+1)*2**20-1] and sha256(body).hexdigest()==meta['sha256']
        b=body[start:]
        if shift:
            a=np.frombuffer(b,np.uint8)
            b=((a[:-1]>>shift)|(a[1:]<<(8-shift))).tobytes()
        z0,z1=[zlib.decompressobj(-15,zdict=bytes([i])*32768).decompress(b,20*1024*1024) for i in [0,255]]
        prefix=f'data_upload/rc_database_ml_177_materials/jobs/{model}/leave_out_system/job/split_{split}/'
        frames=[]
        for part in ('train','test'):
            pair=[]
            for col in ('X_extra','y'):
                p=prefix+f'{col}_{part}.csv'
                idx=z0.index(p.encode())
                h=tarfile.TarInfo.frombuf(z0[idx:idx+512],'utf-8','strict')
                end=idx+512+h.size
                assert h.isfile() and h.name==p and end<=len(z0)
                assert z0[idx:end]==z1[idx:end]
                raw_csv=z0[idx+512:end]
                payload=pd.read_csv(BytesIO(raw_csv))
                assert payload.shape[1]==1
                pair.append(payload)
                audit.append(dict(range_file=name,offset_in_range=start,bit_shift=shift,member=p,
                                  member_sha256=sha256(raw_csv).hexdigest(),n=len(payload),
                                  column=payload.columns[0],tar_checksum='pass',dictionary_independence='pass'))
            assert len(pair[0])==len(pair[1])
            df=pd.concat(pair,axis=1)
            df.columns=['composition_orig','logRc']
            df['formula']=df.composition_orig.str.replace(' ','',regex=False)
            df['source_row']=[f'{model}/split_{split}/{part}:{k}' for k in range(2,len(df)+2)]
            frames.append(df)
        data=pd.concat(frames,ignore_index=True).sort_values('formula').reset_index(drop=True)
        assert len(data)==177 and data.formula.is_unique
        data['system']=data.formula.map(system)
        output.append(data)
    d,e=output
    assert d.formula.equals(e.formula) and d.logRc.equals(e.logRc)
    s5=pd.read_csv(BASE/'inputs'/'schultz_table5_counts.csv').set_index('system').n
    assert s5.to_dict()==d.system.value_counts().to_dict()
    d['copy_2']=e.source_row
    d['Rc']=10**d.logRc
    d.to_csv(DATA/'D15_reconciled.csv',index=False)
    pd.DataFrame(audit).to_csv(DATA/'D15_members.csv',index=False)
    return d

def rc():
    from .data import parse
    d13=pd.read_parquet(RAW/'D13.parquet')
    d13.to_csv(DATA/'D13.csv',index=False)
    pilot=d13.iloc[:73][['index','FORMULA','quality','logRc']].copy()
    pilot.FORMULA=pilot.FORMULA.str.rstrip()
    pilot.logRc=pilot.logRc.round(6)
    pilot.to_csv(DATA/'D13_pilot.csv',index=False,float_format='%.6f',lineterminator='\n')
    assert sha256((DATA/'D13_pilot.csv').read_bytes()).hexdigest()==(BASE/'reference'/'rc.sha256').read_text().strip()
    z=ZipFile(RAW/'D12.zip')
    d12s={}
    for i in (1,2,3,4):
        frame=pd.read_csv(z.open(f'datasets/DS{i}.csv'))
        same=d13.set_index('index').loc[frame['index']].reset_index()[frame.columns]
        assert (frame==same).all().all()
        d12s[i]=set(frame['index'])
    assert d12s[4]==set(d13['index']) and d12s[1]==set(d13.loc[d13.quality.eq('expt'),'index'])
    assert d13['index'].is_unique
    ref=sheet(ZipFile(BytesIO(z.read('datasets/BMG_master - V2.xlsx'))),1)
    ref=ref[ref.M.notna()].iloc[1:].copy()
    audit=d13[d13.quality.eq('expt')][['index','FORMULA','logRc']].copy()
    audit.FORMULA=audit.FORMULA.str.strip()
    audit=audit.merge(ref[['A','M','AE']].reset_index(names='book_row').rename(columns={'A':'FORMULA','M':'book_Rc','AE':'book_doi'}),
                      on='FORMULA',how='left',validate='one_to_one')
    audit['published_dataset_Rc']=10**audit.logRc
    audit['check']=np.select([audit.book_Rc.isna(),np.isclose(audit.published_dataset_Rc,audit.book_Rc.astype(float),rtol=1e-7)],
                             ['missing','same'],'conflict')
    audit.to_csv(DATA/'D12_direct_reference.csv',index=False)
    assert list(audit.loc[audit.check.eq('conflict'),'index'])==[37]
    refs=audit.set_index('index').book_doi.fillna('').to_dict()
    d14=pd.read_parquet(RAW/'D14.parquet')
    manual=sheet(ZipFile(RAW/'D14.xlsx'),9).iloc[1:].copy()
    assert len(manual)==299 and len(d14)==297
    manual['source_row']=manual.index
    manual.loc[manual.C.eq('EN AW-6005A'),['source_row','B','C','D','E']].to_csv(DATA/'D14_excel_only.csv',index=False)
    manual=manual[~manual.C.eq('EN AW-6005A')].reset_index(drop=True)
    for letter,col in [('A','Passage'),('B','DOI'),('E','Unit')]:
        assert (manual[letter].str.replace(r'\s+','',regex=True)==d14[col].str.replace(r'\s+','',regex=True)).all()
    assert np.allclose(manual.D.astype(float),d14.Rc,rtol=3e-8,atol=1e-10)
    assert np.allclose(d14['log(Rc)'],np.log10(d14.Rc),atol=1e-8)
    cross=manual[['source_row','B','C','D','E']].copy()
    cross['D14_hf_position']=d14.index
    cross['D14_hf_Material']=d14.Material
    cross['D14_hf_Rc']=d14.Rc
    cross['diff_Rc']=d14.Rc-manual.D.astype(float)
    cross.to_csv(DATA/'D14_versions.csv',index=False)
    d15=extract_D15()
    evidence={
      'Cu50Ti35Zr15':('Turnbull_TS_mean',[165,267]),
      'Cu50Ti45Zr5':('Turnbull_TS_mean',[280,286]),
      'Cu50Ti8Zr42':('Turnbull_TS_mean',[44,226]),
      'Cu60Ti10Zr30':('Turnbull_TS_mean',[45,223]),
      'Cu60Ti8Zr32':('Turnbull_TS_mean',[37,221]),
      'Cu50Ti10Zr40':('secondary_citation',[210]),
      'Ca5Mg65Zn30':('Dmax_estimate',[219]),
      'Ca6Mg65Zn29':('Dmax_estimate',[179]),
      'Ca6Mg67Zn27':('Dmax_estimate',[195]),
      'Al20Fe20Nd60':('gamma_estimate',[222]),
      'Al10Fe20Nd70':('TTT_homogeneous',[259]),
    }
    important=[]
    excluded=read_json(BASE/'registration.json')['excluded']
    for s,t in d15.groupby('system'):
        if s in excluded or s.count('-')!=2 or len(t)<2: continue
        for i,row in t.iterrows():
            f=row.formula
            kind,positions=evidence.get(f,('secondary_table',[]))
            if positions:
                src=d14.loc[positions]
                assert np.isclose(row.Rc,src.Rc.mean())
                ref=','.join(src.DOI.unique())
                ids='D14_HF:'+','.join(map(str,positions))
                raw=','.join(src.Material.unique())
                vals=','.join(map(str,src.Rc))
            elif f=='Al10Fe30Nd60':
                ref='10.1016/S0022-3093(00)00064-8,10.1016/S1359-6462(99)00417-0'
                ids='D14_xlsx:GPT_tables-standardized_MG!218,262'
                raw=f;vals='12,12'
            else:
                assert f=='Ca65Mg15Zn20'
                ref='10.1016/j.jmrt.2020.09.082,10.1016/j.jallcom.2008.07.087'
                ids='D14_xlsx:GPT_tables-standardized_MG!45,D13:51'
                raw=f;vals='20,20'
            important.append(dict(system=s,D15_row=row.source_row,D15_formula=f,Rc_K_s=row.Rc,
                              evidence=kind,matched_rows=ids,source_formula=raw,source_Rcs=vals,reference_doi=ref))
    pd.DataFrame(important).to_csv(DATA/'D15_new_series_evidence.csv',index=False)
    rows=[]
    def add(src,i,f,y,quality,reason='',ref='',unit='K/s'):
        eq=f.strip()
        try: c=parse(eq)
        except ValueError: c={}
        sys='-'.join(sorted(c))
        if src=='D14' and c and abs(sum(c.values())-100)>.05: # standardized formula: stoichiometric coefficients
            c={k:100*n/sum(c.values()) for k,n in c.items()}
        if not c or abs(sum(c.values())-100)>.05:reason=reason or 'sum_or_formula'
        track=src+('_proxy' if src in ('D13','D15') else '_archive')
        if quality in ['exptdmax','exptzmax','omega','meltspunCR','meltspunAC']: track=src+'_indirect'
        protocol=src+'_'+('not_harmonized' if not reason else quality)
        doi={'D12':'10.1021/acs.chemmater.1c03542','D13':'10.18126/rtsj-2e11',
             'D14':'10.1038/s41467-024-45914-8','D15':'10.1016/j.jmat.2024.100964'}[src]
        rows.append(dict(source=src,source_row=i,formula=f,composition=json.dumps(c),track=track,
                         series_id='|'.join([src,protocol,sys]),low=y,high=y,open_low=0,open_high=0,
                         reference=ref or doi,paper_doi=doi,originating_doi='',protocol_id=protocol,
                         geometry='not_harmonized',units='-log10(Rc/(K/s))' if unit=='K/s' else unit,
                         fidelity=quality,exclusion_reason=reason))
    for i,f,q,y in d13[['index','FORMULA','quality','logRc']].itertuples(index=False,name=None):
        add('D12',i,f,-y,q,'same_record_as_D13',refs.get(i,''))
        reason='' if q=='expt' else 'indirect_Rc'
        if i==37:reason='D12_master_conflict'
        if i>=8888:reason='laser_surrogate_D16'
        add('D13',i,f,-y,q,reason,refs.get(i,''))
    for i,r in d14.iterrows():
        add('D14',i,r.Material,-r['log(Rc)'] if r.Unit=='K/s' else np.nan,'manual_standardized',
            'unverified_or_reused_in_D15' if r.Unit=='K/s' else 'wrong_unit',r.DOI,r.Unit)
    m={r['D15_formula']:r for r in important}
    for _,r in d15.iterrows():
        evidence_row=m.get(r.formula,{})
        kind=evidence_row.get('evidence','curated_mixed_unverified')
        indirect=kind in ['Turnbull_TS_mean','Dmax_estimate','gamma_estimate','TTT_homogeneous']
        add('D15',r.source_row,r.formula,-r.logRc,kind,'indirect_Rc' if indirect else '',evidence_row.get('reference_doi',''))
    out=pd.DataFrame(rows)
    out.to_csv(DATA/'rc.csv',index=False)
    print(out.groupby(['source','track','exclusion_reason']).size())
    return out

def harmonize_landolt():
    """Exact normalized formula match for documenting the official aggregation.

    No Matbench label or cross-process fusion enters the D01 benchmark.
    """
    from .data import parse
    from fractions import Fraction
    d1=pd.DataFrame(**read_json(BASE/'raw/glass_ternary_landolt.json.gz'))
    d2=pd.read_parquet(DATA/'matbench_oof.parquet')
    def signature(formula):
        c={k:Fraction(str(v)) for k,v in parse(formula).items() if v>0}
        return '|'.join(f'{k}:{c[k]/sum(c.values())}' for k in sorted(c))
    d1['key']=d1.formula.map(signature)
    d1['am']=d1.phase.eq('AM')
    d1['sum']=d1.formula.map(lambda f:sum(parse(f).values()))
    d1['nonstandard_total']=(d1['sum']-100).abs()>.05
    d1['source_row']=d1.index.astype(str)
    d1['meltspin']=d1.processing.eq('meltspin')
    d1['meltspin_am']=d1.meltspin&d1.am
    d1['sputter_am']=~d1.meltspin&d1.am
    d2['key']=d2.composition.map(signature)
    c=d1.groupby('key').agg(rows=('source_row','|'.join),phase=('phase','|'.join),formula=('formula','|'.join),
                          processes=('processing','|'.join),n=('source_row','size'),meltspin=('meltspin','sum'),
                          any_am=('am','max'),all_am=('am','min'),meltspin_am=('meltspin_am','sum'),
                          sputter_am=('sputter_am','sum'),nonstandard_total=('nonstandard_total','sum'))
    m=d2.merge(c,left_on='key',right_index=True,how='outer',indicator=True,validate='one_to_one')
    assert len(m)==5680 and m._merge.eq('both').all() and m.any_am.equals(m.gfa)
    m['process_group']=np.select([m.meltspin.eq(0),m.meltspin.eq(m.n)],['only_sputter','only_meltspin'],'both')
    m['conflicting_am']=m.any_am.ne(m.all_am)
    m['diff_from_meltspin_label']=m.meltspin.gt(0)&m.gfa.ne(m.meltspin_am.gt(0))
    m.drop(columns=['M02','M03','_merge']).sort_values('obs_id').to_csv(DATA/'D02_D01_join.csv',index=False)
    result=m.groupby('process_group').agg(n=('n','size'),positive=('gfa','sum'),raw=('n','sum'),
                conflicting_am=('conflicting_am','sum'),diff_from_meltspin_label=('diff_from_meltspin_label','sum'),
                nonstandard_total=('nonstandard_total','sum'))
    result.to_csv(DATA/'D02_D01_summary.csv')
    print(result)
    return result

def triads_metadata():
    """Static literal inspection only. Never unpickle or load the checkpoint."""
    w=ZipFile(RAW/'M04.glass.bin')
    raw=w.read(next(n for n in w.namelist() if n.endswith('data.pkl')))
    strings=[a for op,a,_ in pickletools.genops(raw) if op.name in {'BINUNICODE','SHORT_BINUNICODE','UNICODE'}]
    assert 'model_state' in strings and 'matbench_glass' in strings
    info={'literal_keys':sorted(set(s for s in strings if not s.isdigit())),
          'potential_scaler_or_index_fields':[s for s in strings if 'scal' in s.lower() or 'ids' in s.lower()],
          'checkpoint_executed':False,'older_and_current_training_code_equal':(RAW/'M04.code.txt').read_bytes()==(RAW/'M04.newcode.txt').read_bytes()}
    (DATA/'M04_literal_keys.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
    return info

def md34():
    """Exploratory, LOSO by whole system on simulation-rich X, scaled inside train.

    Source archive's split_0 is used only for joining two pieces of a table,
    never as an evaluation split. 177-row labels may differ and are not pooled.
    """
    from .data import parse
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import Ridge
    from sklearn.metrics import mean_absolute_error,mean_squared_error,r2_score
    files={}
    with tarfile.open(fileobj=BytesIO((RAW/'D15.head.bin').read_bytes()),mode='r:gz') as tf:
        for a in tf:
            if '/all_k_fold/job/split_1/' in a.name:break
            if '/all_k_fold/job/split_0/' not in a.name or not a.name.endswith('.csv'):continue
            if a.isfile() and a.size<100000:
                files[a.name.split('/')[-1]]=pd.read_csv(tf.extractfile(a))
    frames=[]
    for part in ['train','test']:
        f=files['X_extra_'+part+'.csv']
        y=files['y_'+part+'.csv'].iloc[:,0].values
        assert np.allclose(np.log10(f.rc),y,atol=1e-8)
        d=pd.concat([f,files['X_'+part+'.csv']],axis=1)
        d['member_part']=part
        d['source_csv_row']=np.arange(len(d))+2
        d['target']=-y
        frames.append(d)
    df=pd.concat(frames,ignore_index=True)
    df['system']=df.comp.map(system)
    assert len(df)==34 and df.comp.nunique()==34 and df.system.nunique()==20
    def entropy(f):
        x=np.array(list(parse(f).values()))/100
        assert np.isclose(x.sum(),1)
        return float(-x@np.log(x))
    df['ideal']=df.comp.map(entropy)
    full=files['X_train.csv'].columns.tolist()
    sets={'mean':[],'entropy':['ideal'],'paper_four':['smix','E_above_Hull_meV_per_atom','delta_slope','ico_like_1500.0'],
          'all':full}
    folds={}
    for s in sorted(df.system.unique()):
        test=df.system==s
        folds[s]={'train':df.comp[~test].tolist(),'test':df.comp[test].tolist()}
        assert set(folds[s]['train']).isdisjoint(folds[s]['test'])
        for model,features in sets.items():
            if features:
                pipe=make_pipeline(StandardScaler(),Ridge(alpha=1.0))
                pipe.fit(df.loc[~test,features],df.target[~test])
                pred=pipe.predict(df.loc[test,features])
            else:pred=df.target[~test].mean()
            df.loc[test,'pred_'+model]=pred
    (SPLITS/'D15_md34.json').write_text(json.dumps({'features':sets,'folds':folds},indent=1))
    score=[]
    for model in sets:
        y=df.target;pred=df['pred_'+model]
        score.append(dict(model=model,n=len(df),n_systems=df.system.nunique(),features=len(sets[model]),
                      MAE=mean_absolute_error(y,pred),MAE_macro=abs(y-pred).groupby(df.system).mean().mean(),
                      RMSE=np.sqrt(mean_squared_error(y,pred)),R2=r2_score(y,pred)))
    out=pd.DataFrame(score)
    out.to_csv(DATA/'D15_md34_summary.csv',index=False)
    df.to_csv(DATA/'D15_md34_oof.csv',index=False)
    full_set=pd.read_csv(DATA/'D15_reconciled.csv')
    compare=df[['comp','system','rc']].merge(full_set[['formula','Rc','source_row']],left_on='comp',right_on='formula',
                                            how='left',validate='one_to_one')
    compare['differs']=~np.isclose(compare.rc,compare.Rc)
    assert len(compare)==34 and compare.differs.sum()==9
    compare.to_csv(DATA/'D15_md34_vs_177.csv',index=False)
    print(out)
    return out

def manifest():
    records=[]
    mb_rev='102cff4f2765abf6222348b98e65f65957b6e77e'
    desc={
     'D02.json.gz':(5680,'composition, gfa'),'D02.split.json':(5,'train, test: mb-glass-* lists'),
     'M02.json.gz':(5680,'matbench_glass: fold, ID, probability'),
     'M03.json.gz':(5680,'matbench_glass: fold, ID, boolean'),
     'M04.glass.bin':('','ZIP Pytorch, literal keys only'),
     'D12.zip':(2125,'DS4: index, FORMULA, logRc, Prediction, phase, quality, weight, composition; nested DS1..DS3'),
     'D13.parquet':(2125,'index, FORMULA, Prediction, phase, quality, weight, composition, logRc'),
     'D14.parquet':(297,'Passage, DOI, Material, Rc, Unit, log(Rc)'),
     'D14.xlsx':(299,'MANUAL_standardized: Passage, DOI, Material, Value, Unit; GPT_tables-standardized_MG checked'),
     'D15.head.bin':(34,'all_k_fold/split_0: comp, atoms, rc, 27 features, y'),
     'D15.sample470.bin':(177,'all/split_69: Composition, y_train/y_test'),
     'D15.sample600.bin':(177,'mastml/split_22: Composition, y_train/y_test'),
     'D16.fig2.jpg':(8,'five SEM rows, eight columns, Fig. 2b-c'),
     'D16.aws.jpg':(4,'Fig. 3a: contours, 3b: four thicknesses'),
    }
    for path in sorted(RAW.glob('*.meta.json')):
        rec=read_json(path)
        name=rec['name']
        src=name[:3]
        if src in ('D02','M02','M03'):
            version=mb_rev if name!='D02.json.gz' else 'Matbench v0.1'
            lic='MIT for repository code; data rights not inferred'
        elif src=='M04':
            version='b90bf213d9bc922b14041cf997bf323b1c4d05c8' if name=='M04.code.txt' else read_json(RAW/'M04.hf.json')['sha']
            lic='MIT per model card'
        elif src=='D16':
            version='PMC7887254.1';lic='CC BY 4.0'
        elif src in ('D13','D14') and not name.startswith(('D14.xlsx','D14.fig')):
            version=read_json(RAW/(src+'.hf.json'))['sha'];lic='other (HF card)'
        else:
            version=read_json(RAW/(src+'.fig.json'))['doi'];lic='not specified in Figshare API'
        status='error' if 'error' in rec else 'archived'
        if status=='archived':
            assert sha256((RAW/name).read_bytes()).hexdigest()==rec['sha256']
        rows,schema=desc.get(name,('','metadata / ancillary artifact / unused range'))
        records.append(dict(source=src,version=version,license=lic,status=status,rows=rows,schema=schema,
               use='local research only, no redistribution assumed',**rec))
    pd.DataFrame(records).to_csv(DATA/'rcoff_sources.csv',index=False)
    return records

def run():
    manifest()
    official()
    harmonize_landolt()
    triads_metadata()
    rc()
    md34()

if __name__=='__main__':run()
