from pathlib import Path
from itertools import combinations
import gzip,hashlib,json,re,csv,datetime
import numpy as np,pandas as pd
P=Path
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def js(p):return json.loads(P(p).read_text(encoding='utf-8-sig'))
def write(p,x):P(p).write_text(json.dumps(x,ensure_ascii=False,indent=1,default=str),encoding='utf8')
def save(df,p):pd.DataFrame(df).to_csv(p,index=False,encoding='utf-8-sig',lineterminator='\n')
def registration():
    assert sha('registration.json')==P('registration.json.sha256').read_text().split()[0]
    reg=js('registration.json')
    for p,h in reg['sources'].items():
        if not p.startswith('..'):assert sha(p.replace(chr(92),'/'))==h,p
    return reg
ELEMENTS='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split()
def parse(s):
    words=re.findall(r'[A-Z][a-z]?|\d+(?:\.\d+)?|\.\d+|[()]',s)
    if ''.join(words)!=s:raise ValueError('syntax')
    a=[{}];i=0
    while i<len(words):
        token=words[i];i+=1
        if token=='(':a.append({});continue
        if token==')' and len(a)>1 and a[-1]:part=a.pop()
        elif token in ELEMENTS:part={token:1.}
        else:raise ValueError('unknown element or bracket')
        n=1.
        if i<len(words) and words[i][0] in '.0123456789':n=float(words[i]);i+=1
        for e,x in part.items():a[-1][e]=a[-1].get(e,0)+n*x
    if len(a)!=1 or not a[0]:raise ValueError('brackets')
    return a[0]
def normalize(c):
    if not c or any(k not in ELEMENTS for k in c) or min(c.values())<0:raise ValueError('components')
    t=sum(c.values())
    if not np.isfinite(t) or abs(t-100)>.0500000001:raise ValueError('sum')
    return {k:c[k]/t for k in sorted(c) if c[k]>0}
def make_rows():
    for name,source,doi in [('landolt','D01','10.1007/10510374_2'),('hipt','D03','10.1126/sciadv.aaq1566')]:
        f=P('raw/glass_ternary_'+name+'.json.gz')
        assert sha(f)=={'D01':'748efd0bd85da497ebcb894b2681bc7c16aed52295344432ca501216832aa260','D03':'4a4c60ef227891203570dbc3decb606649b877f6b75289afd4e78fe8e8095e63'}[source]
        d=json.load(gzip.open(f))
        for i,row in zip(d['index'],d['data']):
            r=dict(zip(d['columns'],row))
            track='meltspin' if r['processing']=='meltspin' else ('sputter' if source=='D03' else 'D01_sputter')
            yield dict(source=source,source_row=i,formula=r['formula'],phase=r['phase'],nominal=r.get('system',''),track=track,
                geometry='ribbon' if track=='meltspin' else 'film',units='class',fidelity='experiment',reference=doi,paper_doi=doi,
                originating_doi=doi if source=='D03' else '',protocol_id=source+'_'+track,low=int(r['phase']=='AM'),high=int(r['phase']=='AM'),open_low=0,open_high=0)
    for name in ['bulk','rc']:
        path=P('data/'+name+'.csv')
        if path.exists():
            with path.open(encoding='utf-8-sig',newline='') as f:
                yield from csv.DictReader(f)
    for part in ['train','test']:
        path=P('raw/access/M10-'+part+'_data2.csv.dat')
        if not path.exists():continue
        for i,row in enumerate(csv.DictReader(path.open(encoding='utf-8-sig')),2):
            c={e:100*float(v) for e,v in row.items() if e in ELEMENTS and float(v)>0}
            sys='-'.join(sorted(c))
            yield dict(source='M10',source_row=part+':'+str(i),formula=''.join(e+str(v) for e,v in c.items()),
                composition=json.dumps(c),track='M10_proxy',series_id='M10|'+sys,paper_doi='10.1088/1402-4896/ae8ac8',
                protocol_id='unverified',units='mm',geometry='unknown',fidelity='proxy',low=row['Dmax'],high=row['Dmax'],
                exclusion_reason='' if float(row['Dmax'])>0 else 'nonpositive')
def row_data(raw,reg):
    r={k:raw.get(k,'') for k in ('source source_row formula phase track series_id reference paper_doi originating_doi protocol_id geometry units fidelity exclusion_reason nominal lab map_id').split()}
    s=r['source'];t=r['track']; r['synthesis']=t
    r['obs_id']=s+':'+str(r['source_row'])+':'+t
    r['target']='AM' if s in ('D01','D03') else ('-log10Rc' if s in ('D12','D13','D14','D15') else 'Dmax_mm')
    r['source_row']=str(r['source_row'])
    try:
        c=json.loads(raw['composition']) if raw.get('composition') else parse(r['formula'])
        r['sum_atpct']=float(raw.get('sum_raw') or sum(c.values()));r['nominal']=r['nominal'] or '-'.join(c)
        for k in ['raw_file','page','characterization','mould','state','Tg','Tx','Tl','Zmax']:r[k]=raw.get(k,'')
        if s in ('D01','D03'):
            for k in ['low','high']:r[k]=float(raw[k])
        x=normalize(c)
        r.update(at_frac=json.dumps(x),system='-'.join(x),components=len(x),normalized_sum=sum(x.values()))
        r['composition_id']=''.join(f'{k}{a:.12f}' for k,a in x.items())
        if t.endswith('_proxy') and t not in ('D13_proxy','D15_proxy') and r['units']!='mm' and 'Rc' in str(r['units']):r['target']='-log10Rc'
        r['duplicate_group']=r['composition_id']+'|'+r['protocol_id']
        r['split_group']=r['system']
        r['seen']=r['system'] in reg['excluded'];r['screened']=r['system'] in reg['landolt_previously_screened']
        if len(x)==3:r.update(zip(['x1','x2','x3'],x.values()))
        else:r['exclusion_reason']=r['exclusion_reason'] or 'non_ternary'
        if not r['series_id']:r['series_id']=s+'|'+t+'|'+r['system']
        for k in ['low','high']:r[k]=float(raw[k])
        for k in ['open_low','open_high']:r[k]=int(str(raw.get(k,'0')).lower() in ('1','true','1.0'))
        if not (r['low']<r['high'] or (r['low']==r['high'] and np.isfinite(r['low']) and not(r['open_low'] or r['open_high']))):raise ValueError('interval')
    except (ValueError,TypeError,KeyError,AttributeError) as exc:r['exclusion_reason']=r['exclusion_reason'] or str(exc)[:80]
    return r
def ingest():
    reg=registration()
    d=pd.DataFrame(row_data(r,reg) for r in make_rows())
    for k in ('Tg','Tx','Tl','Zmax'):d[k]=pd.to_numeric(d[k],errors='coerce')
    if d.obs_id.duplicated().any():d.obs_id+=':'+d.groupby('obs_id').cumcount().astype(str)
    d['conflict']=False;d['duplicate']=False
    a=d[d.exclusion_reason==''];cols=['source','track','system','series_id','composition_id']
    g=a.groupby(cols)
    for k in ['low','high','open_low','open_high']:d.loc[a.index,'conflict']|=g[k].transform('nunique').gt(1)
    d.loc[a.index,'duplicate']=a.duplicated(cols)
    d.loc[d.conflict,'exclusion_reason']='conflict'
    d.loc[d.duplicate&~d.conflict,'exclusion_reason']='duplicate'
    d['family']=d.system.fillna('').map(lambda s:'metalloid' if set(s.split('-'))&set('B C Si P Ge As Sb Te'.split()) else 'metal')
    d.to_parquet('data/observations.parquet',index=False)
    save(d[['obs_id','source','source_row','formula','system','composition_id','track','series_id','paper_doi','originating_doi','reference','protocol_id','exclusion_reason']],'data/lineage.csv')
    save(d[d.conflict],'conflicts.csv');save(d[d.exclusion_reason!=''],'quarantine.csv')
    z=d[d.exclusion_reason==''].sort_values(['track','system','series_id','obs_id']).reset_index(drop=True)
    assert z.obs_id.is_unique and not z.duplicated(cols).any()
    z.to_parquet('data/analysis.parquet',index=False)
    return z
def audit():
    d=pd.read_parquet('data/observations.parquet')
    overlap=[];coverage=[]
    for (s,t),g in d.groupby(['source','track']):
        ok=g[g.exclusion_reason=='']; new=ok[~ok.seen.astype(bool)];sizes=new.groupby(['system','series_id']).size()
        coverage.append(dict(source=s,track=t,raw=len(g),parsed=g.system.notna().sum(),unique_compositions=g.composition_id.nunique(),
            n_ternary=g.components.eq(3).sum(),conflicts=g.conflict.sum(),duplicate=g.duplicate.sum(),included=len(ok),systems=ok.system.nunique(),
            new_rows=len(new),new_systems=new.system.nunique(),**{f'series_{i}':(sizes>=i).sum() for i in [2,5,10]}))
    for (sa,a),(sb,b) in combinations(d.groupby('source'),2):
        def sets(g):
            g=g.dropna(subset=['composition_id'])
            proto=~g.protocol_id.str.contains('unknown|unverified|not_harmonized|unspecified',case=False,na=True)&g.protocol_id.ne('')
            geom=~g.geometry.str.contains('unknown|unverified|not_harmonized|unspecified',case=False,na=True)&g.geometry.ne('')
            return [set(g.originating_doi.str.lower())-set(['','nan']),set(g.system),set(g.composition_id),set(g.duplicate_group[proto]),set((g.composition_id+'|'+g.geometry)[geom]),set(g.duplicate_group)]
        overlap.append([sa,sb]+[len(x&y) for x,y in zip(sets(a),sets(b))])
    save(pd.DataFrame(overlap,columns=['a','b','DOI','system','composition','composition_protocol','composition_geometry','protocol_including_placeholders']),'data/overlap.csv')
    save(coverage,'coverage.csv');print(pd.DataFrame(coverage).to_string(index=False))
if __name__=='__main__':ingest();audit()
