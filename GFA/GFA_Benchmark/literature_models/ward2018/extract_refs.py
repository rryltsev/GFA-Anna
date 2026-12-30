"""Static numeric audit for Ward2018.zip. No Java, object loading, or archive code execution.

The offsets, byte patterns and tables are valid for the checked archive only.
Run: python -B extract_refs.py --archive path/to/Ward2018.zip
"""
import argparse,io,hashlib,json,re,struct,zipfile
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

HERE=Path(__file__).resolve().parent
SHA='bcd1d73cc4c771340d0f730b13e413743a6ae129691bdc3fa2c48d7b04aa7299'


def phases(a):
    symbols=[''.join(g.decode() for g in pair) for pair in re.findall(rb't\x00(?:\x01([A-Z])|\x02([A-Z][a-z]))',a[6592:7140])]
    assert len(symbols)==112
    assert a[6065:6071].find(b'YU')>=0
    rows=[(('H',),(1.,),struct.unpack_from('>d',a,7659)[0],7659)]
    pos=7667
    flags=[0,0]
    pattern=re.compile(rb'uq\x00\x7e\x01/\x00\x00\x00([\x01-\x07])')
    for m in pattern.finditer(a,7667,4620265):
        size=m.group(1)[0]
        k=m.end()
        el=tuple(symbols[j] for j in struct.unpack_from('>'+str(size)+'I',a,k))
        k+=4*size
        assert a[k:k+15]==b'q\x00~\x011uq\x00~\x01*\x00\x00\x00'+bytes([size])
        k+=15
        fr=struct.unpack_from('>'+str(size)+'d',a,k)
        k+=8*size
        assert a[k:k+11]==b'q\x00~\x01\xa3sq\x00~\x01\xa4'
        k+=11
        energy=struct.unpack_from('>d',a,k)[0]
        assert np.isfinite(energy) and len(set(el))==size and min(fr)>0 and abs(sum(fr)-1)<1e-8
        assert a[pos:pos+6]==b'sq\x00~\x01%'
        p=a.find(b'uq\x00~\x01*\x00\x00\x00\x06',pos,m.start())
        if p>=0:
            flags[0]+=1
            flags[1]+=int(struct.unpack_from('>d',a,p+10+4*8)[0]==energy)
        rows.append((el,fr,energy,k))
        pos=k+8
    assert len(rows)==22869 and pos==4620265
    assert flags==[22757,22719]
    return symbols,rows

def formula_parts(text):
    stack=[defaultdict(float)]
    text=text.translate(str.maketrans('[]{}','()()'))
    parts=re.findall(r'([A-Z][a-z]?|\(|\))([0-9.]*)',text)
    assert ''.join(e+v for e,v in parts)==text,text
    for symbol,value in parts:
        scale=float(value or 1)
        if symbol=='(':
            stack.append(defaultdict(float))
        elif symbol==')':
            for key,amount in stack.pop().items():
                stack[-1][key]+=amount*scale
        else:
            stack[-1][symbol]+=scale
    assert len(stack)==1
    return [(k,v) for k,v in stack[0].items() if v>0]

def features(formula,sy,tab):
    pairs=formula_parts(formula)
    names=tuple(e for e,v in pairs)
    x=np.array([float(v or 1) for e,v in pairs]);x/=x.sum()
    ids=[sy.index(e) for e in names]
    f=[len(names)]+[np.linalg.norm(x,ord=o) for o in (2,3,5,7,10)]
    for k in tab:
        values=tab[k][ids]
        mu=x@values
        f.extend([mu,np.ptp(values),x@np.abs(values-mu),values.max(),values.min(),values[x==x.max()].mean()])
    V=np.array([x@tab['N'+l+'Valence'][ids] for l in 'spdf'])
    f.extend(V/V.sum())
    X=tab['Electronegativity'][ids]
    ic=1-np.exp(-.25*(X[:,None]-X[None,:])**2)
    f.extend([np.nan,np.max(ic),x@ic@x])
    return f,names,x

def solve(names,x,by):
    from scipy.optimize import linprog
    from itertools import combinations
    rows=[r for n in range(1,len(names)+1) for items in combinations(names,n) for r in by.get(frozenset(items),())]
    A=np.zeros((len(names),len(rows)))
    b=np.array([r[2] for r in rows])
    for j,(el,f,*_) in enumerate(rows):
        for e,v in zip(el,f):
            A[names.index(e),j]=v
    result=linprog(b,A_eq=A,b_eq=x,method='highs')
    assert result.success
    active=result.x>1.e-6
    y=result.x[active]
    dist=np.linalg.norm(A[:,active]-x[:,None],axis=0)
    return [result.fun,len(y),dist.min(),dist.mean(),y@np.log(y)]

def audit(archive,out):
    if not __debug__:
        raise RuntimeError("Checks must remain enabled. Remove -O or PYTHONOPTIMIZE.")
    with archive.open('rb') as f:
        h=hashlib.sha256()
        for chunk in iter(lambda:f.read(1024*1024),b''):
            h.update(chunk)
    assert h.hexdigest()==SHA,'Mismatched archive: recheck offsets first'
    out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        def read(name):
            return z.read('Ward2018/data/'+name)
        a=read('Dmax/Dmax-data.obj')
        t=read('dTx/dTx-data.obj')
        df=pd.read_csv(io.BytesIO(read('dTx/dTx.csv')))
        rawdata=read('datasets/bmg.data').decode().splitlines()
        dmax=read('Dmax/Dmax.obj')
    assert a[6000:4620265]==t[5998:4620263]
    assert df.shape==(621,214)
    cols=list(df.columns[:-1])
    assert len(set(cols))==213
    for file in (a,dmax):
        names=b''.join(b't'+struct.pack('>H',len(c))+c.encode() for c in cols)
        assert names in file[:6000]
    sy,rows=phases(a)
    attrs=[c[5:] for c in cols if c.startswith('mean_')]
    matches=list(re.finditer(rb'\x75\x71\x00\x7e\x01\x2a\x00\x00\x00p',a))
    assert len(matches)==62 and len(attrs)==31
    tab={}
    offsets=[]
    for j,m in enumerate(matches[31:]):
        ix=struct.unpack_from('>H',a,m.start()-2)[0]-0xf9
        k=attrs[ix]
        assert k==sorted(attrs)[j]
        start=m.end()
        dup=matches[j].end()
        assert a[start:start+896]==a[dup:dup+896]==t[start-2:start+894]
        tab[k]=np.frombuffer(a,dtype='>f8',offset=start,count=112).astype(float)
        offsets.append(dict(property=k,offset=start,copy_offset=dup,finite=int(np.isfinite(tab[k]).sum())))
    tab={k:tab[k] for k in attrs}
    assert np.array_equal(tab['Number'],np.arange(1,113))
    elem=pd.DataFrame(tab,index=sy)
    elem.to_csv(out/'elements.csv',index_label='element')
    pd.DataFrame(offsets).to_csv(out/'offsets.csv',index=False)
    pd.DataFrame(dict(index=np.arange(1,214),attribute=cols)).to_csv(out/'attributes.csv',index=False)
    by=defaultdict(list)
    for r in rows:
        by[frozenset(r[0])].append(r)
    pd.DataFrame([dict(elements='|'.join(e),fractions='|'.join(map(str,x)),delta_e=y,offset=k)
                  for e,x,y,k in rows]).to_csv(out/'phases.csv',index=False)
    # Local reference checks. The 97-element CBFV table contains imputed cells.
    mag=pd.read_csv(HERE.parent/'assets/xlit/magpie.csv',index_col='element').rename(columns={'NValence':'NValance'})
    rad=pd.read_csv(HERE.parent/'assets/physical/MiracleRadius.table',header=None,skip_blank_lines=False)
    assert len(rad)==112
    comparisons=[]
    for k in [*mag.columns,'MiracleRadius']:
        local=mag[k] if k!='MiracleRadius' else pd.Series(rad[0].values,index=sy)
        other=elem.loc[local.index,k]
        equal=np.isclose(local,other,equal_nan=True,rtol=1e-10,atol=1e-11)
        comparisons.append(dict(property=k,n=len(local),equal=int(equal.sum()),
            missing_Ward=int(other.isna().sum()),missing_local=int(local.isna().sum()),
            different_symbols='|'.join(other.index[~equal])))
    pd.DataFrame(comparisons).to_csv(out/'comparison.csv',index=False)
    # dTx.csv contains no composition column. Match its first 7 selected statistics
    # to formulas from bmg.data before comparing other features and GCLP.
    keys=[]
    values=[]
    for line,s in enumerate(rawdata[1:],2):
        r=s.split()
        if r[3] in ('None','Unknown'):
            continue
        formula=r[0]
        if formula=='Fe72Mo4B24)96Dy4':
            formula='Fe72Mo4B24Dy4'
        v=features(formula,sy,tab)
        keys.append((line,r[0],formula))
        values.append(v)
    X=np.array([f for f,n,x in values])
    f=df.to_numpy()
    idx=[0,1,2,6,18,36,42]
    distances=cdist(f[:,idx],X[:,idx])
    assert distances.min(1).max()<1e-7
    eval_ids=[i for i in range(199) if i!=196 and i not in idx]
    tests=[]
    for i,j in enumerate(distances.argmin(1)):
        vec,names,x=values[j]
        ref=f[i,199:204]
        got=np.array(solve(names,x,by))
        diff=np.abs(got-ref)
        candidates=np.flatnonzero(distances[i]<1e-7)
        common=np.max(abs(X[candidates][:,eval_ids]-f[i,eval_ids]))
        tests.append(dict(csv_row=i+2,bmg_rows='|'.join(str(keys[h][0]) for h in candidates),
                          raw_formula=keys[j][1],formula=keys[j][2],matched_by=distances[i,j],
                          other_191_max_abs=common,gclp_max_abs=diff.max(),
                          **{f'ref_{c}':v for c,v in zip(cols[199:204],ref)},
                          **{f'calc_{c}':v for c,v in zip(cols[199:204],got)}))
    check=pd.DataFrame(tests)
    check.to_csv(out/'validation.csv',index=False)
    assert (check.other_191_max_abs<1e-7).all() and (check.gclp_max_abs<1e-7).all()
    summary=dict(archive_sha256=SHA,dmax_template_sha256=hashlib.sha256(a).hexdigest(),
        method='static fixed offsets and byte signatures only',elements=len(sy),attributes=len(cols),properties=len(attrs),
        phases=len(rows),by_cardinality=dict(Counter(len(r[0]) for r in rows)),
        equal_dTx_phase_bytes=True,duplicated_table_bytes=True,embedded_target_equal=22719,
        embedded_target_different=38,matched=len(check),max_other_191=float(check.other_191_max_abs.max()),
        GCLP_equal_1e_7=int((check.gclp_max_abs<=1e-7).sum()),max_GCLP=float(check.gclp_max_abs.max()),
        GCLP_per_column={c:int((abs(check['calc_'+c]-check['ref_'+c])<1e-7).sum()) for c in cols[199:204]})
    (out/'audit.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    print(summary)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--archive',type=Path,default=HERE/'Ward2018.zip')
    parser.add_argument('--out',type=Path,default=HERE/'embedded')
    audit(**vars(parser.parse_args()))
