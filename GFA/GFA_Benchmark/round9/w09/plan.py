"""Lock definition before joining the two digitised sections to the compositions."""
from round8.strict import P,R,sha,js,lock,write,save,normalize,parse,key
from datetime import datetime,timezone
import sys,pandas as pd,numpy as np
D=P('round9/w09');A=D/'phase';S='Co-Ni-Ta';E=S.split('-');f=.15
inputs=[R/'Резерв.csv',P('round9/w05/Резерв_05.csv'),P('round9/w08/Резерв_08.csv')]
def register():
    lock()
    p=D/'plan.json';q=D/'plan.sha256'
    if '--register' in sys.argv:
        assert not p.exists()and not q.exists()
        files=inputs+[D/'plan.py',A/'Sha13.jpg',A/'Sha15.jpg',A/'Sha16.jpg',P('branch_H/method/hphase.py'),P('gfa_bench/predict.py'),P('gfa_bench/physics.py'),P('gfa_bench/phys_phases.py'),P('round9/w03/yb.py'),P('inputs/pilot_properties.json'),P('engine/data/inputs.json'),P('raw/tak.tsv'),P('round8/protocol.json')]
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),scope='Exploratory Co-Ni-Ta only, previously viewed XRD data, no Dmax outcome or model selection. Retain all 12 unique reserve compositions from R8, w05, w08 independent of evidence type. No strict benchmark entry or metrics. Prior knowledge of Shaipov 2017 sections, one zero heat and expected closest mu layer. Atomic fractions in Co Ni Ta order only. No change to project H or f=0.15. Evaluate separately at T=1200 K and 1375 K. Use all reported phase-field limits from the local digitisation (not sample coordinates), including three pure vertices. Test vertices-only discretisation with official code and exact weighted support. Separately test line interpolation along the drawn phase boundaries, and whole phase fields if feasible, with an independent projection/optimality check, grid resolution and +/- 1 and 2 px normal offsets. Note approximations, limitation from small original images and active phases. No interpolation between temperatures or predictive claim. This is a retrospective exploration.',sha256={n.as_posix():sha(n)for n in files}))
        q.write_text(sha(p),encoding='ascii')
    assert sha(p)==q.read_text()
    for name,h in js(p)['sha256'].items():assert sha(name)==h,name
def reserve():
    a=[]
    for path in inputs:
        for v in pd.read_csv(path,sep=';',dtype=str,keep_default_na=False).values:
            if v[0]!=S:continue
            p=parse(v[1])
            assert set(p)==set(E)and abs(sum(p.values())-100)<1e-10 and min(p.values())>0
            a.append([v[1],*[p[e]/100 for e in E],path.as_posix()])
    df=pd.DataFrame(a,columns=['formula',*E,'file'])
    assert len(a)==len(df.drop_duplicates(E))==12
    return df
def emit(name,df):
    p=D/(name+'.csv')
    if '--record'in sys.argv and not p.exists():save(df,p)
    t=pd.read_csv(p,keep_default_na=False,dtype=str).astype({k:float for k in df if df[k].dtype.kind in 'iuf'})
    pd.testing.assert_frame_equal(df,t,check_dtype=False,rtol=0,atol=1e-10)
def main():
    register()
    x=reserve();emit('inputs',x)
    print('Unique compositions without labels',len(x))
if __name__=='__main__':main()
