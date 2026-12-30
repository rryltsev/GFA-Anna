"""Lock the scope of the sensitivity check before extracting protocols or running the new analyses."""
from round8.strict import P,R,js,write,sha,lock,key,normalize,parse,save
from datetime import datetime,timezone
from gfa_bench.predict import tables
from branch_H.method.hphase import predict_h_phase,score_compositions
import sys,pandas as pd,numpy as np
D=P('round9/w10');A=D/'phase';J=D/'supp';f=.15
s1='Ag-Nb-Ni';s2='Ni-P-Ta';s3='Ir-Ni-Ta';systems=[s1,s2,s3]
w=D.parent
files=[w/'w03/Резерв_03.csv',w/'w06/Резерв_06.csv',w/'w07/Резерв_07.csv',P('round3/transition/ir_unconfirmed.tsv'),P('round3/transition/supplemented.tsv')]
def registration():
    lock()
    p=D/'plan.json';fp=D/'plan.sha256'
    if '--register'in sys.argv:
        assert not p.exists()and not fp.exists()
        paths=files+[D/'plan.py',P('branch_H/method/hphase.py'),P('gfa_bench/predict.py'),P('gfa_bench/physics.py'),P('gfa_bench/phys_phases.py'),P('round9/w03/yb.py'),P('inputs/pilot_properties.json'),P('engine/data/inputs.json'),P('raw/tak.tsv'),P('round8/protocol.json'),A/'TaP_large1.jpg',w/'w03/transition/Yuan11_4.png',w/'w03/transition/Yuan11_6.png',P('round3/transition/Ir_Wang19_CAS.pdf')]
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),f=f,scope='Exploratory, retrospective. Existing reserve + earlier Ir evidence as named, never counted as independent sources. No acceptance or strict C or Hit calculation. No change of radii, mixing enthalpies, f, or scoring. No adjustment to improve fit.',known='Initial H centres, TaNiP map, historical reserve outcomes known. Nb-Ni-Sb has no radius for Sb. Two-centre predictions to be evaluated on all listed unambiguous nominal compositions, never mix source protocols. Prior algebra suggests H15 may rank the four Ag additions in the opposite direction to the observed one-sided comparisons at 3 mm, and may prefer P5 to P2, whose protocols differ.',tasks=['Prove or disprove order invariance under unconstrained additional crystal compositions for Ag-Nb-Ni and Ni-P-Ta using the balance alone. Include boundary cases. Do not count a <3 mm upper limit as a numeric value. Recheck source images.','At 1070 K, use the newly sourced partial Ni-P-Ta field limits and both nominal and refined TaNi2P independently. Record any changes in active phases, sensitivity to interpolation, and whether the unknown P-rich corner can change conclusions. Use fixed known temperatures one at a time.','For Ir-Ni-Ta check only prediction comparisons and sensitivity under feasible centres, without upgrading the prior upper or lower limit classifications. Treat each nominal once while distinguishing samples, bounds and directly stated outcome types.'],sha256={v.as_posix():sha(v)for v in paths}))
        fp.write_text(sha(p),encoding='ascii')
    assert sha(p)==fp.read_text()
    for k,h in js(p)['sha256'].items():assert sha(k)==h,k
def emit(n,df):
    p=D/(n+'.csv')
    if '--record'in sys.argv and not p.exists():save(df,p)
    t=pd.read_csv(p,keep_default_na=False,dtype=str).astype({k:float for k in df if df[k].dtype.kind in 'iuf'})
    pd.testing.assert_frame_equal(df,t,check_dtype=False,rtol=0,atol=1e-10)
def inputs():
    out={}
    for i,path in enumerate(files):
        for row in pd.read_csv(path,sep=';'if i<3 else '\t',keep_default_na=False,dtype=str).to_dict('records'):
            name=row['Состав, ат.%']if i<3 else row['formula']
            if i<3 and row['Система']not in systems:continue
            x=parse(name);s='-'.join(sorted(x))
            if s not in systems:continue
            assert s==systems[min(2,i)]
            assert min(x.values())>0 and abs(sum(x.values())-100)<1e-8
            k=key(normalize(x))
            if k not in out:out[k]=[s,name,*[x[c]/100 for c in s.split('-')],path.name]
            else:out[k][-1]+='|'+path.name
    b=pd.DataFrame(out.values(),columns='system formula x1 x2 x3 source'.split())
    emit('inputs',b);return b
def main():
    registration()
    b=inputs()
    print(b.groupby('system').size())
if __name__=='__main__':main()

