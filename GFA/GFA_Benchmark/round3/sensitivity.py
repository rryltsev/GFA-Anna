"""Prespecified variations in transcription or admission. No retraining."""
from round3.cohort import *
from gfa_bench.metrics import evaluate_series
from gfa_bench.physics import score_compositions,predict_system
from gfa_bench.predict import tables

def fromfile(path):
    rows=[]
    for a in csv.DictReader(open(R/path,encoding='utf-8-sig'),delimiter='\t'):
        y=normalize(parse(a['formula']));s='-'.join(y)
        l,h,ol,oh=interval(a['Dmm']);x=list(y.values())
        rows.append(dict(a,system=s,series_id=s,track='rod',target='Dmax_mm',family=max(y,key=y.get),seen=False,screened=False,
             low=l,high=h,open_low=ol,open_high=oh,x1=x[0],x2=x[1],x3=x[2]))
    return pd.DataFrame(rows)
def scenarios(d):
    ho=d[d.system=='Al-Co-Ho'];er=d[d.system=='B-Co-Er'];fe=d[d.system=='B-Fe-Y']
    yield 'Ho_from_55',ho[ho.x3>=.55]
    yield 'CoErB_all_markers',pd.concat([er,fromfile('transition/approx.tsv')],ignore_index=True)
    yield 'FeYB_all_markers',fromfile('light/bounds_all.tsv')
    z=pd.read_csv(R/'early/FeBY_reader2.csv')
    yield 'FeYB_both_diameters',fe[fe.formula.isin(z[z.formula.duplicated()].formula)]
    yield 'AlCoEr_author_only',fromfile('light/er_intervals.tsv')
def run():
    d=read()
    r,h=tables()
    y=pd.read_csv(R/'systems.csv').query('not original_RF').set_index('system')
    out=[]
    for label,a in scenarios(d):
        s=a.system.iat[0];m=predict_system(s.split('-'),r,h)
        assert a.formula.is_unique and a.system.nunique()==1
        A=score_compositions(a[['x1','x2','x3']].to_numpy(),m)
        metrics,_=evaluate_series(a,pd.DataFrame({k:A[k] for k in ('W','negP','H')}),m)
        other=y.drop(index=s,errors='ignore')
        for q in metrics:
            k=q['method']
            q.update(scenario=label,systems=len(other)+1,C_novel=(other[k].sum()+q['C'])/(len(other)+1))
            out.append(q)
    z=pd.DataFrame(out); save(z,R/'sensitivity.csv')
    print(z[['scenario','method','n','pairs','C','hit2','C_novel']].round(5).to_string(index=False))
if __name__=='__main__':run()
