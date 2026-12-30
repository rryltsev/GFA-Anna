"""Freeze the scope of secondary checks separately from the H15 benchmark."""
from round8.strict import R,js,P,sha,write,lock
import sys,datetime
D=P('round9/w12');W=D.parent;A=D/'phase';S=D/'supp'
def design(create=False):
    lock()
    p=D/'design.json';h=p.with_suffix('.sha256')
    paths=[A/s for s in ['Ce_segment.csv','Ce_samples.csv','Ce_methods.csv','Ce_Nakotte.csv','Ce14_2.jpg']]
    paths+=[S/s for s in ['Nd_gr8.jpg','Nd.json','alcl_gr1.jpg','alcl_gr4.jpg']]
    paths+=[D/'design.py',W/'w03/yb.py',W/'w08/plateau.csv',R/'phase_points.csv',R/'phase_centres.csv',R/'phase_scores.csv',R/'observations.csv',R/'predictions.csv',P('round7/structural/models.json'),P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py')]
    if create:
        assert not p.exists() and not h.exists()
        write(p,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='Secondary retrospective diagnostics only. Existing R8 scores and D known. No new equilibrium admissions.',
        Ce='Run full 5 x 3 x 2 structural sensitivity on R8 combined. BaAl4 as original, both removed, endpoints substituted, eight reported nominal specimens substituted, continuous between endpoints substituted only as a sensitivity scenario. Cross with a single 1:13 site as reported, EDS or ICP-OES. Cross with optional two noncoincident 1:2 specimens. Never infer a common temperature. Check balance, co-minimal distances, analytic minimum on segment, centre motion, scores, C and Hit@2 for all eight. f=0.15 throughout. If unaffected, bound distance to the entire Ce<=1/3 region separately for each centre.',
        Nd='Check 773 K fig.8 against printed endpoints in abstract, 3 vertices and binary sides, 16/33/17 regions, keep disputes separate. Neither magnetization specimen carries a numerical Dmax. Do not calculate C.',
        La='Check five assignments from x=0 against fixed w08 plateau certificates. No equilibrium inference.',
        sha256={p.as_posix():sha(p)for p in paths}))
        h.write_text(sha(p),encoding='ascii')
    assert sha(p)==h.read_text()
    for k,v in js(p)['sha256'].items():assert sha(k)==v,k
if __name__=='__main__':design('--register'in sys.argv)
