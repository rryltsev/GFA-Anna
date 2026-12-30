"""Retrospective replay and sensitivity specification fixed before computations in w13."""
import sys,json,datetime
from round8.strict import P,R,prev,write,js,sha,data
from round9.w12.freeze import main as check_frozen
D=P('round9/w13');W=D.parent;U=W/'w12';S='B-Co-W'
def register(record=False):
    check_frozen()
    p=D/'protocol.json';h=D/'protocol.sha256'
    if record:
        assert not p.exists() and not h.exists()
        files=[D/'design.py',U/'lock_Dmax.json',U/'lock_H15.json',U/'Dmax_fixed.csv',U/'B-Co-W_fixed.csv',R/'protocol.json',R/'manifest.json',R/'strict.py',R/'folds.json',R/'observations.csv',R/'predictions.csv',R/'series.csv',R/'test_rf.csv',R/'summary.csv',R/'sensitivity.csv',R/'contrasts.csv',R/'allpairs.csv',prev/'models.json',prev/'scores.parquet',P('gfa_bench/data.py'),P('gfa_bench/ml.py'),P('gfa_bench/physics.py'),P('gfa_bench/metrics.py'),P('gfa_bench/phys_phases.py')]
        files+=list(P('raw').glob('matminer-*.whl'))
        for b in ['h15','partial','structural']:files.append(prev/b/'models.json')
        write(p,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        status='Retrospective, R8 data and prior scores known. No changes to benchmark, f, subsets or fitted hyperparameters.',
        scope='Round 8 strict with W12 locks. Check 9 chemistries/7 sources. Compare W minus negP primary. Same metrics and grouped bootstrap as R8. Report no substitution of geometry or Dmax. Check every prediction and pair and explicit tie probabilities.',
        models='Rebuild M from composition. 500-tree RF of log10(D/mm) with min_samples_leaf=2, max_features=.5, weighting each training chemistry equally, 3 seeds 20261228..30, leave entire source and chemistry out. Compare full out-of-fold refits with R8. For each of seven sources deleted and the two flagged Co-W-B readings deleted together, report RF retrained versus simply restricting test outputs. A complete experiment drop is not a new independent experiment. Include seed spread.',
        uncertainty='Preserve R8 system-weighted vs separately source-weighted measures. Additional exact multinomial bootstrap on independent sources retaining original ratio sum over chemistries / number of chemistries, and exact conditional null probability for Hit@2 for each set if every chemistry receives an independent uniformly random choice. Label limitations.',
        phase='Redistribute all three lists for each chemistry in h15, structural and partial separately, f=0.15. Reproduce B-Co-W all 17 rods as the only reviewed primary. Check element balance and minimum-distance active sites. Exhaust all 2^15 choices of non-element positions from extended B-Co-W, including 2^12 core-only positions. Pure elements always kept. Compare solver, use active-set certificates, report gaps, changes to pairs and Hit@2, including omission of the two flagged rods. These artificial subsets are not independent phase diagrams. Assess analytical limits for arbitrary added phases with fixed h and f, using separation of B and Co between both centres and all rods. No tuning.',
        new_sources='Follow up investigations after W12 in separate folders. Never count secondary reviews as measurements. Include a late addition to the benchmark only after the full original eligibility and separation checks, in a new version.',
        sha256={f.as_posix():sha(f)for f in sorted(files)}))
        h.write_text(sha(p),encoding='ascii')
    assert sha(p)==h.read_text()
    for k,v in js(p)['sha256'].items():assert sha(k)==v,k
if __name__=='__main__':register('--register'in sys.argv)
