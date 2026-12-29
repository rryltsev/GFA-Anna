"""Offline checks for the R9 comparison. Read-only for the repository. Python 3.10+."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys, os
ROOT=Path(__file__).resolve().parent

def run(*args):
    subprocess.run([sys.executable,'-B',*args],cwd=ROOT,check=True,
                   env=dict(os.environ,PYTHONUTF8='1',PYTHONNOUSERSITE='1',PYTHONPATH=''))

def main():
    run('integrity/audit.py')
    run('verify.py')
    run('all_rounds/check.py')
    run('seeds/offline.py')
    run('triples/run.py')
    for name in ['sources','inversions']:
        run(f'{name}/{name}.py','--input','results','--out',f'{name}/tables','--check')
    run('tail/run.py','--input','.','--out','tail/tables','--check')
    run('spatial/run.py','--check')
    run('unified/run.py','--check')
    run('unified/random_features/score.py','--check')
    run('h_feature/score.py','--check')
    run('matched/evaluate.py','--check')
    run('calibration/test_lad.py')
    run('calibration/audit.py','--check')
    run('conditional/audit.py','--check')
    run('filter_cost/audit.py','--check')
    run('chemistry/audit.py','--check')
    run('m09/audit.py','--check')
    run('extension/audit.py','--check')
    run('evidence/audit.py','--check')
    run('reference/audit.py','--check')
    run('physical/audit.py','--check')
    run('m05/audit.py','--check')
    run('design/audit.py','--check')
    run('constants/audit.py','--check')
    run('stress/audit.py','--check')
    run('stress_seeds/audit.py','--check')
    run('stress_h/audit.py','--check')
    run('release/audit.py','--check')
    run('inference/audit.py','--check')
    run('synthesis/audit.py','--check')
    with TemporaryDirectory(prefix='r9_audit_') as tmp:
        for name in ['budgets','filter']:
            dest=Path(tmp)/name
            for task in ['analyze','verify']:
                run(f'{name}/{task}.py','--input','results','--out',dest)
            saved=ROOT/name/'results'
            expected={f.name for f in saved.glob('*.csv')}
            regenerated={f.name for f in dest.glob('*.csv')}
            if not expected or expected!=regenerated:raise ValueError((name,expected,regenerated))
            for n in expected:
                if (dest/n).read_bytes()!=(saved/n).read_bytes():raise ValueError((name,n))
    print('OK | R9 snapshot, four-round union, sources, seeds, triples, budgets, inversions, diameter threshold, spatial coverage, filter, unified budgets and sources, M12, H features, matched fits, calibration, X21_C, filter costs, chemistry, M09 refits, extension, evidence, reference replays, physical criteria, M05 order, design strata, constants, stress refits, stress seeds, stress H features, multi-series assembly, paired intervals, sign tests and synthesis')
if __name__=='__main__':main()
