"""Проверки для стартового пакета, без запуска MD."""
import csv, json, sys, subprocess, unittest
from pathlib import Path
root=Path(__file__).resolve().parent
def run():
    order=[sys.executable,'-B']
    subprocess.run(order+[str(root/'plan.py')],check=True)
    def rows(name):
        with (root/'design'/name).open(encoding='utf-8') as f:return list(csv.DictReader(f))
    c,w=rows('chains.csv'),rows('windows.csv')
    d=rows('decision_template.csv')
    assert len(d)==40 and len({tuple(i[k] for k in ['composition','T_K','center','mode']) for i in d})==40
    assert sum(i['role']=='primary' for i in d)==20 and all(i['status']=='pending' for i in d)
    assert len(c)==len({v['chain'] for v in c})==24
    assert len(w)==len({v['window'] for v in w})==48
    assert len({i[key] for i in c for key in i if key.startswith('seed_')})==96
    assert sum(float(i['base_ps']) for i in c)==10560
    assert sum(int(i['dense_inside_obs_ps']) for i in w)==160
    for ch in c:
        assert sum(int(ch[f'n_{x}']) for x in ('Zr','Ni','Cu','Al'))==1000
        assert ('development' if int(ch['rep'])<3 else 'validation')==ch['split']
        a,b=[v for v in w if v['chain']==ch['chain']]
        assert (a['T_K'],b['T_K'])==('1600','1300')
        assert a['npt_checkpoint']==b['cooling_from']
        assert ch['split']==a['split']==b['split']
    assert not any(v['dense_inside_obs_ps']!='0' for v in w if v['split']=='validation')
    subprocess.run(order+['-m','unittest','discover','-v'],cwd=root/'starter',check=True)
    subprocess.run(order+['demo.py'],cwd=root/'starter',check=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Disable Python optimization for validation')
    run()
