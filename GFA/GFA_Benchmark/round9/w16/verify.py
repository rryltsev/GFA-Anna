"""Round 9 closeout. Run with local venv and PYTHONPATH=local_lib;<project>. Read only by default."""
from .results import *
from . import intervals,figure,book_check,prepare
import subprocess,os
from urllib.parse import unquote
from datetime import datetime
manifest=T/'manifest.json'
documents=[W/'README.md',T/'phases/notes.md',T/'evidence/notes.md',T/'papers/notes.md']
def md_sources():
    files=set();remote=set();local=0
    for p in documents:
        for u in re.findall(r'\]\(([^)]+)\)',read(p)):
            if u.startswith('https://'):
                assert not re.search(r'\s',u)
                remote.add(u);continue
            f=P(os.path.normpath(p.parent/unquote(u.split('#')[0])))
            assert f==manifest or (f.is_file()and f.stat().st_size>0),(p,u)
            assert f.resolve().is_relative_to(P('.').resolve())
            if f not in {manifest,W/'Журнал.md'}:files.add(f)
            local+=1
    print('Internal links',local,'distinct external URLs',len(remote))
    return files
def inventory():
    f={p for p in T.rglob('*')if p.is_file()and '__pycache__'not in p.parts and p!=manifest}
    f.update(p for p in W.glob('*.csv'))
    f.update([W/'Dmax.png',W/'Dmax.pdf',W/'README.md',W/'План_12ч.md',W/'queue.py',prepare.destination])
    f.update(L.glob('*_09.*'))
    f.update([L/'Очередь_08.csv',L/'Очередь_08.md',P('registration.json'),R/'protocol.json',R/'mining/excluded.txt',R/'observations.csv',R/'Резерв.csv',R/'Системы.csv',W/'wave01.json'])
    f.update([W/f'w{i:02}/manifest.json'for i in range(2,16)])
    f.update([V/s for s in ['Сверка_120.csv','rational.csv','stress.csv','stress_by_system.csv','stress_folds.csv','stress_members.csv','stress_raw.csv','stress_delta.csv','phases/coverage.csv','attrition.csv']])
    f.update([B/s for s in ['predictions.csv','macro.csv','series.csv','cluster.csv','alternatives.csv','phase_balance.csv','protocol.json']])
    f.update([D/s for s in ['Ночной_резерв.csv','Отбор_01–15.csv','Карта_очереди.csv','Предел_по_системам.csv','Учёт_112.csv']])
    f.update((D/'finish').glob('*'))
    f.update([W/r['Файл'] for r in rc(W/'Dmax.csv')])
    f.update([W/r['Отчёт']for r in rc(T/'Прирост.csv')])
    f.update([W/f'w{i:02}/Резерв_{i:02}.csv'for i in range(2,16)])
    f.update(md_sources())
    return {p.as_posix():sha(p)for p in sorted(f)}
def agents():
    env=os.environ.copy()
    env.update(PYTHONUTF8='1',PYTHONPATH=os.pathsep.join([str(P('local_lib').resolve()),str(P('.').resolve())]),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    for item in ['papers','phases','evidence']:
        r=subprocess.run([sys.executable,'-B',str(T/item/'check.py')],capture_output=True,encoding='utf8',env=env)
        if r.returncode:print(r.stdout[-1000:],r.stderr[-1500:]);r.check_returncode()
        print(item,r.stdout.strip().splitlines()[-1])
def reconcile():
    assert sha(D/'manifest.json')=='a49a4762183d1a87b449c7e39329eccd4d4ca94180e369f594c9a90c4aa0d3f4'
    for p in (D/'finish').glob('*'):assert sha(p)==sha((W if p.name=='queue.py'else L)/p.name)
    prior=js(T/'replay.json')['stages']
    assert len(prior)==18 and all(p['returncode']==0 for p in prior)and prior[0]['module']=='round9.w15.check_stage --live' and prior[-1]['module']=='round8.verify'
    assert len(rc(W/'Отбор.csv'))==57 and len(rc(T/'evidence/Протоколы.csv'))==65
    assert len(rc(T/'evidence/Системы.csv'))==47 and len(rc(T/'evidence/Числа.csv'))==20
    assert sum(len([w for w in rc(W/'Dmax.csv')if w['Система']==r['Система']]) for r in rc(W/'Системы.csv'))==120
    assert len(rows(M/'formulas.csv'))==22508 and len(rows(B/'alternatives.csv'))==24
    assert len(rows(B/'phase_balance.csv'))==60
    core={r['Система']:r for r in rc(T/'phases/H15.csv')}
    assert len(core)==9 and [s for s,r in core.items()if r['Допуск H15']=='да']==['B-Co-W']
    for v in rc(W/'Системы.csv'):
        p=core[v['Система']]
        for name in ['C(H)','Hit@2(H)','C(H15)','Hit@2(H15)','Составов','Пар','Допуск H15']:assert p[name]==v[name],(v['Система'],name,p[name],v[name])
    assert len(rows(V/'stress_delta.csv'))==26
    for x in rows(V/'stress_delta.csv'):
        if x['metric']=='C':assert num(x['W_minus_negP'])<0
    a=rc(W/'Сравнение.csv')
    assert len(a)==52 and len(rc(T/'Контроль_метрик.csv'))==453
    s={(r['case'],r['method']):r for r in rows(V/'stress.csv')}
    for v in a:
        k=v['Вариант'];m=v['Метод'];p=s[k,('negP' if m=='−P'else m)]
        assert all(num(p[x])==num(v[y]) for x,y in zip(['systems','sources','n','pairs'],['Систем','Источников','Составов','Пар']))
        assert all(abs(num(p[x])-num(v[y]))<=F('5.00001e-10') for x,y in zip(['C','hit2','random'],['C','Hit@2','Случайный Hit@2']))
    print('Cross-file counts, phase eligibility, trial exclusions, scores and live queue matched.')
def main():
    rec='--record'in sys.argv;dry='--dry'in sys.argv
    if rec:assert not manifest.exists()
    before=inventory()
    if not (rec or dry):assert js(manifest)['sha256']==before
    intervals.main(validation(check_data(False),False));figure.make(False);book_check.main()
    agents();reconcile()
    assert before==inventory()
    if rec:
        manifest.write_text(json.dumps(dict(created=datetime.now().astimezone().isoformat(),description='Round 9 local closeout. Relative to GFA_Benchmark. Journal kept separate to avoid a hash cycle.',result={'strict':9,'needed':6,'observations':120,'unequal_pairs':641,'sources':7,'full_H15':1,'reserve_this_round':86,'queue':86,'priority':7},sha256=before),ensure_ascii=False,indent=2),encoding='utf8')
    if not dry:assert js(manifest)['sha256']==before
    print('W16 OK',len(before),'files checked. 9/15, new systems 0, H15 1. No patent: 8, 104, 602, 6.')
if __name__=='__main__':main()
