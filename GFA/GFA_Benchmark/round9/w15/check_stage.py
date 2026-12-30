"""Re-check offline using the two frozen states of the queue. Run from GFA_Benchmark."""
from .base import *
from . import library,metadata,integrate,bridge
from .edge import check
import subprocess,os
def gather():
 files={p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts and p!=D/'manifest.json'}
 files|={P(i) for i in js(D/'start.json')['hashes']}
 files|={P(i) for i in js(D/'cached.json')}
 files|={W/'queue_add/w15.csv',W/'w10/supp/pending.csv',R/'Резерв.csv',B/'phase_models.json',V/'Отбор_01–14.csv',P('registration.json'),A/'design.json',P('data/bulk.csv'),P('expansion/coverage.csv'),V/'audit.py',W/'Резерв_01.csv'}
 return {p.as_posix():sha(p)for p in sorted(files)}
def agents():
 base=gather()
 local=os.environ.copy();local['PYTHONPATH']=os.pathsep.join([str(P('local_lib').resolve()),str(P('.').resolve())])
 for path in ['bulk/verify.py','rare/check.py','phases/check.py']:
    q=subprocess.run([sys.executable,'-B',str(D/path)],capture_output=True,encoding='utf-8',env=local)
    if q.returncode:print(q.stdout,q.stderr);q.check_returncode()
    print(path,q.stdout.splitlines()[-1])
 assert base==gather()
def verify():
 assert js(D/'start.json')['hashes']=={k:sha(k)for k in js(D/'start.json')['hashes']}
 assert len(js(D/'cached.json'))==269 and len(js(D/'inventory.json'))==1878
 assert len(csvrows(D/'local_links.csv'))==236
 assert set(t['no']for t in csvrows(D/'check_titles.csv'))==set('27 28 29 54 75 83 105 107 109'.split())
 assert all(sha(z['source'])==z['sha256'] for z in csvrows(D/'access.csv'))
 allreq=[json.loads(line)for line in read(S/'access.jsonl').splitlines()]
 assert len(allreq)==127 and sum(r.get('status')==200 for r in allreq)==81
 for r in allreq:
    if 'error'in r:continue
    p=S/r['name']
    assert r['sha256']==sha(p)and r['bytes']==p.stat().st_size
 assert len(js(S/'web.json'))==21 and sum(len(z['q'])for z in js(S/'web.json'))==59
 assert not js(S/'mpg100_public.json').get('files')
 assert all(v['add_to_H15']=='0'for v in csvrows(D/'phases/samples.csv'))
 assert [r['system']for r in csvrows(V/'phases/coverage.csv')if r['admitted_h15']=='1']==['B-Co-W']
 assert all(v['sha256']==sha(D/'phases'/v['file'])for v in csvrows(D/'phases/manifest.csv'))
 assert len(csvrows(D/'phases/manifest.csv'))==133
 assert len(js(D/'bulk/locked.json'))==222
 assert len(csvrows(D/'rare/review.csv'))==26
 s=read(D/'replay.log').splitlines()
 assert len(s)==36 and s[-2]=='Manifest OK 604' and 'active 86 retrieved 3'in s[-6]
 print('Earlier replay',s[0],s[-1])
 for f in [D/'README.md',D/'rare/notes.md',D/'bulk/notes.md',D/'phases/notes.md',*(D/'edge').glob('*.md'),D/'finish/Очередь_09.md']:
    if f==D/'README.md'and '--dry'in sys.argv and not f.exists():continue
    for t in re.findall(r'\]\(([^)]+)\)',read(f)):
        if t.startswith(('https://','http://','#','mailto:')):continue
        x=(L if f.name=='Очередь_09.md'else f.parent)/unquote(t.split('#')[0])
        assert x.exists() or x==D/'manifest.json',(f,t)
def main():
 p=D/'manifest.json';rec='--record'in sys.argv
 if rec:assert not p.exists()
 elif '--dry'not in sys.argv:assert js(p)['sha256']==gather()
 if rec or '--live'in sys.argv:
    for f in (D/'finish').iterdir():
        assert sha(f)==sha((W if f.name=='queue.py'else L)/f.name)
 verify();agents();metadata.main();integrate.run();bridge.run();bridge.local();check.run();library.main()
 if '--dry'in sys.argv:return
 if rec:emit(p,dict(utc=datetime.now(timezone.utc).isoformat(),description='Offline consistency audit. Prior snapshot + amendments. No admission. The w15/finish copy of the article queue is authoritative here.',sha256=gather()))
 assert js(p)['sha256']==gather()
 print('w15 OK. SHA-256 files',len(js(p)['sha256']),'Strict 9 systems, 120 points. Full H15 1. Reserve 86. Queue 86, priority 7.')
if __name__=='__main__':main()

