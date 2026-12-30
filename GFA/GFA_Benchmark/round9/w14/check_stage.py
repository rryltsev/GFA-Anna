"""Offline verification. Optional --train refits the forests. Never regenerates saved estimates."""
from .audit import *
from . import draft,uploads,cerium,figure,ho,robust,recover
from .scan import analyse,extract
from .patent import read
import subprocess
from datetime import datetime,timezone
from urllib.parse import unquote

def agents():
 for n,p,k in [('phases','manifest.csv','file'),('rare','bundle.csv','filename'),('light','locked.json','')]:
    d=D/n;file=d/p
    source=js(file) if not k else {v[k]:v['sha256'] for v in rows(file)}
    assert len(source)=={'phases':103,'rare':180,'light':197}[n]
    for v,h in source.items():assert sha(d/v)==h,(n,v)
    assert not {v.name for v in d.iterdir() if v.is_file()and v.name!=p}-source.keys()
    print(n,'verified',len(source))
 assert all((D/'phases'/r['asset']).is_file()for r in rows(D/'phases/structural_candidates.csv'))
 assert all(t['add_to_core']=='0'for t in rows(D/'phases/structural_candidates.csv'))
 assert len(rows(D/'phases/evidence.csv'))==35
 for p in [D/'light/verify.py',D/'rare/finalcheck.py']:
    subprocess.run([sys.executable,'-B',p.name],cwd=p.parent,check=True)
def check_ocr():
 analyse.main()
 backup={}
 for k in range(4):
    for ln in (D/f'scan/work{k}.jsonl').read_text(encoding='ascii').splitlines():
        v=json.loads(ln);id=tuple(v[:3]);assert id not in backup
        backup[id]=v
 assert len(backup)==2539
 for row in extract.cached():assert row==backup.pop(tuple(row[:3]))
 assert not backup
 assert len(rows(D/'scan/renders.csv'))==4396
 vals=[t for t in rows(D/'scan/formula.csv')if t['status']=='candidate']
 assert len(vals)==93 and len({t['key']for t in vals})==47
 assert len({t['key']for t in vals if t['w13']=='0'})==37
 assert len({t['key']for t in vals if t['near_mm']=='1'or t['near_rod']=='1'})==14
 assert sorted((t['system'],t['compositions'])for t in rows(D/'scan/summary.csv')if int(t['compositions'])>=5 and t['status']=='candidate')==[('C-Nb-Ni','5'),('Ir-Ni-Ta','5')]
def literature():
 q=rows(W/'queue_add/w14.csv',';');assert [r['№']for r in q]==list(map(str,range(108,112)))
 for r,f in zip(q,['supp/xu','phases/Hua_c','phases/Pang_c','phases/Ho_Al_c']):
    v=js(D/(f+'.json'))['message']
    assert r['DOI'].lower()==v['DOI'].lower()and r['Ссылка']=='https://doi.org/'+r['DOI']
    assert v['page'].replace('-','–')in r['Статья']
 for line in (D/'supp/access.jsonl').read_text(encoding='utf8').splitlines():
    v=json.loads(line)
    if v.get('sha256'):assert sha(D/'supp'/v['name'])==v['sha256']
 assert len(js(D/'supp/web.json'))==20
 docs=[D/'README.md',D/'scan/notes.md',D/'patent/notes.md',D/'phases/notes.md',D/'rare/README.md',D/'light/notes.md']
 for p in docs:
    if '--dry'in sys.argv and not p.exists():continue
    for url in re.findall(r'\]\((?!https?://)([^)]*)\)',p.read_text(encoding='utf-8')):
        assert (p.parent/unquote(url.split('#')[0])).is_file(),(p,url)
def extra():
 # All predictions in the sensitivity file must use the exact corresponding
 # observation sets, including loss of a whole system below the eligibility threshold.
 inputs={t['obs_id']:t for t in rows(R/'observations.csv')}
 new=rows(D/'stress_members.csv');raw=rows(D/'stress_raw.csv')
 cases=sorted({t['case']for t in new})
 assert len(cases)==13 and len(new)==1560 and len(raw)==4236
 test={(t['case'],t['obs_id']):t['system'] for t in new if t['status']=='kept'}
 assert len(test)*3==len(raw)
 assert all(t['system']==test[t['case'],t['obs_id']]for t in raw)
 assert all(len({t['obs_id']for t in new if t['case']==u})==120 for u in cases)
 agg=rows(D/'stress_by_system.csv')
 results={(r['case'],r['system'],r['method']):r for r in agg}
 scores={t['obs_id']:t for t in rows(B/'predictions.csv')}
 fresh=collections.defaultdict(list)
 for t in raw:fresh[t['case'],t['obs_id']].append(F(t['pred']))
 for code,s,m in results:
    ids=[i for (k,i),group in test.items()if k==code and s==group]
    assert len(ids)>=5 and len({inputs[i]['series_id']for i in ids})==1
    y=[F(inputs[i]['low'])for i in ids]
    z=[sum(fresh[code,i])/3 if m=='RF'else F(scores[i]['RF'if m=='RF_old'else m]) for i in ids]
    vals=draft.metrics(y,z);prev=results[code,s,m]
    assert int(prev['pairs'])==vals[0]>=3
    assert all(abs(F(prev[k])-v)<F('1e-12')for k,v in zip(['C','hit2','random'],vals[-3:]))
 print('Independent scores',len(results),'scenario, chemistry, method combinations')
def gather():
 files={p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts and p!=D/'manifest.json'}
 files|={W/'queue_add/w14.csv',R/'Dmax_строго.csv',R/'Резерв.csv',A/'sources/source.json',B/'pdf_unique.csv',B/'pdf_refs.csv',B/'ref_matches.csv',B/'macro.csv',B/'contrasts.csv',B/'Отбор_01–13.csv',W/'Резерв_01.csv',P('expansion/rare/patent.tsv'),P('expansion/rare/CN102534434A.pdf'),P('round4/light/YbWang09.pdf'),W/'w12/alloys/Tr1.pdf',W/'w12/secondary.csv'}
 files|={W/f'w{i:02}/Резерв_{i:02}.csv'for i in range(2,14)}
 for p in ('plan','cerium','ho'):files.update(P(v)for v in js(D/(p+'.json'))['hashes'])
 return {p.as_posix():sha(p)for p in sorted(files)}
def main():
 p=D/'manifest.json'
 if '--record'in sys.argv:assert not p.exists()
 elif '--dry'not in sys.argv:assert js(p)['sha256']==gather()
 agents();literature();check_ocr();read.audit();recover.main();compare();uploads.main()
 draft.main();cerium.main();ho.evaluate();robust.main(train='--train'in sys.argv);figure.data();extra()
 if '--dry'in sys.argv:return
 if '--record'in sys.argv:
    hashes=gather()
    obj=dict(utc=datetime.now(timezone.utc).isoformat(),description='Offline. No strict admissions. Results for control and sensitivity only.',sha256=hashes)
    p.write_text(json.dumps(obj,indent=1,ensure_ascii=False),encoding='utf8')
 assert js(p)['sha256']==gather()
 print('w14 verified',len(gather()),'SHA-256. Strict 9, 120 points, 641 pairs, 7 sources. H15 1. Night reserve 82.')
if __name__=='__main__':main()
