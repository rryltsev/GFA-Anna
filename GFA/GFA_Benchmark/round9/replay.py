"""Run the unchanged first-wave pilot against its own signed queue snapshot, then
verify the live queue separately, including every paper recovered after that wave.
Use python -B -m round9.replay instead of round9.pilot after the first recovery.
"""
from round9 import pilot
from round8.strict import P,sha,js
import csv,tempfile
R=P('round9');Q=P('literature_request')
def rd(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=';'))
def items(p):
    rows=rd(p);ids={int(r['№']):r['DOI'].lower() for r in rows}
    assert len(rows)==len(ids)==len(set(ids.values()))
    return ids
def run():
    signed=js(R/'wave01.json')['sha256']
    snap=R/'queue_wave01'
    assert sha('round9/pilot.py')==signed['round9/pilot.py']
    # An isolated copy keeps both the original snapshots and today's requests intact.
    with tempfile.TemporaryDirectory(prefix='r9_queue_')as temp:
        for p in snap.iterdir():
            assert sha(p)==signed[p.as_posix()]
            (P(temp)/p.name).write_bytes(p.read_bytes())
        old=Q/'Все_DOI_08.txt'
        (P(temp)/old.name).write_bytes(old.read_bytes())
        pilot.L=P(temp)
        try:pilot.study()
        finally:pilot.L=Q
    active=items(Q/'Очередь_09.csv');done=items(Q/'Получены_09.csv')
    assert not set(active)&set(done)and not set(active.values())&set(done.values())
    allrows=items(snap/'Очередь_09.csv')
    for path in sorted((R/'queue_add').glob('*.csv')):
        pairs=items(path)
        assert not set(allrows)&set(pairs) and not set(allrows.values())&set(pairs.values())
        allrows.update(pairs)
    assert allrows=={**active,**done}
    assert items(Q/'Очередь_08.csv').items()<=allrows.items()
    for row in rd(Q/'Получены_09.csv'):
        p=P(row['Файл'])
        assert p.is_file()and p.stat().st_size>1000 and row['URL'].startswith('https://')
        if p.suffix=='.pdf':assert p.read_bytes().startswith(b'%PDF-')
    rows=rd(Q/'Очередь_09.csv')
    for t,s in [('Все',rows),('Новые',[k for k in rows if k['Добавлена']=='да']),('Приоритет',[k for k in rows if k['Приоритет']=='Первая очередь'])]:
        vals=(Q/(t+'_DOI_09.txt')).read_text(encoding='utf-8-sig').splitlines()
        assert len(vals)==len(s) and set(vals)=={k['DOI']for k in s}
    print('Unchanged pilot with signed snapshot OK. Current DOI queue verified, active',len(active),'retrieved',len(done),'accounted for',len(allrows))
if __name__=='__main__':run()
