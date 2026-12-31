"""Read-only verification of the chapter 1 delivery, Python 3.11+."""
from pathlib import Path
from zipfile import ZipFile
import csv,hashlib,subprocess,sys
ROOT=Path(__file__).resolve().parent
def table(p):
    with (ROOT/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def main():
    if not __debug__:raise RuntimeError('Assertions required')
    checks=ROOT/'SHA256SUMS.txt'
    if checks.exists():
        seen=set()
        for row in checks.read_text(encoding='utf8').splitlines():
            sha,name=row.split('  ',1)
            p=(ROOT/name).resolve()
            assert p.is_relative_to(ROOT) and p not in seen and hashlib.sha256(p.read_bytes()).hexdigest()==sha,name
            seen.add(p)
        print('SHA-256:',len(seen))
    for p in [ROOT/'План_главы_1_Майорова_v2.docx',ROOT/'audit/Assignment/ТЗ_Миедема_Майорова.docx']:
        with ZipFile(p) as z:assert 'word/document.xml' in z.namelist() and z.testzip() is None
    with (ROOT/'audit/Assignment/Miedema_157.csv').open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.reader(f,delimiter=';'))
        assert len(rows)==158 and len({len(r) for r in rows})==1
    data=table('audit/BinaryCALPHAD/comparison157.csv')
    assert len(data)==157 and len({r['id'] for r in data})==157
    assert {r['pair'] for r in data if not r['model']}=={'Na-Tl'}
    assert len({r['pair'] for r in data if r['model']})==44
    assert sum(bool(r['model']) and r['T_match']=='1' for r in data)==133
    assert [r['id'] for r in data if r['liquid_split']=='1']==['280']
    assert len(table('audit/ChapterComparison/results/archive427.csv'))==427
    assert len(table('audit/BinaryComparison/results/revised94.csv'))==94
    plans=table('umt/series26/inputs/slots.csv')
    assert len(plans)==len({r['seed'] for r in plans})==78
    assert {int(r['id']) for r in plans}==set(range(658,685))-{671}
    for p in sorted((ROOT/'umt/series26/snapshots').glob('*/qc/comparison29.csv')):
        subset=table(p)
        assert len(subset)==29
        assert all((int(r['complete_starts'])==3)==bool(r['GRACE']) for r in subset)
    subprocess.run([sys.executable,'-I','-B',str(ROOT/'umt/final_review/production.py')],check=True)
    print('OK: assignments, H_mix, pilot, 26 additional compositions, 78 starts')
if __name__=='__main__':main()
