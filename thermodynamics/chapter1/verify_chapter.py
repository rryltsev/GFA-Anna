"""Read-only verification of the chapter 1 delivery, Python 3.11+."""
from pathlib import Path
from zipfile import ZipFile
import csv,hashlib,subprocess,sys,gzip,json,math,statistics
ROOT=Path(__file__).resolve().parent
def table(p):
    with (ROOT/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def check_au():
    root='audit/AuGaIn/results/'
    m=table(root+'published120.csv')+table(root+'cross_section.csv')
    tri=[r for r in m if r['kind']=='ternary']
    assert len(m)==253 and len(tri)==242 and len({(r['T_K'],r['x_Au'],r['x_In']) for r in tri})==241
    assert len({r['id'] for r in m})==253
    for r in m:
        a,b,c=[float(r['x_'+k]) for k in ['Au','Ga','In']]
        assert abs(a+b+c-1)<1e-10 and abs(float(r['derivative_error']))<1e-7
        assert abs(float(r['C3'])-float(r['C2'])-20.5*a*b*c)<1e-9
    for key,records in [('1223_II',[r for r in tri if r['id'].isdigit()]),('all_C54',tri)]:
        for method in ['C3','C2','M_V2','D_V2_RK']:
            score=next(r for r in table(root+'scores.csv') if r['weight']=='row' and
                       r['selection']==key and r['method']==method)
            assert len(records)==int(score['n'])
            assert abs(statistics.fmean(abs(float(r[method])-float(r['H_exp'])) for r in records)-float(score['MAE']))<1e-9
    eq=table(root+'phase_check.csv')
    assert len(eq)==311 and sum(r['grid']!='test' for r in eq)==293
    assert all(abs(float(r['error_kJ_mol']))<1.e-7 for r in eq)
    assert all(r['phases']==r['phases_two_signs']=='LIQUID' for r in eq if r['grid']!='test')
    byid={r['id']:r for r in eq if r['grid'] in ('table3','table4')}
    assert all(abs(float(byid[r['id']]['H_TDB'])-float(r['C3']))<1.e-8 for r in m)
    cov=table(root+'coverage427.csv')
    assert len(cov)==427 and sum(int(r['has_calphad']) for r in cov)==348
    print('Au-Ga-In: 242 observations, 241 unique ternary states, 348/427 archive rows with CALPHAD')

def check_md():
    root=ROOT/'umt/series26'
    sn=(root/'latest_snapshot.txt').read_text().strip()
    tasks=table(root/'snapshots'/sn/'dispatch.csv')
    done={(r['id'],r['replica']) for r in tasks if r['status']=='COMPLETED'}
    saved=table(root/'verified/replicas.csv')
    assert len(tasks)==78 and done=={(r['id'],r['replica']) for r in saved} and len(done)==len(saved)
    for r in saved:
        stem=r['id']+'_r'+r['replica']
        phase=json.loads((root/'verified'/(stem+'_phase.json')).read_bytes())
        assert phase['full_history'] and phase['last_step']==80000 and phase['sha256']==r['trajectory_sha256']
        with gzip.open(root/'verified'/(stem+'_production.csv.gz'),'rt',encoding='utf8') as f:
            seq=list(csv.DictReader(f))
        assert [int(s['step']) for s in seq]==list(range(50010,80001,10))
        h=statistics.fmean(((float(s['Epot_eV'])+float(s['Ekin_eV']))*96.48533212331+
                        1.01325*float(s['V_A3'])*6.02214076e-5)/800 for s in seq)
        assert math.isfinite(h) and abs(h-float(r['H_kJmol_atom']))<1.e-9
    print('Verified extension trajectories:',len(saved),'of 78')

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
    check_au()
    check_md()
    with ZipFile(ROOT/'audit/References/Источники_главы_1.xlsx') as z:
        assert z.testzip() is None and 'xl/worksheets/sheet13.xml' in z.namelist()
    assert len({s.lower() for s in (ROOT/'audit/References/Глава_1_DOI.ris').read_text('utf8').splitlines() if s.startswith('DO  - ')})==218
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
