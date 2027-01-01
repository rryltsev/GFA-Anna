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
    print('Au-Ga-In: 242 observations, 241 unique ternary states, 348/427 before the Y extension')

def check_extension():
    root='audit/Remaining/'
    base=table('audit/AuGaIn/results/coverage427.csv')
    ext=table(root+'results/coverage427.csv')
    assert len(ext)==len({r['id'] for r in ext})==427
    assert sum(int(r['has_calphad_before_Ag']) for r in ext)==407
    assert sum(int(r['has_calphad']) for r in ext)==410
    assert [sum(bool(r[k]) for r in ext) for k in ('C2_nominal','C3_nominal')]==[348,272]
    assert len({r['system'] for r in ext if r['has_calphad']=='1'})==9
    yy=table(root+'YSystems/results/calc.csv')
    y={r['id']:r for r in yy}
    assert list(map(int,y))==list(range(702,761))
    eq=table(root+'YSystems/results/equilibria.csv')
    assert len(eq)==177 and {r['id']for r in eq if r['grid']=='exp' and r['assemblage']!='LIQUID'}=={'738','739'}
    assert {(r['id'],r['grid'])for r in eq}=={(i,k) for i in y for k in ('exp','archive','cell')}
    for r in eq:
        k={'exp':'C2_exp','archive':'C2_nominal','cell':'C2_cell'}[r['grid']]
        assert abs(float(r['H_pycalphad_kJ_mol'])-float(y[r['id']][k]))<1.e-7
        if r['grid']=='exp':assert r['assemblage']==y[r['id']]['phase_C2'] and float(r['balance_error'])<1.e-6
    for s in table(root+'YSystems/results/scores.csv'):
        sel=s['selection']
        group=[r for r in yy if r['system']==s['system'] and (sel=='all' or
               sel=='phase_only' and r['phase_C2']=='LIQUID' or sel=='screened' and r['status']=='screened')]
        assert len(group)==int(s['n'])
        assert abs(statistics.fmean(abs(float(r[s['method']])-float(r['H_exp'])) for r in group)-float(s['MAE']))<1.e-8
    extra=table(root+'YSystems/results/extra.csv')
    phases=table(root+'YSystems/results/extra_equilibria.csv')
    assert len(extra)==len(phases)==8 and not {x['id'] for x in extra}&{x['id'] for x in ext}
    for x,q in zip(extra,phases):
        assert x['id']==q['id'] and x['phase']==q['assemblage']=='LIQUID'
        assert abs(float(x['C2_exp'])-float(q['H_pycalphad_kJ_mol']))<1.e-7
    ag=table(root+'AgLiSb/results/calc.csv')
    fe=table(root+'AlFeGe/results/diagnostic17.csv')
    assert len(ag)==3 and len(fe)==17
    diag={r['id']:(r['C2_exp'],r['status']) for r in ag}
    diag.update({r['id']:(r['H_hybrid'],r['model']) for r in fe})
    new={r['id']:r for r in table(root+'AgLiSb/followup/results/calc.csv')}
    assert new.keys()=={'860','861','862'}
    assert abs(statistics.fmean(abs(float(r['C2_exp'])-float(r['H_exp'])) for r in new.values())-1.95141)<1.e-5
    nist=table(root+'AgLiSb/followup/results/binary104.csv')
    assert len(nist)==104 and sum(int(r['within_U95']) for r in nist)==53
    natl=table(root+'NaTl/followup/Iwase1984_table4.csv')
    assert len(natl)==9 and all(abs(float(r['H_kJ_mol'])-673*float(r['S_J_mol_K'])/1000-float(r['G_kJ_mol']))<.006 for r in natl)
    assert float(natl[4]['H_kJ_mol'])==-11.8 and float(natl[4]['x_Na'])==.5
    ras=table(root+'NaTl/associated.csv')
    assert len(ras)==6 and all(r['status']=='RAS_diagnostic_only' and abs(float(r['check_J_mol']))<.0001 for r in ras)
    for a,b in zip(base,ext):
        i=b['id']
        assert all(a[k]==b[k] for k in ('id','system','form','T_K','H_archive','C3_nominal'))
        assert b['C2_nominal']==(y[i]['C2_nominal'] if i in y else new[i]['C2_nominal'] if i in new else a['C2_nominal'])
        assert bool(b['C2_nominal'] or b['C3_nominal'])==(b['has_calphad']=='1')==(i not in diag or i in new)
        assert (b['has_calphad_before_Ag']=='1')==(i not in diag)
        assert (b['diagnostic_H'],b['diagnostic_method'])==diag.get(i,('',''))
    print('CALPHAD: 407 + 3 projected = 410/427 ternary rows, 177 Y checks, 104 binary Ag-Li observations')

def check_fege():
    root='audit/Remaining/'
    base=table(root+'results/coverage427.csv')
    liquid=table(root+'results/coverage427_liquid.csv')
    z=root+'AlFeGe/liquid1978/results/'
    fe={r['id']:r for r in table(z+'calc.csv')}
    assert set(fe)=={str(i)for i in range(761,778)}
    assert len(liquid)==427 and len({r['system'] for r in liquid})==10
    assert sum(bool(r['C2_nominal'])for r in liquid)==365
    assert sum(bool(r['C3_nominal'])for r in liquid)==272
    for r,q in zip(liquid,base):
        idx=r['id']
        assert r['has_liquid_model']=='1' and q['has_calphad']==r['has_calphad_baseline']
        assert all(r[k]==q[k] for k in ['id','form','H_archive','T_K','C3_nominal'])
        if idx not in fe:
            assert q['C2_nominal']==r['C2_nominal']
            continue
        y=fe[idx]
        a,f,g=map(float,[y['x_Al'],y['x_Fe'],y['x_Ge']])
        h=a*f*(-89.1191-10.7525*(a-f)+3.1032*(a-f)**2)+a*g*(-14.869+3.325*(a-g))+f*g*(-37.484+15.385*(g-f))
        assert r['C2_nominal']==y['C2_exp']==y['C2_cell']
        assert abs(h-float(r['C2_nominal']))<1.e-8 and abs(float(y['check_derivative']))<1.e-7
    checks=table(z+'pycalphad.csv')
    assert len(checks)==28 and all(abs(float(r['dH']))<1.e-8 and abs(float(r['dGex']))<1.e-7 for r in checks)
    assert {r['id']for r in checks if r['T_K']=='1740'}==set(fe)
    assert all(abs(float(r['HM_MIX'])-float(fe[r['id']]['C2_exp']))<1.e-8 for r in checks if r['T_K']=='1740')
    assert abs(statistics.fmean(abs(float(r['C2_exp'])-float(r['H_exp']))for r in fe.values())-.919590316)<1.e-8
    assert len(table(z+'replay1870.csv'))==11 and len(table(z+'versus1988.csv'))==21
    assert len(table(z+'variants.csv'))==18
    print('Al-Fe-Ge: 17 liquid C2 estimates, 28 TDB checks, expanded inventory 427/427')

def check_natl():
    base='audit/Remaining/'
    q=base+'NaTl/qca2024/'
    old=table('audit/BinaryCALPHAD/comparison157.csv')
    new=table(base+'results/coverage157_liquid.csv')
    assert len(new)==len(old)==157 and [r['id']for r in new if r['liquid_class']!='baseline']==['419']
    for a,b in zip(old,new):
        assert all(a[k]==b[k]for k in ('id','pair','T','reference','xB','origin','model','revised_use','H_CALPHAD'))
        if a['id']=='419':
            assert not a['H_CALPHAD'] and b['liquid_class']=='QCA_RK_Panthi2024'
            assert abs(float(b['H_liquid'])+11.2576273982)<1.e-8
        else:assert b['H_liquid']==a['H_CALPHAD']!=''
    src=table(q+'input.csv')
    assert [tuple(float(r[k]) for k in ('w673','slope','w1000')) for r in src]==[
        (-1.185,-.921,-1.099),(-7.122,3.910,-3.514),(5.221,-8.994,.573)]
    rk=table(q+'rk.csv')
    assert len(rk)==3 and [r['order'] for r in rk]==['0','1','2']
    rows=table(q+'comparison.csv')
    pc=table(q+'pycalphad.csv')
    assert len(rows)==len(pc)==18
    assert {(float(r['x_Na']),int(r['T_K']))for r in rows}=={(i/10,t)for t in (673,1000)for i in range(1,10)}
    iw=table(base+'NaTl/followup/Iwase1984_table4.csv')
    by_state={(int(v['T_K']),float(v['x_Na'])):v for v in pc}
    assert len(by_state)==18
    for r in rows:
        u=float(r['x_Na'])
        t=int(r['T_K'])
        v=by_state[t,u]
        c=1-u
        weights=[u*c,c/6+c*c-5*c**3/3+c**4/2,-c/4+c*c/2-c**4/4]
        h=8.31446261815324*673*sum(w*(float(y['w673'])-float(y['slope'])) for w,y in zip(weights,src))/1000
        hr=u*c*sum(float(y['A_J_mol'])*(u-c)**i for i,y in enumerate(rk))/1000
        assert max(abs(h-a)for a in (hr,float(r['H_mix_kJ_mol']),float(v['HM_MIX'])))<1.e-8
        assert abs(float(v['dGex']))<1.e-8
        assert (r['id']=='419')==(t==673 and u==.5)
        if t==673:
            obs=iw[round(10*u)-1]
            assert float(obs['x_Na'])==u and abs(h-float(obs['H_kJ_mol'])-float(r['err_H']))<1.e-8
    assert abs(statistics.mean(abs(float(r['err_H']))for r in rows if r['T_K']=='673')-.34657089064)<1e-8
    print('Na-Tl: QCA and RK verified at 18 states. Independent EMF comparison at 9 compositions. CALPHAD baseline 156/157 unchanged.')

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
    windows=table(root/'verified/windows.csv')
    blocks=table(root/'verified/block_checks.csv')
    assert len(windows)==len(done) and len(blocks)==8*len(done)
    assert {(r['id'],r['replica']) for r in windows}==done
    for r in windows:
        grid=[a for a in blocks if (a['id'],a['replica'])==(r['id'],r['replica'])]
        assert len(grid)==8
        for label in ['H','rho']:
            assert sum(abs(float(a[label+'_ratio']))>3 for a in grid)==int(r[label+'_above3'])
        assert (abs(float(r['rho_ratio']))>3)==('density_g_cm3:drift' in r['thermal_flags'])
    print('Verified extension trajectories:',len(saved),'of 78')

def check_an9():
    a=ROOT/'umt/al1565'
    for script in (a/'replay/replay.py',a/'comparison/compare9.py'):
        subprocess.run([sys.executable,'-I','-B',str(script)],check=True)
    scores=table('audit/ChapterComparison/results/scores.csv')
    labels={'all9':'T_AN9','without_flags':'T_AN6'}
    names={'Miedema_V2':'M','Deffrennes_V2_RK':'RK','CALPHAD_A':'CALPHAD','GRACE':'GRACE'}
    for r in table(a/'comparison/metrics.csv'):
        if r['sample'] not in labels:continue
        match,=[x for x in scores if x['selection']==labels[r['sample']] and x['system']=='ALL' and x['method']==names[r['method']]]
        assert match['n']==r['n']
        for i,j in [('MAE','mae_rows'),('RMSE','rmse'),('bias','bias')]:
            assert abs(float(r[i])-float(match[j]))<1e-8
    pilot=table(a/'reconciliation/verified.csv')
    assert len(pilot)==36 and all(r['status']=='COMPLETED' and r['exit_code']=='0:0' for r in pilot)
    st=table(a/'review/structure/summary.csv')
    assert len(st)==36 and {r['seed'] for r in st}=={r['seed'] for r in pilot}
    assert all(int(r['max_cluster'])<=7 and float(r['msd10'])>float(r['msd5'])>float(r['msd1']) for r in st)
    pure=table(a/'review/diffraction/summary.csv')
    assert len(pure)==6 and all(abs(float(r['Fs_10000fs']))<.002 for r in pure)
    b=a/'series56'
    slots=table(b/'inputs/slots.csv')
    assert len(slots)==len({(v['id'],v['replica'])for v in slots})==168
    assert len({r['seed']for r in pilot+slots})==204
    assert len({r['id'] for r in slots})==56 and not {r['id'] for r in pilot}&{r['id'] for r in slots}
    assert all(r['T_K']=='1565' and sum(int(r[k]) for k in ['N_Al','N_Ni','N_Zr'])==800 for r in slots)
    live=table(b/'progress/dispatch.csv')
    done={r['slot']:r for r in live if r['status']=='COMPLETED'}
    assert len(live)==168 and all(all(r[k]==v for k,v in s.items()) for r,s in zip(live,slots))
    means=table(b/'progress/preliminary.csv')
    assert len(means)==len(done) and {r['slot'] for r in means}==done.keys()
    for r in means:
        job=done[r['slot']]
        assert job['exit_code']=='0:0' and job['reported_done']=='1' and job['step']=='80000'
        assert all(r[k]==job[k] for k in ['id','replica','N_Al','N_Ni','N_Zr'])
        assert r['samples']=='3000' and len(r['thermo_sha256'])==64
        assert all(math.isfinite(float(r[k])) for k in ['H_kJ_mol_atom','T_K','rho_g_cm3','p_bar'])
    print('Al-Ni-Zr: 9 cells, 36 starts, 168 additional slots and',len(means),'preliminary means')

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
    check_extension()
    check_fege()
    check_natl()
    check_md()
    check_an9()
    final=ROOT/'umt/series26/final'
    subprocess.run([sys.executable,'-I','-B',str(final/'replay.py')],check=True)
    assert (final/'models29.csv').read_bytes()==(ROOT/'audit/ChapterComparison/input/models29.csv').read_bytes()
    scores=table('audit/ChapterComparison/results/scores.csv')
    labels={'all29':'T_CN29','no_primary_thermal_flags':'T_CN25'}
    names={'M_V2_Muggianu':'M','RK':'RK','CALPHAD_A':'CALPHAD','GRACE':'GRACE'}
    for row in table(final/'metrics.csv'):
        if row['sample'] in labels and row['method'] in names:
            a,=[r for r in scores if r['system']=='ALL' and r['selection']==labels[row['sample']] and r['method']==names[row['method']]]
            assert row['n']==a['n']
            assert all(abs(float(row[i])-float(a[j]))<1e-7 for i,j in [('MAE','mae_rows'),('bias','bias'),('RMSE','rmse')])
    assert len(table(final/'spatial/spatial.csv'))==78
    assert len(table('audit/Calculator/checks.csv'))==140
    assert len(table('audit/Calculator/residuals.csv'))==46 and not any(r['matches'] for r in table('audit/Calculator/residuals.csv'))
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
