"""Offline diagnostics and rolling report. Run in pilot directory with python -B src/review.py [system]."""
from pathlib import Path
import csv, datetime, json, sys, time, traceback
import numpy as np
R=Path('results')
P=json.load(open('configs/pilot.json'))
def read(file,default=None):
    file=Path(file)
    return json.loads(file.read_text(encoding='utf-8')) if file.exists() else default
def write(file,txt):
    file.parent.mkdir(exist_ok=True,parents=True)
    t=file.with_suffix(file.suffix+'.part')
    t.write_text(txt,encoding='utf-8')
    t.replace(file)
def save(file,obj):
    write(file,json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2))
def stats(arr):
    # Nine short descriptive blocks, not independent replicas. Compare outer thirds (3+3 blocks).
    x=np.asarray(arr,dtype=float)
    if not np.isfinite(x).all() or len(x)<18:raise ValueError('invalid thermodynamics')
    b=np.asarray([v.mean() for v in np.array_split(x,9)])
    err=float((b[:3].var(ddof=1)/3+b[-3:].var(ddof=1)/3)**.5)
    diff=float(b[-3:].mean()-b[:3].mean())
    return dict(mean=float(x.mean()),first=float(b[:3].mean()),last=float(b[-3:].mean()),
        block_means=b.tolist(),delta=diff,combined_SE=err,shift=abs(diff)>max(1e-12,2*err),
        monotonic_blocks=bool(np.all(np.diff(b)>0) or np.all(np.diff(b)<0)))
def thermo(path,n):
    x=np.genfromtxt(path/'thermo.csv',delimiter=',',names=True)
    if not np.all(np.diff(x['t_fs'])==10):raise ValueError('thermo time gap')
    return {key:stats(v) for key,v in dict(T_K=x['T_K'],p_GPa=x['p_GPa'],v_A3=x['V_A3']/n,U_eV_atom=x['U_eV']/n,
         kin_eV_atom=x['K_eV']/n,fmax=x['fmax_eV_A'],rmin=x['rmin_A']).items()}
def load_chunks(path,st):
    from ase.data import atomic_masses
    n=1000; z=None; cell=None; times=[]; frames=[]; vr=[]
    for file in sorted(path.glob('chunk_*.npz')):
        with np.load(file) as f:
            if z is None:z=f['numbers'];cell=f['cell'][0]
            if not (np.array_equal(f['ids'],np.arange(1,n+1)) and np.array_equal(z,f['numbers'])
                    and np.allclose(f['cell'],cell,atol=1e-10,rtol=0)
                    and np.allclose(cell,np.eye(3)*cell[0,0],atol=1e-10,rtol=0)):
                raise ValueError('atom or cell mismatch')
            times.append(f['t_fs'])
            if not np.array_equal(times[-1],f['step']*st['dt_fs']):raise ValueError('invalid step')
            frames.append(f['xyz'])
            if 'v' in f:
                if not np.isfinite(f['forces']).all():raise ValueError('invalid forces')
                vr.append(f['v'])
    t=np.concatenate(times)
    expected=np.arange(0,round(st['duration_ps']*1000)+1)
    expected=expected[(expected<=10000)|(expected%5==0)]
    if not np.array_equal(t,expected):raise ValueError('wrong sampling')
    x=np.concatenate(frames); v=np.concatenate(vr)
    if not np.isfinite(x).all() or len(v)!=sum(t<=10000):raise ValueError('incomplete dense series')
    # Compare stored atom velocities to unwrapped central differences.
    if not np.isfinite(v).all():raise ValueError('invalid velocities')
    dx=(x[2:len(v)]-x[:len(v)-2])/2
    err=float(np.sqrt(np.mean((dx-v[1:-1])**2)))
    if err>1.e-4:raise ValueError('velocity/position mismatch')
    return x,t,z,float(cell[0,0]),atomic_masses[z],err
def apparent_diffusion(file):
    with file.open(encoding='utf-8') as stream:
        rows=list(csv.DictReader(stream))
    ret={}
    for el in sorted(set(v['element'] for v in rows)):
        a=np.asarray([(float(v['lag_fs'])/1000,float(v['msd_A2'])) for v in rows if v['element']==el])
        a=a[a[:,0]>=a[-1,0]*.5]
        if len(a)<4 or not np.all(a>0): continue
        expo=float(np.polyfit(np.log(a[:,0]),np.log(a[:,1]),1)[0])
        val=float(np.polyfit(a[:,0],a[:,1],1)[0]/6*10)
        ret[el]=dict(D_apparent_1e9_m2_s=val,exponent=expo,t_min_ps=a[0,0],t_max_ps=a[-1,0],
                     near_linear=bool(.8<=expo<=1.2 and val>0))
    return ret
def evaluate(system,T):
    import liquid_qc,fast_qc
    dest=R/f'{system}_{T}'
    root=Path('runs/screen')/system
    hold=root/f'hold{T}'; obs=root/f'observe{T}'; st=read(obs/'stats.json')
    if st is None: raise ValueError('incomplete observation')
    started=time.perf_counter()
    dest.mkdir(parents=True,exist_ok=True)
    x,t,z,L,masses,err=load_chunks(obs,st)
    counts=P['systems'][system][:3]
    if sorted(np.unique(z,return_counts=True)[1].tolist())!=sorted(counts):raise ValueError('composition')
    for num,count in zip([40,28 if system.startswith('Ni') else 29,13],counts):
        if np.sum(z==num)!=count:raise ValueError('chemical labels')
    md={name:thermo(path,len(z)) for name,path in [('NPT',hold),('NVT',obs)]}
    save(dest/'thermo_blocks.json',md)
    check=liquid_qc.analyze(x,t,z,L,masses,dest)
    fast=fast_qc.analyze(x,t,z,L,masses,dest)
    extra=[]
    for mode,fields in [('NPT',['v_A3','U_eV_atom','T_K']),('NVT',['U_eV_atom','p_GPa','T_K'])]:
        for field in fields:
            if md[mode][field]['shift']:extra.append(mode+'_'+field)
    check.update(system=system,T_target=T,frames=len(t),origin='real_md',sample='pilot',n_starts=1,
        T_K=md['NVT']['T_K']['mean'],p_GPa=md['NVT']['p_GPa']['mean'],thermo_shifts=extra,
        density_npt=float(masses.mean()*1.66053906660/md['NPT']['v_A3']['mean']),
        D_diag=apparent_diffusion(dest/'dynamics.csv'),velocity_rms_A_fs=err,elapsed_s=time.perf_counter()-started)
    save(dest/'qc.json',check)
def full_cost():
    costs={}
    for s in P['systems']:
        sp=read(R/f'speed_{s}.json')
        if not sp:continue
        states=read(Path('runs/screen')/s/'stages.json',[])
        modes={}
        for mode,steps in [('NPT',200000),('NVT',240000)]:
            chosen=[k for k in states if k['mode']==mode and k['duration_ps']>=1]
            if chosen:
                rate=sum(k['steps'] for k in chosen)/sum(k['steps']/k['warm_rate'] for k in chosen)
            else:rate=sp[mode]['sps_io']
            modes[mode]=dict(rate_sps=rate,source='trajectory' if chosen else 'timing',
                  sps_plain=sp[mode]['sps_plain'],sps_io=sp[mode]['sps_io'],
                  seconds=steps/rate/sp[mode]['tests'][0]['dt_fs'])
        modes['hours_parent']=(modes['NPT']['seconds']+modes['NVT']['seconds'])/3600
        costs[s]=modes
    return costs
def f(v,places=2):
    return '—' if v is None else f'{v:.{places}f}'.replace('.',',')
def report():
    status=read(R/'status.json',{})
    plan=read(R/'plan.json')
    costs=full_cost()
    q=[read(R/f'{s}_{T}/qc.json') for s in P['systems'] for T in [1300,1600]]
    q=[v for v in q if v]
    labels={'checking_NVE':'идёт проверка интегратора','timing':'измеряется скорость','plan_selected':'выбран объём пилота',
           'screen':'идёт МД','diagnostics':'проверяются окна','complete':'пилот завершён','partial':'есть пропуски','stopped':'остановлено'}
    h=['# Предварительная МД Zr–Ni–Al и Zr–Cu–Al','',
        ' · '.join(filter(None,['**'+labels.get(status.get('phase'),'подготовка')+'**',status.get('system'),status.get('date')])),
        '',f"Обработано {len(q)} из 8 коротких окон. Лимит до {P['stop_at']}. В каждом составе один отдельный старт. "
        "Два окна одного состава имеют общего предка. Цель пробы — измерить стоимость, проверить интегратор и оценить доступный диапазон лагов. "
        "Времена жизни состояний и локальные медленные моды на этих данных не определялись.",'']
    if status.get('reason'):h+=['Причина остановки — '+status['reason'],'']
    h+=['## Интегратор при 2300 К, по 400 атомов','',
        '| Состав | Шаг, фс | Средняя T, К | Тренд за 5 пс, мэВ/атом | Модуль / kBT | Спектр пары | Рестарт |',
        '|---|---:|---:|---:|---:|---|---|']
    for s in ('Ni_P1','Cu_P1'):
        n=read(R/f'nve_{s}/summary.json')
        if n:
            for dt,b in n['branches'].items():
                h.append(f"| {s} | {dt} | {f(b['T_mean_K'],1)} | {f(1000*b['drift_eV_atom_5ps'],4)} | {f(b['drift_kBT'],6)} | "
                         f"{'да' if n['comparison']['spectra_pass'] else 'проверить'} | {'да' if n['timing'][dt]['restart']['passed'] else 'сбой'} |")
            if n['reasons']:h+=['',' '.join(n['reasons']),'']
    h+=['','Ориентир по дрейфу за 5 пс составляет 0,01 kBT на атом. В расчёте использована измеренная температура каждой ветви.','']
    if costs:
        h+=['## Затраты на RTX 3060 для 1000 атомов','',
           '| Состав | NPT с записью, шаг/с | NVT с записью, шаг/с | 440 пс, ч |','|---|---:|---:|---:|']
        for s,m in costs.items():
            h.append(f"| {s} | {f(m['NPT']['rate_sps'])} | {f(m['NVT']['rate_sps'])} | {f(m['hours_parent'],1)} |")
        save(R/'costs.json',costs)
        if len(costs)==4:
            hours=sum(m['hours_parent'] for m in costs.values())
            h+=['',f'При сохранении скорости оценка для четырёх полных историй равна {f(hours/24,1)} суткам. '
             f'Восемь историй разработки займут {f(2*hours/24,1)} суток. Базовые 24 истории займут {f(6*hours/24,1)} суток на одной карте. '
             'Учитываются 200 пс NPT и 240 пс NVT на историю. Разогрев, продления и анализ добавят время. Скорость другой машины необходимо измерить.']
        h+=['','До накопления реальных сегментов используются короткие пробы с уставкой 2300 К. Затем они заменяются измерениями с записью после первых 0,5 пс каждого сегмента.','']
    if plan:
        h+=['## Пилотный график','',f"Шаг {f(plan['dt_fs'],1)} фс. На состав отведено {f(plan['total_ps_per_system'])} пс. "
          f"Горячая жидкость {f(plan['hot']/1000)} пс, охлаждение {f(plan['K_ps'])} К/пс. "
          f"При каждой температуре выдержка NPT {f(plan['hold']/1000)} пс, затем NVT {f(plan['equil']/1000)} + {f(plan['obs']/1000)} пс. "
          "Объём ветви взят из второй половины выдержки NPT одного старта. Объём для серий r01–r06 не зафиксирован.",'']
    if q:
        h+=['## Наблюдения','',
            '| Состав | Цель, К | T, К | ρ NVT, г/см³ | p, ГПа | q, Å⁻¹ | τ Zr / X / Al, пс | Макс. кластер | Статус |',
            '|---|---:|---:|---:|---:|---:|---|---:|---|']
        for v in q:
            def tau(symbol):
                m=v['species'][symbol]
                if m['tau_alpha_ps'] is not None:return f(m['tau_alpha_ps'],3)
                return '>'+f(m['tau_lower_bound_ps']) if m['tau_status']=='right_censored' else '—'
            symbols=['Zr',v['system'][:2],'Al']
            ts=' / '.join(tau(i) for i in symbols)
            h.append(f"| {v['system']} | {v['T_target']} | {f(v['T_K'],1)} | {f(v['density_g_cm3'],3)} | {f(v['p_GPa'],3)} | "
               f"{f(v['q_peak_Ainv']) if v['q_resolved'] else '—'} | {ts} | {v['largest_cluster_max']} | {v['status']} |")
        h+=['','τ относится к собственной части промежуточной функции рассеяния Fs на первом максимуме невзвешенного S(q). Знак > указывает нижнюю границу. Прочерк означает отсутствие оценки. '
        'Кластеры выделены по Q₆, одного такого индикатора недостаточно для установления кристаллической фазы.','',
        '### Проверка стационарности','']
        for v in q:
            h.append(f"- {v['system']} при {v['T_target']} К, лаг до {f(v['last_lag_ps'])} пс. "
                     f"Сдвиги между третями свыше двух блочных ошибок — {', '.join(v['thermo_shifts']+v['structural_shifts']) or 'не выявлены'}. "
                     f"Флаги — {', '.join(v['flags']) or 'нет'}.")
        h+=['','Все окна короче 100 пс. Блоки могут быть коррелированы. Даже при видимом пересечении 1/e и отсутствии тренда эти окна не проходят критерии допуска основной серии. '
            'Положение ликвидуса данной модели по пилоту неизвестно. Независимой проверки DFT в восьми точках нет.']
    write(Path('reports/pilot.md'),'\n'.join(h)+'\n')
if __name__=='__main__':
    if len(sys.argv)>1:
        failed=False
        for T in (1600,1300):
            try:evaluate(sys.argv[1],T)
            except Exception:traceback.print_exc();failed=True
        report()
        if failed:sys.exit(2)
    else:report()
