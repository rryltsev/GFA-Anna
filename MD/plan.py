"""Формирование плана без запуска MD. Python 3.10+, только стандартная библиотека."""
import argparse, csv, json, io, math
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def build(cfg):
    q=cfg["md"]
    chains=[]; windows=[]
    for x in cfg["systems_X"]:
        for name,(nz,nx,na) in cfg["counts_Zr_X_Al"].items():
            if nz+nx+na!=q['N']: raise ValueError("sum of counts")
            for group,reps in cfg['replicas'].items():
                for r in reps:
                    cid=f"{x}_{name}_r{r:02d}"
                    base=cfg['seeds_base']+len(chains)*100
                    traj=dict(chain=cid,id=f"{x}_{name}",rep=r,split=group,n_Zr=nz,
                              n_Ni=nx if x=="Ni" else 0,n_Cu=nx if x=="Cu" else 0,n_Al=na)
                    traj.update({f'seed_{s}':base+i for i,s in enumerate(
                        ['positions','labels','velocities','thermostat'],1)})
                    t=q['T_initial_K']; ps=q['melt_min_ps']; parent=f'{cid}_melt'
                    for temp in q["targets_K"]:
                        if temp>=t: raise ValueError("temperatures must decrease")
                        cool=(t-temp)/q["cooling_K_per_ps"]
                        ps+=cool+q["npt_min_ps_per_T"]+q["nvt_eq_min_ps_per_T"]+q["nvt_obs_min_ps_per_T"]
                        win=f'{cid}_{temp}K'
                        windows.append(dict(window=win,chain=cid,split=group,T_K=temp,
                          role='primary' if temp==q['primary_T_K'] else 'control',
                          cooling_from=parent,cool_ps=cool,npt_checkpoint=win+'_npt',
                          npt_ps=q["npt_min_ps_per_T"],nvt_eq_ps=q["nvt_eq_min_ps_per_T"],
                          nvt_obs_ps=q["nvt_obs_min_ps_per_T"],
                          dense_inside_obs_ps=q['dense_development_ps'] if group=='development' else 0))
                        t=temp;parent=win+'_npt'
                    traj['base_ps']=ps
                    chains.append(traj)
    return chains,windows

def decisions(cfg):
    rows=[]
    for x in cfg['systems_X']:
        for name in cfg['counts_Zr_X_Al']:
            for t in cfg['md']['targets_K']:
                for model in cfg['primary_modes']:
                    mode,center,*scope=model.split('_')
                    if scope and scope[-1]!=x:continue
                    rows.append(dict(model_hash='',composition=f'{x}_{name}',T_K=t,
                      role='primary' if t==cfg['md']['primary_T_K'] else 'control',
                      center=x if center=='X' else center,mode=mode,
                      family='prism' if mode=='theta3' else ('belts' if mode=='theta5' else 'shell'),
                      n_valid_histories='',n_pass='',fraction_measurable='',b_min='',p_minor='',
                      R_A_lower='',R_B_lower='',n_centers_return='',calibration='',status='pending',
                      interpretation='',limit='',evidence=''))
    return rows

def render(rows):
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader(); w.writerows(rows)
    return out.getvalue().encode()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--config',type=Path,default=ROOT/'design/protocol.json')
    ap.add_argument('--out',type=Path,help='создать новый каталог с тремя CSV')
    ap.add_argument('--rate',type=float,help='измеренные шаги/с на одном ускорителе')
    ap.add_argument('--step-fs',type=float)
    ap.add_argument('--sample-fs',type=float)
    a=ap.parse_args(); cfg=json.loads(a.config.read_text('utf8')); md=cfg["md"]
    step=md['dt_trial_fs'] if a.step_fs is None else a.step_fs
    sample=md['sample_trial_fs'] if a.sample_fs is None else a.sample_fs
    dense=md['dense_development_fs']
    if any(v<=0 or not math.isfinite(v) for v in [sample,step,dense]+([] if a.rate is None else [a.rate])):
        ap.error('positive finite values required')
    for v in [sample,dense]:
        if not math.isclose(v/step,round(v/step)): ap.error('sampling must be a multiple of dt')
    if dense>sample:ap.error('development stride exceeds nominal sample stride')
    c,w=build(cfg)
    if a.out: a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [('chains',c),('windows',w),('decision_template',decisions(cfg))]:
        blob=render(rows)
        if a.out: (a.out/(name+'.csv')).write_bytes(blob)
        elif blob!=(ROOT/'design'/(name+'.csv')).read_bytes():
            raise SystemExit('CSV differs from protocol: '+name)
    ps=sum(i['base_ps'] for i in c);steps=round(ps*1000/step)
    count=lambda v,d: math.ceil(v*1000/d-1e-8)
    frames=sum(count(i['dense_inside_obs_ps'],dense)+count(i['nvt_obs_ps']-i['dense_inside_obs_ps'],sample) for i in w)
    print('chains, windows, base ps, steps:',len(c),len(w),ps,steps)
    print('frames in NVT observations (incl. dense), float32 xyz GB:',frames,round(frames*md['N']*12/1e9,5))
    if a.rate: print('base GPU hours for one GPU per trajectory:',round(steps/a.rate/3600,3))
if __name__=='__main__':main()
