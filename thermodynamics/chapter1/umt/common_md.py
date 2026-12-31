"""Cu-Ni-Zr pilot, energies in eV per cell and stresses in ASE order."""
import csv, hashlib, json, os
from pathlib import Path
import numpy as np
import ase
from ase import units
from ase.build import bulk
from ase.md.nose_hoover_chain import IsotropicMTKNPT
import grace_runtime as gr

ROOT = Path(__file__).resolve().parent
WEIGHTS = ROOT / 'kokkos.npz'
HASH = 'c8da113dc07e6c4543bf92d965edb637fe8e82abcd1f10491ef89aed55e41b28'
PLAN = ROOT / 'UMT_pilot_CuNiZr_1566K.csv'
SYMBOLS = ('Cu','Ni','Zr')
ID = ['REF-Cu-1566','REF-Ni-1566','REF-Zr-1566','657','671','685']
COUNTS = [(800,0,0),(0,800,0),(0,0,800),(771,10,19),(561,86,153),(416,138,246)]

def sha(path):
    with Path(path).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def check():
    assert gr.__version__=='0.1.4' and ase.__version__=='3.29.0'
    assert sha(WEIGHTS)==HASH
    with PLAN.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
    assert [r['id'] for r in rows]==ID and all(int(r['T_K'])==1566 for r in rows)
    assert [tuple(int(r['N_'+e]) for e in SYMBOLS) for r in rows]==COUNTS

def calculator(device,nt):
    calc=gr.GRACERuntimeCalculator(str(WEIGHTS),device=device,num_threads=nt)
    if device.split(':')[0] not in str(calc.backend).lower():
        raise RuntimeError(f'Unexpected backend {calc.backend} for {device}')
    return calc

def initial(i,seed,temp=3200.0):
    rng=np.random.default_rng(seed)
    total=np.dot(COUNTS[i],[13.5,12.6,23.8])
    a=bulk('Cu','fcc',a=(total/200)**(1/3),cubic=True).repeat((5,5,8))
    a.set_chemical_symbols(rng.permutation(np.repeat(SYMBOLS,COUNTS[i])).tolist())
    a.positions+=rng.normal(0,0.075,size=(800,3))
    p=rng.normal(size=(800,3))*np.sqrt(a.get_masses()[:,None]*units.kB*temp)
    p-=a.get_masses()[:,None]*p.sum(axis=0)/a.get_masses().sum()
    a.set_momenta(p)
    a.set_momenta(p*np.sqrt(temp/a.get_temperature()))
    return a

def npt(a,temp,dt_fs=1.0):
    return IsotropicMTKNPT(a,timestep=dt_fs*units.fs,temperature_K=temp,pressure_au=1.01325*units.bar,
        tdamp=100*units.fs,pdamp=1000*units.fs,tchain=3,pchain=3,tloop=1,ploop=1,logfile=None)

def thermo(a):
    return np.array([a.get_temperature(),-np.mean(a.get_stress(include_ideal_gas=True)[:3])/units.bar,
                     a.get_volume(),a.get_potential_energy(),a.get_kinetic_energy()])

def efs(a,calc):
    a=a.copy()
    a.calc=calc
    vals=(np.array([a.get_potential_energy()/len(a)]),a.get_forces(),a.get_stress())
    assert all(np.all(np.isfinite(v)) for v in vals)
    return vals

def dump(path,d):
    p=Path(path)
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(d,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    tmp.replace(p)
